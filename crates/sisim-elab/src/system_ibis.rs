// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

//! System-level `.IBIS`, `.PKG`, `.EBD`, `.ICM` elaboration lowering (P3-2) and
//! 2D EM Field Solver (`.MATERIAL`, `.SHAPE`, `.LAYERSTACK`, `.FSOPTIONS`, `MODELTYPE=FieldSolver`)
//! integration (P3-3).

use std::collections::HashMap;
use std::path::Path;
use std::sync::Arc;

use sisim_field2d::{
    ConductorInstance, CrossSectionProblem, DielectricLayer, FsOptions, LayerStack, MaterialSpec,
    ShapeSpec,
};
use sisim_ibis::{Corner, EbdToken, IcmSection, ModelType};
use sisim_ir::{
    Device, DeviceKind, IbisBufferDev, IbisBufferKind, IbisTerminals, NodeId, NodeTable,
    RlgcLineDev, RlgcTablePoint, SParamDelayMode, SParamDev,
};
use sisim_netlist::DotBlockCmd;
use sisim_source::code::{E_IO_ERROR, E_SYNTAX};
use sisim_source::{Diagnostic, Origin, SearchPath, SourceMap};

use crate::external::ExternalCache;

fn strip_quotes(s: &str) -> &str {
    s.trim().trim_matches(|c| c == '\'' || c == '"')
}

fn find_param<'a>(params: &'a [(String, String)], key: &str) -> Option<&'a str> {
    params
        .iter()
        .rev()
        .find(|(k, _)| k.eq_ignore_ascii_case(key))
        .map(|(_, v)| strip_quotes(v))
}

fn resolve_file(
    raw: &str,
    origin: &Origin,
    sources: &SourceMap,
    search: &SearchPath,
) -> Option<std::path::PathBuf> {
    let cur = sources.get(origin.span.file).map(|f| f.path.as_path());
    search.resolve(cur, strip_quotes(raw))
}

/// Lower a `.PKG` card (`[Define Package Model]` in `.pkg` or `.ibs`) into coupled RLC devices.
#[allow(clippy::too_many_arguments)]
pub fn lower_pkg_card(
    card: &DotBlockCmd,
    origin: &Origin,
    nodes: &mut NodeTable,
    devices: &mut Vec<Device>,
    sources: &SourceMap,
    search: &SearchPath,
    diags: &mut Vec<Diagnostic>,
) {
    let Some(file_ref) = find_param(&card.params, "file") else {
        diags.push(Diagnostic::error(
            E_SYNTAX,
            format!(".PKG '{}' missing FILE=<path>", card.name),
            origin.clone(),
        ));
        return;
    };
    let Some(path) = resolve_file(file_ref, origin, sources, search) else {
        diags.push(Diagnostic::error(
            E_IO_ERROR,
            format!(".PKG '{}' cannot locate file '{file_ref}'", card.name),
            origin.clone(),
        ));
        return;
    };
    let pkgs = match sisim_ibis::parse_pkg_file(&path) {
        Ok(v) => v,
        Err(e) => {
            diags.push(Diagnostic::error(
                E_IO_ERROR,
                format!(".PKG '{}' parse error: {e}", card.name),
                origin.clone(),
            ));
            return;
        }
    };
    let model_name =
        find_param(&card.params, "model").or_else(|| find_param(&card.params, "pkgmodel"));
    let pkg = match model_name {
        Some(mn) => pkgs.iter().find(|p| p.name.eq_ignore_ascii_case(mn)),
        None => pkgs.first(),
    };
    let Some(pkg) = pkg else {
        diags.push(Diagnostic::error(
            E_SYNTAX,
            format!(
                ".PKG '{}' found no matching [Define Package Model]",
                card.name
            ),
            origin.clone(),
        ));
        return;
    };

    let prefix = if card.name.is_empty() {
        "pkg"
    } else {
        card.name.as_str()
    };
    let n = pkg.pins.len();
    let die_prefix = find_param(&card.params, "die_prefix").unwrap_or("die");
    let pin_prefix = find_param(&card.params, "pin_prefix").unwrap_or("pin");

    let mut ind_names: Vec<Option<String>> = vec![None; n];
    let mut l_diag: Vec<f64> = vec![0.0; n];

    for (i, pin) in pkg.pins.iter().enumerate() {
        let n_die = nodes.intern(&format!("{prefix}_{die_prefix}_{pin}"));
        let n_pin = nodes.intern(&format!("{prefix}_{pin_prefix}_{pin}"));
        let r_ii = pkg.r_mat.get(i * n + i).copied().unwrap_or(0.0);
        let l_ii = pkg.l_mat.get(i * n + i).copied().unwrap_or(0.0);
        let c_ii = pkg.c_mat.get(i * n + i).copied().unwrap_or(0.0);

        // Series R + L from die to pin
        if r_ii > 0.0 && l_ii > 0.0 {
            let n_mid = nodes.intern(&format!("{prefix}_mid_{pin}"));
            devices.push(Device {
                name: format!("R_{prefix}_{pin}"),
                kind: DeviceKind::Resistor {
                    n1: n_die,
                    n2: n_mid,
                    resistance: r_ii,
                },
                origin: origin.clone(),
            });
            let lname = format!("L_{prefix}_{pin}");
            devices.push(Device {
                name: lname.clone(),
                kind: DeviceKind::Inductor {
                    n1: n_mid,
                    n2: n_pin,
                    inductance: l_ii,
                    ic: None,
                },
                origin: origin.clone(),
            });
            ind_names[i] = Some(lname);
            l_diag[i] = l_ii;
        } else if l_ii > 0.0 {
            let lname = format!("L_{prefix}_{pin}");
            devices.push(Device {
                name: lname.clone(),
                kind: DeviceKind::Inductor {
                    n1: n_die,
                    n2: n_pin,
                    inductance: l_ii,
                    ic: None,
                },
                origin: origin.clone(),
            });
            ind_names[i] = Some(lname);
            l_diag[i] = l_ii;
        } else {
            devices.push(Device {
                name: format!("R_{prefix}_{pin}"),
                kind: DeviceKind::Resistor {
                    n1: n_die,
                    n2: n_pin,
                    resistance: r_ii.max(1e-6),
                },
                origin: origin.clone(),
            });
        }

        // Shunt Maxwell capacitance (split half at die, half at pin)
        let mut c_self = c_ii;
        for j in 0..n {
            if j != i {
                c_self += pkg.c_mat.get(i * n + j).copied().unwrap_or(0.0);
            }
        }
        if c_self > 1e-18 {
            devices.push(Device {
                name: format!("C_{prefix}_die_{pin}"),
                kind: DeviceKind::Capacitor {
                    n1: n_die,
                    n2: NodeId::GROUND,
                    capacitance: 0.5 * c_self,
                    ic: None,
                },
                origin: origin.clone(),
            });
            devices.push(Device {
                name: format!("C_{prefix}_pin_{pin}"),
                kind: DeviceKind::Capacitor {
                    n1: n_pin,
                    n2: NodeId::GROUND,
                    capacitance: 0.5 * c_self,
                    ic: None,
                },
                origin: origin.clone(),
            });
        }
    }

    // Mutual inductance & mutual capacitance between pins i < j
    for i in 0..n {
        for j in (i + 1)..n {
            let m_ij = pkg.l_mat.get(i * n + j).copied().unwrap_or(0.0);
            if m_ij.abs() > 1e-18
                && let (Some(l1), Some(l2)) = (&ind_names[i], &ind_names[j])
                && l_diag[i] > 0.0
                && l_diag[j] > 0.0
            {
                let k = (m_ij / (l_diag[i] * l_diag[j]).sqrt()).clamp(-0.999, 0.999);
                devices.push(Device {
                    name: format!("K_{prefix}_{i}_{j}"),
                    kind: DeviceKind::Mutual {
                        l1_name: l1.clone(),
                        l2_name: l2.clone(),
                        k,
                    },
                    origin: origin.clone(),
                });
            }
            let c_mut = -pkg.c_mat.get(i * n + j).copied().unwrap_or(0.0);
            if c_mut > 1e-18 {
                let n_pi = nodes.intern(&format!("{prefix}_{pin_prefix}_{}", pkg.pins[i]));
                let n_pj = nodes.intern(&format!("{prefix}_{pin_prefix}_{}", pkg.pins[j]));
                devices.push(Device {
                    name: format!("Cm_{prefix}_{i}_{j}"),
                    kind: DeviceKind::Capacitor {
                        n1: n_pi,
                        n2: n_pj,
                        capacitance: c_mut,
                        ic: None,
                    },
                    origin: origin.clone(),
                });
            }
        }
    }
}

/// Lower an `.EBD` card (`[Begin Board Description]` paths, forks, lumped/distributed segments).
#[allow(clippy::too_many_arguments)]
pub fn lower_ebd_card(
    card: &DotBlockCmd,
    origin: &Origin,
    nodes: &mut NodeTable,
    devices: &mut Vec<Device>,
    sources: &SourceMap,
    search: &SearchPath,
    diags: &mut Vec<Diagnostic>,
) {
    let Some(file_ref) = find_param(&card.params, "file") else {
        diags.push(Diagnostic::error(
            E_SYNTAX,
            format!(".EBD '{}' missing FILE=<path>", card.name),
            origin.clone(),
        ));
        return;
    };
    let Some(path) = resolve_file(file_ref, origin, sources, search) else {
        diags.push(Diagnostic::error(
            E_IO_ERROR,
            format!(".EBD '{}' cannot locate file '{file_ref}'", card.name),
            origin.clone(),
        ));
        return;
    };
    let ebd = match sisim_ibis::parse_ebd_file(&path) {
        Ok(v) => v,
        Err(e) => {
            diags.push(Diagnostic::error(
                E_IO_ERROR,
                format!(".EBD '{}' parse error: {e}", card.name),
                origin.clone(),
            ));
            return;
        }
    };

    let prefix = if card.name.is_empty() {
        "ebd"
    } else {
        card.name.as_str()
    };

    for (pi, ep) in ebd.paths.iter().enumerate() {
        let mut cur_node: Option<NodeId> = None;
        let mut fork_stack: Vec<NodeId> = Vec::new();
        let mut seg_idx = 0usize;

        for tok in &ep.tokens {
            match tok {
                EbdToken::Pin(p) => {
                    let nid = nodes.intern(&format!("{prefix}_{p}"));
                    if let Some(prev) = cur_node {
                        devices.push(Device {
                            name: format!("R_{prefix}_p{pi}_join{seg_idx}"),
                            kind: DeviceKind::Resistor {
                                n1: prev,
                                n2: nid,
                                resistance: 1e-6,
                            },
                            origin: origin.clone(),
                        });
                    }
                    cur_node = Some(nid);
                }
                EbdToken::Node(nd) => {
                    let clean = nd.replace('.', "_");
                    let nid = nodes.intern(&format!("{prefix}_{clean}"));
                    if let Some(prev) = cur_node {
                        devices.push(Device {
                            name: format!("R_{prefix}_p{pi}_nd{seg_idx}"),
                            kind: DeviceKind::Resistor {
                                n1: prev,
                                n2: nid,
                                resistance: 1e-6,
                            },
                            origin: origin.clone(),
                        });
                    }
                    cur_node = Some(nid);
                }
                EbdToken::Fork => {
                    if let Some(n) = cur_node {
                        fork_stack.push(n);
                    }
                }
                EbdToken::Endfork => {
                    if let Some(saved) = fork_stack.pop() {
                        cur_node = Some(saved);
                    }
                }
                EbdToken::Segment { len, l, r, c } => {
                    let start =
                        cur_node.unwrap_or_else(|| nodes.intern(&format!("{prefix}_p{pi}_start")));
                    let end = nodes.intern(&format!("{prefix}_p{pi}_s{seg_idx}"));
                    if *len > 0.0 && *l > 0.0 && *c > 0.0 {
                        // Distributed transmission segment -> 1-conductor W-line
                        devices.push(Device {
                            name: format!("W_{prefix}_p{pi}_s{seg_idx}"),
                            kind: DeviceKind::RlgcLine(RlgcLineDev {
                                n_lines: 1,
                                left_nodes: vec![start],
                                left_ref: NodeId::GROUND,
                                right_nodes: vec![end],
                                right_ref: NodeId::GROUND,
                                length: *len,
                                r0: vec![*r],
                                l0: vec![*l],
                                g0: vec![0.0],
                                c0: vec![*c],
                                rs: None,
                                gd: None,
                                table: None,
                                fgd: None,
                            }),
                            origin: origin.clone(),
                        });
                    } else {
                        // Lumped RLC segment (`Len=0`)
                        let r_val = if *len > 0.0 { r * len } else { *r };
                        let l_val = if *len > 0.0 { l * len } else { *l };
                        let c_val = if *len > 0.0 { c * len } else { *c };
                        if r_val > 0.0 && l_val > 0.0 {
                            let mid = nodes.intern(&format!("{prefix}_p{pi}_sm{seg_idx}"));
                            devices.push(Device {
                                name: format!("R_{prefix}_p{pi}_s{seg_idx}"),
                                kind: DeviceKind::Resistor {
                                    n1: start,
                                    n2: mid,
                                    resistance: r_val,
                                },
                                origin: origin.clone(),
                            });
                            devices.push(Device {
                                name: format!("L_{prefix}_p{pi}_s{seg_idx}"),
                                kind: DeviceKind::Inductor {
                                    n1: mid,
                                    n2: end,
                                    inductance: l_val,
                                    ic: None,
                                },
                                origin: origin.clone(),
                            });
                        } else if l_val > 0.0 {
                            devices.push(Device {
                                name: format!("L_{prefix}_p{pi}_s{seg_idx}"),
                                kind: DeviceKind::Inductor {
                                    n1: start,
                                    n2: end,
                                    inductance: l_val,
                                    ic: None,
                                },
                                origin: origin.clone(),
                            });
                        } else {
                            devices.push(Device {
                                name: format!("R_{prefix}_p{pi}_s{seg_idx}"),
                                kind: DeviceKind::Resistor {
                                    n1: start,
                                    n2: end,
                                    resistance: r_val.max(1e-6),
                                },
                                origin: origin.clone(),
                            });
                        }
                        if c_val > 1e-18 {
                            devices.push(Device {
                                name: format!("C_{prefix}_p{pi}_s{seg_idx}"),
                                kind: DeviceKind::Capacitor {
                                    n1: end,
                                    n2: NodeId::GROUND,
                                    capacitance: c_val,
                                    ic: None,
                                },
                                origin: origin.clone(),
                            });
                        }
                    }
                    cur_node = Some(end);
                    seg_idx += 1;
                }
            }
        }
    }
}

/// Lower an `.ICM` card (`[Begin ICM Model]` RLGC or Touchstone S-parameter sections).
#[allow(clippy::too_many_arguments)]
pub fn lower_icm_card(
    card: &DotBlockCmd,
    origin: &Origin,
    nodes: &mut NodeTable,
    devices: &mut Vec<Device>,
    ext_cache: &mut ExternalCache,
    sources: &SourceMap,
    search: &SearchPath,
    diags: &mut Vec<Diagnostic>,
) {
    let Some(file_ref) = find_param(&card.params, "file") else {
        diags.push(Diagnostic::error(
            E_SYNTAX,
            format!(".ICM '{}' missing FILE=<path>", card.name),
            origin.clone(),
        ));
        return;
    };
    let Some(path) = resolve_file(file_ref, origin, sources, search) else {
        diags.push(Diagnostic::error(
            E_IO_ERROR,
            format!(".ICM '{}' cannot locate file '{file_ref}'", card.name),
            origin.clone(),
        ));
        return;
    };
    let icm = match sisim_ibis::parse_icm_file(&path) {
        Ok(v) => v,
        Err(e) => {
            diags.push(Diagnostic::error(
                E_IO_ERROR,
                format!(".ICM '{}' parse error: {e}", card.name),
                origin.clone(),
            ));
            return;
        }
    };
    let model_name = find_param(&card.params, "model");
    let model = match model_name {
        Some(mn) => icm.models.iter().find(|m| m.name.eq_ignore_ascii_case(mn)),
        None => icm.models.first(),
    };
    let Some(model) = model else {
        diags.push(Diagnostic::error(
            E_SYNTAX,
            format!(".ICM '{}' found no matching [Begin ICM Model]", card.name),
            origin.clone(),
        ));
        return;
    };

    let prefix = if card.name.is_empty() {
        "icm"
    } else {
        card.name.as_str()
    };

    for (si, sec) in model.sections.iter().enumerate() {
        match sec {
            IcmSection::Rlgc {
                n_lines,
                length,
                r0,
                l0,
                g0,
                c0,
            } => {
                let left_nodes: Vec<NodeId> = (0..*n_lines)
                    .map(|k| nodes.intern(&format!("{prefix}_in_{}", k + 1)))
                    .collect();
                let right_nodes: Vec<NodeId> = (0..*n_lines)
                    .map(|k| nodes.intern(&format!("{prefix}_out_{}", k + 1)))
                    .collect();
                devices.push(Device {
                    name: format!("W_{prefix}_s{si}"),
                    kind: DeviceKind::RlgcLine(RlgcLineDev {
                        n_lines: *n_lines,
                        left_nodes,
                        left_ref: NodeId::GROUND,
                        right_nodes,
                        right_ref: NodeId::GROUND,
                        length: *length,
                        r0: r0.clone(),
                        l0: l0.clone(),
                        g0: g0.clone(),
                        c0: c0.clone(),
                        rs: None,
                        gd: None,
                        table: None,
                        fgd: None,
                    }),
                    origin: origin.clone(),
                });
            }
            IcmSection::SParam { file, .. } => {
                if let Some(net) = ext_cache.load_touchstone(file, origin, sources, search, diags) {
                    let ports: Vec<(NodeId, NodeId)> = (0..net.num_ports)
                        .map(|k| {
                            (
                                nodes.intern(&format!("{prefix}_p{}", k + 1)),
                                NodeId::GROUND,
                            )
                        })
                        .collect();
                    devices.push(Device {
                        name: format!("S_{prefix}_s{si}"),
                        kind: DeviceKind::SParam(SParamDev {
                            ports,
                            network: net,
                            z0_override: None,
                            delay_mode: SParamDelayMode::Auto,
                        }),
                        origin: origin.clone(),
                    });
                }
            }
        }
    }
}

/// Lower a system-level `.IBIS` component instantiation card into `IbisBuffer` devices per pin.
#[allow(clippy::too_many_arguments)]
pub fn lower_ibis_component_card(
    card: &DotBlockCmd,
    origin: &Origin,
    nodes: &mut NodeTable,
    devices: &mut Vec<Device>,
    ext_cache: &mut ExternalCache,
    sources: &SourceMap,
    search: &SearchPath,
    diags: &mut Vec<Diagnostic>,
) {
    let Some(file_ref) = find_param(&card.params, "file") else {
        diags.push(Diagnostic::error(
            E_SYNTAX,
            format!(".IBIS '{}' missing FILE=<path>", card.name),
            origin.clone(),
        ));
        return;
    };
    let Some(ibis_file) = ext_cache.load_ibis(file_ref, origin, sources, search, diags) else {
        return;
    };
    let comp_name = find_param(&card.params, "component");
    let comp = match comp_name {
        Some(cn) => ibis_file
            .components
            .iter()
            .find(|c| c.name.eq_ignore_ascii_case(cn)),
        None => ibis_file.components.first(),
    };
    let Some(comp) = comp else {
        diags.push(Diagnostic::error(
            E_SYNTAX,
            format!(".IBIS '{}' found no matching [Component]", card.name),
            origin.clone(),
        ));
        return;
    };

    let corner = match find_param(&card.params, "typ")
        .or_else(|| find_param(&card.params, "corner"))
        .map(|s| s.to_ascii_lowercase())
        .as_deref()
    {
        Some("min") => Corner::Min,
        Some("max") => Corner::Max,
        Some("fast") => Corner::Fast,
        Some("slow") => Corner::Slow,
        _ => Corner::Typ,
    };

    let prefix = if card.name.is_empty() {
        comp.name.as_str()
    } else {
        card.name.as_str()
    };

    for pin in &comp.pins {
        let Some(model) = ibis_file.find_model(&pin.model_name) else {
            continue;
        };
        let kind = match model.model_type {
            ModelType::Input | ModelType::InputEcl => IbisBufferKind::Input,
            ModelType::Output | ModelType::OutputEcl => IbisBufferKind::Output,
            ModelType::Io | ModelType::IoEcl => IbisBufferKind::Io,
            ModelType::ThreeState => IbisBufferKind::ThreeState,
            ModelType::OpenDrain
            | ModelType::OpenSink
            | ModelType::IoOpenDrain
            | ModelType::IoOpenSink => IbisBufferKind::OpenDrain,
            ModelType::OpenSource | ModelType::IoOpenSource => IbisBufferKind::OpenSource,
            _ => IbisBufferKind::Terminator,
        };
        let nd_pad = nodes.intern(&format!("{prefix}_{}", pin.pin));
        let nd_pu = Some(nodes.intern(&format!("{prefix}_pu_{}", pin.pin)));
        let nd_pd = Some(nodes.intern(&format!("{prefix}_pd_{}", pin.pin)));
        let nd_in = if model.model_type.is_driver() {
            Some(nodes.intern(&format!("{prefix}_in_{}", pin.pin)))
        } else {
            None
        };
        let nd_en = if model.model_type.has_enable() {
            Some(nodes.intern(&format!("{prefix}_en_{}", pin.pin)))
        } else {
            None
        };
        let nd_out = if model.model_type.is_receiver() {
            Some(nodes.intern(&format!("{prefix}_out_{}", pin.pin)))
        } else {
            None
        };
        let r_pkg = pin
            .r_pin
            .or_else(|| comp.package.r_pkg.get(corner))
            .unwrap_or(0.0);
        let l_pkg = pin
            .l_pin
            .or_else(|| comp.package.l_pkg.get(corner))
            .unwrap_or(0.0);
        let c_pkg = pin
            .c_pin
            .or_else(|| comp.package.c_pkg.get(corner))
            .unwrap_or(0.0);
        let package_rlc = if r_pkg > 0.0 || l_pkg > 0.0 || c_pkg > 0.0 {
            Some((r_pkg, l_pkg, c_pkg))
        } else {
            None
        };
        devices.push(Device {
            name: format!("B_{prefix}_{}", pin.pin),
            kind: DeviceKind::IbisBuffer(IbisBufferDev {
                kind,
                terminals: IbisTerminals {
                    nd_pu,
                    nd_pd,
                    nd_pc: nd_pu,
                    nd_gc: nd_pd,
                    nd_pad,
                    nd_in,
                    nd_en,
                    nd_out_of_in: nd_out,
                },
                model: Arc::new(model.clone()),
                corner,
                power_on: true,
                package_rlc,
                rm_dly_rwf: None,
                rm_dly_fwf: None,
                rm_tail_rwf: None,
                rm_tail_fwf: None,
            }),
            origin: origin.clone(),
        });
    }
}

/// Collected `.MATERIAL`, `.SHAPE`, `.LAYERSTACK`, `.FSOPTIONS` environment for `MODELTYPE=FieldSolver`.
#[derive(Debug, Default)]
pub struct FieldSolverEnv {
    pub materials: HashMap<String, MaterialSpec>,
    pub shapes: HashMap<String, ShapeSpec>,
    pub layerstacks: HashMap<String, LayerStack>,
    pub options: HashMap<String, FsOptions>,
}

impl FieldSolverEnv {
    pub fn register_material(&mut self, card: &DotBlockCmd) {
        let name = card.name.to_ascii_lowercase();
        let is_metal = card
            .positional
            .iter()
            .any(|p| p.eq_ignore_ascii_case("metal"))
            || find_param(&card.params, "type")
                .map(|s| s.eq_ignore_ascii_case("metal"))
                .unwrap_or(false)
            || find_param(&card.params, "conductivity").is_some()
                && find_param(&card.params, "dielectric").is_none()
                && find_param(&card.params, "er").is_none();

        let parse_num = |key: &str| -> Option<f64> {
            find_param(&card.params, key).and_then(|v| sisim_expr::parse_number(v).ok())
        };
        let spec = if is_metal {
            MaterialSpec::Metal {
                conductivity: parse_num("conductivity").unwrap_or(5.8e7),
                roughness_rms: parse_num("roughness")
                    .or_else(|| parse_num("roughness_rms"))
                    .unwrap_or(0.0),
            }
        } else {
            MaterialSpec::Dielectric {
                er: parse_num("dielectric")
                    .or_else(|| parse_num("er"))
                    .unwrap_or(1.0),
                loss_tangent: parse_num("losstangent")
                    .or_else(|| parse_num("tand"))
                    .unwrap_or(0.0),
                conductivity: parse_num("conductivity").unwrap_or(0.0),
                fgd_hz: parse_num("fgd").unwrap_or(1.0e9),
            }
        };
        self.materials.insert(name, spec);
    }

    pub fn register_shape(&mut self, card: &DotBlockCmd) {
        let name = card.name.to_ascii_lowercase();
        let kind = card
            .positional
            .first()
            .map(|s| s.to_ascii_lowercase())
            .or_else(|| find_param(&card.params, "type").map(|s| s.to_ascii_lowercase()))
            .unwrap_or_else(|| "rectangle".into());
        let parse_num = |key: &str| -> Option<f64> {
            find_param(&card.params, key).and_then(|v| sisim_expr::parse_number(v).ok())
        };
        let spec = if kind.starts_with("circ") {
            ShapeSpec::Circle {
                radius: parse_num("radius").unwrap_or(50e-6),
            }
        } else if kind.starts_with("trap") {
            let bw = parse_num("bottom_width")
                .or_else(|| parse_num("width"))
                .unwrap_or(100e-6);
            let tw = parse_num("top_width").unwrap_or(bw);
            let h = parse_num("height")
                .or_else(|| parse_num("thickness"))
                .unwrap_or(35e-6);
            ShapeSpec::Trapezoid {
                bottom_width: bw,
                top_width: tw,
                height: h,
            }
        } else {
            ShapeSpec::Rectangle {
                width: parse_num("width").unwrap_or(100e-6),
                height: parse_num("height")
                    .or_else(|| parse_num("thickness"))
                    .unwrap_or(35e-6),
            }
        };
        self.shapes.insert(name, spec);
    }

    pub fn register_layerstack(&mut self, card: &DotBlockCmd) {
        let name = card.name.to_ascii_lowercase();
        let mut y_cur = 0.0_f64;
        let mut bottom_gnd: Option<f64> = None;
        let mut top_gnd: Option<f64> = None;
        let mut gnd_sigma = 5.8e7_f64;
        let mut layers = Vec::new();

        // Parse ordered `STACK=(mat, thickness)` or `LAYER=(mat, thickness)` tuples
        for (k, v) in &card.params {
            let kl = k.to_ascii_lowercase();
            if kl == "stack" || kl == "layer" {
                let cleaned = v
                    .trim()
                    .trim_matches(|c| c == '(' || c == ')' || c == '\'' || c == '"');
                let toks: Vec<&str> = cleaned
                    .split(|c: char| c == ',' || c.is_ascii_whitespace())
                    .filter(|s| !s.is_empty())
                    .collect();
                if toks.len() >= 2 {
                    let mat_name = toks[0].to_ascii_lowercase();
                    let thick = sisim_expr::parse_number(toks[1]).unwrap_or(0.0);
                    match self.materials.get(&mat_name) {
                        Some(MaterialSpec::Metal { conductivity, .. }) => {
                            gnd_sigma = *conductivity;
                            if bottom_gnd.is_none() && layers.is_empty() {
                                y_cur += thick;
                                bottom_gnd = Some(y_cur);
                            } else {
                                top_gnd = Some(y_cur);
                                y_cur += thick;
                            }
                        }
                        Some(MaterialSpec::Dielectric {
                            er,
                            loss_tangent,
                            fgd_hz,
                            ..
                        }) => {
                            if bottom_gnd.is_none() && layers.is_empty() {
                                bottom_gnd = Some(y_cur);
                            }
                            let y0 = y_cur;
                            y_cur += thick;
                            layers.push(DielectricLayer {
                                y_bottom: y0,
                                y_top: y_cur,
                                er: *er,
                                loss_tangent: *loss_tangent,
                                fgd_hz: *fgd_hz,
                            });
                        }
                        None => {
                            if mat_name.contains("pec")
                                || mat_name.contains("gnd")
                                || mat_name.contains("copper")
                                || mat_name.contains("cu")
                            {
                                if bottom_gnd.is_none() && layers.is_empty() {
                                    y_cur += thick;
                                    bottom_gnd = Some(y_cur);
                                } else {
                                    top_gnd = Some(y_cur);
                                    y_cur += thick;
                                }
                            } else {
                                let y0 = y_cur;
                                y_cur += thick;
                                layers.push(DielectricLayer {
                                    y_bottom: y0,
                                    y_top: y_cur,
                                    er: 1.0,
                                    loss_tangent: 0.0,
                                    fgd_hz: 1.0e9,
                                });
                            }
                        }
                    }
                }
            }
        }
        if bottom_gnd.is_none() {
            bottom_gnd = Some(0.0);
        }
        self.layerstacks.insert(
            name,
            LayerStack {
                bottom_ground_y: bottom_gnd,
                top_ground_y: top_gnd,
                ground_conductivity: gnd_sigma,
                dielectric_layers: layers,
            },
        );
    }

    pub fn register_fsoptions(&mut self, card: &DotBlockCmd) {
        let name = card.name.to_ascii_lowercase();
        let mut opts = FsOptions::default();
        if let Some(acc) = find_param(&card.params, "accuracy") {
            opts.panels_per_face = match acc.to_ascii_lowercase().as_str() {
                "low" => 10,
                "high" | "ultra" => 24,
                _ => 16,
            };
        }
        if let Some(fmax) = find_param(&card.params, "maxfreq")
            .or_else(|| find_param(&card.params, "fmax"))
            .and_then(|v| sisim_expr::parse_number(v).ok())
        {
            opts.max_freq_hz = fmax;
        }
        self.options.insert(name, opts);
    }

    /// Solve a `.MODEL ... W MODELTYPE=FieldSolver` specification into frequency-tabulated `RlgcTablePoint`s.
    pub fn solve_wline_fieldsolver(
        &self,
        params: &[(String, String)],
        n_lines: usize,
        origin: &Origin,
        diags: &mut Vec<Diagnostic>,
    ) -> Option<Vec<RlgcTablePoint>> {
        let stack_name = find_param(params, "layerstack")?.to_ascii_lowercase();
        let Some(stack) = self.layerstacks.get(&stack_name) else {
            diags.push(Diagnostic::error(
                E_SYNTAX,
                format!("FieldSolver W-line references undefined .LAYERSTACK '{stack_name}'"),
                origin.clone(),
            ));
            return None;
        };

        let opts = find_param(params, "fsoptions")
            .and_then(|s| self.options.get(&s.to_ascii_lowercase()))
            .cloned()
            .unwrap_or_default();

        // Parse each `CONDUCTOR=(SHAPE=s, MATERIAL=m, ORIGIN=(x, y))` clause
        let mut conductors = Vec::new();
        for (k, v) in params {
            if !k.eq_ignore_ascii_case("conductor") {
                continue;
            }
            let inner = v
                .trim()
                .trim_matches(|c| c == '(' || c == ')' || c == '\'' || c == '"');
            let mut shape_name = String::new();
            let mut mat_name = String::new();
            let mut origin_x = 0.0_f64;
            let mut origin_y = stack
                .dielectric_layers
                .first()
                .map(|l| l.y_top)
                .unwrap_or(100e-6);

            // Tokenize key=val pairs inside CONDUCTOR=(...)
            let normalized = inner
                .replace("ORIGIN=", "ORIGIN:")
                .replace("origin=", "ORIGIN:")
                .replace("Origin=", "ORIGIN:");
            if let Some(pos) = normalized.find("ORIGIN:") {
                let after = &normalized[pos + 7..];
                let paren = after
                    .trim_start()
                    .trim_start_matches('(')
                    .split(')')
                    .next()
                    .unwrap_or("");
                let coords: Vec<f64> = paren
                    .split(|c: char| c == ',' || c.is_ascii_whitespace())
                    .filter(|s| !s.is_empty())
                    .filter_map(|s| sisim_expr::parse_number(s).ok())
                    .collect();
                if coords.len() >= 2 {
                    origin_x = coords[0];
                    origin_y = coords[1];
                }
            }
            for piece in inner.split(|c: char| c == ',' || c.is_ascii_whitespace()) {
                if let Some((pk, pv)) = piece.split_once('=') {
                    let pkl = pk.trim().to_ascii_lowercase();
                    let pvl = strip_quotes(pv).to_ascii_lowercase();
                    if pkl == "shape" {
                        shape_name = pvl;
                    } else if pkl == "material" {
                        mat_name = pvl;
                    }
                }
            }

            let shape = self
                .shapes
                .get(&shape_name)
                .cloned()
                .unwrap_or(ShapeSpec::Rectangle {
                    width: 100e-6,
                    height: 35e-6,
                });
            let (conductivity, roughness_rms) = match self.materials.get(&mat_name) {
                Some(MaterialSpec::Metal {
                    conductivity,
                    roughness_rms,
                }) => (*conductivity, *roughness_rms),
                _ => (5.8e7, 0.0),
            };
            conductors.push(ConductorInstance {
                name: format!("c{}", conductors.len()),
                shape,
                origin_x,
                origin_y,
                conductivity,
                roughness_rms,
            });
        }

        if conductors.len() != n_lines {
            diags.push(Diagnostic::error(
                E_SYNTAX,
                format!(
                    "FieldSolver W-line expects N={n_lines} CONDUCTOR=(...) entries, found {}",
                    conductors.len()
                ),
                origin.clone(),
            ));
            return None;
        }

        let problem = CrossSectionProblem {
            stack: stack.clone(),
            signal_conductors: conductors,
            options: opts,
        };
        match sisim_field2d::solve_cross_section(&problem) {
            Ok(solved) => {
                // Optional RLGCFILE output export
                if let Some(out_file) = find_param(params, "rlgcfile") {
                    let p = Path::new(out_file);
                    let _ = std::fs::write(p, solved.format_rlgc_file());
                }
                let pts = solved
                    .samples
                    .into_iter()
                    .map(|s| RlgcTablePoint {
                        freq_hz: s.freq_hz,
                        r: s.r,
                        l: s.l,
                        g: s.g,
                        c: s.c,
                    })
                    .collect();
                Some(pts)
            }
            Err(e) => {
                diags.push(Diagnostic::error(
                    E_SYNTAX,
                    format!("FieldSolver 2D EM solve failed: {e}"),
                    origin.clone(),
                ));
                None
            }
        }
    }
}
