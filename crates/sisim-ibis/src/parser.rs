// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::fs;
use std::path::Path;

use thiserror::Error;

use crate::model::*;

#[derive(Debug, Error)]
pub enum IbisError {
    #[error("I/O error reading IBIS file '{path}': {source}")]
    Io {
        path: String,
        #[source]
        source: std::io::Error,
    },
    #[error("IBIS parse error at line {line}: {message}")]
    Parse { line: usize, message: String },
}

/// Parse an IBIS scaled numeric literal (IBIS 7.2 §3: `T, G, M=1e6, k/K=1e3, m=1e-3, u, n, p, f`,
/// trailing unit letters like `V, A, F, H, s, Ohm, Ohms, C` ignored; `NA` -> None).
pub fn parse_ibis_number(tok: &str) -> Option<f64> {
    let s = tok.trim();
    if s.is_empty() || s.eq_ignore_ascii_case("na") {
        return None;
    }
    let bytes = s.as_bytes();
    let mut i = 0;
    if i < bytes.len() && (bytes[i] == b'+' || bytes[i] == b'-') {
        i += 1;
    }
    let mut has_digits = false;
    while i < bytes.len() && bytes[i].is_ascii_digit() {
        has_digits = true;
        i += 1;
    }
    if i < bytes.len() && bytes[i] == b'.' {
        i += 1;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            has_digits = true;
            i += 1;
        }
    }
    if !has_digits {
        return None;
    }
    if i < bytes.len() && matches!(bytes[i], b'e' | b'E') {
        let save = i;
        i += 1;
        if i < bytes.len() && (bytes[i] == b'+' || bytes[i] == b'-') {
            i += 1;
        }
        let exp_start = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        if i == exp_start {
            i = save;
        }
    }
    let base: f64 = s[..i].parse().ok()?;
    let suffix = &s[i..];
    if suffix.is_empty() {
        return Some(base);
    }
    let first = suffix.as_bytes()[0];
    let lower = suffix.to_ascii_lowercase();
    let scale = if lower.starts_with("meg") {
        1e6
    } else if first == b'T' {
        1e12
    } else if first == b'G' {
        1e9
    } else if first == b'M' {
        1e6
    } else if first == b'k' || first == b'K' {
        1e3
    } else if first == b'm' {
        1e-3
    } else if first == b'u' || first == b'U' {
        1e-6
    } else if first == b'n' || first == b'N' {
        1e-9
    } else if first == b'p' || first == b'P' {
        1e-12
    } else if first == b'f' || first == b'F' {
        // Watch out for `1.0F` (Farad) vs `1.0fF` (femtoFarad) or `1.0f`
        if suffix == "F" { 1.0 } else { 1e-15 }
    } else {
        1.0
    };
    Some(base * scale)
}

fn parse_triple(tokens: &[&str]) -> CornerTriple {
    CornerTriple {
        typ: tokens.first().and_then(|t| parse_ibis_number(t)),
        min: tokens.get(1).and_then(|t| parse_ibis_number(t)),
        max: tokens.get(2).and_then(|t| parse_ibis_number(t)),
    }
}

fn parse_ramp_entry(tok: &str) -> (Option<f64>, Option<f64>) {
    if tok.eq_ignore_ascii_case("na") {
        return (None, None);
    }
    if let Some((dv_s, dt_s)) = tok.split_once('/') {
        let dv = parse_ibis_number(dv_s);
        let dt = parse_ibis_number(dt_s);
        match (dv, dt) {
            (Some(v), Some(t)) if t > 0.0 => (Some(v / t), Some(t)),
            _ => (None, None),
        }
    } else {
        (None, None)
    }
}

pub fn parse_file(path: &Path) -> Result<IbisFile, IbisError> {
    let raw = fs::read(path).map_err(|e| IbisError::Io {
        path: path.display().to_string(),
        source: e,
    })?;
    let content = match String::from_utf8(raw) {
        Ok(s) => s,
        Err(err) => err.into_bytes().into_iter().map(|b| b as char).collect(),
    };
    parse_str(&content)
}

pub fn parse_str(content: &str) -> Result<IbisFile, IbisError> {
    let mut ibis = IbisFile::default();
    let mut comment_char: char = '|';

    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    enum Section {
        Top,
        Component,
        Package,
        Pin,
        DiffPin,
        ModelSelector,
        ModelHeader,
        ModelSpec,
        AddSubmodel,
        SubmodelHeader,
        Pullup,
        Pulldown,
        PowerClamp,
        GndClamp,
        IssoPu,
        IssoPd,
        Ramp,
        RisingWaveform,
        FallingWaveform,
        CompositeCurrentRising,
        CompositeCurrentFalling,
        AlgorithmicModel,
        Ignore,
    }

    let mut section = Section::Top;
    let mut cur_comp: Option<ComponentSpec> = None;
    let mut cur_selector: Option<(String, Vec<String>)> = None;
    let mut cur_model: Option<IbisModel> = None;
    let mut cur_submodel: Option<IbisSubmodel> = None;
    let mut cur_vt: Option<VtWaveform> = None;

    let flush_vt = |sec: Section,
                    vt: &mut Option<VtWaveform>,
                    model: &mut Option<IbisModel>,
                    submodel: &mut Option<IbisSubmodel>| {
        if let Some(w) = vt.take() {
            if let Some(m) = model.as_mut() {
                match sec {
                    Section::RisingWaveform | Section::CompositeCurrentRising => {
                        m.rising_waveforms.push(w)
                    }
                    Section::FallingWaveform | Section::CompositeCurrentFalling => {
                        m.falling_waveforms.push(w)
                    }
                    _ => {}
                }
            } else if let Some(sm) = submodel.as_mut() {
                match sec {
                    Section::RisingWaveform | Section::CompositeCurrentRising => {
                        sm.rising_waveforms.push(w)
                    }
                    Section::FallingWaveform | Section::CompositeCurrentFalling => {
                        sm.falling_waveforms.push(w)
                    }
                    _ => {}
                }
            }
        }
    };

    let flush_active = |sec: Section,
                        vt: &mut Option<VtWaveform>,
                        model: &mut Option<IbisModel>,
                        submodel: &mut Option<IbisSubmodel>,
                        ibis: &mut IbisFile| {
        flush_vt(sec, vt, model, submodel);
        if let Some(m) = model.take() {
            ibis.models.insert(m.name.to_ascii_lowercase(), m);
        }
        if let Some(sm) = submodel.take() {
            ibis.submodels.insert(sm.name.to_ascii_lowercase(), sm);
        }
    };

    for (idx, raw_line) in content.lines().enumerate() {
        let line_no = idx + 1;
        let stripped = match raw_line.find(comment_char) {
            Some(pos) => &raw_line[..pos],
            None => raw_line,
        }
        .trim();
        if stripped.is_empty() {
            continue;
        }

        if stripped.starts_with('[') {
            let Some(rb) = stripped.find(']') else {
                continue;
            };
            let kw = stripped[1..rb]
                .split(|c: char| c.is_whitespace() || c == '_')
                .filter(|s| !s.is_empty())
                .collect::<Vec<_>>()
                .join(" ")
                .to_ascii_lowercase();
            let rest = stripped[rb + 1..].trim();

            // Flush any open V/T waveform before transitioning (unless entering [Composite Current] for it)
            if matches!(
                section,
                Section::RisingWaveform
                    | Section::FallingWaveform
                    | Section::CompositeCurrentRising
                    | Section::CompositeCurrentFalling
            ) && kw != "composite current"
            {
                flush_vt(section, &mut cur_vt, &mut cur_model, &mut cur_submodel);
            }
            if section == Section::ModelSelector
                && kw != "model selector"
                && let Some((name, list)) = cur_selector.take()
            {
                ibis.model_selectors.insert(name.to_ascii_lowercase(), list);
            }

            match kw.as_str() {
                "ibis ver" => {
                    ibis.version = rest.to_string();
                    section = Section::Top;
                }
                "file name" => {
                    ibis.file_name = rest.to_string();
                    section = Section::Top;
                }
                "comment char" => {
                    if let Some(ch) = rest.chars().next() {
                        comment_char = ch;
                    }
                    section = Section::Top;
                }
                "component" => {
                    flush_active(
                        section,
                        &mut cur_vt,
                        &mut cur_model,
                        &mut cur_submodel,
                        &mut ibis,
                    );
                    if let Some(c) = cur_comp.take() {
                        ibis.components.push(c);
                    }
                    cur_comp = Some(ComponentSpec {
                        name: rest.to_string(),
                        ..ComponentSpec::default()
                    });
                    section = Section::Component;
                }
                "manufacturer" => {
                    if let Some(c) = cur_comp.as_mut() {
                        c.manufacturer = rest.to_string();
                    }
                }
                "package" => {
                    section = Section::Package;
                }
                "pin" => {
                    section = Section::Pin;
                }
                "diff pin" => {
                    section = Section::DiffPin;
                }
                "model selector" => {
                    flush_active(
                        section,
                        &mut cur_vt,
                        &mut cur_model,
                        &mut cur_submodel,
                        &mut ibis,
                    );
                    cur_selector = Some((rest.to_string(), Vec::new()));
                    section = Section::ModelSelector;
                }
                "model" => {
                    flush_active(
                        section,
                        &mut cur_vt,
                        &mut cur_model,
                        &mut cur_submodel,
                        &mut ibis,
                    );
                    cur_model = Some(IbisModel::new(rest.to_string(), line_no));
                    section = Section::ModelHeader;
                }
                "model spec" => {
                    section = Section::ModelSpec;
                }
                "c comp corner" => {
                    if let Some(m) = cur_model.as_mut() {
                        m.has_c_comp_corner = true;
                    }
                    section = Section::ModelHeader;
                }
                "add submodel" => {
                    section = Section::AddSubmodel;
                }
                "voltage range" => {
                    let toks: Vec<&str> = rest.split_whitespace().collect();
                    if let Some(m) = cur_model.as_mut() {
                        m.voltage_range = parse_triple(&toks);
                    }
                    section = Section::ModelHeader;
                }
                "pullup reference" => {
                    let toks: Vec<&str> = rest.split_whitespace().collect();
                    if let Some(m) = cur_model.as_mut() {
                        m.pullup_ref = parse_triple(&toks);
                    }
                    section = Section::ModelHeader;
                }
                "pulldown reference" => {
                    let toks: Vec<&str> = rest.split_whitespace().collect();
                    if let Some(m) = cur_model.as_mut() {
                        m.pulldown_ref = parse_triple(&toks);
                    }
                    section = Section::ModelHeader;
                }
                "power clamp reference" => {
                    let toks: Vec<&str> = rest.split_whitespace().collect();
                    if let Some(m) = cur_model.as_mut() {
                        m.power_clamp_ref = parse_triple(&toks);
                    }
                    section = Section::ModelHeader;
                }
                "gnd clamp reference" => {
                    let toks: Vec<&str> = rest.split_whitespace().collect();
                    if let Some(m) = cur_model.as_mut() {
                        m.gnd_clamp_ref = parse_triple(&toks);
                    }
                    section = Section::ModelHeader;
                }
                "pullup" => section = Section::Pullup,
                "pulldown" => section = Section::Pulldown,
                "power clamp" => section = Section::PowerClamp,
                "gnd clamp" => section = Section::GndClamp,
                "isso pu" => section = Section::IssoPu,
                "isso pd" => section = Section::IssoPd,
                "composite current" => {
                    section = match section {
                        Section::RisingWaveform | Section::CompositeCurrentRising => {
                            Section::CompositeCurrentRising
                        }
                        Section::FallingWaveform | Section::CompositeCurrentFalling => {
                            Section::CompositeCurrentFalling
                        }
                        _ => Section::Ignore,
                    };
                }
                "ramp" => {
                    if let Some(m) = cur_model.as_mut()
                        && m.ramp.is_none()
                    {
                        m.ramp = Some(RampSpec::default());
                    } else if let Some(sm) = cur_submodel.as_mut()
                        && sm.ramp.is_none()
                    {
                        sm.ramp = Some(RampSpec::default());
                    }
                    section = Section::Ramp;
                }
                "rising waveform" => {
                    cur_vt = Some(VtWaveform::default());
                    section = Section::RisingWaveform;
                }
                "falling waveform" => {
                    cur_vt = Some(VtWaveform::default());
                    section = Section::FallingWaveform;
                }
                "end" => {
                    flush_active(
                        section,
                        &mut cur_vt,
                        &mut cur_model,
                        &mut cur_submodel,
                        &mut ibis,
                    );
                    break;
                }
                "algorithmic model" => {
                    section = Section::AlgorithmicModel;
                }
                "end algorithmic model" => {
                    section = Section::ModelHeader;
                }
                "submodel" => {
                    flush_active(
                        section,
                        &mut cur_vt,
                        &mut cur_model,
                        &mut cur_submodel,
                        &mut ibis,
                    );
                    cur_submodel = Some(IbisSubmodel::new(rest.to_string(), line_no));
                    section = Section::SubmodelHeader;
                }
                _ => {
                    // Non-core / informational sections ([Temperature Range], [ISSO_PU], [ISSO_PD],
                    // [Composite Current], [Receiver Thresholds], [Notes], etc.)
                    section = Section::Ignore;
                }
            }
            continue;
        }

        // Body lines inside current section
        match section {
            Section::AlgorithmicModel => {
                let toks: Vec<&str> = stripped.split_whitespace().collect();
                if toks.len() >= 4
                    && toks[0].eq_ignore_ascii_case("executable")
                    && let Some(m) = cur_model.as_mut()
                {
                    m.algorithmic_model.push(AmiExecutable {
                        platform: toks[1].to_string(),
                        shared_lib: toks[2].to_string(),
                        param_file: toks[3].to_string(),
                    });
                }
            }
            Section::Package => {
                let toks: Vec<&str> = stripped.split_whitespace().collect();
                if toks.len() >= 2
                    && let Some(c) = cur_comp.as_mut()
                {
                    match toks[0].to_ascii_lowercase().as_str() {
                        "r_pkg" => c.package.r_pkg = parse_triple(&toks[1..]),
                        "l_pkg" => c.package.l_pkg = parse_triple(&toks[1..]),
                        "c_pkg" => c.package.c_pkg = parse_triple(&toks[1..]),
                        _ => {}
                    }
                }
            }
            Section::Pin => {
                let toks: Vec<&str> = stripped.split_whitespace().collect();
                if toks.len() >= 3
                    && let Some(c) = cur_comp.as_mut()
                {
                    c.pins.push(PinSpec {
                        pin: toks[0].to_string(),
                        signal_name: toks[1].to_string(),
                        model_name: toks[2].to_string(),
                        r_pin: toks.get(3).and_then(|t| parse_ibis_number(t)),
                        l_pin: toks.get(4).and_then(|t| parse_ibis_number(t)),
                        c_pin: toks.get(5).and_then(|t| parse_ibis_number(t)),
                    });
                }
            }
            Section::DiffPin => {
                let toks: Vec<&str> = stripped.split_whitespace().collect();
                if toks.len() >= 2
                    && let Some(c) = cur_comp.as_mut()
                {
                    c.diff_pins.push(DiffPinSpec {
                        pin: toks[0].to_string(),
                        inv_pin: toks[1].to_string(),
                        vdiff: toks.get(2).and_then(|t| parse_ibis_number(t)),
                        tdelay_typ: toks.get(3).and_then(|t| parse_ibis_number(t)),
                        tdelay_min: toks.get(4).and_then(|t| parse_ibis_number(t)),
                        tdelay_max: toks.get(5).and_then(|t| parse_ibis_number(t)),
                    });
                }
            }
            Section::ModelSelector => {
                if let Some(first) = stripped.split_whitespace().next()
                    && let Some((_, list)) = cur_selector.as_mut()
                {
                    list.push(first.to_string());
                }
            }
            Section::ModelHeader => {
                if let Some(m) = cur_model.as_mut() {
                    parse_model_header_line(stripped, m);
                }
            }
            Section::ModelSpec => {
                // Keep Vinl/Vinh/Vmeas/Vref typ if not already set
                if let Some(m) = cur_model.as_mut() {
                    let toks: Vec<&str> = stripped.split_whitespace().collect();
                    if toks.len() >= 2 {
                        match toks[0].to_ascii_lowercase().as_str() {
                            "vinl" if m.vinl.is_none() => m.vinl = parse_ibis_number(toks[1]),
                            "vinh" if m.vinh.is_none() => m.vinh = parse_ibis_number(toks[1]),
                            "vmeas" if m.vmeas.is_none() => m.vmeas = parse_ibis_number(toks[1]),
                            "vref" if m.vref.is_none() => m.vref = parse_ibis_number(toks[1]),
                            _ => {}
                        }
                    }
                }
            }
            Section::AddSubmodel => {
                let toks: Vec<&str> = stripped.split_whitespace().collect();
                if toks.len() >= 2
                    && let Some(m) = cur_model.as_mut()
                {
                    m.add_submodels.push(AddedSubmodel {
                        name: toks[0].to_string(),
                        mode: SubmodelMode::parse(toks[1]),
                    });
                }
            }
            Section::SubmodelHeader => {
                let toks: Vec<&str> = stripped.split_whitespace().collect();
                if toks.len() >= 2
                    && toks[0].eq_ignore_ascii_case("submodel_type")
                    && let Some(sm) = cur_submodel.as_mut()
                {
                    sm.submodel_type = SubmodelType::parse(toks[1]);
                }
            }
            Section::Pullup
            | Section::Pulldown
            | Section::PowerClamp
            | Section::GndClamp
            | Section::IssoPu
            | Section::IssoPd => {
                let toks: Vec<&str> = stripped.split_whitespace().collect();
                if toks.len() >= 2
                    && let Some(v) = parse_ibis_number(toks[0])
                {
                    let pt = IvPoint {
                        voltage: v,
                        current: parse_triple(&toks[1..]),
                    };
                    if let Some(m) = cur_model.as_mut() {
                        match section {
                            Section::Pullup => m.pullup.points.push(pt),
                            Section::Pulldown => m.pulldown.points.push(pt),
                            Section::PowerClamp => m.power_clamp.points.push(pt),
                            Section::GndClamp => m.gnd_clamp.points.push(pt),
                            Section::IssoPu => m.isso_pu.points.push(pt),
                            Section::IssoPd => m.isso_pd.points.push(pt),
                            _ => {}
                        }
                    } else if let Some(sm) = cur_submodel.as_mut() {
                        match section {
                            Section::Pullup => sm.pullup.points.push(pt),
                            Section::Pulldown => sm.pulldown.points.push(pt),
                            Section::PowerClamp => sm.power_clamp.points.push(pt),
                            Section::GndClamp => sm.gnd_clamp.points.push(pt),
                            _ => {}
                        }
                    }
                }
            }
            Section::Ramp => {
                let ramp_opt = if let Some(m) = cur_model.as_mut() {
                    m.ramp.as_mut()
                } else if let Some(sm) = cur_submodel.as_mut() {
                    sm.ramp.as_mut()
                } else {
                    None
                };
                if let Some(ramp) = ramp_opt {
                    if let Some((k, v)) = stripped.split_once('=') {
                        if k.trim().eq_ignore_ascii_case("r_load")
                            && let Some(r) = parse_ibis_number(v)
                        {
                            ramp.r_load = r;
                        }
                    } else {
                        let toks: Vec<&str> = stripped.split_whitespace().collect();
                        if toks.len() >= 2 {
                            let kw = toks[0].to_ascii_lowercase();
                            if kw == "dv/dt_r" || kw == "dv/dt_f" {
                                let (r_typ, dt_typ) = parse_ramp_entry(toks[1]);
                                let (r_min, dt_min) = toks
                                    .get(2)
                                    .map(|t| parse_ramp_entry(t))
                                    .unwrap_or((None, None));
                                let (r_max, dt_max) = toks
                                    .get(3)
                                    .map(|t| parse_ramp_entry(t))
                                    .unwrap_or((None, None));
                                let rates = CornerTriple {
                                    typ: r_typ,
                                    min: r_min,
                                    max: r_max,
                                };
                                let dts = CornerTriple {
                                    typ: dt_typ,
                                    min: dt_min,
                                    max: dt_max,
                                };
                                if kw == "dv/dt_r" {
                                    ramp.dv_dt_r = rates;
                                    ramp.dt_r = dts;
                                } else {
                                    ramp.dv_dt_f = rates;
                                    ramp.dt_f = dts;
                                }
                            }
                        }
                    }
                }
            }
            Section::RisingWaveform | Section::FallingWaveform => {
                if let Some(vt) = cur_vt.as_mut() {
                    if let Some((k, v)) = stripped.split_once('=') {
                        let key = k.trim().to_ascii_lowercase();
                        let val = parse_ibis_number(v);
                        match key.as_str() {
                            "r_fixture" => {
                                if let Some(x) = val {
                                    vt.r_fixture = x;
                                }
                            }
                            "v_fixture" => vt.v_fixture.typ = val,
                            "v_fixture_min" => vt.v_fixture.min = val,
                            "v_fixture_max" => vt.v_fixture.max = val,
                            "c_fixture" => vt.c_fixture = val,
                            "l_fixture" => vt.l_fixture = val,
                            "r_dut" => vt.r_dut = val,
                            "l_dut" => vt.l_dut = val,
                            "c_dut" => vt.c_dut = val,
                            _ => {}
                        }
                    } else {
                        let toks: Vec<&str> = stripped.split_whitespace().collect();
                        if toks.len() >= 2
                            && let Some(t) = parse_ibis_number(toks[0])
                        {
                            vt.points.push(VtPoint {
                                time: t,
                                voltage: parse_triple(&toks[1..]),
                            });
                        }
                    }
                }
            }
            Section::CompositeCurrentRising | Section::CompositeCurrentFalling => {
                if let Some(vt) = cur_vt.as_mut() {
                    let toks: Vec<&str> = stripped.split_whitespace().collect();
                    if toks.len() >= 2
                        && let Some(t) = parse_ibis_number(toks[0])
                    {
                        vt.composite_current.push(VtPoint {
                            time: t,
                            voltage: parse_triple(&toks[1..]),
                        });
                    }
                }
            }
            Section::Top | Section::Component | Section::Ignore => {}
        }
    }

    // Flush remaining open items
    flush_active(
        section,
        &mut cur_vt,
        &mut cur_model,
        &mut cur_submodel,
        &mut ibis,
    );
    if let Some((name, list)) = cur_selector.take() {
        ibis.model_selectors.insert(name.to_ascii_lowercase(), list);
    }
    if let Some(c) = cur_comp.take() {
        ibis.components.push(c);
    }

    // Resolve [Add Submodel] references onto each IbisModel
    if !ibis.submodels.is_empty() {
        for m in ibis.models.values_mut() {
            m.submodels.clear();
            for entry in &m.add_submodels {
                if let Some(sub) = ibis.submodels.get(&entry.name.to_ascii_lowercase()) {
                    m.submodels.push(ResolvedSubmodel {
                        mode: entry.mode,
                        submodel: sub.clone(),
                    });
                }
            }
        }
    }

    if ibis.models.is_empty() && ibis.components.is_empty() {
        return Err(IbisError::Parse {
            line: 1,
            message: "no [Model] or [Component] blocks found in IBIS file".into(),
        });
    }

    Ok(ibis)
}

fn parse_model_header_line(line: &str, m: &mut IbisModel) {
    if let Some((k, v)) = line.split_once('=') {
        let key = k.trim().to_ascii_lowercase();
        let val = v.trim();
        match key.as_str() {
            "vinl" => m.vinl = parse_ibis_number(val),
            "vinh" => m.vinh = parse_ibis_number(val),
            "vmeas" => m.vmeas = parse_ibis_number(val),
            "vref" => m.vref = parse_ibis_number(val),
            "rref" => m.rref = parse_ibis_number(val),
            "cref" => m.cref = parse_ibis_number(val),
            _ => {}
        }
        return;
    }

    let toks: Vec<&str> = line.split_whitespace().collect();
    if toks.len() < 2 {
        return;
    }
    match toks[0].to_ascii_lowercase().as_str() {
        "model_type" => m.model_type = ModelType::parse(toks[1]),
        "polarity" => {
            m.polarity = if toks[1].eq_ignore_ascii_case("inverting") {
                Polarity::Inverting
            } else {
                Polarity::NonInverting
            };
        }
        "enable" => {
            m.enable = if toks[1].eq_ignore_ascii_case("active-low") {
                EnablePolarity::ActiveLow
            } else {
                EnablePolarity::ActiveHigh
            };
        }
        "c_comp" => m.c_comp = parse_triple(&toks[1..]),
        "c_comp_pullup" => m.c_comp_pullup = parse_triple(&toks[1..]),
        "c_comp_pulldown" => m.c_comp_pulldown = parse_triple(&toks[1..]),
        "c_comp_power_clamp" => m.c_comp_power_clamp = parse_triple(&toks[1..]),
        "c_comp_gnd_clamp" => m.c_comp_gnd_clamp = parse_triple(&toks[1..]),
        "vinl" => m.vinl = parse_ibis_number(toks[1]),
        "vinh" => m.vinh = parse_ibis_number(toks[1]),
        "vmeas" => m.vmeas = parse_ibis_number(toks[1]),
        "vref" => m.vref = parse_ibis_number(toks[1]),
        "rref" => m.rref = parse_ibis_number(toks[1]),
        "cref" => m.cref = parse_ibis_number(toks[1]),
        _ => {}
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Corner;

    #[test]
    fn parse_underscore_clamp_keywords_and_c_comp_corner() {
        let ibs = "\
[IBIS Ver] 7.0
[File Name] test_underscore.ibs
[Model] DQ_ODT_60
Model_type Input
C_comp 0.30pF 0.25pF 0.35pF
[Voltage Range] 0.5V 0.45V 0.55V
[C Comp Corner]
C_comp 0.31pF 0.34pF 0.26pF
[GND_clamp]
-0.5V -10mA -9mA -11mA
0.0V 0.0mA 0.0mA 0.0mA
0.5V 8.3mA 7.5mA 9.2mA
[POWER_clamp]
-0.5V 10mA 9mA 11mA
0.0V 0.0mA 0.0mA 0.0mA
[End]
";
        let file = parse_str(ibs).expect("should parse underscore IBIS keywords");
        let m = file.find_model("DQ_ODT_60").expect("model should exist");
        assert_eq!(m.gnd_clamp.points.len(), 3);
        assert_eq!(m.power_clamp.points.len(), 2);
        // [C Comp Corner] overwrites C_comp with corner-correlated (Typ, Min/Slow, Max/Fast)
        assert!((m.total_c_comp(Corner::Typ) - 0.31e-12).abs() < 1e-16);
        assert!((m.total_c_comp(Corner::Min) - 0.34e-12).abs() < 1e-16);
        assert!((m.total_c_comp(Corner::Max) - 0.26e-12).abs() < 1e-16);
    }
}
