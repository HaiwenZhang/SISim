// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use super::*;

#[allow(clippy::too_many_arguments)]
pub(super) fn expand(
    name: &str,
    kind: char,
    fields: &[String],
    params: &[(String, String)],
    hier: &str,
    port_map: Option<&HashMap<String, NodeId>>,
    scope: &ParamScope,
    origin: &Origin,
    ctx: &mut ExpandCtx<'_>,
) {
    let count = match kind {
        'D' => 2,
        'W' => 3,
        'Q' if fields.len() >= 5 && !ctx.models.contains_key(&fields[3].to_ascii_lowercase()) => 4,
        'Q' => 3,
        'M' if fields.len() >= 4 && ctx.models.contains_key(&fields[3].to_ascii_lowercase()) => 3,
        _ => 4,
    };
    let Some(model_name) = fields.get(count) else {
        ctx.diags.push(Diagnostic::error(
            E_SYNTAX,
            format!("missing terminals or model for '{name}'"),
            origin.clone(),
        ));
        return;
    };
    let Some((model, _)) = ctx.models.get(&model_name.to_ascii_lowercase()) else {
        ctx.diags.push(Diagnostic::error(
            E_UNDEF_MODEL,
            format!("undefined model '{model_name}' for '{name}'"),
            origin.clone(),
        ));
        return;
    };
    let tail = &fields[count + 1..];
    let mut values = HashMap::new();
    let allowed: &[&str] = match (kind, model.model_type.as_str()) {
        ('D', "d" | "diode") => &["is", "n", "rs", "area", "bv", "ibv", "cjo", "cj0", "tt"],
        ('Q', "npn" | "pnp") => &[
            "is", "bf", "br", "nf", "nr", "vaf", "va", "area", "tf", "cje", "cjc", "rb", "rc", "re",
        ],
        ('M', "nmos" | "pmos") => &[
            "vto", "vt0", "kp", "lambda", "gamma", "phi", "l", "w", "rd", "rs", "cgso", "cgdo",
            "is",
        ],
        ('S', "sw") => &["vt", "vh", "ron", "roff", "smooth"],
        ('W', "csw") => &["it", "ih", "ron", "roff", "smooth"],
        _ => {
            ctx.diags.push(Diagnostic::error(
                E_SYNTAX,
                format!("model '{model_name}' is incompatible with '{name}'"),
                origin.clone(),
            ));
            return;
        }
    };
    let positional: &[&str] = match kind {
        'D' | 'Q' => &["area"],
        'M' => &["l", "w"],
        _ => &[],
    };
    let mut initial = false;
    for (i, raw) in tail.iter().enumerate() {
        if matches!(kind, 'S' | 'W')
            && i == 0
            && (raw.eq_ignore_ascii_case("on") || raw.eq_ignore_ascii_case("off"))
        {
            initial = raw.eq_ignore_ascii_case("on");
        } else if let Some(&k) = positional.get(i) {
            let Some(v) = scope.eval_str(raw, origin, ctx.diags) else {
                return;
            };
            values.insert(k.to_owned(), v);
        } else {
            ctx.diags.push(Diagnostic::error(
                E_SYNTAX,
                format!("unexpected argument '{raw}' on '{name}'"),
                origin.clone(),
            ));
            return;
        }
    }
    for (key, raw) in model.params.iter().chain(params) {
        if !allowed.contains(&key.as_str()) && !matches!(key.as_str(), "level" | "m" | "dtemp") {
            ctx.diags.push(Diagnostic::warning(
                W_OPTION_IGNORED,
                format!("basic model for '{name}' ignores {key}"),
                origin.clone(),
            ));
            continue;
        }
        let Some(v) = scope.eval_str(raw.trim_matches(['\'', '"']), origin, ctx.diags) else {
            return;
        };
        let key = match key.as_str() {
            "it" => "vt",
            "ih" => "vh",
            "cj0" => "cjo",
            "vt0" => "vto",
            "va" => "vaf",
            other => other,
        };
        values.insert(key.to_owned(), v);
    }
    let get = |k: &str, d: f64| values.get(k).copied().unwrap_or(d);
    let bad = values.iter().find(|(k, v)| {
        !v.is_finite()
            || match k.as_str() {
                "level" => **v != 1.,
                "smooth" | "cjo" | "tt" | "tf" | "cje" | "cjc" | "rb" | "rc" | "re" | "rd"
                | "cgso" | "cgdo" | "rs" | "vh" | "gamma" | "lambda" => **v < 0.,
                "vt" | "vto" | "dtemp" => false,
                _ => **v <= 0.,
            }
    });
    let temp_k = ctx.options.temp_c + get("dtemp", 0.) + 273.15;
    if bad.is_some() || temp_k <= 0. {
        let key = bad.map_or("temperature", |(k, _)| k.as_str());
        ctx.diags.push(Diagnostic::error(
            E_SYNTAX,
            format!("invalid or unsupported {key} for '{name}'"),
            origin.clone(),
        ));
        return;
    }
    let vt = 8.617333262145e-5 * temp_k;
    let mult = get("m", 1.);
    let area = get("area", 1.) * mult;
    let polarity = if model.model_type.starts_with('p') {
        -1.
    } else {
        1.
    };
    let model = match kind {
        'D' => BasicModel::Diode {
            saturation: get("is", 1e-14) * area,
            emission_voltage: get("n", 1.) * vt,
            bv: get("bv", f64::INFINITY),
            ibv: get("ibv", 1e-3) * area,
            cjo: get("cjo", 0.) * area,
            tt: get("tt", 0.),
        },
        'M' => BasicModel::Mos {
            polarity,
            beta: get("kp", 2e-5) * get("w", 1e-4) / get("l", 1e-4) * mult,
            threshold: polarity * get("vto", 0.),
            lambda: get("lambda", 0.),
            gamma: get("gamma", 0.),
            phi: get("phi", 0.6),
            body_is: get("is", 1e-14) * mult,
            thermal: vt,
            cgs: get("cgso", 0.) * get("w", 1e-4) * mult,
            cgd: get("cgdo", 0.) * get("w", 1e-4) * mult,
        },
        'Q' => BasicModel::Bjt {
            polarity,
            saturation: get("is", 1e-16) * area,
            vf: get("nf", 1.) * vt,
            vr: get("nr", 1.) * vt,
            bf: get("bf", 100.),
            br: get("br", 1.),
            cje: get("cje", 0.) * area,
            cjc: get("cjc", 0.) * area,
            tf: get("tf", 0.),
            inv_vaf: get("vaf", f64::INFINITY).recip(),
        },
        _ => BasicModel::Switch {
            ron: get("ron", 1.) / mult,
            roff: get("roff", 1e12) / mult,
            vt: get("vt", 0.),
            vh: get("vh", 0.),
            initial,
            smooth: get("smooth", 0.),
        },
    };
    let mut pins = [NodeId::GROUND; 4];
    for (i, node) in fields[..if kind == 'W' { 2 } else { count }]
        .iter()
        .enumerate()
    {
        pins[i] = map_node(node, hier, port_map, ctx);
    }
    if kind == 'M' && count == 3 {
        pins[3] = pins[2];
    }
    if kind == 'W' {
        let ctrl = qualify_name(hier, &fields[2]);
        pins[2] = ctx.nodes.intern(&format!("{name}#control"));
        ctx.devices.push(Device {
            name: format!("{name}#sense"),
            origin: origin.clone(),
            kind: DeviceKind::Ccvs {
                n_pos: pins[2],
                n_neg: NodeId::GROUND,
                vsource_name: ctrl,
                rm: 1.,
            },
        });
    }
    let series: &[(usize, &str)] = match kind {
        'D' => &[(0, "rs")],
        'M' => &[(0, "rd"), (2, "rs")],
        'Q' => &[(0, "rc"), (1, "rb"), (2, "re")],
        _ => &[],
    };
    for &(idx, key) in series {
        let r = get(key, 0.) / area;
        if r > 0. {
            pins[idx] = series_node(name, key, pins[idx], r, origin, ctx);
        }
    }
    ctx.devices.push(Device {
        name: name.to_owned(),
        kind: DeviceKind::Nonlinear(NonlinearDevice { pins, model }),
        origin: origin.clone(),
    });
}

pub(super) fn series_node(
    name: &str,
    key: &str,
    outer: NodeId,
    r: f64,
    origin: &Origin,
    ctx: &mut ExpandCtx<'_>,
) -> NodeId {
    let label = format!("{name}#{key}");
    let inner = ctx.nodes.intern(&label);
    ctx.devices.push(Device {
        name: label,
        origin: origin.clone(),
        kind: DeviceKind::Resistor {
            n1: outer,
            n2: inner,
            resistance: r,
        },
    });
    inner
}
