// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use sisim_source::code::{E_IBIS_MISSING_TABLE, W_IBIS_NON_MONOTONIC};
use sisim_source::{Diagnostic, Origin};

use crate::model::{Corner, IbisModel, IvTable, ModelType};

fn check_monotonic(
    table: &IvTable,
    corner: Corner,
    increasing: bool,
    table_name: &str,
    model_name: &str,
    origin: &Origin,
    diags: &mut Vec<Diagnostic>,
) {
    let pts = table.corner_pairs(corner);
    if pts.len() < 2 {
        return;
    }
    for w in pts.windows(2) {
        let di = w[1].1 - w[0].1;
        let bad = if increasing { di < -1e-9 } else { di > 1e-9 };
        if bad {
            diags.push(Diagnostic::warning(
                W_IBIS_NON_MONOTONIC,
                format!(
                    "IBIS model '{model_name}' {table_name} table ({corner:?}) is non-monotonic near V={}V",
                    w[1].0
                ),
                origin.clone(),
            ));
            break;
        }
    }
}

/// Validate an IBIS model for the requested corner.
/// Missing required I-V tables produce errors; non-monotonic tables produce warnings (per ibischk7).
pub fn validate_model(model: &IbisModel, corner: Corner, origin: &Origin) -> Vec<Diagnostic> {
    let mut diags = Vec::new();
    match model.model_type {
        ModelType::Output | ModelType::Io | ModelType::ThreeState => {
            if model.pullup.is_empty() {
                diags.push(Diagnostic::error(
                    E_IBIS_MISSING_TABLE,
                    format!(
                        "IBIS model '{}' ({:?}) is missing required [Pullup] table",
                        model.name, model.model_type
                    ),
                    origin.clone(),
                ));
            }
            if model.pulldown.is_empty() {
                diags.push(Diagnostic::error(
                    E_IBIS_MISSING_TABLE,
                    format!(
                        "IBIS model '{}' ({:?}) is missing required [Pulldown] table",
                        model.name, model.model_type
                    ),
                    origin.clone(),
                ));
            }
        }
        ModelType::OpenDrain
        | ModelType::OpenSink
        | ModelType::IoOpenDrain
        | ModelType::IoOpenSink => {
            if model.pulldown.is_empty() {
                diags.push(Diagnostic::error(
                    E_IBIS_MISSING_TABLE,
                    format!(
                        "IBIS model '{}' ({:?}) is missing required [Pulldown] table",
                        model.name, model.model_type
                    ),
                    origin.clone(),
                ));
            }
        }
        ModelType::OpenSource | ModelType::IoOpenSource if model.pullup.is_empty() => {
            diags.push(Diagnostic::error(
                E_IBIS_MISSING_TABLE,
                format!(
                    "IBIS model '{}' ({:?}) is missing required [Pullup] table",
                    model.name, model.model_type
                ),
                origin.clone(),
            ));
        }
        _ => {}
    }

    // Pulldown & GND Clamp increase with V; Pullup & POWER Clamp decrease with V_table (= Vcc - Vpad)
    check_monotonic(
        &model.pulldown,
        corner,
        true,
        "[Pulldown]",
        &model.name,
        origin,
        &mut diags,
    );
    check_monotonic(
        &model.gnd_clamp,
        corner,
        true,
        "[GND Clamp]",
        &model.name,
        origin,
        &mut diags,
    );
    check_monotonic(
        &model.pullup,
        corner,
        false,
        "[Pullup]",
        &model.name,
        origin,
        &mut diags,
    );
    check_monotonic(
        &model.power_clamp,
        corner,
        false,
        "[POWER Clamp]",
        &model.name,
        origin,
        &mut diags,
    );

    diags
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parser::parse_str;

    #[test]
    fn parse_synthetic_ibis_model() {
        let txt = "\
[IBIS Ver] 5.1
[File name] demo.ibs
[Component] DemoChip
[Package]
R_pkg 100m 80m 120m
L_pkg 1nH 0.8nH 1.2nH
C_pkg 0.5pF 0.4pF 0.6pF
[Model] DRV50
Model_type I/O
Polarity Non-Inverting
Enable Active-High
C_comp_pullup 0.3pF 0.25pF 0.35pF
C_comp_pulldown 0.3pF 0.25pF 0.35pF
Vinl = 0.2V
Vinh = 0.8V
[Voltage Range] 1.0V 0.9V 1.1V
[Pulldown]
0.0 0.0 0.0 0.0
1.0 20mA 18mA 22mA
[Pullup]
0.0 0.0 0.0 0.0
1.0 -20mA -18mA -22mA
[Ramp]
R_load = 50Ohm
dV/dt_r 0.6V/100ps 0.54V/120ps 0.66V/80ps
dV/dt_f 0.6V/100ps 0.54V/120ps 0.66V/80ps
[End]
";
        let ibis = parse_str(txt).unwrap();
        let m = ibis.find_model("DRV50").unwrap();
        assert_eq!(m.model_type, ModelType::Io);
        assert!((m.total_c_comp(Corner::Typ) - 0.6e-12).abs() < 1e-18);
        assert!((m.effective_pullup_ref(Corner::Typ) - 1.0).abs() < 1e-12);
        let diags = validate_model(m, Corner::Typ, &Origin::synthetic());
        assert!(diags.is_empty(), "diags: {diags:?}");
    }
}
