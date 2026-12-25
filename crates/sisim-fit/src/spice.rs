// SPDX-License-Identifier: Apache-2.0 AND BSD-3-Clause
// Copyright 2026 The SISim Authors (modifications, Apache-2.0)
//
// Derived from scikit-rf skrf/vectorFitting.py (write_spice_subcircuit_s)
// Copyright (c) 2010, Alexander Arsenovic
// Copyright (c) 2020, scikit-rf Developers
// Licensed under the BSD-3-Clause license; see licenses/scikit-rf-BSD-3-Clause.txt
//
// Reference: S. Grivet-Talocia and B. Gustavsen, "Passive Macromodeling", Wiley, 2016.

use std::fmt::Write as _;

use crate::vector_fit::{Pole, RationalModel};

/// Synthesize a passive broadband SPICE `.SUBCKT` equivalent circuit for a vector-fitted
/// multiport scattering-parameter `RationalModel`.
///
/// Uses a frequency-normalized state-space realization (`C_x = 1 / |p|`, `R ~ O(1 Ohm)`)
/// so all internal state node voltages stay `O(1 V)` for crisp SPICE `vntol` conditioning,
/// compatible with `spice-si`, `ngspice`, HSPICE, and LTspice.
///
/// - When `create_reference_pins == false`: subcircuit pins are `p1 p2 ... pN` with internal reference `0`.
/// - When `create_reference_pins == true`: subcircuit pins are `p1 p1_ref p2 p2_ref ... pN pN_ref`.
pub fn synthesize_spice_subcircuit(
    model: &RationalModel,
    subckt_name: &str,
    create_reference_pins: bool,
) -> String {
    let n_ports = model.num_ports;
    let mut out = String::with_capacity(n_ports * n_ports * model.poles.len() * 64 + 1024);

    let _ = writeln!(out, "* EQUIVALENT CIRCUIT FOR VECTOR FITTED S-MATRIX");
    let _ = writeln!(
        out,
        "* Synthesized by SISim (sisim-fit) — {n_ports}-port, {} pole states, RMS={:.3e}, max_sigma={:.5}",
        model.report.num_poles_states,
        model.report.rms_error,
        model.report.passivity.final_max_sigma
    );
    let _ = writeln!(out, "*");

    let mut pin_list = String::new();
    for i in 0..n_ports {
        if i > 0 {
            pin_list.push(' ');
        }
        if create_reference_pins {
            let _ = write!(pin_list, "p{} p{}_ref", i + 1, i + 1);
        } else {
            let _ = write!(pin_list, "p{}", i + 1);
        }
    }
    let _ = writeln!(out, ".SUBCKT {subckt_name} {pin_list}");

    for i in 0..n_ports {
        let _ = writeln!(out, "*");
        let _ = writeln!(out, "* Port network for port {}", i + 1);
        let ref_i = if create_reference_pins {
            format!("p{}_ref", i + 1)
        } else {
            "0".to_string()
        };
        let z0_i = model.z_ref[i].max(1e-6);
        let sqrt_z0_i = z0_i.sqrt();
        let gain_v_i = 0.5 / sqrt_z0_i;
        let gain_i_i = 0.5 * sqrt_z0_i;
        let gain_b_i = 2.0 / sqrt_z0_i;

        // 0V current sensor for port current I_i entering port i + matched reference resistor Z0_i
        let _ = writeln!(out, "V_sense_{} p{} s{} 0", i + 1, i + 1, i + 1);
        let _ = writeln!(out, "R_ref_{} s{} {ref_i} {z0_i:.15e}", i + 1, i + 1);

        // Coupled wave reflection sources into port i from all ports j
        for j in 0..n_ports {
            let ref_j = if create_reference_pins {
                format!("p{}_ref", j + 1)
            } else {
                "0".to_string()
            };
            let z0_j = model.z_ref[j].max(1e-6);
            let sqrt_z0_j = z0_j.sqrt();
            let gain_v_j = 0.5 / sqrt_z0_j;
            let gain_i_j = 0.5 * sqrt_z0_j;
            let idx_ij = i * n_ports + j;

            // Direct feedthrough D_{ij}
            let d = model.d[idx_ij];
            if d.abs() > 1e-18 {
                let g_ij = gain_b_i * d * gain_v_j;
                let f_ij = gain_b_i * d * gain_i_j;
                let _ = writeln!(
                    out,
                    "Gd_{}_{} {ref_i} s{} p{} {ref_j} {g_ij:.15e}",
                    i + 1,
                    j + 1,
                    i + 1,
                    j + 1
                );
                let _ = writeln!(
                    out,
                    "Fd_{}_{} {ref_i} s{} V_sense_{} {f_ij:.15e}",
                    i + 1,
                    j + 1,
                    i + 1,
                    j + 1
                );
            }

            // Pole-residue readouts from port j's shared state nodes into port i
            for (k, &pole) in model.poles.iter().enumerate() {
                let res = model.residues[k][idx_ij];
                match pole {
                    Pole::Real(pr) => {
                        let w0 = pr.abs().max(1.0);
                        let g_re = gain_b_i * res.re / w0;
                        if g_re.abs() > 1e-18 {
                            let _ = writeln!(
                                out,
                                "Gr_{}_{}_{} {ref_i} s{} x{}_a{} 0 {g_re:.15e}",
                                k + 1,
                                i + 1,
                                j + 1,
                                i + 1,
                                k + 1,
                                j + 1
                            );
                        }
                    }
                    Pole::ConjPair { re, im } => {
                        let w0 = re.hypot(im).max(1.0);
                        let g_re = gain_b_i * res.re / w0;
                        let g_im = gain_b_i * res.im / w0;
                        if g_re.abs() > 1e-18 {
                            let _ = writeln!(
                                out,
                                "Gr_{}_re_{}_{} {ref_i} s{} x{}_re_a{} 0 {g_re:.15e}",
                                k + 1,
                                i + 1,
                                j + 1,
                                i + 1,
                                k + 1,
                                j + 1
                            );
                        }
                        if g_im.abs() > 1e-18 {
                            let _ = writeln!(
                                out,
                                "Gr_{}_im_{}_{} {ref_i} s{} x{}_im_a{} 0 {g_im:.15e}",
                                k + 1,
                                i + 1,
                                j + 1,
                                i + 1,
                                k + 1,
                                j + 1
                            );
                        }
                    }
                }
            }
        }

        // State networks driven by incident wave a_i of port i (shared across all output ports)
        let _ = writeln!(out, "*");
        let _ = writeln!(out, "* State networks driven by port {}", i + 1);
        for (k, &pole) in model.poles.iter().enumerate() {
            match pole {
                Pole::Real(pr) => {
                    let neg_pr = (-pr).max(1e-6);
                    let w0 = neg_pr.max(1.0);
                    let c_val = 1.0 / w0;
                    let r_val = w0 / neg_pr;
                    let xki = format!("x{}_a{}", k + 1, i + 1);
                    let _ = writeln!(out, "Cx_{}_a{} {xki} 0 {c_val:.15e}", k + 1, i + 1);
                    let _ = writeln!(out, "Rp_{}_a{} 0 {xki} {r_val:.15e}", k + 1, i + 1);
                    let _ = writeln!(
                        out,
                        "Gx_{}_a{} 0 {xki} p{} {ref_i} {gain_v_i:.15e}",
                        k + 1,
                        i + 1,
                        i + 1
                    );
                    let _ = writeln!(
                        out,
                        "Fx_{}_a{} 0 {xki} V_sense_{} {gain_i_i:.15e}",
                        k + 1,
                        i + 1,
                        i + 1
                    );
                }
                Pole::ConjPair { re, im } => {
                    let neg_re = (-re).max(1e-6);
                    let w0 = re.hypot(im).max(1.0);
                    let c_val = 1.0 / w0;
                    let r_val = w0 / neg_re;
                    let g_im = im / w0;
                    let x_re = format!("x{}_re_a{}", k + 1, i + 1);
                    let x_im = format!("x{}_im_a{}", k + 1, i + 1);

                    // Real state node (excited by 2 * a_i)
                    let _ = writeln!(out, "Cx_{}_re_a{} {x_re} 0 {c_val:.15e}", k + 1, i + 1);
                    let _ = writeln!(out, "Rp_{}_re_a{} 0 {x_re} {r_val:.15e}", k + 1, i + 1);
                    let _ = writeln!(
                        out,
                        "Gx_{}_re_a{} 0 {x_re} p{} {ref_i} {:.15e}",
                        k + 1,
                        i + 1,
                        i + 1,
                        2.0 * gain_v_i
                    );
                    let _ = writeln!(
                        out,
                        "Fx_{}_re_a{} 0 {x_re} V_sense_{} {:.15e}",
                        k + 1,
                        i + 1,
                        i + 1,
                        2.0 * gain_i_i
                    );
                    let _ = writeln!(
                        out,
                        "Gp_{}_re_im_a{} 0 {x_re} {x_im} 0 {g_im:.15e}",
                        k + 1,
                        i + 1
                    );

                    // Imaginary state node (gyrator-coupled to x_re)
                    let _ = writeln!(out, "Cx_{}_im_a{} {x_im} 0 {c_val:.15e}", k + 1, i + 1);
                    let _ = writeln!(out, "Rp_{}_im_a{} 0 {x_im} {r_val:.15e}", k + 1, i + 1);
                    let _ = writeln!(
                        out,
                        "Gp_{}_im_re_a{} 0 {x_im} {x_re} 0 {:.15e}",
                        k + 1,
                        i + 1,
                        -g_im
                    );
                }
            }
        }
    }

    let _ = writeln!(out, ".ENDS {subckt_name}");
    out
}
