// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use crate::network::{C64, Network, ParamKind};

/// Invert a small dense complex matrix using Gaussian elimination with partial pivoting.
fn invert_complex(n: usize, a: &[C64]) -> Result<Vec<C64>, String> {
    let mut aug = vec![C64::ZERO; n * 2 * n];
    for r in 0..n {
        for c in 0..n {
            aug[r * 2 * n + c] = a[r * n + c];
        }
        aug[r * 2 * n + n + r] = C64::ONE;
    }

    for col in 0..n {
        let mut piv = col;
        let mut max_abs = aug[col * 2 * n + col].abs();
        for r in (col + 1)..n {
            let v = aug[r * 2 * n + col].abs();
            if v > max_abs {
                max_abs = v;
                piv = r;
            }
        }
        if max_abs < 1e-30 {
            return Err("singular network matrix during parameter conversion".into());
        }
        if piv != col {
            for c in 0..(2 * n) {
                aug.swap(col * 2 * n + c, piv * 2 * n + c);
            }
        }
        let diag = aug[col * 2 * n + col];
        for c in col..(2 * n) {
            aug[col * 2 * n + c] = aug[col * 2 * n + c] / diag;
        }
        for r in 0..n {
            if r == col {
                continue;
            }
            let factor = aug[r * 2 * n + col];
            if factor.norm_sqr() == 0.0 {
                continue;
            }
            for c in col..(2 * n) {
                let sub = factor * aug[col * 2 * n + c];
                aug[r * 2 * n + c] = aug[r * 2 * n + c] - sub;
            }
        }
    }

    let mut inv = vec![C64::ZERO; n * n];
    for r in 0..n {
        for c in 0..n {
            inv[r * n + c] = aug[r * 2 * n + n + c];
        }
    }
    Ok(inv)
}

fn matmul_complex(n: usize, a: &[C64], b: &[C64]) -> Vec<C64> {
    let mut out = vec![C64::ZERO; n * n];
    for r in 0..n {
        for k in 0..n {
            let aik = a[r * n + k];
            if aik.norm_sqr() == 0.0 {
                continue;
            }
            for c in 0..n {
                out[r * n + c] = out[r * n + c] + aik * b[k * n + c];
            }
        }
    }
    out
}

/// Convert any S/Y/Z network to S-parameters normalized to `target_z_ref` (length == `num_ports`).
pub fn to_s_parameters(net: &Network, target_z_ref: &[f64]) -> Result<Network, String> {
    let n = net.num_ports;
    if target_z_ref.len() != n {
        return Err(format!(
            "target_z_ref length {} does not match {n} ports",
            target_z_ref.len()
        ));
    }

    // Fast path: already S with matching z_ref
    if net.kind == ParamKind::S
        && net
            .z_ref
            .iter()
            .zip(target_z_ref.iter())
            .all(|(a, b)| (a - b).abs() <= 1e-12 * a.abs().max(1.0))
    {
        return Ok(net.clone());
    }

    // Convert to Z first (or directly from Y/Z/S), then S = F * (Z - Z0) * (Z + Z0)^-1 * F^-1
    let mut out_mats = Vec::with_capacity(net.matrices.len());
    for mat in &net.matrices {
        let z_mat = match net.kind {
            ParamKind::Z => mat.clone(),
            ParamKind::Y => invert_complex(n, mat)?,
            ParamKind::S => {
                // Z = sqrt(Z0) * (I + S) * (I - S)^-1 * sqrt(Z0)
                let mut ip = vec![C64::ZERO; n * n];
                let mut im = vec![C64::ZERO; n * n];
                for r in 0..n {
                    for c in 0..n {
                        let eye = if r == c { C64::ONE } else { C64::ZERO };
                        ip[r * n + c] = eye + mat[r * n + c];
                        im[r * n + c] = eye - mat[r * n + c];
                    }
                }
                let im_inv = invert_complex(n, &im)?;
                let mut prod = matmul_complex(n, &ip, &im_inv);
                for r in 0..n {
                    let sr = net.z_ref[r].sqrt();
                    for c in 0..n {
                        let sc = net.z_ref[c].sqrt();
                        prod[r * n + c] = prod[r * n + c] * C64::new(sr * sc, 0.0);
                    }
                }
                prod
            }
            _ => return Err(format!("conversion from {:?} to S not supported", net.kind)),
        };

        // S = F (Z - Z0) (Z + Z0)^-1 F^-1 where F = diag(1 / (2*sqrt(Z0))) -> simplifies to
        // diag(1/sqrt(Z0)) * (Z - Z0) * (Z + Z0)^-1 * diag(sqrt(Z0))
        let mut zm = z_mat.clone();
        let mut zp = z_mat;
        for i in 0..n {
            zm[i * n + i] = zm[i * n + i] - C64::new(target_z_ref[i], 0.0);
            zp[i * n + i] = zp[i * n + i] + C64::new(target_z_ref[i], 0.0);
        }
        let zp_inv = invert_complex(n, &zp)?;
        let mut s_mat = matmul_complex(n, &zm, &zp_inv);
        for r in 0..n {
            let inv_sr = 1.0 / target_z_ref[r].sqrt();
            for c in 0..n {
                let sc = target_z_ref[c].sqrt();
                s_mat[r * n + c] = s_mat[r * n + c] * C64::new(inv_sr * sc, 0.0);
            }
        }
        out_mats.push(s_mat);
    }

    Ok(Network {
        version: net.version,
        num_ports: n,
        kind: ParamKind::S,
        z_ref: target_z_ref.to_vec(),
        freqs_hz: net.freqs_hz.clone(),
        matrices: out_mats,
        mixed_mode_order: net.mixed_mode_order.clone(),
        noise_data: net.noise_data.clone(),
    })
}

/// Convert a 4-port single-ended S-matrix (ports `(1,2)` = diff pair A, `(3,4)` = diff pair B)
/// into mixed-mode S-matrix `[Sdd, Sdc; Scd, Scc]` via $M S M^T$.
pub fn single_ended_to_mixed_mode_4port(s: &[C64]) -> Result<[C64; 16], String> {
    if s.len() != 16 {
        return Err("mixed-mode 4-port conversion requires 4x4 matrix".into());
    }
    let inv_s2 = std::f64::consts::FRAC_1_SQRT_2;
    let m: [f64; 16] = [
        inv_s2, -inv_s2, 0.0, 0.0, // D1 = (1 - 2)/sqrt(2)
        0.0, 0.0, inv_s2, -inv_s2, // D2 = (3 - 4)/sqrt(2)
        inv_s2, inv_s2, 0.0, 0.0, // C1 = (1 + 2)/sqrt(2)
        0.0, 0.0, inv_s2, inv_s2, // C2 = (3 + 4)/sqrt(2)
    ];
    let mc: Vec<C64> = m.iter().map(|&x| C64::new(x, 0.0)).collect();
    let mut mt = vec![C64::ZERO; 16];
    for r in 0..4 {
        for c in 0..4 {
            mt[r * 4 + c] = mc[c * 4 + r];
        }
    }
    let ms = matmul_complex(4, &mc, s);
    let msmt = matmul_complex(4, &ms, &mt);
    let mut arr = [C64::ZERO; 16];
    arr.copy_from_slice(&msmt);
    Ok(arr)
}
