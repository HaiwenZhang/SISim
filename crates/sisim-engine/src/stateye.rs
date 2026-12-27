// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

//! `.STATEYE` statistical and non-LTI bit-stream eye diagram simulation engine with
//! isolated IBIS-AMI (`AMI_Init` / `AMI_GetWave` / `AMI_Close`) and built-in FFE/DFE support.

use std::collections::HashMap;
use std::f64::consts::PI;
use std::path::Path;
use std::time::Instant;

use rayon::prelude::*;
use sisim_ibis::AmiFile;
use sisim_ir::{
    Analysis, DeviceKind, ExtraOutput, MeasureDomain, MeasureOp, PortDev, ProbeExpr, ProbeSpec,
    RunStats, SimJob, StatEyeConfig, TranAnalysis, Waveform,
};
use sisim_linalg::{Complex64, Scalar};
use sisim_source::Diagnostic;
use sisim_source::code::{E_CAP_AMI, E_CAP_STATEYE, E_IO_ERROR};
use sisim_wave::{
    ColumnInfo, ColumnKind, EyeMap, MeasureRecord, MemorySink, RunStatus, WaveHeader, WaveSink,
    eval_at,
};

use crate::ami_client::AmiWorkerClient;
use crate::circuit::EngineCircuit;
use crate::linalg::{LinearSolver, SolverKind};
use crate::parallel::par_enabled;
use crate::tran::run_tran;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum XtalkMode {
    Sync,
    Async,
    Ddp,
    No,
    Only,
}

#[derive(Debug, Clone)]
pub struct ParsedStatEye {
    pub ui: f64,
    pub trf: f64,
    pub incident_ports: Vec<usize>,
    pub probe_ports: Vec<usize>,
    pub edge: usize,
    pub clock_port: Option<(usize, f64)>,
    pub clock_mode: usize,
    pub max_bits: usize,
    pub ignore_bits: usize,
    pub align_center: bool,
    pub vd_adj: bool,
    pub steady_state: usize,
    pub rj_ui: f64,
    pub dj_ui: f64,
    pub dbi: bool,
    pub stat_only: bool,
    pub xtalk_mode: XtalkMode,
    pub samples_per_ui: usize,
    pub v_bins: usize,
}

fn parse_port_list(raw: &str) -> Vec<usize> {
    raw.split(|c: char| c == ',' || c.is_ascii_whitespace() || c == '(' || c == ')')
        .filter(|s| !s.is_empty())
        .filter_map(|s| s.parse::<f64>().ok().map(|v| v.round() as usize))
        .collect()
}

fn parse_f64_opt(params: &[(String, String)], key: &str) -> Option<f64> {
    params
        .iter()
        .find(|(k, _)| k.eq_ignore_ascii_case(key))
        .and_then(|(_, v)| {
            let s = v.trim().trim_matches(|c| c == '\'' || c == '"');
            s.parse::<f64>().ok()
        })
}

fn parse_str_opt<'a>(params: &'a [(String, String)], key: &str) -> Option<&'a str> {
    params
        .iter()
        .find(|(k, _)| k.eq_ignore_ascii_case(key))
        .map(|(_, v)| v.trim().trim_matches(|c| c == '\'' || c == '"'))
}

pub fn parse_stateye_config(
    cfg: &StatEyeConfig,
    job: &SimJob,
) -> Result<ParsedStatEye, Box<Diagnostic>> {
    let ui = cfg
        .ui
        .or_else(|| parse_f64_opt(&cfg.params, "t"))
        .or_else(|| parse_f64_opt(&cfg.params, "ui"))
        .unwrap_or(100e-12);
    let trf = cfg
        .trf
        .or_else(|| parse_f64_opt(&cfg.params, "trf"))
        .unwrap_or(0.1 * ui);

    let incident_ports = parse_str_opt(&cfg.params, "incident_port")
        .map(parse_port_list)
        .unwrap_or_default();
    let probe_ports = parse_str_opt(&cfg.params, "probe_port")
        .map(parse_port_list)
        .unwrap_or_default();

    if incident_ports.is_empty() || probe_ports.is_empty() {
        return Err(Box::new(Diagnostic::error(
            E_CAP_STATEYE,
            ".STATEYE requires INCIDENT_PORT and PROBE_PORT referencing P port elements",
            job.analysis_origin.clone(),
        )));
    }

    // Verify every referenced port exists in the circuit
    let port_nums: HashMap<usize, &PortDev> = job
        .circuit
        .devices
        .iter()
        .filter_map(|d| match &d.kind {
            DeviceKind::Port(p) => Some((p.port_num, p)),
            _ => None,
        })
        .collect();
    for &p in incident_ports.iter().chain(probe_ports.iter()) {
        if !port_nums.contains_key(&p) {
            return Err(Box::new(Diagnostic::error(
                E_CAP_STATEYE,
                format!(".STATEYE references undefined port number {p}"),
                job.analysis_origin.clone(),
            )));
        }
    }

    let edge = parse_f64_opt(&cfg.params, "edge")
        .map(|v| (v.round() as usize).clamp(1, 2))
        .unwrap_or(2);
    let max_bits = parse_f64_opt(&cfg.params, "max_bits")
        .map(|v| v.max(0.0).round() as usize)
        .unwrap_or(100_000);
    let ignore_bits = parse_f64_opt(&cfg.params, "ignore_bits")
        .map(|v| v.max(0.0).round() as usize)
        .unwrap_or(200);
    let align_center = parse_str_opt(&cfg.params, "align_eye")
        .map(|s| !s.eq_ignore_ascii_case("none") && !s.eq_ignore_ascii_case("off"))
        .unwrap_or(true);
    let vd_adj = parse_f64_opt(&cfg.params, "vd_adj")
        .map(|v| v != 0.0)
        .unwrap_or(true);
    let steady_state = parse_f64_opt(&cfg.params, "steady_state")
        .map(|v| v.max(0.0).round() as usize)
        .unwrap_or(2);
    let rj_ui = parse_f64_opt(&cfg.params, "rj").unwrap_or(0.0);
    let dj_ui = parse_f64_opt(&cfg.params, "dj").unwrap_or(0.0);
    let dbi = parse_f64_opt(&cfg.params, "dbi")
        .map(|v| v != 0.0)
        .unwrap_or(false);
    let stat_only = parse_f64_opt(&cfg.params, "stat_only")
        .map(|v| v != 0.0)
        .unwrap_or(false);
    let xtalk_mode = match parse_str_opt(&cfg.params, "xtalk_type")
        .unwrap_or("sync")
        .to_ascii_lowercase()
        .as_str()
    {
        "ddp" => XtalkMode::Ddp,
        "async" => XtalkMode::Async,
        "no" | "none" | "off" => XtalkMode::No,
        "only" => XtalkMode::Only,
        _ => XtalkMode::Sync,
    };
    let clock_mode = parse_f64_opt(&cfg.params, "clock_mode")
        .map(|v| (v.round() as usize).clamp(1, 2))
        .unwrap_or(1);
    let samples_per_ui = parse_f64_opt(&cfg.params, "samples_per_ui")
        .map(|v| (v.round() as usize).clamp(32, 400))
        .unwrap_or(200);
    let v_bins = parse_f64_opt(&cfg.params, "v_bins")
        .map(|v| (v.round() as usize).clamp(64, 400))
        .unwrap_or(200);

    let clock_port = parse_str_opt(&cfg.params, "clock_port").and_then(|raw| {
        let cleaned = raw.trim().trim_matches(|c| c == '(' || c == ')');
        let mut parts = cleaned
            .split(|c: char| c == ',' || c.is_ascii_whitespace())
            .filter(|s| !s.is_empty());
        let p = parts.next()?.parse::<f64>().ok()?.round() as usize;
        let th = parts
            .next()
            .and_then(|s| s.parse::<f64>().ok())
            .unwrap_or(0.0);
        Some((p, th))
    });

    Ok(ParsedStatEye {
        ui,
        trf,
        incident_ports,
        probe_ports,
        edge,
        clock_port,
        clock_mode,
        max_bits,
        ignore_bits,
        align_center,
        vd_adj,
        steady_state,
        rj_ui,
        dj_ui,
        dbi,
        stat_only,
        xtalk_mode,
        samples_per_ui,
        v_bins,
    })
}

/// Extract `(v_low, v_high)` logic levels for an incident port from its stimulus waveform.
fn port_logic_levels(p: &PortDev) -> (f64, f64) {
    match &p.waveform {
        Some(Waveform::Lfsr(l)) => (l.vlow, l.vhigh),
        Some(Waveform::Pat(pat)) => (pat.vlo, pat.vhi),
        Some(Waveform::Pulse { v1, v2, .. }) => (*v1, *v2),
        Some(Waveform::Dc(v)) => (*v, *v),
        _ => (0.0, 1.0),
    }
}

/// Generate `n_bits` logical bits (`0` or `1`) from an incident port's `LFSR` / `PAT` stimulus.
fn generate_port_bits(p: &PortDev, n_bits: usize, port_idx: usize) -> Vec<u8> {
    let mut bits = Vec::with_capacity(n_bits);
    match &p.waveform {
        Some(Waveform::Lfsr(l)) => {
            for k in 0..n_bits {
                bits.push(l.bit_at(k as u64));
            }
        }
        Some(Waveform::Pat(pat)) => {
            for k in 0..n_bits {
                let b = match pat.symbol_at(k as u64) {
                    sisim_ir::PatSymbol::One => 1,
                    _ => 0,
                };
                bits.push(b);
            }
        }
        _ => {
            // Fallback deterministic PRBS-11 seeded by port index
            let mut reg: u32 = (0x5A3 ^ ((port_idx as u32 + 1) * 37)) & 0x7FF;
            if reg == 0 {
                reg = 1;
            }
            for _ in 0..n_bits {
                bits.push((reg & 1) as u8);
                let fb = ((reg >> 10) ^ (reg >> 8)) & 1;
                reg = ((reg << 1) | fb) & 0x7FF;
            }
        }
    }
    bits
}

/// Extract the nominal first-transition 50% time of an incident port stimulus (seconds),
/// used to preserve sub-UI phase skew between data (`LFSR`) and clock (`PAT`) incident ports.
fn port_nominal_edge_time(p: &PortDev, ui: f64) -> f64 {
    match &p.waveform {
        Some(Waveform::Lfsr(l)) => l.td + l.bit_period() - 0.5 * l.tr,
        Some(Waveform::Pat(pat)) => pat.td + pat.tsample,
        Some(Waveform::Pulse { td, tr, .. }) => *td + 0.5 * *tr,
        _ => ui,
    }
}

/// Extract DDR/NRZ clock trigger crossings (in fractional sample units) where `clk_wave` crosses `vth`.
fn extract_clock_triggers(clk_wave: &[f64], vth: f64, n_spui: usize) -> Vec<f64> {
    let min_gap = (0.45 * (n_spui as f64)).max(4.0);
    let mut trigs = Vec::with_capacity(clk_wave.len() / n_spui.max(1) + 4);
    for i in 1..clk_wave.len() {
        let v0 = clk_wave[i - 1] - vth;
        let v1 = clk_wave[i] - vth;
        if (v0 < 0.0 && v1 >= 0.0) || (v0 >= 0.0 && v1 < 0.0) {
            let dv = v1 - v0;
            let frac = if dv.abs() > 1e-18 {
                (-v0 / dv).clamp(0.0, 1.0)
            } else {
                0.5
            };
            let pos = ((i - 1) as f64) + frac;
            if trigs.last().is_none_or(|&prev| pos - prev >= min_gap) {
                trigs.push(pos);
            }
        }
    }
    trigs
}

/// Generate an uncorrelated deterministic PRBS-23 bit stream for `XTALK_TYPE = DDP` aggressors
/// so aggressors with identical netlist seeds explore independent switching polarities vs victim.
fn generate_ddp_aggressor_bits(n_bits: usize, prb_idx: usize, inc_idx: usize) -> Vec<u8> {
    let mut bits = Vec::with_capacity(n_bits);
    let mut reg: u32 =
        (((prb_idx as u32 + 1) * 0x1F_3D5B) ^ ((inc_idx as u32 + 1) * 0x5B_29A7) ^ 0x3A_5C19)
            & 0x7F_FFFF;
    if reg == 0 {
        reg = 0x5A_A5A5;
    }
    for _ in 0..n_bits {
        bits.push((reg & 1) as u8);
        // Primitive polynomial x^23 + x^18 + 1
        let fb = (reg ^ (reg >> 5)) & 1;
        reg = (reg >> 1) | (fb << 22);
    }
    bits
}

/// Apply 8-bit Data Bus Inversion (DBI) across groups of up to 8 data bit streams.
fn apply_dbi(bit_streams: &mut [Vec<u8>]) {
    let n_ch = bit_streams.len().min(8);
    if n_ch < 2 {
        return;
    }
    let n_bits = bit_streams[0].len();
    for k in 0..n_bits {
        let zeros = (0..n_ch).filter(|&c| bit_streams[c][k] == 0).count();
        if zeros > n_ch / 2 {
            for ch in bit_streams.iter_mut().take(n_ch) {
                ch[k] ^= 1;
            }
        }
    }
}

/// Build a clone of `job` configured as a short transient step characterization run.
#[allow(clippy::too_many_arguments)]
fn build_step_tran_job(
    base_job: &SimJob,
    probe_ports: &[usize],
    active_port: Option<usize>,
    mode: StepRunMode,
    t0_step: f64,
    trf: f64,
    tstop: f64,
    dt_step: f64,
) -> SimJob {
    let mut job = base_job.clone();
    job.measures.clear();
    job.prints.clear();

    // Override incident port waveforms
    for dev in &mut job.circuit.devices {
        if let DeviceKind::Port(p) = &mut dev.kind {
            if p.waveform.is_none() {
                continue;
            }
            let (vlo, vhi) = port_logic_levels(p);
            let new_wf = match (active_port == Some(p.port_num), mode) {
                (_, StepRunMode::SteadyLow) => Waveform::Dc(vlo),
                (_, StepRunMode::SteadyHigh) => Waveform::Dc(vhi),
                (false, StepRunMode::Rise) => Waveform::Dc(vlo),
                (false, StepRunMode::Fall) => Waveform::Dc(vlo),
                (true, StepRunMode::Rise) => Waveform::Pwl(vec![
                    (0.0, vlo),
                    (t0_step, vlo),
                    (t0_step + trf.max(1e-13), vhi),
                    (tstop + 1e-9, vhi),
                ]),
                (true, StepRunMode::Fall) => Waveform::Pwl(vec![
                    (0.0, vhi),
                    (t0_step, vhi),
                    (t0_step + trf.max(1e-13), vlo),
                    (tstop + 1e-9, vlo),
                ]),
            };
            p.waveform = Some(new_wf);
        }
    }

    // Probe every requested probe port differential voltage `V(n_pos, n_neg)`
    let port_map: HashMap<usize, &PortDev> = base_job
        .circuit
        .devices
        .iter()
        .filter_map(|d| match &d.kind {
            DeviceKind::Port(p) => Some((p.port_num, p)),
            _ => None,
        })
        .collect();
    job.probes = probe_ports
        .iter()
        .map(|&pnum| {
            let p = port_map[&pnum];
            let expr = if p.n_neg.is_ground() {
                ProbeExpr::NodeVoltage(p.n_pos)
            } else {
                ProbeExpr::DiffVoltage(p.n_pos, p.n_neg)
            };
            ProbeSpec {
                label: format!("port_{pnum}"),
                expr,
                origin: base_job.analysis_origin.clone(),
            }
        })
        .collect();

    job.analysis = Analysis::Tran(TranAnalysis {
        simstart: 0.,
        segments: Vec::new(),
        tstep: dt_step,
        tstop,
        tstart: 0.0,
        tmax: Some(dt_step),
        uic: false,
    });
    job
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum StepRunMode {
    SteadyLow,
    SteadyHigh,
    Rise,
    Fall,
}

fn run_step_transient(
    step_job: &SimJob,
    solver_kind: SolverKind,
    t0_step: f64,
    dt_samp: f64,
    n_samp: usize,
) -> Result<Vec<Vec<f64>>, Vec<Diagnostic>> {
    let mut circuit = EngineCircuit::compile(step_job)?;
    let mut solver = LinearSolver::new(solver_kind);
    let mut sink = MemorySink::new();
    let Analysis::Tran(ref tr) = step_job.analysis else {
        unreachable!();
    };
    let _ = run_tran(step_job, tr, &mut circuit, &mut solver, &mut sink)?;
    let wf = sink
        .into_single()
        .unwrap_or_else(sisim_wave::Waveforms::empty);

    let n_probes = step_job.probes.len();
    let mut sampled = vec![vec![0.0_f64; n_samp]; n_probes];
    for p_idx in 0..n_probes {
        let ys = &wf.data[p_idx];
        let v_last = ys.last().copied().unwrap_or(0.0);
        for (k, slot) in sampled[p_idx].iter_mut().enumerate().take(n_samp) {
            let t = t0_step + (k as f64) * dt_samp;
            *slot = eval_at(&wf.time, ys, t).unwrap_or(v_last);
        }
    }
    Ok(sampled)
}

/// In-place iterative radix-2 Cooley-Tukey FFT (`inverse == false` for forward, `true` for IFFT).
fn fft_radix2(buf: &mut [Complex64], inverse: bool) {
    let n = buf.len();
    debug_assert!(n.is_power_of_two());
    // Bit-reversal permutation
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while (j & bit) != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            buf.swap(i, j);
        }
    }
    let sign = if inverse { 1.0 } else { -1.0 };
    let mut len = 2usize;
    while len <= n {
        let half = len >> 1;
        let ang = sign * 2.0 * PI / (len as f64);
        let wlen = Complex64::new(ang.cos(), ang.sin());
        let mut i = 0;
        while i < n {
            let mut w = Complex64::ONE;
            for k in 0..half {
                let u = buf[i + k];
                let v = buf[i + k + half] * w;
                buf[i + k] = u + v;
                buf[i + k + half] = u - v;
                w = w * wlen;
            }
            i += len;
        }
        len <<= 1;
    }
    if inverse {
        let inv_n = 1.0 / (n as f64);
        for c in buf.iter_mut() {
            *c = c.scale_f64(inv_n);
        }
    }
}

/// Apply built-in Tx FFE cursor taps (`c_0, c_1, ...`, L1-normalized) to a step response `ds`.
fn apply_tx_ffe_to_step(ds: &[f64], taps: &[f64], n_spui: usize) -> Vec<f64> {
    let norm: f64 = taps.iter().map(|t| t.abs()).sum();
    let scale = if norm > 1e-12 { 1.0 / norm } else { 1.0 };
    let len = ds.len();
    let mut out = vec![0.0_f64; len];
    for (ti, &c) in taps.iter().enumerate() {
        let shift = ti * n_spui;
        let w = c * scale;
        for k in shift..len {
            out[k] += w * ds[k - shift];
        }
    }
    out
}

/// Convolve step response `ds` with a discrete finite-difference FIR kernel from Tx AMI_GetWave
/// driven by a unit step (`-0.5 -> +0.5`, input span = `1.0`).
fn convolve_step_with_tx_fir(ds: &[f64], tx_step_out: &[f64], warm_offset: usize) -> Vec<f64> {
    let n = ds.len();
    if warm_offset + 2 >= tx_step_out.len() {
        return ds.to_vec();
    }
    let slice = &tx_step_out[warm_offset..];
    let v0 = slice[0];
    let vend = *slice.last().unwrap_or(&v0);
    if (vend - v0).abs() < 1e-9 {
        return ds.to_vec();
    }
    // Extract impulse taps `h_tx[m] = (slice[m] - slice[m-1]) / 1.0` (preserving true Tx FFE de-emphasis gain)
    let mut taps: Vec<(usize, f64)> = Vec::new();
    for m in 1..slice.len().min(n) {
        let d = slice[m] - slice[m - 1];
        if d.abs() > 1e-5 {
            taps.push((m, d));
        }
    }
    if taps.is_empty() {
        return ds.to_vec();
    }
    let mut out = vec![0.0_f64; n];
    for &(m, w) in &taps {
        for k in m..n {
            out[k] += w * ds[k - m];
        }
    }
    out
}

/// Synthesize a probe port's multi-edge analog waveform via FFT overlap-add over all incident ports,
/// optionally injecting per-transition Dual-Dirac + Gaussian timing jitter (`TxJitter_Mode = 2`).
#[allow(clippy::too_many_arguments)]
fn synthesize_probe_waveform_fft(
    n_bits: usize,
    n_spui: usize,
    v_init: f64,
    bit_streams: &[Vec<u8>],
    ds_rise: &[Vec<f64>],
    ds_fall: &[Vec<f64>],
    phase_shifts_samp: &[usize],
    tx_dj_ui: &[f64],
    tx_rj_ui: &[f64],
    numerical_tx_jitter: bool,
) -> Vec<f64> {
    let n_inc = bit_streams.len();
    let total_samp = n_bits * n_spui;
    let l_step = ds_rise.first().map(|v| v.len()).unwrap_or(0);
    if total_samp == 0 || l_step == 0 || n_inc == 0 {
        return vec![v_init; total_samp];
    }

    // Separate each step response into symmetric steady DC jump `dc[i]` + decaying transient tail
    // `r_rise(t) = ds_rise(t) - dc[i]`, `r_fall(t) = ds_fall(t) + dc[i]`.
    let mut dc_sym = vec![0.0_f64; n_inc];
    let mut active_inc = Vec::new();
    let mut max_tail_len = 0usize;

    for i in 0..n_inc {
        let dr = ds_rise[i].last().copied().unwrap_or(0.0);
        let df = ds_fall[i].last().copied().unwrap_or(0.0);
        let d = 0.5 * (dr - df);
        dc_sym[i] = d;
        let peak_r = ds_rise[i].iter().map(|x| x.abs()).fold(0.0_f64, f64::max);
        let peak_f = ds_fall[i].iter().map(|x| x.abs()).fold(0.0_f64, f64::max);
        let peak = peak_r.max(peak_f);
        if peak < 1e-6 {
            continue;
        }
        let thr = 1e-4 * peak;
        let last_r = ds_rise[i]
            .iter()
            .rposition(|&x| (x - d).abs() > thr)
            .map(|p| p + 1)
            .unwrap_or(1);
        let last_f = ds_fall[i]
            .iter()
            .rposition(|&x| (x + d).abs() > thr)
            .map(|p| p + 1)
            .unwrap_or(1);
        max_tail_len = max_tail_len.max(last_r.max(last_f));
        active_inc.push(i);
    }

    let l_tail = max_tail_len.clamp(n_spui, l_step);
    let max_shift = phase_shifts_samp.iter().copied().max().unwrap_or(0);

    // Precompute per-incident transition sample indices `(sample_pos, is_rising)` including sub-UI
    // stimulus skew and optional `TxJitter_Mode = 2` Dual-Dirac + Gaussian edge timing jitter.
    let mut edges_by_inc: Vec<Vec<(usize, bool)>> = vec![Vec::new(); n_inc];
    for &i in &active_inc {
        let ph = phase_shifts_samp.get(i).copied().unwrap_or(0);
        let dj = if numerical_tx_jitter {
            tx_dj_ui.get(i).copied().unwrap_or(0.0)
        } else {
            0.0
        };
        let rj = if numerical_tx_jitter {
            tx_rj_ui.get(i).copied().unwrap_or(0.0)
        } else {
            0.0
        };
        let has_jit = dj > 1e-9 || rj > 1e-9;
        let max_j_samp = (0.42 * (n_spui as f64)) as isize;
        let mut rng_state: u64 = 0x9E37_79B9_7F4A_7C15u64
            .wrapping_mul((i as u64) + 1)
            .wrapping_add(0xBF58_476D_1CE4_E5B9);
        let mut next_u64 = || -> u64 {
            rng_state = rng_state.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = rng_state;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        };
        let mut edges = Vec::with_capacity(n_bits / 2 + 4);
        let mut prev_pos: isize = -1;
        for k in 0..n_bits {
            let prev = if k == 0 { 0 } else { bit_streams[i][k - 1] };
            let cur = bit_streams[i][k];
            if prev == cur {
                continue;
            }
            let base_pos = (k * n_spui + ph) as isize;
            let mut jitter_samp = 0isize;
            if has_jit {
                let u0 = next_u64();
                let dd_sign = if (u0 & 1) == 0 { -1.0 } else { 1.0 };
                let mut jit_ui = 0.5 * dj * dd_sign;
                if rj > 1e-9 {
                    let u1 = (((u0 >> 1) as f64) + 0.5) / ((1u64 << 63) as f64);
                    let u2 = ((next_u64() as f64) + 0.5) / ((u64::MAX as f64) + 1.0);
                    let g = (-2.0 * u1.max(1e-15).ln()).sqrt() * (2.0 * PI * u2).cos();
                    jit_ui += rj * g;
                }
                jitter_samp = (jit_ui * (n_spui as f64)).round() as isize;
                jitter_samp = jitter_samp.clamp(-max_j_samp, max_j_samp);
            }
            let mut pos = (base_pos + jitter_samp).clamp(0, (total_samp - 1) as isize);
            if pos <= prev_pos {
                pos = (prev_pos + 1).min((total_samp - 1) as isize);
            }
            prev_pos = pos;
            edges.push((pos as usize, cur == 1));
        }
        edges_by_inc[i] = edges;
    }

    // 1. Exact drift-free piecewise-constant steady-state DC aligned with exact transition positions
    let mut out = vec![v_init; total_samp];
    for &i in &active_inc {
        let d = dc_sym[i];
        if d.abs() < 1e-15 {
            continue;
        }
        let edges = &edges_by_inc[i];
        let mut high = false;
        let mut cur_s = 0usize;
        for &(pos, is_rise) in edges {
            if high && pos > cur_s {
                for slot in &mut out[cur_s..pos] {
                    *slot += d;
                }
            }
            high = is_rise;
            cur_s = pos;
        }
        if high && cur_s < total_samp {
            for slot in &mut out[cur_s..total_samp] {
                *slot += d;
            }
        }
    }

    if active_inc.is_empty() {
        return out;
    }

    // 2. FFT overlap-add for decaying transient tails `r_rise(t) = ds_rise(t) - dc`, `r_fall(t) = ds_fall(t) + dc`
    let block_bits = 1024usize.min(n_bits);
    let block_samp = block_bits * n_spui;
    let n_fft = (block_samp + l_tail + max_shift + n_spui).next_power_of_two();

    let mut r_rise_fft: Vec<Vec<Complex64>> = Vec::with_capacity(active_inc.len());
    let mut r_fall_fft: Vec<Vec<Complex64>> = Vec::with_capacity(active_inc.len());
    for &i in &active_inc {
        let mut fr = vec![Complex64::ZERO; n_fft];
        let mut ff = vec![Complex64::ZERO; n_fft];
        let d = dc_sym[i];
        for m in 0..l_tail {
            fr[m] = Complex64::from_f64(ds_rise[i][m] - d);
            ff[m] = Complex64::from_f64(ds_fall[i][m] + d);
        }
        fft_radix2(&mut fr, false);
        fft_radix2(&mut ff, false);
        r_rise_fft.push(fr);
        r_fall_fft.push(ff);
    }

    let mut u_r = vec![Complex64::ZERO; n_fft];
    let mut u_f = vec![Complex64::ZERO; n_fft];
    let mut acc = vec![Complex64::ZERO; n_fft];
    let mut edge_cursors = vec![0usize; active_inc.len()];

    let mut s_start = 0usize;
    while s_start < total_samp {
        let s_end = (s_start + block_samp).min(total_samp);
        acc.fill(Complex64::ZERO);

        for (ai, &i) in active_inc.iter().enumerate() {
            u_r.fill(Complex64::ZERO);
            u_f.fill(Complex64::ZERO);
            let mut has_r = false;
            let mut has_f = false;
            let edges = &edges_by_inc[i];
            let mut c = edge_cursors[ai];
            while c < edges.len() && edges[c].0 < s_end {
                let (pos, is_rise) = edges[c];
                if pos >= s_start {
                    let local_samp = pos - s_start;
                    if is_rise {
                        u_r[local_samp] += Complex64::ONE;
                        has_r = true;
                    } else {
                        u_f[local_samp] += Complex64::ONE;
                        has_f = true;
                    }
                }
                c += 1;
            }
            edge_cursors[ai] = c;
            if has_r {
                fft_radix2(&mut u_r, false);
                let rr = &r_rise_fft[ai];
                for m in 0..n_fft {
                    acc[m] += u_r[m] * rr[m];
                }
            }
            if has_f {
                fft_radix2(&mut u_f, false);
                let rf = &r_fall_fft[ai];
                for m in 0..n_fft {
                    acc[m] += u_f[m] * rf[m];
                }
            }
        }

        fft_radix2(&mut acc, true);
        let write_len = ((s_end - s_start) + l_tail).min(total_samp - s_start);
        for m in 0..write_len {
            out[s_start + m] += acc[m].re;
        }
        s_start = s_end;
    }

    out
}

/// Apply simple built-in Rx DFE post-cursor tap feedback to a bit-stream waveform.
fn apply_builtin_rx_dfe(wave: &mut [f64], taps: &[f64], v_mid: f64, n_spui: usize) {
    if taps.is_empty() || wave.len() < n_spui {
        return;
    }
    let n_bits = wave.len() / n_spui;
    let mut decisions = vec![0.0_f64; n_bits];
    for b in 0..n_bits {
        let base = b * n_spui;
        let mut feedback = 0.0;
        for (ti, &tap) in taps.iter().enumerate() {
            if b > ti {
                feedback += tap * decisions[b - 1 - ti];
            }
        }
        for s in 0..n_spui {
            wave[base + s] -= feedback;
        }
        let sample_v = wave[base + n_spui / 2];
        decisions[b] = if sample_v >= v_mid { 1.0 } else { -1.0 };
    }
}

/// Validate an IBIS-AMI `.so` + `.ami` pair in an isolated `sisim-ami-worker` process (`spice-si amicheck`).
pub fn check_ami_model(
    so_path: &Path,
    ami_path: &Path,
    ui: f64,
    samples_per_ui: usize,
) -> Result<String, String> {
    let ami = AmiFile::parse_file(ami_path).map_err(|e| e.to_string())?;
    let mut worker = AmiWorkerClient::spawn_and_load(so_path)?;
    let dt = ui / (samples_per_ui.max(16) as f64);
    let row_size = 16 * samples_per_ui;
    let mut impulse = vec![0.0_f64; row_size];
    // Synthetic smooth Gaussian unit-area channel impulse (integral = 1.0 V)
    let center = (2 * samples_per_ui) as f64;
    let sigma = (0.3 * samples_per_ui as f64).max(1.0);
    let mut area = 0.0;
    for (k, slot) in impulse.iter_mut().enumerate() {
        let x = ((k as f64) - center) / sigma;
        let g = (-0.5 * x * x).exp();
        *slot = g;
        area += g * dt;
    }
    if area > 0.0 {
        for slot in &mut impulse {
            *slot /= area;
        }
    }

    let params_in = ami.build_parameters_in(&[], ami.reserved.dc_offset_default.or(Some(0.0)));
    let init_res = worker.ami_init(&impulse, row_size, 0, dt, ui, &params_in)?;
    let mut gw_summary = String::from("not-present");
    if worker.has_getwave && ami.reserved.getwave_exists {
        let wave = vec![0.25_f64; 32 * samples_per_ui];
        let gw_res = worker.ami_getwave(&wave, true)?;
        gw_summary = format!(
            "status={}, out_len={}, clocks={}, params_out='{}'",
            gw_res.status,
            gw_res.wave.len(),
            gw_res.clock_times.len(),
            gw_res.params_out
        );
    }
    let close_status = worker.ami_close()?;
    Ok(format!(
        "AMI OK: root='{}' version={:?} Init_Returns_Impulse={} GetWave_Exists={} Ignore_Bits={} Tx_Dj={} Tx_Rj={} | AMI_Init(status={}, params_out='{}', msg='{}') | AMI_GetWave({}) | AMI_Close(status={})",
        ami.root_name,
        ami.reserved.ami_version,
        ami.reserved.init_returns_impulse,
        ami.reserved.getwave_exists,
        ami.reserved.ignore_bits,
        ami.reserved.tx_dj_ui,
        ami.reserved.tx_rj_ui,
        init_res.status,
        init_res.params_out,
        init_res.msg,
        gw_summary,
        close_status
    ))
}

pub fn run_stateye(
    job: &SimJob,
    se_cfg: &StatEyeConfig,
    solver_kind: SolverKind,
    sink: &mut dyn WaveSink,
) -> Result<RunStats, Vec<Diagnostic>> {
    let t0 = Instant::now();
    let cfg = parse_stateye_config(se_cfg, job).map_err(|d| vec![*d])?;

    let port_map: HashMap<usize, &PortDev> = job
        .circuit
        .devices
        .iter()
        .filter_map(|d| match &d.kind {
            DeviceKind::Port(p) => Some((p.port_num, p)),
            _ => None,
        })
        .collect();

    let n_inc = cfg.incident_ports.len();
    let n_prb = cfg.probe_ports.len();
    let n_spui = cfg.samples_per_ui;
    let dt_samp = cfg.ui / (n_spui as f64);
    let char_uis = 54usize;
    let t0_step = 1.0e-9_f64;
    let tstop_step = t0_step + (char_uis as f64) * cfg.ui;
    let n_samp = char_uis * n_spui;
    let dt_tran = (cfg.trf * 0.25).min(cfg.ui / 16.0).max(1e-12);

    // 1. Parse `.ami` metadata for any incident or probe port that specifies AMI_PARAM
    let load_ami = |p: &PortDev| -> Result<Option<(String, AmiFile)>, Box<Diagnostic>> {
        let (Some(obj), Some(pfile)) = (&p.ami_obj, &p.ami_param) else {
            return Ok(None);
        };
        let ami = AmiFile::parse_file(Path::new(pfile)).map_err(|e| {
            Box::new(Diagnostic::error(
                E_CAP_AMI,
                format!("failed to parse AMI file '{pfile}': {e}"),
                job.analysis_origin.clone(),
            ))
        })?;
        Ok(Some((obj.clone(), ami)))
    };

    let mut tx_amis: Vec<Option<(String, AmiFile)>> = Vec::with_capacity(n_inc);
    for &pnum in &cfg.incident_ports {
        tx_amis.push(load_ami(port_map[&pnum]).map_err(|d| vec![*d])?);
    }
    let mut rx_amis: Vec<Option<(String, AmiFile)>> = Vec::with_capacity(n_prb);
    for &pnum in &cfg.probe_ports {
        rx_amis.push(load_ami(port_map[&pnum]).map_err(|d| vec![*d])?);
    }

    // 2. Parallel multi-edge step + steady-state analog transient characterization
    let mut step_jobs: Vec<(Option<usize>, StepRunMode, SimJob)> = Vec::new();
    if cfg.steady_state > 0 {
        step_jobs.push((
            None,
            StepRunMode::SteadyLow,
            build_step_tran_job(
                job,
                &cfg.probe_ports,
                None,
                StepRunMode::SteadyLow,
                t0_step,
                cfg.trf,
                tstop_step,
                dt_tran,
            ),
        ));
        if cfg.steady_state >= 2 {
            step_jobs.push((
                None,
                StepRunMode::SteadyHigh,
                build_step_tran_job(
                    job,
                    &cfg.probe_ports,
                    None,
                    StepRunMode::SteadyHigh,
                    t0_step,
                    cfg.trf,
                    tstop_step,
                    dt_tran,
                ),
            ));
        }
    }
    for &inc in &cfg.incident_ports {
        step_jobs.push((
            Some(inc),
            StepRunMode::Rise,
            build_step_tran_job(
                job,
                &cfg.probe_ports,
                Some(inc),
                StepRunMode::Rise,
                t0_step,
                cfg.trf,
                tstop_step,
                dt_tran,
            ),
        ));
        if cfg.edge >= 2 {
            step_jobs.push((
                Some(inc),
                StepRunMode::Fall,
                build_step_tran_job(
                    job,
                    &cfg.probe_ports,
                    Some(inc),
                    StepRunMode::Fall,
                    t0_step,
                    cfg.trf,
                    tstop_step,
                    dt_tran,
                ),
            ));
        }
    }

    let step_results: Vec<Result<Vec<Vec<f64>>, Vec<Diagnostic>>> = if par_enabled() {
        step_jobs
            .par_iter()
            .map(|(_, _, sj)| run_step_transient(sj, solver_kind, t0_step, dt_samp, n_samp))
            .collect()
    } else {
        step_jobs
            .iter()
            .map(|(_, _, sj)| run_step_transient(sj, solver_kind, t0_step, dt_samp, n_samp))
            .collect()
    };

    let mut steady_low_v: Option<Vec<f64>> = None;
    let mut steady_high_v: Option<Vec<f64>> = None;
    // raw_rise[inc_idx][prb_idx][samp]
    let mut raw_rise: Vec<Vec<Vec<f64>>> = vec![vec![vec![0.0; n_samp]; n_prb]; n_inc];
    let mut raw_fall: Vec<Vec<Vec<f64>>> = vec![vec![vec![0.0; n_samp]; n_prb]; n_inc];

    for ((port_opt, mode, _), res) in step_jobs.iter().zip(step_results) {
        let waves = res?;
        match (port_opt, mode) {
            (None, StepRunMode::SteadyLow) => {
                steady_low_v = Some(
                    waves
                        .iter()
                        .map(|w| w.last().copied().unwrap_or(0.0))
                        .collect(),
                );
            }
            (None, StepRunMode::SteadyHigh) => {
                steady_high_v = Some(
                    waves
                        .iter()
                        .map(|w| w.last().copied().unwrap_or(0.0))
                        .collect(),
                );
            }
            (Some(inc_p), StepRunMode::Rise) => {
                let ii = cfg
                    .incident_ports
                    .iter()
                    .position(|&x| x == *inc_p)
                    .unwrap();
                raw_rise[ii] = waves;
            }
            (Some(inc_p), StepRunMode::Fall) => {
                let ii = cfg
                    .incident_ports
                    .iter()
                    .position(|&x| x == *inc_p)
                    .unwrap();
                raw_fall[ii] = waves;
            }
            _ => {}
        }
    }

    // 3. Extract baseline-subtracted rising & falling step deltas `ds_rise[prb][inc][samp]`
    //    and perform crosstalk DC_Adjust so crosstalk paths settle cleanly to 0 DC offset.
    let mut ds_rise: Vec<Vec<Vec<f64>>> = vec![vec![vec![0.0; n_samp]; n_inc]; n_prb];
    let mut ds_fall: Vec<Vec<Vec<f64>>> = vec![vec![vec![0.0; n_samp]; n_inc]; n_prb];
    let mut v_low_prb = vec![0.0_f64; n_prb];
    let mut v_high_prb = vec![0.0_f64; n_prb];
    let mut primary_inc_for_prb = vec![0usize; n_prb];

    for j in 0..n_prb {
        // Identify primary driving incident port (largest steady-state step amplitude)
        let mut best_i = 0usize;
        let mut best_amp = -1.0_f64;
        for (i, rr_i) in raw_rise.iter().enumerate().take(n_inc) {
            let v0 = rr_i[j][0];
            let vend = *rr_i[j].last().unwrap_or(&v0);
            let amp = (vend - v0).abs();
            if amp > best_amp {
                best_amp = amp;
                best_i = i;
            }
        }
        primary_inc_for_prb[j] = best_i;

        let base_lo = steady_low_v
            .as_ref()
            .map(|v| v[j])
            .unwrap_or(raw_rise[best_i][j][0]);
        let base_hi = steady_high_v
            .as_ref()
            .map(|v| v[j])
            .unwrap_or_else(|| *raw_rise[best_i][j].last().unwrap_or(&base_lo));
        v_low_prb[j] = base_lo;
        v_high_prb[j] = base_hi;

        for i in 0..n_inc {
            let r0 = raw_rise[i][j][0];
            let mut dr: Vec<f64> = raw_rise[i][j].iter().map(|&v| v - r0).collect();
            let mut df: Vec<f64> = if cfg.edge >= 2 {
                let f0 = raw_fall[i][j][0];
                raw_fall[i][j].iter().map(|&v| v - f0).collect()
            } else {
                dr.iter().map(|&x| -x).collect()
            };

            // Enforce exact symmetric steady-state endpoints (and HSPICE DC_Adjust for crosstalk)
            let dr_end = *dr.last().unwrap_or(&0.0);
            let df_end = *df.last().unwrap_or(&0.0);
            let target_dc = if i != best_i && dr_end.abs() < 0.05 * best_amp.max(1e-3) {
                0.0
            } else {
                0.5 * (dr_end - df_end)
            };
            let err_r = dr_end - target_dc;
            let err_f = df_end + target_dc;
            if err_r.abs() > 1e-12 || err_f.abs() > 1e-12 {
                let denom = (n_samp - 1).max(1) as f64;
                for k in 0..n_samp {
                    let frac = (k as f64) / denom;
                    dr[k] -= err_r * frac;
                    df[k] -= err_f * frac;
                }
            }

            // Apply built-in Tx FFE if configured on the incident port
            if let Some(ref taps) = port_map[&cfg.incident_ports[i]].tx_ffe_taps {
                dr = apply_tx_ffe_to_step(&dr, taps, n_spui);
                df = apply_tx_ffe_to_step(&df, taps, n_spui);
            }

            ds_rise[j][i] = dr;
            ds_fall[j][i] = df;
        }
    }

    // 4. Tx AMI_Init & optional Tx AMI_GetWave step shaping
    let mut tx_dj_by_inc = vec![0.0_f64; n_inc];
    let mut tx_rj_by_inc = vec![0.0_f64; n_inc];
    let mut tx_ignore_max = 0usize;

    for i in 0..n_inc {
        let Some((so_path, ami)) = &tx_amis[i] else {
            continue;
        };
        tx_dj_by_inc[i] = ami.reserved.tx_dj_ui;
        tx_rj_by_inc[i] = ami.reserved.tx_rj_ui;
        tx_ignore_max = tx_ignore_max.max(ami.reserved.ignore_bits);

        let inc_port = port_map[&cfg.incident_ports[i]];
        let mut worker = AmiWorkerClient::spawn_and_load(Path::new(so_path)).map_err(|e| {
            vec![Diagnostic::error(
                E_CAP_AMI,
                format!("Tx AMI port {}: {e}", cfg.incident_ports[i]),
                job.analysis_origin.clone(),
            )]
        })?;

        // Build primary impulse response (in V/s per IBIS v7.2) for Tx AMI_Init
        let main_j = (0..n_prb)
            .find(|&j| primary_inc_for_prb[j] == i)
            .unwrap_or(0);
        let mut imp_in = vec![0.0_f64; n_samp];
        for k in 1..n_samp {
            imp_in[k] = (ds_rise[main_j][i][k] - ds_rise[main_j][i][k - 1]) / dt_samp;
        }
        let params_in = ami.build_parameters_in(&inc_port.ami_overrides, None);
        let init_res = worker
            .ami_init(&imp_in, n_samp, 0, dt_samp, cfg.ui, &params_in)
            .map_err(|e| {
                vec![Diagnostic::error(
                    E_CAP_AMI,
                    format!("Tx AMI_Init failed on port {}: {e}", cfg.incident_ports[i]),
                    job.analysis_origin.clone(),
                )]
            })?;

        // Check if Tx AMI_GetWave modifies a clean NRZ step (e.g. Tx FFE) vs pass-through
        if worker.has_getwave && ami.reserved.getwave_exists {
            let warm_bits = 8usize;
            let step_bits = 16usize;
            let mut u_step = vec![-0.5_f64; (warm_bits + step_bits) * n_spui];
            for slot in &mut u_step[warm_bits * n_spui..] {
                *slot = 0.5;
            }
            if let Ok(gw_res) = worker.ami_getwave(&u_step, false)
                && gw_res.wave.len() == u_step.len()
            {
                let max_diff = gw_res
                    .wave
                    .iter()
                    .zip(u_step.iter())
                    .skip(warm_bits * n_spui)
                    .map(|(a, b)| (a - b).abs())
                    .fold(0.0_f64, f64::max);
                if max_diff > 1e-3 {
                    for j in 0..n_prb {
                        ds_rise[j][i] = convolve_step_with_tx_fir(
                            &ds_rise[j][i],
                            &gw_res.wave,
                            warm_bits * n_spui,
                        );
                        ds_fall[j][i] = convolve_step_with_tx_fir(
                            &ds_fall[j][i],
                            &gw_res.wave,
                            warm_bits * n_spui,
                        );
                    }
                }
            }
        } else if ami.reserved.init_returns_impulse && init_res.impulse_matrix.len() == n_samp {
            // Re-integrate modified impulse if AMI_Init changed it
            let diff: f64 = init_res
                .impulse_matrix
                .iter()
                .zip(imp_in.iter())
                .map(|(a, b)| (a - b).abs() * dt_samp)
                .fold(0.0_f64, f64::max);
            if diff > 1e-4 {
                let mut acc = 0.0;
                for k in 0..n_samp {
                    acc += init_res.impulse_matrix[k] * dt_samp;
                    ds_rise[main_j][i][k] = acc;
                }
            }
        }
        let _ = worker.ami_close();
    }

    // 5. Decide execution mode: Bit-Stream FFT + AMI_GetWave vs Pure Statistical PDF Convolution
    let any_rx_getwave = rx_amis
        .iter()
        .any(|opt| opt.as_ref().is_some_and(|(_, a)| a.reserved.getwave_exists));
    let use_bitstream = !cfg.stat_only && cfg.max_bits > 0;

    let bit_streams: Vec<Vec<u8>> = if use_bitstream {
        let mut bs: Vec<Vec<u8>> = cfg
            .incident_ports
            .iter()
            .enumerate()
            .map(|(i, &pnum)| generate_port_bits(port_map[&pnum], cfg.max_bits, i))
            .collect();
        if cfg.dbi {
            apply_dbi(&mut bs);
        }
        bs
    } else {
        Vec::new()
    };

    // Precompute per-incident sub-UI phase shift (samples) preserving relative `td` skew
    let edge_times: Vec<f64> = cfg
        .incident_ports
        .iter()
        .map(|&pnum| port_nominal_edge_time(port_map[&pnum], cfg.ui))
        .collect();
    let min_edge_t = edge_times.iter().copied().fold(f64::INFINITY, f64::min);
    let phase_shifts_samp: Vec<usize> = edge_times
        .iter()
        .map(|&t| {
            let mut dt = (t - min_edge_t) % cfg.ui;
            if dt < 0.0 {
                dt += cfg.ui;
            }
            ((dt / dt_samp).round() as usize) % n_spui
        })
        .collect();

    let numerical_tx_jitter = cfg.clock_mode == 2;

    // 5b. Under `CLOCK_MODE = 2` with `CLOCK_PORT = (clk_port, vth)`, pre-synthesize the external
    //     clock waveform to extract cycle-by-cycle trigger crossings for data ports.
    let clk_port_idx = cfg
        .clock_port
        .and_then(|(cp, _)| cfg.probe_ports.iter().position(|&p| p == cp));
    let ext_clock_triggers: Option<Vec<f64>> = if use_bitstream
        && cfg.clock_mode == 2
        && let Some(cj) = clk_port_idx
    {
        let vth = cfg.clock_port.unwrap().1;
        let clk_streams: Vec<Vec<u8>> = match cfg.xtalk_mode {
            XtalkMode::Ddp => bit_streams.clone(),
            XtalkMode::No => (0..n_inc)
                .map(|i| {
                    if i == primary_inc_for_prb[cj] {
                        bit_streams[i].clone()
                    } else {
                        vec![0u8; cfg.max_bits]
                    }
                })
                .collect(),
            _ => (0..n_inc)
                .map(|i| {
                    if i == primary_inc_for_prb[cj]
                        || matches!(
                            port_map[&cfg.incident_ports[i]].waveform,
                            Some(Waveform::Pat(_))
                        )
                    {
                        bit_streams[i].clone()
                    } else {
                        generate_ddp_aggressor_bits(cfg.max_bits, cj, i)
                    }
                })
                .collect(),
        };
        let clk_wave = synthesize_probe_waveform_fft(
            cfg.max_bits,
            n_spui,
            v_low_prb[cj],
            &clk_streams,
            &ds_rise[cj],
            &ds_fall[cj],
            &phase_shifts_samp,
            &tx_dj_by_inc,
            &tx_rj_by_inc,
            numerical_tx_jitter,
        );
        let trigs = extract_clock_triggers(&clk_wave, vth, n_spui);
        if trigs.len() >= 100 {
            Some(trigs)
        } else {
            None
        }
    } else {
        None
    };

    // 6. Compute EyeMap for each probe port in parallel across probe ports!
    let build_probe_eye = |j: usize| -> Result<EyeMap, Box<Diagnostic>> {
        let prb_num = cfg.probe_ports[j];
        let prb_port = port_map[&prb_num];
        let main_i = primary_inc_for_prb[j];
        let v_dc = 0.5 * (v_low_prb[j] + v_high_prb[j]);
        let dj_ui = cfg.dj_ui + tx_dj_by_inc[main_i];
        let rj_ui = (cfg.rj_ui * cfg.rj_ui + tx_rj_by_inc[main_i] * tx_rj_by_inc[main_i]).sqrt();

        if !use_bitstream && !any_rx_getwave {
            // Pure statistical ISI PDF convolution (Casper 2002)
            let make_pulse = |ds: &[f64]| -> Vec<f64> {
                let mut p = vec![0.0_f64; ds.len()];
                for k in 0..ds.len() {
                    p[k] = ds[k] - if k >= n_spui { ds[k - n_spui] } else { 0.0 };
                }
                p
            };
            let main_pulse = make_pulse(&ds_rise[j][main_i]);
            let agg_pulses: Vec<Vec<f64>> = (0..n_inc)
                .filter(|&i| i != main_i)
                .map(|i| make_pulse(&ds_rise[j][i]))
                .collect();
            return Ok(EyeMap::from_statistical_pulses(
                prb_num,
                &main_pulse,
                &agg_pulses,
                v_dc,
                cfg.ui,
                n_spui,
                cfg.v_bins,
                prb_port.rx_dfe_taps.as_deref(),
                cfg.align_center,
                dj_ui,
                rj_ui,
            ));
        }

        // Build per-probe bit-streams:
        //  - `XTALK_TYPE = DDP`: exact netlist input bit patterns for both aggressors and victim
        //  - `XTALK_TYPE = NO`: mute aggressor ports
        //  - `XTALK_TYPE = ONLY`: mute primary victim port
        //  - `XTALK_TYPE = SYNC/ASYNC`: decorrelate aggressors
        let probe_streams: Vec<Vec<u8>> = match cfg.xtalk_mode {
            XtalkMode::Ddp => bit_streams.clone(),
            XtalkMode::No => (0..n_inc)
                .map(|i| {
                    if i == main_i {
                        bit_streams[i].clone()
                    } else {
                        vec![0u8; cfg.max_bits]
                    }
                })
                .collect(),
            XtalkMode::Only => (0..n_inc)
                .map(|i| {
                    if i == main_i {
                        vec![0u8; cfg.max_bits]
                    } else {
                        bit_streams[i].clone()
                    }
                })
                .collect(),
            XtalkMode::Sync | XtalkMode::Async => (0..n_inc)
                .map(|i| {
                    if i == main_i
                        || matches!(
                            port_map[&cfg.incident_ports[i]].waveform,
                            Some(Waveform::Pat(_))
                        )
                    {
                        bit_streams[i].clone()
                    } else {
                        generate_ddp_aggressor_bits(cfg.max_bits, j, i)
                    }
                })
                .collect(),
        };

        // Under `Clock_Mode = 2`, inject Dual-Dirac `Tx_Dj` numerically on bit transitions
        // (capturing exact pulse-narrowing J2A ISI), and apply analytical Gaussian `Tx_Rj`
        // tail extrapolation in `EyeMap::finalize_2ui` down to `BER = 1e-20` (avoiding finite
        // 100k-bit Gaussian truncation AND avoiding double-counting RJ).
        let zero_rj = vec![0.0_f64; n_inc];
        let mut wave = synthesize_probe_waveform_fft(
            cfg.max_bits,
            n_spui,
            v_low_prb[j],
            &probe_streams,
            &ds_rise[j],
            &ds_fall[j],
            &phase_shifts_samp,
            &tx_dj_by_inc,
            &zero_rj,
            numerical_tx_jitter,
        );

        let mut eff_ignore = cfg.ignore_bits.max(tx_ignore_max);
        let mut rx_dj = 0.0_f64;
        let mut rx_rj = 0.0_f64;
        let mut rx_cdr_triggers: Vec<f64> = Vec::new();

        // Apply Rx IBIS-AMI if attached to probe port j
        if let Some((so_path, ami)) = &rx_amis[j] {
            eff_ignore = eff_ignore.max(ami.reserved.ignore_bits);
            rx_dj = ami.reserved.rx_dj_ui;
            rx_rj = ami.reserved.rx_rj_ui;

            let mut worker = AmiWorkerClient::spawn_and_load(Path::new(so_path)).map_err(|e| {
                Box::new(Diagnostic::error(
                    E_CAP_AMI,
                    format!("Rx AMI port {prb_num}: {e}"),
                    job.analysis_origin.clone(),
                ))
            })?;

            // Build column-major impulse_matrix (col 0 = main channel, cols 1.. = aggressors) in V/s
            let max_agg = ami
                .reserved
                .max_init_aggressors
                .min(n_inc.saturating_sub(1));
            let agg_indices: Vec<usize> =
                (0..n_inc).filter(|&i| i != main_i).take(max_agg).collect();
            let n_agg = agg_indices.len();
            let mut imp_mat = vec![0.0_f64; n_samp * (n_agg + 1)];
            for k in 1..n_samp {
                imp_mat[k] = (ds_rise[j][main_i][k] - ds_rise[j][main_i][k - 1]) / dt_samp;
            }
            for (c, &ai) in agg_indices.iter().enumerate() {
                let off = (c + 1) * n_samp;
                for k in 1..n_samp {
                    imp_mat[off + k] = (ds_rise[j][ai][k] - ds_rise[j][ai][k - 1]) / dt_samp;
                }
            }

            let params_in = ami.build_parameters_in(&prb_port.ami_overrides, Some(v_dc));
            let _init_res = worker
                .ami_init(&imp_mat, n_samp, n_agg, dt_samp, cfg.ui, &params_in)
                .map_err(|e| {
                    Box::new(Diagnostic::error(
                        E_CAP_AMI,
                        format!("Rx AMI_Init failed on port {prb_num}: {e}"),
                        job.analysis_origin.clone(),
                    ))
                })?;

            if worker.has_getwave && ami.reserved.getwave_exists {
                if prb_port.ami_remove_dc_offset {
                    for s in &mut wave {
                        *s -= v_dc;
                    }
                }
                // Stream in chunks of 4,000 bits to keep IPC buffers bounded
                let chunk_samp = (4000 * n_spui).min(wave.len());
                let mut pos = 0usize;
                while pos < wave.len() {
                    let end = (pos + chunk_samp).min(wave.len());
                    let gw = worker.ami_getwave(&wave[pos..end], true).map_err(|e| {
                        Box::new(Diagnostic::error(
                            E_CAP_AMI,
                            format!("Rx AMI_GetWave failed on port {prb_num}: {e}"),
                            job.analysis_origin.clone(),
                        ))
                    })?;
                    if gw.wave.len() == end - pos {
                        wave[pos..end].copy_from_slice(&gw.wave);
                    }
                    // Collect valid Rx CDR clock ticks (`clock_times >= 0`, relative to chunk start)
                    for &ct in &gw.clock_times {
                        if ct.is_finite() && ct >= 0.0 {
                            let tick_samp = (pos as f64) + ct / dt_samp;
                            if rx_cdr_triggers
                                .last()
                                .is_none_or(|&prev| tick_samp - prev >= 0.4 * (n_spui as f64))
                            {
                                rx_cdr_triggers.push(tick_samp);
                            }
                        }
                    }
                    pos = end;
                }
                if cfg.vd_adj && prb_port.ami_remove_dc_offset {
                    for s in &mut wave {
                        *s += v_dc;
                    }
                }
            }
            let _ = worker.ami_close();
        } else if let Some(ref dfe_taps) = prb_port.rx_dfe_taps {
            apply_builtin_rx_dfe(&mut wave, dfe_taps, v_dc, n_spui);
        }

        // Guard ignore_bits so at least 100 bits remain for histogramming
        if eff_ignore + 100 >= cfg.max_bits {
            eff_ignore = cfg.max_bits / 2;
        }

        // Remaining horizontal DJ (do not double-count `tx_dj_by_inc[main_i]` when already
        // injected numerically on transitions under `Clock_Mode = 2`)
        let post_dj = if numerical_tx_jitter {
            cfg.dj_ui + rx_dj
        } else {
            dj_ui + rx_dj
        };
        let post_rj = (rj_ui * rj_ui + rx_rj * rx_rj).sqrt();

        // Trigger priority per HSPICE `stateye.html`:
        //   1. Rx AMI CDR `clock_times` when present
        //   2. External `CLOCK_PORT` crossings under `CLOCK_MODE = 2` (for non-clock data ports)
        //   3. Ideal uniform UI grid
        let triggers_ref: Option<&[f64]> = if rx_cdr_triggers.len() >= 100 {
            Some(&rx_cdr_triggers)
        } else if Some(j) != clk_port_idx {
            ext_clock_triggers.as_deref()
        } else {
            None
        };

        Ok(EyeMap::from_bitstream_synced(
            prb_num,
            &wave,
            cfg.ui,
            n_spui,
            cfg.v_bins,
            eff_ignore,
            cfg.align_center,
            post_dj,
            post_rj,
            triggers_ref,
        ))
    };

    let eye_results: Vec<Result<EyeMap, Box<Diagnostic>>> = if par_enabled() && n_prb > 1 {
        (0..n_prb).into_par_iter().map(build_probe_eye).collect()
    } else {
        (0..n_prb).map(build_probe_eye).collect()
    };

    let mut eye_maps = Vec::with_capacity(n_prb);
    for r in eye_results {
        match r {
            Ok(m) => eye_maps.push(m),
            Err(d) => return Err(vec![*d]),
        }
    }

    // 7. Evaluate `.MEASURE STATEYE Heye / Veye`
    let eye_by_port: HashMap<usize, &EyeMap> = eye_maps.iter().map(|e| (e.port_num, e)).collect();
    let mut measures = Vec::new();
    for m in &job.measures {
        if let MeasureOp::StatEye {
            is_veye,
            port_num,
            tol,
        } = m.op
        {
            let val = eye_by_port.get(&port_num).map(|em| {
                let eff_tol = tol.unwrap_or(0.0).max(0.0);
                if is_veye {
                    em.measure_veye(eff_tol)
                } else {
                    em.measure_heye(eff_tol)
                }
            });
            measures.push(MeasureRecord {
                name: m.name.clone(),
                value: val,
            });
        }
    }

    // 8. Emit `.PRINT STATEYE` `printSte/data_map_<port>` files when requested
    let mut extra_outputs = Vec::new();
    let wants_print_ste = job
        .prints
        .iter()
        .any(|p| p.domain == MeasureDomain::StatEye);
    if wants_print_ste {
        for em in &eye_maps {
            extra_outputs.push(ExtraOutput {
                rel_path: format!("printSte/data_map_{}", em.port_num),
                bytes: em.format_data_map().into_bytes(),
            });
        }
    }

    // 9. Stream per-port vertical eye opening profiles vs UI phase to `WaveSink`
    let columns: Vec<ColumnInfo> = eye_maps
        .iter()
        .map(|em| ColumnInfo {
            name: format!("veye_port_{}", em.port_num),
            kind: ColumnKind::Voltage,
        })
        .collect();
    let mut header = WaveHeader::new(job.title.clone(), columns);
    header.plotname = "StatEye Analysis".to_string();
    header.job_label = job.label.clone();
    sink.begin(&header).map_err(|e| {
        vec![Diagnostic::error(
            E_IO_ERROR,
            format!("failed to open StatEye waveform sink: {e}"),
            job.analysis_origin.clone(),
        )]
    })?;
    let profiles: Vec<Vec<f64>> = eye_maps.iter().map(|em| em.veye_profile(0.0)).collect();
    let mut row = vec![0.0_f64; eye_maps.len()];
    for ti in 0..n_spui {
        let t = (ti as f64) * dt_samp;
        for (pi, prof) in profiles.iter().enumerate() {
            row[pi] = prof[ti];
        }
        sink.push(t, &row).map_err(|e| {
            let _ = sink.finish(RunStatus::Failed);
            vec![Diagnostic::error(
                E_IO_ERROR,
                format!("failed to write StatEye summary row: {e}"),
                job.analysis_origin.clone(),
            )]
        })?;
    }
    sink.finish(RunStatus::Ok).map_err(|e| {
        vec![Diagnostic::error(
            E_IO_ERROR,
            format!("failed to close StatEye waveform sink: {e}"),
            job.analysis_origin.clone(),
        )]
    })?;

    Ok(RunStats {
        backend_name: "rust",
        accepted_steps: n_spui,
        rejected_steps: 0,
        nr_iterations: step_jobs.len(),
        elapsed_secs: t0.elapsed().as_secs_f64(),
        warnings: Vec::new(),
        extra_outputs,
        measures,
    })
}
