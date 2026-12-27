// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use crate::circuit::CurrentIndex;
use std::collections::HashMap;
use std::f64::consts::PI;
use std::time::Instant;

use rayon::prelude::*;
use sisim_ir::{
    AcAnalysis, AcPart, DeviceKind, ExtraOutput, FosterTerm, NodeId, ProbeExpr, ProbeSpec,
    RunStats, SimJob,
};
use sisim_linalg::{Complex64, KluSolver, Scalar, SparseLu, TripletBuilder};
use sisim_source::Diagnostic;
use sisim_source::code::{E_IO_ERROR, E_SINGULAR_MATRIX};
use sisim_touchstone::{
    C64, DataFormat, FreqUnit, Network, ParamKind, TouchstoneVersion, write_v1,
};
use sisim_wave::{ColumnInfo, ColumnKind, RunStatus, WaveHeader, WaveSink};

use crate::circuit::EngineCircuit;
use crate::linalg::LinearSolver;
use crate::op::solve_op;
use crate::parallel::par_enabled;

fn eval_ac_part(z: Complex64, part: AcPart) -> f64 {
    match part {
        AcPart::Mag => z.abs(),
        AcPart::Db => 20.0 * z.abs().max(1e-300).log10(),
        AcPart::PhaseDeg => z.im.atan2(z.re).to_degrees(),
        AcPart::Real => z.re,
        AcPart::Imag => z.im,
    }
}

fn phasor_from_mag_deg(mag: f64, deg: f64) -> Complex64 {
    let rad = deg.to_radians();
    Complex64::new(mag * rad.cos(), mag * rad.sin())
}

fn interp_network_s(net: &Network, freq_hz: f64) -> Vec<Complex64> {
    let p = net.num_ports;
    let n_f = net.freqs_hz.len();
    if n_f == 0 {
        return vec![Complex64::ZERO; p * p];
    }
    let to_c = |c: C64| Complex64::new(c.re, c.im);
    if freq_hz <= net.freqs_hz[0] {
        return net.matrices[0].iter().copied().map(to_c).collect();
    }
    if freq_hz >= net.freqs_hz[n_f - 1] {
        return net.matrices[n_f - 1].iter().copied().map(to_c).collect();
    }
    let idx = net.freqs_hz.partition_point(|&f| f < freq_hz);
    let f0 = net.freqs_hz[idx - 1];
    let f1 = net.freqs_hz[idx];
    let a = if (f1 - f0).abs() > 1e-30 {
        (freq_hz - f0) / (f1 - f0)
    } else {
        0.0
    };
    let m0 = &net.matrices[idx - 1];
    let m1 = &net.matrices[idx];
    m0.iter()
        .zip(m1.iter())
        .map(|(&c0, &c1)| Complex64::new(c0.re + a * (c1.re - c0.re), c0.im + a * (c1.im - c0.im)))
        .collect()
}

struct AcPortEntry {
    port_num: usize,
    n_pos: NodeId,
    n_neg: NodeId,
    z0: f64,
    ac_phasor: Complex64,
    br: usize,
}

type AcFosterEntry = (NodeId, NodeId, NodeId, NodeId, f64, f64, Vec<FosterTerm>);
type AcTlineEntry = (NodeId, NodeId, NodeId, NodeId, f64, f64, usize, usize);
type AcSparamEntry = (
    Vec<(NodeId, NodeId)>,
    std::sync::Arc<Network>,
    Vec<f64>,
    Vec<usize>,
);
type AcWLineEntry = (Vec<(NodeId, NodeId)>, sisim_ir::RlgcLineDev, Vec<usize>);
type FreqSolveRes = Result<(Vec<f64>, Option<Vec<C64>>), Box<Diagnostic>>;

struct AcCircuit {
    behavior: Vec<(crate::behavior::Source, Vec<f64>)>,
    basic: Vec<crate::basic::Linearization>,
    charge: Vec<crate::basic::Linearization>,
    num_vars: usize,
    branch_by_name: HashMap<String, usize>,
    current_index: HashMap<String, CurrentIndex>,
    resistors: Vec<(NodeId, NodeId, f64)>,
    capacitors: Vec<(NodeId, NodeId, f64)>,
    inductors: Vec<(NodeId, NodeId, f64, usize)>,
    mutuals: Vec<(usize, usize, f64)>,
    vsources: Vec<(NodeId, NodeId, f64, Complex64, usize)>,
    isources: Vec<(NodeId, NodeId, Complex64)>,
    vcvss: Vec<(NodeId, NodeId, NodeId, NodeId, f64, usize)>,
    vccss: Vec<(NodeId, NodeId, NodeId, NodeId, f64)>,
    cccss: Vec<(NodeId, NodeId, usize, f64)>,
    ccvss: Vec<(NodeId, NodeId, usize, f64, usize)>,
    fosters: Vec<AcFosterEntry>,
    ideal_tlines: Vec<AcTlineEntry>,
    sparams: Vec<AcSparamEntry>,
    wlines: Vec<AcWLineEntry>,
    ports: Vec<AcPortEntry>,
    gshunt: f64,
}

impl AcCircuit {
    fn build(job: &SimJob, dc_circuit: &EngineCircuit, op_sol: &[f64]) -> Self {
        let mut num_nodes = job.circuit.nodes.num_nodes();
        let mut alloc_node = || -> NodeId {
            let id = NodeId(num_nodes as u32);
            num_nodes += 1;
            id
        };

        // Pre-allocate internal nodes for IBIS package parasitics (W-lines use exact S_W(jw) port stamping)
        let mut ibis_pkg: Vec<(usize, NodeId, Option<NodeId>, f64, f64, f64)> = Vec::new();
        for (idx, dev) in job.circuit.devices.iter().enumerate() {
            if let DeviceKind::IbisBuffer(ib) = &dev.kind
                && let Some((r_pkg, l_pkg, c_pkg)) = ib.package_rlc
            {
                let die = alloc_node();
                let mid = if r_pkg > 0.0 && l_pkg > 0.0 {
                    Some(alloc_node())
                } else {
                    None
                };
                ibis_pkg.push((idx, die, mid, r_pkg, l_pkg, c_pkg));
            }
        }

        let mut next_var = num_nodes - 1;
        let mut alloc_br = || -> usize {
            let v = next_var;
            next_var += 1;
            v
        };

        let mut resistors = Vec::new();
        let mut capacitors = Vec::new();
        let mut inductors = Vec::new();
        let mut ind_by_name: HashMap<String, usize> = HashMap::new();
        let mut pending_mutuals = Vec::new();
        let mut vsources = Vec::new();
        let mut isources = Vec::new();
        let mut vcvss = Vec::new();
        let mut vccss = Vec::new();
        let mut pending_cccs = Vec::new();
        let mut pending_ccvs = Vec::new();
        let mut fosters = Vec::new();
        let mut ideal_tlines = Vec::new();
        let mut sparams = Vec::new();
        let mut wlines = Vec::new();
        let mut ports = Vec::new();
        let mut basic = Vec::new();
        let mut charge = Vec::new();
        let mut behavior = Vec::new();
        let mut current_index = HashMap::new();
        let mut branch_by_name: HashMap<String, usize> = HashMap::new();

        let ibis_pkg_map: HashMap<usize, (NodeId, Option<NodeId>, f64, f64, f64)> = ibis_pkg
            .into_iter()
            .map(|(i, d, m, r, l, c)| (i, (d, m, r, l, c)))
            .collect();

        // Linearize IBIS pads from DCOP Jacobian (finite difference of pad static I-V + C_comp)
        let mut ibis_idx = 0usize;

        for (dev_idx, dev) in job.circuit.devices.iter().enumerate() {
            match &dev.kind {
                DeviceKind::Behavioral {
                    pos,
                    neg,
                    voltage,
                    formula,
                } => {
                    let branch = alloc_br();
                    branch_by_name.insert(dev.name.clone(), branch);
                    let (slopes, _) = dc_circuit.behavior[behavior.len()].linearize(
                        op_sol,
                        0.,
                        &dc_circuit.branch_by_name,
                    );
                    behavior.push((
                        crate::behavior::Source {
                            pos: *pos,
                            neg: *neg,
                            voltage: *voltage,
                            branch,
                            formula: formula.clone(),
                        },
                        slopes,
                    ));
                }
                DeviceKind::Nonlinear(_) => {
                    current_index.insert(
                        dev.name.to_ascii_lowercase(),
                        CurrentIndex::Nonlinear(basic.len()),
                    );
                    charge.push(dc_circuit.basic[basic.len()].charge(op_sol));
                    basic.push(dc_circuit.basic[basic.len()].linearize(op_sol));
                }
                DeviceKind::Resistor { n1, n2, resistance } => {
                    let r = if resistance.abs() < 1e-12 {
                        1e-12_f64.copysign(*resistance)
                    } else {
                        *resistance
                    };
                    current_index.insert(
                        dev.name.to_ascii_lowercase(),
                        CurrentIndex::Resistor(resistors.len()),
                    );
                    resistors.push((*n1, *n2, 1.0 / r));
                }
                DeviceKind::Capacitor {
                    n1,
                    n2,
                    capacitance,
                    ..
                } => {
                    current_index.insert(
                        dev.name.to_ascii_lowercase(),
                        CurrentIndex::Capacitor(capacitors.len()),
                    );
                    capacitors.push((*n1, *n2, *capacitance));
                }
                DeviceKind::Inductor {
                    n1, n2, inductance, ..
                } => {
                    let br = alloc_br();
                    let idx = inductors.len();
                    let lname = dev.name.to_ascii_lowercase();
                    ind_by_name.insert(lname.clone(), idx);
                    branch_by_name.insert(lname, br);
                    inductors.push((*n1, *n2, *inductance, br));
                }
                DeviceKind::Mutual {
                    l1_name,
                    l2_name,
                    k,
                } => {
                    pending_mutuals.push((
                        l1_name.to_ascii_lowercase(),
                        l2_name.to_ascii_lowercase(),
                        *k,
                    ));
                }
                DeviceKind::VSource {
                    n_pos,
                    n_neg,
                    ac,
                    rout,
                    ..
                } => {
                    let br = alloc_br();
                    branch_by_name.insert(dev.name.to_ascii_lowercase(), br);
                    let ph = ac
                        .map(|(m, deg)| phasor_from_mag_deg(m, deg))
                        .unwrap_or(Complex64::ZERO);
                    vsources.push((*n_pos, *n_neg, *rout, ph, br));
                }
                DeviceKind::ISource {
                    n_pos, n_neg, ac, ..
                } => {
                    let ph = ac
                        .map(|(m, deg)| phasor_from_mag_deg(m, deg))
                        .unwrap_or(Complex64::ZERO);
                    current_index.insert(
                        dev.name.to_ascii_lowercase(),
                        CurrentIndex::Source(isources.len()),
                    );
                    isources.push((*n_pos, *n_neg, ph));
                }
                DeviceKind::Vcvs {
                    n_pos,
                    n_neg,
                    nc_pos,
                    nc_neg,
                    gain,
                } => {
                    let br = alloc_br();
                    branch_by_name.insert(dev.name.to_ascii_lowercase(), br);
                    vcvss.push((*n_pos, *n_neg, *nc_pos, *nc_neg, *gain, br));
                }
                DeviceKind::Vccs {
                    n_pos,
                    n_neg,
                    nc_pos,
                    nc_neg,
                    gm,
                } => {
                    current_index.insert(
                        dev.name.to_ascii_lowercase(),
                        CurrentIndex::Vccs(vccss.len()),
                    );
                    vccss.push((*n_pos, *n_neg, *nc_pos, *nc_neg, *gm));
                }
                DeviceKind::Cccs {
                    n_pos,
                    n_neg,
                    vsource_name,
                    gain,
                } => {
                    pending_cccs.push((
                        dev.name.to_ascii_lowercase(),
                        *n_pos,
                        *n_neg,
                        vsource_name.to_ascii_lowercase(),
                        *gain,
                    ));
                }
                DeviceKind::Ccvs {
                    n_pos,
                    n_neg,
                    vsource_name,
                    rm,
                } => {
                    let br = alloc_br();
                    branch_by_name.insert(dev.name.to_ascii_lowercase(), br);
                    pending_ccvs.push((*n_pos, *n_neg, vsource_name.to_ascii_lowercase(), *rm, br));
                }
                DeviceKind::FosterVccs {
                    n_pos,
                    n_neg,
                    nc_pos,
                    nc_neg,
                    k0,
                    k1,
                    terms,
                } => {
                    fosters.push((*n_pos, *n_neg, *nc_pos, *nc_neg, *k0, *k1, terms.clone()));
                }
                DeviceKind::IdealTLine {
                    n1_pos,
                    n1_neg,
                    n2_pos,
                    n2_neg,
                    z0,
                    td,
                } => {
                    let br1 = alloc_br();
                    let br2 = alloc_br();
                    ideal_tlines.push((*n1_pos, *n1_neg, *n2_pos, *n2_neg, *z0, *td, br1, br2));
                }
                DeviceKind::SParam(sp) => {
                    let p = sp.ports.len();
                    let brs: Vec<usize> = (0..p).map(|_| alloc_br()).collect();
                    let z_ref: Vec<f64> = if let Some(z0) = sp.z0_override {
                        vec![z0; p]
                    } else if sp.network.z_ref.len() == p {
                        sp.network.z_ref.clone()
                    } else {
                        vec![sp.network.z_ref.first().copied().unwrap_or(50.0); p]
                    };
                    sparams.push((sp.ports.clone(), sp.network.clone(), z_ref, brs));
                }
                DeviceKind::Port(p) => {
                    let br = alloc_br();
                    branch_by_name.insert(dev.name.to_ascii_lowercase(), br);
                    let ph =
                        p.ac.map(|(m, deg)| phasor_from_mag_deg(m, deg))
                            .unwrap_or(Complex64::ZERO);
                    ports.push(AcPortEntry {
                        port_num: p.port_num,
                        n_pos: p.n_pos,
                        n_neg: p.n_neg,
                        z0: p.z0.max(1e-12),
                        ac_phasor: ph,
                        br,
                    });
                }
                DeviceKind::IbisBuffer(ib) => {
                    let pad = if let Some(&(die, mid, r_pkg, l_pkg, c_pkg)) =
                        ibis_pkg_map.get(&dev_idx)
                    {
                        let ext = ib.terminals.nd_pad;
                        if c_pkg > 0.0 {
                            capacitors.push((ext, NodeId::GROUND, c_pkg));
                        }
                        match mid {
                            Some(m) => {
                                resistors.push((ext, m, 1.0 / r_pkg));
                                let br = alloc_br();
                                inductors.push((m, die, l_pkg, br));
                            }
                            None => {
                                if r_pkg > 0.0 {
                                    resistors.push((ext, die, 1.0 / r_pkg));
                                } else if l_pkg > 0.0 {
                                    let br = alloc_br();
                                    inductors.push((ext, die, l_pkg, br));
                                } else {
                                    resistors.push((ext, die, 1e6));
                                }
                            }
                        }
                        die
                    } else {
                        ib.terminals.nd_pad
                    };
                    let (c_pu, c_pd, c_pc, c_gc) = ib.model.split_c_comp(ib.corner);
                    let nd_pu = ib.terminals.nd_pu.unwrap_or(NodeId::GROUND);
                    let nd_pd = ib.terminals.nd_pd.unwrap_or(NodeId::GROUND);
                    let nd_pc = ib.terminals.nd_pc.unwrap_or(nd_pu);
                    let nd_gc = ib.terminals.nd_gc.unwrap_or(nd_pd);
                    for (c_val, ref_n) in
                        [(c_pu, nd_pu), (c_pd, nd_pd), (c_pc, nd_pc), (c_gc, nd_gc)]
                    {
                        if c_val > 0.0 {
                            capacitors.push((pad, ref_n, c_val));
                        }
                    }
                    // Stamp small-signal conductance at DCOP from compiled IBIS runtime
                    if let Some(rt) = dc_circuit.ibis.get(ibis_idx) {
                        let g_dc = rt.small_signal_pad_conductance(op_sol);
                        if g_dc > 0.0 {
                            resistors.push((pad, nd_pd, g_dc));
                        }
                        for sup in [rt.sup_pu, rt.sup_pd, rt.sup_pc, rt.sup_gc]
                            .into_iter()
                            .flatten()
                        {
                            resistors.push((sup.0, NodeId::GROUND, 1e12));
                        }
                    }
                    ibis_idx += 1;
                }
                DeviceKind::RlgcLine(w) => {
                    let mut w_ports = Vec::with_capacity(2 * w.n_lines);
                    for &n_l in &w.left_nodes {
                        w_ports.push((n_l, w.left_ref));
                    }
                    for &n_r in &w.right_nodes {
                        w_ports.push((n_r, w.right_ref));
                    }
                    let brs: Vec<usize> = (0..w_ports.len()).map(|_| alloc_br()).collect();
                    wlines.push((w_ports, w.clone(), brs));
                }
            }
        }

        let mut mutuals = Vec::new();
        for (l1, l2, k) in pending_mutuals {
            if let (Some(&i1), Some(&i2)) = (ind_by_name.get(&l1), ind_by_name.get(&l2)) {
                let m = k * (inductors[i1].2 * inductors[i2].2).abs().sqrt();
                mutuals.push((i1, i2, m));
            }
        }
        let mut cccss = Vec::new();
        for (name, np, nn, vname, g) in pending_cccs {
            if let Some(&br) = branch_by_name.get(&vname) {
                current_index.insert(name, CurrentIndex::Cccs(cccss.len()));
                cccss.push((np, nn, br, g));
            }
        }
        let mut ccvss = Vec::new();
        for (np, nn, vname, rm, br) in pending_ccvs {
            if let Some(&cbr) = branch_by_name.get(&vname) {
                ccvss.push((np, nn, cbr, rm, br));
            }
        }

        ports.sort_by_key(|p| p.port_num);

        Self {
            num_vars: next_var,
            branch_by_name,
            current_index,
            basic,
            charge,
            behavior,
            resistors,
            capacitors,
            inductors,
            mutuals,
            vsources,
            isources,
            vcvss,
            vccss,
            cccss,
            ccvss,
            fosters,
            ideal_tlines,
            sparams,
            wlines,
            ports,
            gshunt: job.options.gshunt.max(job.options.gmin),
        }
    }

    fn assemble(
        &self,
        freq_hz: f64,
        lin_mode: bool,
    ) -> (sisim_linalg::CscMatrix<Complex64>, Vec<Complex64>) {
        let n = self.num_vars;
        let omega = 2.0 * PI * freq_hz;
        let jw = Complex64::new(0.0, omega);
        let mut tb: TripletBuilder<Complex64> = TripletBuilder::new(n);
        let mut rhs = vec![Complex64::ZERO; n];

        for (source, slopes) in &self.behavior {
            source.stamp(source.branch, slopes, &self.branch_by_name, &mut tb);
        }
        for device in &self.basic {
            device.matrix(&mut tb);
        }
        for lin in &self.charge {
            for (i, a) in lin.pins.iter().enumerate() {
                for (j, b) in lin.pins.iter().enumerate() {
                    if !a.is_ground() && !b.is_ground() {
                        tb.add(a.index() - 1, b.index() - 1, jw.scale_f64(lin.jac[i][j]));
                    }
                }
            }
        }
        if self.gshunt > 0.0 {
            let g = Complex64::from_f64(self.gshunt);
            for i in 0..n {
                tb.add(i, i, g);
            }
        }

        let stamp_y = |tb: &mut TripletBuilder<Complex64>, a: NodeId, b: NodeId, y: Complex64| {
            if !a.is_ground() {
                let ia = a.index() - 1;
                tb.add(ia, ia, y);
                if !b.is_ground() {
                    tb.add(ia, b.index() - 1, -y);
                }
            }
            if !b.is_ground() {
                let ib = b.index() - 1;
                tb.add(ib, ib, y);
                if !a.is_ground() {
                    tb.add(ib, a.index() - 1, -y);
                }
            }
        };

        for &(n1, n2, g) in &self.resistors {
            stamp_y(&mut tb, n1, n2, Complex64::from_f64(g));
        }
        for &(n1, n2, c) in &self.capacitors {
            stamp_y(&mut tb, n1, n2, Complex64::new(0.0, omega * c));
        }
        for &(n1, n2, l, br) in &self.inductors {
            if !n1.is_ground() {
                let i1 = n1.index() - 1;
                tb.add(i1, br, Complex64::ONE);
                tb.add(br, i1, Complex64::ONE);
            }
            if !n2.is_ground() {
                let i2 = n2.index() - 1;
                tb.add(i2, br, -Complex64::ONE);
                tb.add(br, i2, -Complex64::ONE);
            }
            tb.add(br, br, -Complex64::new(0.0, omega * l));
        }
        for &(i1, i2, m) in &self.mutuals {
            let br1 = self.inductors[i1].3;
            let br2 = self.inductors[i2].3;
            let z = -Complex64::new(0.0, omega * m);
            tb.add(br1, br2, z);
            tb.add(br2, br1, z);
        }

        for &(np, nn, rout, ph, br) in &self.vsources {
            if !np.is_ground() {
                let ip = np.index() - 1;
                tb.add(ip, br, Complex64::ONE);
                tb.add(br, ip, Complex64::ONE);
            }
            if !nn.is_ground() {
                let ineg = nn.index() - 1;
                tb.add(ineg, br, -Complex64::ONE);
                tb.add(br, ineg, -Complex64::ONE);
            }
            if rout > 0.0 {
                tb.add(br, br, -Complex64::from_f64(rout));
            }
            if !lin_mode {
                rhs[br] += ph;
            }
        }

        if !lin_mode {
            for &(np, nn, ph) in &self.isources {
                if !np.is_ground() {
                    rhs[np.index() - 1] -= ph;
                }
                if !nn.is_ground() {
                    rhs[nn.index() - 1] += ph;
                }
            }
        }

        for &(np, nn, ncp, ncn, g, br) in &self.vcvss {
            if !np.is_ground() {
                let ip = np.index() - 1;
                tb.add(ip, br, Complex64::ONE);
                tb.add(br, ip, Complex64::ONE);
            }
            if !nn.is_ground() {
                let ineg = nn.index() - 1;
                tb.add(ineg, br, -Complex64::ONE);
                tb.add(br, ineg, -Complex64::ONE);
            }
            if !ncp.is_ground() {
                tb.add(br, ncp.index() - 1, Complex64::from_f64(-g));
            }
            if !ncn.is_ground() {
                tb.add(br, ncn.index() - 1, Complex64::from_f64(g));
            }
        }

        for &(np, nn, ncp, ncn, gm) in &self.vccss {
            let g = Complex64::from_f64(gm);
            if !np.is_ground() {
                let ip = np.index() - 1;
                if !ncp.is_ground() {
                    tb.add(ip, ncp.index() - 1, g);
                }
                if !ncn.is_ground() {
                    tb.add(ip, ncn.index() - 1, -g);
                }
            }
            if !nn.is_ground() {
                let ineg = nn.index() - 1;
                if !ncp.is_ground() {
                    tb.add(ineg, ncp.index() - 1, -g);
                }
                if !ncn.is_ground() {
                    tb.add(ineg, ncn.index() - 1, g);
                }
            }
        }

        for &(np, nn, cbr, gain) in &self.cccss {
            let g = Complex64::from_f64(gain);
            if !np.is_ground() {
                tb.add(np.index() - 1, cbr, g);
            }
            if !nn.is_ground() {
                tb.add(nn.index() - 1, cbr, -g);
            }
        }

        for &(np, nn, cbr, rm, br) in &self.ccvss {
            if !np.is_ground() {
                let ip = np.index() - 1;
                tb.add(ip, br, Complex64::ONE);
                tb.add(br, ip, Complex64::ONE);
            }
            if !nn.is_ground() {
                let ineg = nn.index() - 1;
                tb.add(ineg, br, -Complex64::ONE);
                tb.add(br, ineg, -Complex64::ONE);
            }
            tb.add(br, cbr, Complex64::from_f64(-rm));
        }

        for (np, nn, ncp, ncn, k0, k1, terms) in &self.fosters {
            let mut y = Complex64::new(*k0, omega * (*k1));
            for t in terms {
                let r = Complex64::new(t.res_re, t.res_im);
                let p = Complex64::new(t.pole_re, t.pole_im);
                if t.pole_im.abs() > 1e-12 {
                    let rc = r.conj();
                    let pc = p.conj();
                    y += r / (jw - p) + rc / (jw - pc);
                } else {
                    y += r / (jw - p);
                }
            }
            if !np.is_ground() {
                let ip = np.index() - 1;
                if !ncp.is_ground() {
                    tb.add(ip, ncp.index() - 1, y);
                }
                if !ncn.is_ground() {
                    tb.add(ip, ncn.index() - 1, -y);
                }
            }
            if !nn.is_ground() {
                let ineg = nn.index() - 1;
                if !ncp.is_ground() {
                    tb.add(ineg, ncp.index() - 1, -y);
                }
                if !ncn.is_ground() {
                    tb.add(ineg, ncn.index() - 1, y);
                }
            }
        }

        // Ideal lossless T-line: exact Branin frequency-domain wave relation
        //   (V1 - Z0*I1) - exp(-jw*td) * (V2 + Z0*I2) = 0
        //   (V2 - Z0*I2) - exp(-jw*td) * (V1 + Z0*I1) = 0
        for &(n1p, n1n, n2p, n2n, z0, td, br1, br2) in &self.ideal_tlines {
            let e = Complex64::new((-omega * td).cos(), (-omega * td).sin());
            let z = Complex64::from_f64(z0);
            if !n1p.is_ground() {
                tb.add(n1p.index() - 1, br1, Complex64::ONE);
            }
            if !n1n.is_ground() {
                tb.add(n1n.index() - 1, br1, -Complex64::ONE);
            }
            if !n2p.is_ground() {
                tb.add(n2p.index() - 1, br2, Complex64::ONE);
            }
            if !n2n.is_ground() {
                tb.add(n2n.index() - 1, br2, -Complex64::ONE);
            }

            // Row br1: V1 - Z0*I1 - e*V2 - e*Z0*I2 = 0
            if !n1p.is_ground() {
                tb.add(br1, n1p.index() - 1, Complex64::ONE);
            }
            if !n1n.is_ground() {
                tb.add(br1, n1n.index() - 1, -Complex64::ONE);
            }
            tb.add(br1, br1, -z);
            if !n2p.is_ground() {
                tb.add(br1, n2p.index() - 1, -e);
            }
            if !n2n.is_ground() {
                tb.add(br1, n2n.index() - 1, e);
            }
            tb.add(br1, br2, -(e * z));

            // Row br2: V2 - Z0*I2 - e*V1 - e*Z0*I1 = 0
            if !n2p.is_ground() {
                tb.add(br2, n2p.index() - 1, Complex64::ONE);
            }
            if !n2n.is_ground() {
                tb.add(br2, n2n.index() - 1, -Complex64::ONE);
            }
            tb.add(br2, br2, -z);
            if !n1p.is_ground() {
                tb.add(br2, n1p.index() - 1, -e);
            }
            if !n1n.is_ground() {
                tb.add(br2, n1n.index() - 1, e);
            }
            tb.add(br2, br1, -(e * z));
        }

        // Exact Touchstone S-parameter frequency-domain stamp: b - S(f)*a = 0
        for (sp_ports, net, z_ref, brs) in &self.sparams {
            let p = sp_ports.len();
            let s_mat = interp_network_s(net, freq_hz);
            let inv_2sz: Vec<f64> = z_ref.iter().map(|&z| 0.5 / z.sqrt()).collect();
            let half_sz: Vec<f64> = z_ref.iter().map(|&z| 0.5 * z.sqrt()).collect();

            for k in 0..p {
                let (np, nn) = sp_ports[k];
                let br_k = brs[k];
                if !np.is_ground() {
                    tb.add(np.index() - 1, br_k, Complex64::ONE);
                }
                if !nn.is_ground() {
                    tb.add(nn.index() - 1, br_k, -Complex64::ONE);
                }
                let cv_k = Complex64::from_f64(inv_2sz[k]);
                let ci_k = Complex64::from_f64(half_sz[k]);
                if !np.is_ground() {
                    tb.add(br_k, np.index() - 1, cv_k);
                }
                if !nn.is_ground() {
                    tb.add(br_k, nn.index() - 1, -cv_k);
                }
                tb.add(br_k, br_k, -ci_k);

                for j in 0..p {
                    let skj = s_mat[k * p + j];
                    if skj.abs() == 0.0 {
                        continue;
                    }
                    let (jp, jn) = sp_ports[j];
                    let br_j = brs[j];
                    let cv_j = -skj.scale_f64(inv_2sz[j]);
                    let ci_j = -skj.scale_f64(half_sz[j]);
                    if !jp.is_ground() {
                        tb.add(br_k, jp.index() - 1, cv_j);
                    }
                    if !jn.is_ground() {
                        tb.add(br_k, jn.index() - 1, -cv_j);
                    }
                    tb.add(br_k, br_j, ci_j);
                }
            }
        }

        // Exact dispersive multiconductor W-line frequency-domain stamp: b - S_W(jw)*a = 0
        for (w_ports, w_dev, brs) in &self.wlines {
            let p = w_ports.len();
            let z0 = 50.0_f64;
            let s_mat = crate::tline_w::eval_wline_sparam(w_dev, freq_hz, z0);
            let inv_2sz = 0.5 / z0.sqrt();
            let half_sz = 0.5 * z0.sqrt();
            let cv_k = Complex64::from_f64(inv_2sz);
            let ci_k = Complex64::from_f64(half_sz);

            for k in 0..p {
                let (np, nn) = w_ports[k];
                let br_k = brs[k];
                if !np.is_ground() {
                    tb.add(np.index() - 1, br_k, Complex64::ONE);
                    tb.add(br_k, np.index() - 1, cv_k);
                }
                if !nn.is_ground() {
                    tb.add(nn.index() - 1, br_k, -Complex64::ONE);
                    tb.add(br_k, nn.index() - 1, -cv_k);
                }
                tb.add(br_k, br_k, -ci_k);

                for j in 0..p {
                    let skj = s_mat[k * p + j];
                    if skj.abs() == 0.0 {
                        continue;
                    }
                    let (jp, jn) = w_ports[j];
                    let br_j = brs[j];
                    let cv_j = -skj.scale_f64(inv_2sz);
                    let ci_j = -skj.scale_f64(half_sz);
                    if !jp.is_ground() {
                        tb.add(br_k, jp.index() - 1, cv_j);
                    }
                    if !jn.is_ground() {
                        tb.add(br_k, jn.index() - 1, -cv_j);
                    }
                    tb.add(br_k, br_j, ci_j);
                }
            }
        }

        // Port elements: KCL current `I_p` enters `n_pos`, leaves `n_neg`.
        // Branch equation: (V_pos - V_neg) + Z0 * I_p = V_exc
        for port in &self.ports {
            let br = port.br;
            if !port.n_pos.is_ground() {
                let ip = port.n_pos.index() - 1;
                tb.add(ip, br, Complex64::ONE);
                tb.add(br, ip, Complex64::ONE);
            }
            if !port.n_neg.is_ground() {
                let ineg = port.n_neg.index() - 1;
                tb.add(ineg, br, -Complex64::ONE);
                tb.add(br, ineg, -Complex64::ONE);
            }
            tb.add(br, br, -Complex64::from_f64(port.z0));
            if !lin_mode {
                rhs[br] += port.ac_phasor;
            }
        }

        (tb.build_csc(), rhs)
    }

    fn eval_probes(&self, f_hz: f64, probes: &[ProbeSpec], sol: &[Complex64], out: &mut [f64]) {
        let nv = |nid: NodeId| -> Complex64 {
            if nid.is_ground() {
                Complex64::ZERO
            } else {
                sol[nid.index() - 1]
            }
        };
        let terminal = |lin: &crate::basic::Linearization, row: usize| {
            lin.pins
                .iter()
                .zip(lin.jac[row])
                .fold(Complex64::ZERO, |sum, (&node, g)| {
                    sum + nv(node).scale_f64(g)
                })
        };
        let total = |i: usize, k: usize| {
            terminal(&self.basic[i], k)
                + Complex64::new(0., 2. * PI * f_hz) * terminal(&self.charge[i], k)
        };
        let current = |name: &str| match self.current_index.get(name) {
            Some(&CurrentIndex::Nonlinear(i)) => total(i, 0),
            Some(&CurrentIndex::Resistor(i)) => {
                let (a, b, g) = self.resistors[i];
                (nv(a) - nv(b)).scale_f64(g)
            }
            Some(&CurrentIndex::Capacitor(i)) => {
                let (a, b, c) = self.capacitors[i];
                (nv(a) - nv(b)) * Complex64::new(0.0, 2.0 * PI * f_hz * c)
            }
            Some(&CurrentIndex::Vccs(i)) => {
                let (_, _, a, b, gm) = self.vccss[i];
                (nv(a) - nv(b)).scale_f64(gm)
            }
            Some(&CurrentIndex::Cccs(i)) => {
                let (_, _, br, gain) = self.cccss[i];
                sol[br].scale_f64(gain)
            }
            Some(&CurrentIndex::Source(i)) => self.isources[i].2,
            None => self
                .branch_by_name
                .get(name)
                .map(|&br| sol[br])
                .unwrap_or(Complex64::ZERO),
        };
        for (idx, p) in probes.iter().enumerate() {
            out[idx] = match &p.expr {
                ProbeExpr::NodeVoltage(nid) => nv(*nid).abs(),
                ProbeExpr::DiffVoltage(np, nn) => (nv(*np) - nv(*nn)).abs(),
                ProbeExpr::LinearVoltage { terms, offset } => {
                    let mut sum = Complex64::from_f64(*offset);
                    for &(c, nid) in terms {
                        sum += nv(nid).scale_f64(c);
                    }
                    sum.abs()
                }
                ProbeExpr::Formula(f) => {
                    f.evaluate(&f.sample(f_hz, |a, b| (nv(a) - nv(b)).abs(), |s| current(s).abs()))
                }
                ProbeExpr::BranchCurrent(name) => current(name).abs(),
                ProbeExpr::Power { device, pos, neg } => {
                    // Average power for peak-amplitude phasors.
                    if let Some(&CurrentIndex::Nonlinear(i)) = self.current_index.get(device) {
                        let lin = &self.basic[i];
                        0.5 * lin
                            .pins
                            .iter()
                            .enumerate()
                            .map(|(k, &n)| (nv(n) * total(i, k).conj()).re)
                            .sum::<f64>()
                    } else {
                        0.5 * ((nv(*pos) - nv(*neg)) * current(device).conj()).re
                    }
                }
                ProbeExpr::AcVoltage { pos, neg, part } => {
                    let v = match neg {
                        Some(nn) => nv(*pos) - nv(*nn),
                        None => nv(*pos),
                    };
                    eval_ac_part(v, *part)
                }
                ProbeExpr::AcCurrent { device, part } => eval_ac_part(current(device), *part),
            };
        }
    }
}

/// Convert single-ended `2M`-port S-matrix into generalized mixed-mode S-matrix (`SDD/SDC/SCD/SCC`)
/// pairing adjacent ports `(0,1), (2,3), ...`.
pub fn single_ended_to_mixed_mode(s: &[C64], n_ports: usize) -> Vec<C64> {
    if n_ports < 2 || !n_ports.is_multiple_of(2) {
        return s.to_vec();
    }
    let m = n_ports / 2;
    let inv_s2 = std::f64::consts::FRAC_1_SQRT_2;
    // Transformation matrix M: rows 0..m are differential (p_2k - p_{2k+1})/sqrt(2),
    // rows m..2m are common-mode (p_2k + p_{2k+1})/sqrt(2). M is orthogonal (M^-1 = M^T).
    let mut tm = vec![0.0_f64; n_ports * n_ports];
    for k in 0..m {
        tm[k * n_ports + 2 * k] = inv_s2;
        tm[k * n_ports + 2 * k + 1] = -inv_s2;
        tm[(m + k) * n_ports + 2 * k] = inv_s2;
        tm[(m + k) * n_ports + 2 * k + 1] = inv_s2;
    }
    // S_mm = M * S * M^T
    let mut tmp = vec![C64::ZERO; n_ports * n_ports];
    for r in 0..n_ports {
        for c in 0..n_ports {
            let mut sum = C64::ZERO;
            for k in 0..n_ports {
                let mk = tm[r * n_ports + k];
                if mk != 0.0 {
                    let skc = s[k * n_ports + c];
                    sum = sum + C64::new(mk * skc.re, mk * skc.im);
                }
            }
            tmp[r * n_ports + c] = sum;
        }
    }
    let mut out = vec![C64::ZERO; n_ports * n_ports];
    for r in 0..n_ports {
        for c in 0..n_ports {
            let mut sum = C64::ZERO;
            for k in 0..n_ports {
                let mck = tm[c * n_ports + k];
                if mck != 0.0 {
                    let trk = tmp[r * n_ports + k];
                    sum = sum + C64::new(trk.re * mck, trk.im * mck);
                }
            }
            out[r * n_ports + c] = sum;
        }
    }
    out
}

pub fn run_ac(
    job: &SimJob,
    ac: &AcAnalysis,
    dc_circuit: &mut EngineCircuit,
    dc_solver: &mut LinearSolver,
    sink: &mut dyn WaveSink,
) -> Result<RunStats, Vec<Diagnostic>> {
    let t0 = Instant::now();
    let op = solve_op(
        dc_circuit,
        dc_solver,
        &job.options,
        true,
        &job.analysis_origin,
    )?;

    let ac_ckt = AcCircuit::build(job, dc_circuit, &op.sol);
    let freqs = ac.frequencies();
    let n_freqs = freqs.len();
    let lin_active = ac.lin.is_some() && !ac_ckt.ports.is_empty();
    let n_ports = ac_ckt.ports.len();

    // Solve across all frequency points (parallelized via Rayon when multi-threaded)
    let solve_one_freq = |f_hz: f64| -> FreqSolveRes {
        let mut solver = KluSolver::<Complex64>::new();
        let (csc, rhs) = ac_ckt.assemble(f_hz, lin_active);
        solver.factor(&csc).map_err(|e| {
            Box::new(Diagnostic::error(
                E_SINGULAR_MATRIX,
                format!("AC factorization failed at f={f_hz:.4e} Hz: {e}"),
                job.analysis_origin.clone(),
            ))
        })?;

        let mut probe_vals = vec![0.0_f64; job.probes.len()];
        if !lin_active {
            let mut sol = vec![Complex64::ZERO; ac_ckt.num_vars];
            solver.solve(&rhs, &mut sol).map_err(|e| {
                Box::new(Diagnostic::error(
                    E_SINGULAR_MATRIX,
                    format!("AC solve failed at f={f_hz:.4e} Hz: {e}"),
                    job.analysis_origin.clone(),
                ))
            })?;
            ac_ckt.eval_probes(f_hz, &job.probes, &sol, &mut probe_vals);
            Ok((probe_vals, None))
        } else {
            // `.LIN`: extract exact P x P S-matrix by solving P unit wave excitations
            let mut s_mat = vec![C64::ZERO; n_ports * n_ports];
            let mut unit_rhs = vec![Complex64::ZERO; ac_ckt.num_vars];
            let mut sol = vec![Complex64::ZERO; ac_ckt.num_vars];
            for j in 0..n_ports {
                let pj = &ac_ckt.ports[j];
                unit_rhs.fill(Complex64::ZERO);
                unit_rhs[pj.br] = Complex64::from_f64(2.0 * pj.z0.sqrt());
                solver.solve(&unit_rhs, &mut sol).map_err(|e| {
                    Box::new(Diagnostic::error(
                        E_SINGULAR_MATRIX,
                        format!("LIN port {j} solve failed at f={f_hz:.4e} Hz: {e}"),
                        job.analysis_origin.clone(),
                    ))
                })?;
                for i in 0..n_ports {
                    let pi = &ac_ckt.ports[i];
                    let vp = if pi.n_pos.is_ground() {
                        Complex64::ZERO
                    } else {
                        sol[pi.n_pos.index() - 1]
                    };
                    let vn = if pi.n_neg.is_ground() {
                        Complex64::ZERO
                    } else {
                        sol[pi.n_neg.index() - 1]
                    };
                    let vi = vp - vn;
                    let mut sij = vi.scale_f64(1.0 / pi.z0.sqrt());
                    if i == j {
                        sij -= Complex64::ONE;
                    }
                    s_mat[i * n_ports + j] = C64::new(sij.re, sij.im);
                }
            }
            if !job.probes.is_empty() {
                // Also evaluate AC probes if requested alongside `.LIN`
                let (_, ac_rhs) = ac_ckt.assemble(f_hz, false);
                solver.solve(&ac_rhs, &mut sol).ok();
                ac_ckt.eval_probes(f_hz, &job.probes, &sol, &mut probe_vals);
            }
            Ok((probe_vals, Some(s_mat)))
        }
    };

    let freq_results: Vec<FreqSolveRes> = if par_enabled() && n_freqs >= 8 {
        freqs.par_iter().map(|&f| solve_one_freq(f)).collect()
    } else {
        freqs.iter().map(|&f| solve_one_freq(f)).collect()
    };

    let mut rows_probes = Vec::with_capacity(n_freqs);
    let mut s_matrices = Vec::with_capacity(n_freqs);
    for res in freq_results {
        match res {
            Ok((pv, sm)) => {
                rows_probes.push(pv);
                if let Some(m) = sm {
                    s_matrices.push(m);
                }
            }
            Err(d) => return Err(vec![*d]),
        }
    }

    // Build output columns: probes, plus S_ij magnitudes/dB when `.LIN` has no explicit probes
    let mut columns: Vec<ColumnInfo> = job.probes.iter().map(|p| p.column_info()).collect();
    let emit_s_cols = lin_active && columns.is_empty();
    if emit_s_cols {
        for i in 0..n_ports {
            for j in 0..n_ports {
                columns.push(ColumnInfo {
                    name: format!("s({},{})", i + 1, j + 1),
                    kind: ColumnKind::Other,
                });
            }
        }
    }

    let mut header = WaveHeader::new(job.title.clone(), columns);
    header.plotname = if lin_active {
        "Linear Network Analysis".to_string()
    } else {
        "AC Analysis".to_string()
    };
    header.job_label = job.label.clone();
    header.sweep_name = "frequency".to_string();
    header.sweep_kind = ColumnKind::Frequency;

    sink.begin(&header).map_err(|e| {
        vec![Diagnostic::error(
            E_IO_ERROR,
            format!("failed to open AC waveform sink: {e}"),
            job.analysis_origin.clone(),
        )]
    })?;

    for (fi, &f_hz) in freqs.iter().enumerate() {
        if emit_s_cols {
            let vals: Vec<f64> = s_matrices[fi].iter().map(|c| c.abs()).collect();
            sink.push(f_hz, &vals).map_err(|e| {
                let _ = sink.finish(RunStatus::Failed);
                vec![Diagnostic::error(
                    E_IO_ERROR,
                    format!("failed to write LIN values: {e}"),
                    job.analysis_origin.clone(),
                )]
            })?;
        } else {
            sink.push(f_hz, &rows_probes[fi]).map_err(|e| {
                let _ = sink.finish(RunStatus::Failed);
                vec![Diagnostic::error(
                    E_IO_ERROR,
                    format!("failed to write AC values: {e}"),
                    job.analysis_origin.clone(),
                )]
            })?;
        }
    }
    sink.finish(RunStatus::Ok).map_err(|e| {
        vec![Diagnostic::error(
            E_IO_ERROR,
            format!("failed to close AC waveform sink: {e}"),
            job.analysis_origin.clone(),
        )]
    })?;

    let mut extra_outputs = Vec::new();
    if let Some(lin_cfg) = &ac.lin
        && lin_cfg.sparcalc
        && !s_matrices.is_empty()
    {
        let matrices = if lin_cfg.mixed_mode && n_ports.is_multiple_of(2) {
            s_matrices
                .iter()
                .map(|m| single_ended_to_mixed_mode(m, n_ports))
                .collect()
        } else {
            s_matrices
        };
        let net = Network {
            version: TouchstoneVersion::V1,
            num_ports: n_ports,
            kind: ParamKind::S,
            z_ref: ac_ckt.ports.iter().map(|p| p.z0).collect(),
            freqs_hz: freqs.clone(),
            matrices,
            mixed_mode_order: Vec::new(),
            noise_data: Vec::new(),
        };
        let fmt = match lin_cfg.format.as_str() {
            "ma" => DataFormat::MA,
            "db" => DataFormat::DB,
            _ => DataFormat::RI,
        };
        let ts_text = write_v1(&net, FreqUnit::Hz, fmt);
        let fname = match &lin_cfg.filename {
            Some(base) if base.contains('.') => base.clone(),
            Some(base) => format!("{base}.s{n_ports}p"),
            None => format!("network.s{n_ports}p"),
        };
        extra_outputs.push(ExtraOutput {
            rel_path: fname,
            bytes: ts_text.into_bytes(),
        });
    }

    Ok(RunStats {
        backend_name: "rust",
        accepted_steps: n_freqs,
        rejected_steps: 0,
        nr_iterations: op.iterations,
        elapsed_secs: t0.elapsed().as_secs_f64(),
        warnings: dc_circuit.warnings.clone(),
        extra_outputs,
        measures: Vec::new(),
    })
}
