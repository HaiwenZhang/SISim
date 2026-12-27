// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::sync::Arc;

use sisim_source::Origin;

#[derive(Debug, Clone)]
pub struct Deck {
    pub title: String,
    pub stmts: Vec<Stmt>,
}

#[derive(Debug, Clone)]
pub struct Stmt {
    pub kind: StmtKind,
    pub origin: Origin,
    pub raw: Arc<str>,
}

#[derive(Debug, Clone)]
#[allow(clippy::large_enum_variant)]
pub enum StmtKind {
    Element(ElementCard),
    Subckt(SubcktHeader),
    Ends(Option<String>),
    Param(Vec<ParamDef>),
    Model(ModelCard),
    Tran(TranCmd),
    Dc {
        source: String,
        start: String,
        stop: String,
        step: String,
    },
    Ac(AcCmd),
    Lin(LinCmd),
    Op,
    Sweep(Box<StmtKind>, Vec<String>),
    Data(String, Vec<String>, Vec<String>),
    Conditional(String, String),
    Tf(String, String),
    Four(String, Vec<String>),
    Option(Vec<OptionItem>),
    Probe(ProbeCmd),
    Print(PrintCmd),
    Measure(MeasureCmd),
    Pat(PatDef),
    Global(Vec<String>),
    Temp(Vec<String>),
    Ic(Vec<(String, String)>),
    Nodeset(Vec<(String, String)>),
    Alter(Option<String>),
    StatEye(Vec<(String, String)>),
    IbisCard(DotBlockCmd),
    PkgCard(DotBlockCmd),
    EbdCard(DotBlockCmd),
    IcmCard(DotBlockCmd),
    Material(DotBlockCmd),
    Shape(DotBlockCmd),
    LayerStack(DotBlockCmd),
    FsOptions(DotBlockCmd),
    End,
    Unknown(String),
}

/// Generic HSPICE dot-card representation with name, positional args, and ordered `key=val` pairs
/// (used for `.IBIS`, `.PKG`, `.EBD`, `.ICM`, `.MATERIAL`, `.SHAPE`, `.LAYERSTACK`, `.FSOPTIONS`).
#[derive(Debug, Clone)]
pub struct DotBlockCmd {
    pub name: String,
    pub positional: Vec<String>,
    pub params: Vec<(String, String)>,
}

#[derive(Debug, Clone)]
pub struct ElementCard {
    pub name: String,
    pub kind: ElementKind,
}

#[derive(Debug, Clone)]
pub struct FosterPair {
    pub res_re: f64,
    pub res_im: f64,
    pub pole_re: f64,
    pub pole_im: f64,
}

#[derive(Debug, Clone)]
pub enum ElementKind {
    Semiconductor {
        fields: Vec<String>,
        params: Vec<(String, String)>,
    },
    Resistor {
        n1: String,
        n2: String,
        value: String,
        params: Vec<(String, String)>,
    },
    Capacitor {
        n1: String,
        n2: String,
        value: String,
        params: Vec<(String, String)>,
    },
    Inductor {
        n1: String,
        n2: String,
        value: String,
        params: Vec<(String, String)>,
    },
    Mutual {
        l1: String,
        l2: String,
        k: String,
    },
    VSource {
        n_pos: String,
        n_neg: String,
        dc: Option<String>,
        waveform: Option<SourceFnAst>,
        params: Vec<(String, String)>,
    },
    ISource {
        n_pos: String,
        n_neg: String,
        dc: Option<String>,
        waveform: Option<SourceFnAst>,
        params: Vec<(String, String)>,
    },
    Vcvs {
        n_pos: String,
        n_neg: String,
        nc_pos: String,
        nc_neg: String,
        gain: String,
    },
    Cccs {
        n_pos: String,
        n_neg: String,
        vname: String,
        gain: String,
    },
    Vccs {
        n_pos: String,
        n_neg: String,
        nc_pos: String,
        nc_neg: String,
        gm: String,
    },
    FosterVccs {
        n_pos: String,
        n_neg: String,
        nc_pos: String,
        nc_neg: String,
        k0: f64,
        k1: f64,
        pairs: Vec<FosterPair>,
    },
    Ccvs {
        n_pos: String,
        n_neg: String,
        vname: String,
        rm: String,
    },
    TLine {
        n1_pos: String,
        n1_neg: String,
        n2_pos: String,
        n2_neg: String,
        params: Vec<(String, String)>,
    },
    WLine {
        nodes: Vec<String>,
        params: Vec<(String, String)>,
    },
    SParam {
        nodes: Vec<String>,
        params: Vec<(String, String)>,
    },
    Ibis {
        nodes: Vec<String>,
        params: Vec<(String, String)>,
    },
    Behavioral {
        voltage: bool,
        n_pos: String,
        n_neg: String,
        expr: String,
    },
    Port {
        nodes: Vec<String>,
        params: Vec<(String, String)>,
        waveform: Option<SourceFnAst>,
    },
    SubcktInst {
        /// All positional tokens before `key=val`; the LAST one is the subcircuit name.
        nodes: Vec<String>,
        subckt: String,
        params: Vec<(String, String)>,
    },
}

#[derive(Debug, Clone)]
pub enum SourceFnAst {
    Pulse {
        v1: String,
        v2: String,
        td: Option<String>,
        tr: Option<String>,
        tf: Option<String>,
        pw: Option<String>,
        per: Option<String>,
    },
    Pwl {
        points: Vec<(String, String)>,
    },
    Sin {
        vo: String,
        va: String,
        freq: String,
        td: Option<String>,
        theta: Option<String>,
        phi: Option<String>,
    },
    Exp {
        v1: String,
        v2: String,
        td1: Option<String>,
        tau1: Option<String>,
        td2: Option<String>,
        tau2: Option<String>,
    },
    Lfsr {
        vlow: String,
        vhigh: String,
        td: String,
        tr: String,
        tf: String,
        rate: String,
        seed: String,
        taps: Vec<String>,
        rout: Option<String>,
    },
    Pat {
        vhi: String,
        vlo: String,
        td: String,
        tr: String,
        tf: String,
        tsample: String,
        data: String,
        repeat: Option<String>,
        rb: Option<String>,
    },
}

#[derive(Debug, Clone)]
pub struct SubcktHeader {
    pub name: String,
    pub ports: Vec<String>,
    pub params: Vec<(String, String)>,
}

#[derive(Debug, Clone)]
pub enum ParamDef {
    Var {
        name: String,
        expr: String,
    },
    Func {
        name: String,
        args: Vec<String>,
        expr: String,
    },
}

#[derive(Debug, Clone)]
pub struct ModelCard {
    pub name: String,
    pub model_type: String,
    pub params: Vec<(String, String)>,
}

#[derive(Debug, Clone)]
pub struct TranCmd {
    pub segments: Vec<(String, String)>,
    pub simstart: Option<String>,
    pub tstep: String,
    pub tstop: String,
    pub tstart: Option<String>,
    pub tmax: Option<String>,
    pub uic: bool,
}

#[derive(Debug, Clone)]
pub struct AcCmd {
    pub sweep: String,
    pub npts: String,
    pub fstart: String,
    pub fstop: String,
}

#[derive(Debug, Clone)]
pub struct LinCmd {
    pub params: Vec<(String, String)>,
}

#[derive(Debug, Clone)]
pub struct OptionItem {
    pub name: String,
    pub value: Option<String>,
}

#[derive(Debug, Clone)]
pub struct ProbeCmd {
    pub analysis: Option<String>,
    pub items: Vec<ProbeItemAst>,
}

#[derive(Debug, Clone)]
pub enum ProbeItemAst {
    Pattern(String),
    Voltage {
        node_pos: String,
        node_neg: Option<String>,
        modifier: Option<String>,
        raw: String,
    },
    Current {
        device: String,
        modifier: Option<String>,
        raw: String,
    },
    ParExpr {
        alias: String,
        expr: String,
        raw: String,
    },
    StatEye {
        func: String,
        arg: String,
        raw: String,
    },
}

#[derive(Debug, Clone)]
pub struct PrintCmd {
    pub analysis: Option<String>,
    pub items: Vec<String>,
}

#[derive(Debug, Clone)]
pub struct MeasureCmd {
    pub analysis: String,
    pub name: String,
    pub raw_args: Vec<String>,
}

#[derive(Debug, Clone)]
pub struct PatDef {
    pub name: String,
    pub data: String,
}
