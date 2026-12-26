// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::collections::HashMap;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Corner {
    Typ,
    Min,
    Max,
    Fast,
    Slow,
}

#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct CornerTriple {
    pub typ: Option<f64>,
    pub min: Option<f64>,
    pub max: Option<f64>,
}

impl CornerTriple {
    pub const EMPTY: Self = Self {
        typ: None,
        min: None,
        max: None,
    };

    pub fn get(self, corner: Corner) -> Option<f64> {
        match corner {
            Corner::Typ => self.typ.or(self.min).or(self.max),
            Corner::Min | Corner::Slow => self.min.or(self.typ).or(self.max),
            Corner::Max | Corner::Fast => self.max.or(self.typ).or(self.min),
        }
    }

    /// HSPICE Table 3 inverted fast/slow mapping (`Fast -> min`, `Slow -> max`), used for
    /// `C_comp` (when `[C Comp Corner]` is absent), `Pulldown_Ref`, and `GND_Clamp_Ref`.
    pub fn get_inv(self, corner: Corner) -> Option<f64> {
        match corner {
            Corner::Fast => self.min.or(self.typ).or(self.max),
            Corner::Slow => self.max.or(self.typ).or(self.min),
            _ => self.get(corner),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ModelType {
    Input,
    Output,
    Io,
    ThreeState,
    OpenDrain,
    OpenSink,
    OpenSource,
    IoOpenDrain,
    IoOpenSink,
    IoOpenSource,
    Terminator,
    Series,
    SeriesSwitch,
    InputEcl,
    OutputEcl,
    IoEcl,
    Other,
}

impl ModelType {
    pub fn parse(s: &str) -> Self {
        match s.trim().to_ascii_lowercase().as_str() {
            "input" => Self::Input,
            "output" => Self::Output,
            "i/o" => Self::Io,
            "3-state" => Self::ThreeState,
            "open_drain" => Self::OpenDrain,
            "open_sink" => Self::OpenSink,
            "open_source" => Self::OpenSource,
            "i/o_open_drain" => Self::IoOpenDrain,
            "i/o_open_sink" => Self::IoOpenSink,
            "i/o_open_source" => Self::IoOpenSource,
            "terminator" => Self::Terminator,
            "series" => Self::Series,
            "series_switch" => Self::SeriesSwitch,
            "input_ecl" => Self::InputEcl,
            "output_ecl" => Self::OutputEcl,
            "i/o_ecl" => Self::IoEcl,
            _ => Self::Other,
        }
    }

    pub fn is_driver(self) -> bool {
        matches!(
            self,
            Self::Output
                | Self::Io
                | Self::ThreeState
                | Self::OpenDrain
                | Self::OpenSink
                | Self::OpenSource
                | Self::IoOpenDrain
                | Self::IoOpenSink
                | Self::IoOpenSource
                | Self::OutputEcl
                | Self::IoEcl
        )
    }

    pub fn has_enable(self) -> bool {
        matches!(
            self,
            Self::Io
                | Self::ThreeState
                | Self::IoOpenDrain
                | Self::IoOpenSink
                | Self::IoOpenSource
                | Self::IoEcl
        )
    }

    pub fn is_receiver(self) -> bool {
        matches!(
            self,
            Self::Input
                | Self::Io
                | Self::IoOpenDrain
                | Self::IoOpenSink
                | Self::IoOpenSource
                | Self::InputEcl
                | Self::IoEcl
        )
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Polarity {
    NonInverting,
    Inverting,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EnablePolarity {
    ActiveHigh,
    ActiveLow,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SubmodelMode {
    Driving,
    NonDriving,
    All,
}

impl SubmodelMode {
    pub fn parse(s: &str) -> Self {
        match s.trim().to_ascii_lowercase().as_str() {
            "driving" => Self::Driving,
            "non-driving" | "nondriving" => Self::NonDriving,
            _ => Self::All,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SubmodelType {
    DynamicClamp,
    BusHold,
    FallBack,
    Other,
}

impl SubmodelType {
    pub fn parse(s: &str) -> Self {
        match s.trim().to_ascii_lowercase().as_str() {
            "dynamic_clamp" => Self::DynamicClamp,
            "bus_hold" => Self::BusHold,
            "fall_back" => Self::FallBack,
            _ => Self::Other,
        }
    }
}

#[derive(Debug, Clone)]
pub struct IbisSubmodel {
    pub name: String,
    pub submodel_type: SubmodelType,
    pub pullup: IvTable,
    pub pulldown: IvTable,
    pub power_clamp: IvTable,
    pub gnd_clamp: IvTable,
    /// Optional IBIS 5.0+ `[ISSO PU]` and `[ISSO PD]` power-aware gate-modulation tables.
    pub isso_pu: IvTable,
    pub isso_pd: IvTable,
    pub ramp: Option<RampSpec>,
    pub rising_waveforms: Vec<VtWaveform>,
    pub falling_waveforms: Vec<VtWaveform>,
    pub line: usize,
}

impl IbisSubmodel {
    pub fn new(name: String, line: usize) -> Self {
        Self {
            name,
            submodel_type: SubmodelType::Other,
            pullup: IvTable::default(),
            pulldown: IvTable::default(),
            power_clamp: IvTable::default(),
            gnd_clamp: IvTable::default(),
            isso_pu: IvTable::default(),
            isso_pd: IvTable::default(),
            ramp: None,
            rising_waveforms: Vec::new(),
            falling_waveforms: Vec::new(),
            line,
        }
    }
}

#[derive(Debug, Clone)]
pub struct AddedSubmodel {
    pub name: String,
    pub mode: SubmodelMode,
}

#[derive(Debug, Clone)]
pub struct ResolvedSubmodel {
    pub mode: SubmodelMode,
    pub submodel: IbisSubmodel,
}

#[derive(Debug, Clone)]
pub struct IvPoint {
    pub voltage: f64,
    pub current: CornerTriple,
}

#[derive(Debug, Clone, Default)]
pub struct IvTable {
    pub points: Vec<IvPoint>,
}

impl IvTable {
    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }

    /// Extract sorted `(V, I)` pairs for a specific corner (skipping points where corner is NA).
    pub fn corner_pairs(&self, corner: Corner) -> Vec<(f64, f64)> {
        let mut pts: Vec<(f64, f64)> = self
            .points
            .iter()
            .filter_map(|p| p.current.get(corner).map(|i| (p.voltage, i)))
            .collect();
        pts.sort_by(|a, b| a.0.total_cmp(&b.0));
        pts
    }
}

#[derive(Debug, Clone)]
pub struct VtPoint {
    pub time: f64,
    pub voltage: CornerTriple,
}

#[derive(Debug, Clone, Default)]
pub struct VtWaveform {
    pub r_fixture: f64,
    pub v_fixture: CornerTriple,
    pub c_fixture: Option<f64>,
    pub l_fixture: Option<f64>,
    pub r_dut: Option<f64>,
    pub l_dut: Option<f64>,
    pub c_dut: Option<f64>,
    pub points: Vec<VtPoint>,
    /// Optional IBIS 5.0+ `[Composite Current]` (time, current) table associated with this V-T waveform.
    pub composite_current: Vec<VtPoint>,
}

impl VtWaveform {
    pub fn corner_pairs(&self, corner: Corner) -> Vec<(f64, f64)> {
        let mut pts: Vec<(f64, f64)> = self
            .points
            .iter()
            .filter_map(|p| p.voltage.get(corner).map(|v| (p.time, v)))
            .collect();
        pts.sort_by(|a, b| a.0.total_cmp(&b.0));
        pts
    }

    pub fn composite_current_pairs(&self, corner: Corner) -> Vec<(f64, f64)> {
        let mut pts: Vec<(f64, f64)> = self
            .composite_current
            .iter()
            .filter_map(|p| p.voltage.get(corner).map(|i| (p.time, i)))
            .collect();
        pts.sort_by(|a, b| a.0.total_cmp(&b.0));
        pts
    }
}

#[derive(Debug, Clone, Copy)]
pub struct RampSpec {
    pub r_load: f64,
    pub dv_dt_r: CornerTriple,
    pub dv_dt_f: CornerTriple,
    pub dt_r: CornerTriple,
    pub dt_f: CornerTriple,
}

impl Default for RampSpec {
    fn default() -> Self {
        Self {
            r_load: 50.0,
            dv_dt_r: CornerTriple::EMPTY,
            dv_dt_f: CornerTriple::EMPTY,
            dt_r: CornerTriple::EMPTY,
            dt_f: CornerTriple::EMPTY,
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct PackageSpec {
    pub r_pkg: CornerTriple,
    pub l_pkg: CornerTriple,
    pub c_pkg: CornerTriple,
}

#[derive(Debug, Clone)]
pub struct PinSpec {
    pub pin: String,
    pub signal_name: String,
    pub model_name: String,
    pub r_pin: Option<f64>,
    pub l_pin: Option<f64>,
    pub c_pin: Option<f64>,
}

#[derive(Debug, Clone)]
pub struct DiffPinSpec {
    pub pin: String,
    pub inv_pin: String,
    pub vdiff: Option<f64>,
    pub tdelay_typ: Option<f64>,
    pub tdelay_min: Option<f64>,
    pub tdelay_max: Option<f64>,
}

#[derive(Debug, Clone, Default)]
pub struct ComponentSpec {
    pub name: String,
    pub manufacturer: String,
    pub package: PackageSpec,
    pub pins: Vec<PinSpec>,
    pub diff_pins: Vec<DiffPinSpec>,
}

#[derive(Debug, Clone)]
pub struct AmiExecutable {
    pub platform: String,
    pub shared_lib: String,
    pub param_file: String,
}

#[derive(Debug, Clone)]
pub struct IbisModel {
    pub name: String,
    pub model_type: ModelType,
    pub polarity: Polarity,
    pub enable: EnablePolarity,
    pub vinl: Option<f64>,
    pub vinh: Option<f64>,
    pub vmeas: Option<f64>,
    pub vref: Option<f64>,
    pub rref: Option<f64>,
    pub cref: Option<f64>,
    pub c_comp: CornerTriple,
    pub c_comp_pullup: CornerTriple,
    pub c_comp_pulldown: CornerTriple,
    pub c_comp_power_clamp: CornerTriple,
    pub c_comp_gnd_clamp: CornerTriple,
    /// True when `[C Comp Corner]` (IBIS v6.0+ BIRD 133) explicitly orders C_comp columns as
    /// `(Typ, Slow/Min-corner, Fast/Max-corner)` rather than numeric `(Typ, Min, Max)`.
    pub has_c_comp_corner: bool,
    pub voltage_range: CornerTriple,
    pub pullup_ref: CornerTriple,
    pub pulldown_ref: CornerTriple,
    pub power_clamp_ref: CornerTriple,
    pub gnd_clamp_ref: CornerTriple,
    pub pullup: IvTable,
    pub pulldown: IvTable,
    pub power_clamp: IvTable,
    pub gnd_clamp: IvTable,
    /// Optional IBIS 5.0+ `[ISSO PU]` and `[ISSO PD]` power-aware gate-modulation tables.
    pub isso_pu: IvTable,
    pub isso_pd: IvTable,
    pub ramp: Option<RampSpec>,
    pub rising_waveforms: Vec<VtWaveform>,
    pub falling_waveforms: Vec<VtWaveform>,
    pub add_submodels: Vec<AddedSubmodel>,
    pub submodels: Vec<ResolvedSubmodel>,
    pub algorithmic_model: Vec<AmiExecutable>,
    pub line: usize,
}

impl IbisModel {
    pub fn new(name: String, line: usize) -> Self {
        Self {
            name,
            model_type: ModelType::Other,
            polarity: Polarity::NonInverting,
            enable: EnablePolarity::ActiveHigh,
            vinl: None,
            vinh: None,
            vmeas: None,
            vref: None,
            rref: None,
            cref: None,
            c_comp: CornerTriple::EMPTY,
            c_comp_pullup: CornerTriple::EMPTY,
            c_comp_pulldown: CornerTriple::EMPTY,
            c_comp_power_clamp: CornerTriple::EMPTY,
            c_comp_gnd_clamp: CornerTriple::EMPTY,
            has_c_comp_corner: false,
            voltage_range: CornerTriple::EMPTY,
            pullup_ref: CornerTriple::EMPTY,
            pulldown_ref: CornerTriple::EMPTY,
            power_clamp_ref: CornerTriple::EMPTY,
            gnd_clamp_ref: CornerTriple::EMPTY,
            pullup: IvTable::default(),
            pulldown: IvTable::default(),
            power_clamp: IvTable::default(),
            gnd_clamp: IvTable::default(),
            isso_pu: IvTable::default(),
            isso_pd: IvTable::default(),
            ramp: None,
            rising_waveforms: Vec::new(),
            falling_waveforms: Vec::new(),
            add_submodels: Vec::new(),
            submodels: Vec::new(),
            algorithmic_model: Vec::new(),
            line,
        }
    }

    pub fn effective_pullup_ref(&self, corner: Corner) -> f64 {
        self.pullup_ref
            .get(corner)
            .or_else(|| self.voltage_range.get(corner))
            .unwrap_or(1.0)
    }

    pub fn effective_pulldown_ref(&self, corner: Corner) -> f64 {
        self.pulldown_ref.get_inv(corner).unwrap_or(0.0)
    }

    pub fn effective_power_clamp_ref(&self, corner: Corner) -> f64 {
        self.power_clamp_ref
            .get(corner)
            .or_else(|| self.pullup_ref.get(corner))
            .or_else(|| self.voltage_range.get(corner))
            .unwrap_or(1.0)
    }

    pub fn effective_gnd_clamp_ref(&self, corner: Corner) -> f64 {
        self.gnd_clamp_ref
            .get_inv(corner)
            .or_else(|| self.pulldown_ref.get_inv(corner))
            .unwrap_or(0.0)
    }

    #[inline]
    fn eval_c_comp(&self, triple: CornerTriple, corner: Corner) -> f64 {
        if self.has_c_comp_corner {
            triple.get(corner).unwrap_or(0.0)
        } else {
            triple.get_inv(corner).unwrap_or(0.0)
        }
    }

    /// Split die capacitances `(c_pu, c_pd, c_pc, c_gc)` for the selected corner, respecting
    /// IBIS `[C Comp Corner]` ordering when present and HSPICE Table 3 (`Fast -> min`, `Slow -> max`)
    /// otherwise.
    pub fn split_c_comp(&self, corner: Corner) -> (f64, f64, f64, f64) {
        (
            self.eval_c_comp(self.c_comp_pullup, corner),
            self.eval_c_comp(self.c_comp_pulldown, corner),
            self.eval_c_comp(self.c_comp_power_clamp, corner),
            self.eval_c_comp(self.c_comp_gnd_clamp, corner),
        )
    }

    /// Total die capacitance: per IBIS Spec Section 6a, split `C_comp_*` rails override `C_comp`
    /// when present (matching `circuit.rs` die capacitor instantiation); otherwise use `C_comp`.
    pub fn total_c_comp(&self, corner: Corner) -> f64 {
        let (c_pu, c_pd, c_pc, c_gc) = self.split_c_comp(corner);
        let split_sum = c_pu + c_pd + c_pc + c_gc;
        if split_sum > 0.0 {
            split_sum
        } else {
            self.eval_c_comp(self.c_comp, corner)
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct IbisFile {
    pub version: String,
    pub file_name: String,
    pub components: Vec<ComponentSpec>,
    pub model_selectors: HashMap<String, Vec<String>>,
    /// Keyed by lowercase model name.
    pub models: HashMap<String, IbisModel>,
    /// Keyed by lowercase submodel name.
    pub submodels: HashMap<String, IbisSubmodel>,
}

impl IbisFile {
    pub fn find_model(&self, name: &str) -> Option<&IbisModel> {
        let key = name.trim().to_ascii_lowercase();
        if let Some(m) = self.models.get(&key) {
            return Some(m);
        }
        // Fallback: if `name` is a [Model Selector], select its first entry
        if let Some(list) = self.model_selectors.get(&key)
            && let Some(first) = list.first()
        {
            return self.models.get(&first.to_ascii_lowercase());
        }
        None
    }
}
