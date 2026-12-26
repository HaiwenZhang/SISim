// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::ops::{Add, Div, Mul, Neg, Sub};

#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct C64 {
    pub re: f64,
    pub im: f64,
}

impl C64 {
    pub const ZERO: Self = Self { re: 0.0, im: 0.0 };
    pub const ONE: Self = Self { re: 1.0, im: 0.0 };

    pub const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    pub fn from_polar(mag: f64, deg: f64) -> Self {
        let rad = deg.to_radians();
        Self {
            re: mag * rad.cos(),
            im: mag * rad.sin(),
        }
    }

    pub fn from_db_deg(db: f64, deg: f64) -> Self {
        let mag = 10.0_f64.powf(db / 20.0);
        Self::from_polar(mag, deg)
    }

    pub fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }

    pub fn arg_deg(self) -> f64 {
        self.im.atan2(self.re).to_degrees()
    }

    pub fn conj(self) -> Self {
        Self {
            re: self.re,
            im: -self.im,
        }
    }

    pub fn norm_sqr(self) -> f64 {
        self.re * self.re + self.im * self.im
    }

    pub fn norm(self) -> f64 {
        self.abs()
    }

    pub fn scale(self, s: f64) -> Self {
        Self::new(self.re * s, self.im * s)
    }
}

impl Neg for C64 {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(-self.re, -self.im)
    }
}

impl Add for C64 {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self::new(self.re + rhs.re, self.im + rhs.im)
    }
}

impl Sub for C64 {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.re - rhs.re, self.im - rhs.im)
    }
}

impl Mul for C64 {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self::new(
            self.re * rhs.re - self.im * rhs.im,
            self.re * rhs.im + self.im * rhs.re,
        )
    }
}

impl Div for C64 {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        let d = rhs.norm_sqr();
        Self::new(
            (self.re * rhs.re + self.im * rhs.im) / d,
            (self.im * rhs.re - self.re * rhs.im) / d,
        )
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TouchstoneVersion {
    V1,
    V2_0,
    V2_1,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FreqUnit {
    Hz,
    KHz,
    MHz,
    GHz,
}

impl FreqUnit {
    pub fn scale_hz(self) -> f64 {
        match self {
            FreqUnit::Hz => 1.0,
            FreqUnit::KHz => 1e3,
            FreqUnit::MHz => 1e6,
            FreqUnit::GHz => 1e9,
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            FreqUnit::Hz => "Hz",
            FreqUnit::KHz => "kHz",
            FreqUnit::MHz => "MHz",
            FreqUnit::GHz => "GHz",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ParamKind {
    S,
    Y,
    Z,
    H,
    G,
}

impl ParamKind {
    pub fn as_str(self) -> &'static str {
        match self {
            ParamKind::S => "S",
            ParamKind::Y => "Y",
            ParamKind::Z => "Z",
            ParamKind::H => "H",
            ParamKind::G => "G",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DataFormat {
    RI,
    MA,
    DB,
}

impl DataFormat {
    pub fn as_str(self) -> &'static str {
        match self {
            DataFormat::RI => "RI",
            DataFormat::MA => "MA",
            DataFormat::DB => "DB",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MatrixFormat {
    Full,
    Lower,
    Upper,
}

#[derive(Debug, Clone)]
pub struct NoisePoint {
    pub freq_hz: f64,
    pub nf_min_db: f64,
    pub gamma_opt: C64,
    pub rn_norm: f64,
}

#[derive(Debug, Clone)]
pub struct Network {
    pub version: TouchstoneVersion,
    pub num_ports: usize,
    pub kind: ParamKind,
    /// Per-port reference impedances in Ohms (length == `num_ports`).
    pub z_ref: Vec<f64>,
    /// Frequencies in Hz.
    pub freqs_hz: Vec<f64>,
    /// Row-major `num_ports x num_ports` complex matrices, one per frequency.
    pub matrices: Vec<Vec<C64>>,
    pub mixed_mode_order: Vec<String>,
    pub noise_data: Vec<NoisePoint>,
}

impl Network {
    pub fn get(&self, freq_idx: usize, row: usize, col: usize) -> C64 {
        self.matrices[freq_idx][row * self.num_ports + col]
    }

    pub fn set(&mut self, freq_idx: usize, row: usize, col: usize, val: C64) {
        self.matrices[freq_idx][row * self.num_ports + col] = val;
    }

    /// Convert to S-parameters using `z0_override` (if provided) or the network's own `z_ref`.
    pub fn to_sparam(&self, z0_override: Option<f64>) -> Result<Network, String> {
        let target_z = match z0_override {
            Some(z0) => vec![z0; self.num_ports],
            None => self.z_ref.clone(),
        };
        crate::convert::to_s_parameters(self, &target_z)
    }
}
