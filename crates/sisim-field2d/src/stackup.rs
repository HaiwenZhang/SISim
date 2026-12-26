// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

//! Cross-section stackup, material, shape, and RLGC table data structures for `sisim-field2d`.

use std::fmt::Write as _;

/// Material definition from `.MATERIAL`.
#[derive(Debug, Clone)]
pub enum MaterialSpec {
    Dielectric {
        er: f64,
        loss_tangent: f64,
        conductivity: f64,
        fgd_hz: f64,
    },
    Metal {
        conductivity: f64,
        roughness_rms: f64,
    },
}

/// 2D conductor cross-section shape from `.SHAPE`.
#[derive(Debug, Clone)]
pub enum ShapeSpec {
    Rectangle {
        width: f64,
        height: f64,
    },
    Trapezoid {
        bottom_width: f64,
        top_width: f64,
        height: f64,
    },
    Circle {
        radius: f64,
    },
}

impl ShapeSpec {
    /// Cross-sectional area (m^2) for DC resistance `R_dc = 1 / (sigma * area)`.
    pub fn area(&self) -> f64 {
        match *self {
            ShapeSpec::Rectangle { width, height } => (width * height).abs(),
            ShapeSpec::Trapezoid {
                bottom_width,
                top_width,
                height,
            } => (0.5 * (bottom_width + top_width) * height).abs(),
            ShapeSpec::Circle { radius } => std::f64::consts::PI * radius * radius,
        }
    }

    /// Bounding box `(min_x, max_x, min_y, max_y)` placed at `(origin_x, origin_y)`.
    /// Convention: `origin_x` is horizontal center, `origin_y` is bottom edge (or center for circle).
    pub fn bbox(&self, origin_x: f64, origin_y: f64) -> (f64, f64, f64, f64) {
        match *self {
            ShapeSpec::Rectangle { width, height } => (
                origin_x - 0.5 * width,
                origin_x + 0.5 * width,
                origin_y,
                origin_y + height,
            ),
            ShapeSpec::Trapezoid {
                bottom_width,
                top_width,
                height,
            } => {
                let hw = 0.5 * bottom_width.max(top_width);
                (origin_x - hw, origin_x + hw, origin_y, origin_y + height)
            }
            ShapeSpec::Circle { radius } => (
                origin_x - radius,
                origin_x + radius,
                origin_y - radius,
                origin_y + radius,
            ),
        }
    }

    /// Characteristic thickness `t` (m) for internal skin-depth slab impedance transition.
    pub fn thickness(&self) -> f64 {
        match *self {
            ShapeSpec::Rectangle { height, .. } | ShapeSpec::Trapezoid { height, .. } => {
                height.abs()
            }
            ShapeSpec::Circle { radius } => 2.0 * radius.abs(),
        }
    }
}

/// One horizontal dielectric layer in a `.LAYERSTACK`.
#[derive(Debug, Clone)]
pub struct DielectricLayer {
    pub y_bottom: f64,
    pub y_top: f64,
    pub er: f64,
    pub loss_tangent: f64,
    pub fgd_hz: f64,
}

/// Vertical PCB/package stackup with optional bottom & top infinite reference ground planes.
#[derive(Debug, Clone)]
pub struct LayerStack {
    pub bottom_ground_y: Option<f64>,
    pub top_ground_y: Option<f64>,
    pub ground_conductivity: f64,
    pub dielectric_layers: Vec<DielectricLayer>,
}

impl LayerStack {
    /// Query `(er, loss_tangent, fgd_hz)` at vertical coordinate `y` (defaults to air `er=1.0`).
    pub fn dielectric_at(&self, y: f64) -> (f64, f64, f64) {
        for layer in &self.dielectric_layers {
            if y >= layer.y_bottom && y <= layer.y_top {
                return (layer.er, layer.loss_tangent, layer.fgd_hz);
            }
        }
        (1.0, 0.0, 1.0e9)
    }
}

/// One signal conductor placed in the 2D cross-section.
#[derive(Debug, Clone)]
pub struct ConductorInstance {
    pub name: String,
    pub shape: ShapeSpec,
    /// Horizontal center coordinate (m).
    pub origin_x: f64,
    /// Bottom y coordinate for Rectangle/Trapezoid (or center y for Circle), in meters.
    pub origin_y: f64,
    pub conductivity: f64,
    pub roughness_rms: f64,
}

/// Solver accuracy & sweep options from `.FSOPTIONS`.
#[derive(Debug, Clone)]
pub struct FsOptions {
    /// Panels per conductor face (default `16` = high accuracy, `< 1%` error).
    pub panels_per_face: usize,
    /// Upper frequency for RLGC table generation (Hz, default `25 GHz`).
    pub max_freq_hz: f64,
}

impl Default for FsOptions {
    fn default() -> Self {
        Self {
            panels_per_face: 16,
            max_freq_hz: 25.0e9,
        }
    }
}

#[derive(Debug, Clone)]
pub struct CrossSectionProblem {
    pub stack: LayerStack,
    pub signal_conductors: Vec<ConductorInstance>,
    pub options: FsOptions,
}

#[derive(Debug, Clone)]
pub struct RlgcFreqSample {
    pub freq_hz: f64,
    pub r: Vec<f64>,
    pub l: Vec<f64>,
    pub g: Vec<f64>,
    pub c: Vec<f64>,
}

#[derive(Debug, Clone)]
pub struct SolvedRlgcTable {
    pub n_lines: usize,
    pub samples: Vec<RlgcFreqSample>,
}

impl SolvedRlgcTable {
    /// Format the solved frequency-dependent RLGC table as an ASCII `.rlgc` file.
    pub fn format_rlgc_file(&self) -> String {
        let mut out = String::new();
        let _ = writeln!(
            out,
            "* SISim Field2D extracted RLGC table (N={})",
            self.n_lines
        );
        let _ = writeln!(
            out,
            "* freq_Hz  R_lower_tri  L_lower_tri  G_lower_tri  C_lower_tri"
        );
        let n = self.n_lines;
        for s in &self.samples {
            let _ = write!(out, "{:.6e}", s.freq_hz);
            for mat in [&s.r, &s.l, &s.g, &s.c] {
                for r in 0..n {
                    for c in 0..=r {
                        let _ = write!(out, " {:.6e}", mat[r * n + c]);
                    }
                }
            }
            out.push('\n');
        }
        out
    }
}

#[derive(Debug, Clone)]
pub enum Field2dError {
    InvalidGeometry(String),
    LinearSolve(String),
}

impl std::fmt::Display for Field2dError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Field2dError::InvalidGeometry(m) => write!(f, "field2d geometry error: {m}"),
            Field2dError::LinearSolve(m) => write!(f, "field2d linear solve error: {m}"),
        }
    }
}

impl std::error::Error for Field2dError {}
