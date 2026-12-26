// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

pub mod delay_vf;
pub mod passivity;
pub mod quality;
pub mod spice;
pub mod vector_fit;

use thiserror::Error;

/// Returns `true` only when executing inside an active multi-threaded Rayon `ThreadPool`
/// (never lazily triggers Rayon's global thread pool).
#[inline]
pub(crate) fn par_enabled() -> bool {
    rayon::current_thread_index().is_some() && rayon::current_num_threads() > 1
}

pub use delay_vf::{
    DelayHandleMode, DelayedRationalModel, extract_port_delays, fit_network_delayed,
};
pub use passivity::{
    PassivityReport, check_and_enforce_passivity, max_singular_value, passivity_violation_bands,
};
pub use quality::{NetworkQualityReport, assess_network_quality};
pub use spice::synthesize_spice_subcircuit;
pub use vector_fit::{FitConfig, FitReport, Pole, PoleSpacing, RationalModel, fit_network};

#[derive(Debug, Error)]
pub enum FitError {
    #[error("network conversion failed: {0}")]
    Convert(String),
    #[error("insufficient frequency points ({0}) for rational fitting")]
    TooFewFrequencies(usize),
    #[error("linear algebra error during fitting: {0}")]
    Linalg(#[from] sisim_linalg::LinalgError),
}
