// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

pub mod eig;
pub mod lu;
pub mod qr;

pub use eig::{real_eigenvalues, sym_eigen};
pub use lu::{DenseLu, DenseMatrix};
pub use qr::HouseholderQr;
