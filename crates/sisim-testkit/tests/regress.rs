// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::path::PathBuf;

#[test]
fn run_committed_regression_suite() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .and_then(|p| p.parent())
        .expect("workspace root")
        .to_path_buf();
    let cases_dir = root.join("cases");
    let summary =
        sisim_testkit::run_all_cases(&cases_dir, None).expect("regression discovery failed");
    assert!(
        summary.passed > 0,
        "expected at least one regression case under {}",
        cases_dir.display()
    );
    assert_eq!(
        summary.failed, 0,
        "regression failures:\n{:#?}",
        summary.failures
    );
}
