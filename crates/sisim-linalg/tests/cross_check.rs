// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use sisim_linalg::{
    Complex64, CscMatrix, DenseLu, HouseholderQr, KluSolver, MarkowitzSolver, Scalar, SparseLu,
    TripletBuilder, real_eigenvalues, sym_eigen,
};

struct Lcg(u64);
impl Lcg {
    fn next_f64(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 11) as f64) / ((1u64 << 53) as f64)
    }
    fn next_usize(&mut self, bound: usize) -> usize {
        (self.next_f64() * bound as f64) as usize % bound
    }
}

/// Build a random MNA-like sparse circuit matrix with nodal conductance block + zero-diagonal
/// voltage-source branch rows/cols.
fn build_mna_matrix_real(n_nodes: usize, n_vsources: usize, seed: u64) -> CscMatrix<f64> {
    let mut rng = Lcg(seed);
    let n = n_nodes + n_vsources;
    let mut tb = TripletBuilder::new(n);

    // Random resistors between nodes and ground
    for i in 0..n_nodes {
        let g_gnd = 1e-3 + rng.next_f64() * 0.1;
        tb.add(i, i, g_gnd);
        for _ in 0..3 {
            let j = rng.next_usize(n_nodes);
            if i != j {
                let g = 0.01 + rng.next_f64() * 0.2;
                tb.add(i, i, g);
                tb.add(j, j, g);
                tb.add(i, j, -g);
                tb.add(j, i, -g);
            }
        }
    }

    // Voltage sources with zero diagonal in branch block
    for k in 0..n_vsources {
        let br = n_nodes + k;
        let p = k % n_nodes;
        tb.add(p, br, 1.0);
        tb.add(br, p, 1.0);
        if k + 1 < n_nodes && k % 2 == 1 {
            let m = (k + 1) % n_nodes;
            tb.add(m, br, -1.0);
            tb.add(br, m, -1.0);
        }
    }

    tb.build_csc()
}

fn check_residual<T: Scalar>(a: &CscMatrix<T>, x: &[T], rhs: &[T], transpose: bool) -> f64 {
    let mut ax = vec![T::ZERO; a.n];
    if transpose {
        a.matvec_transpose(x, &mut ax);
    } else {
        a.matvec(x, &mut ax);
    }
    let mut num = 0.0_f64;
    let mut den = 0.0_f64;
    for i in 0..a.n {
        num = num.max((ax[i] - rhs[i]).abs());
        den = den.max(rhs[i].abs());
    }
    num / den.max(1.0)
}

#[test]
fn triple_cross_check_real_mna_and_refactor() {
    for case in 0..10u64 {
        let a = build_mna_matrix_real(25, 6, 1000 + case * 37);
        let mut rng = Lcg(9999 + case);
        let rhs: Vec<f64> = (0..a.n).map(|_| rng.next_f64() * 2.0 - 1.0).collect();

        let mut dense = DenseLu::new();
        let mut mkz = MarkowitzSolver::new();
        let mut klu = KluSolver::new();

        dense.factor(&a).unwrap();
        mkz.factor(&a).unwrap();
        klu.factor(&a).unwrap();

        let mut x_d = vec![0.0; a.n];
        let mut x_m = vec![0.0; a.n];
        let mut x_k = vec![0.0; a.n];
        dense.solve(&rhs, &mut x_d).unwrap();
        mkz.solve(&rhs, &mut x_m).unwrap();
        klu.solve(&rhs, &mut x_k).unwrap();

        assert!(check_residual(&a, &x_d, &rhs, false) < 1e-12);
        assert!(check_residual(&a, &x_m, &rhs, false) < 1e-12);
        assert!(check_residual(&a, &x_k, &rhs, false) < 1e-12);

        for i in 0..a.n {
            assert!((x_d[i] - x_m[i]).abs() < 1e-10);
            assert!((x_d[i] - x_k[i]).abs() < 1e-10);
        }

        // Transpose solve cross-check
        let mut xt_d = vec![0.0; a.n];
        let mut xt_m = vec![0.0; a.n];
        let mut xt_k = vec![0.0; a.n];
        dense.solve_transpose(&rhs, &mut xt_d).unwrap();
        mkz.solve_transpose(&rhs, &mut xt_m).unwrap();
        klu.solve_transpose(&rhs, &mut xt_k).unwrap();
        assert!(check_residual(&a, &xt_m, &rhs, true) < 1e-12);
        assert!(check_residual(&a, &xt_k, &rhs, true) < 1e-12);

        // Refactor with perturbed values, same sparsity pattern
        let mut a2 = a.clone();
        for v in &mut a2.values {
            *v *= 1.0 + 0.05 * (rng.next_f64() - 0.5);
        }
        mkz.refactor(&a2).unwrap();
        klu.refactor(&a2).unwrap();
        mkz.solve(&rhs, &mut x_m).unwrap();
        klu.solve(&rhs, &mut x_k).unwrap();
        assert!(check_residual(&a2, &x_m, &rhs, false) < 1e-12);
        assert!(check_residual(&a2, &x_k, &rhs, false) < 1e-12);
    }
}

#[test]
fn triple_cross_check_complex_mna() {
    let real_a = build_mna_matrix_real(15, 4, 42);
    let c_vals: Vec<Complex64> = real_a
        .values
        .iter()
        .enumerate()
        .map(|(i, &v)| Complex64::new(v, if i % 3 == 0 { 0.2 * v } else { -0.1 * v }))
        .collect();
    let a = CscMatrix {
        n: real_a.n,
        col_ptr: real_a.col_ptr,
        row_idx: real_a.row_idx,
        values: c_vals,
    };
    let rhs: Vec<Complex64> = (0..a.n)
        .map(|i| Complex64::new((i as f64).sin(), (i as f64).cos()))
        .collect();

    let mut dense = DenseLu::new();
    let mut mkz = MarkowitzSolver::new();
    let mut klu = KluSolver::new();
    dense.factor(&a).unwrap();
    mkz.factor(&a).unwrap();
    klu.factor(&a).unwrap();

    let mut x_d = vec![Complex64::ZERO; a.n];
    let mut x_m = vec![Complex64::ZERO; a.n];
    let mut x_k = vec![Complex64::ZERO; a.n];
    dense.solve(&rhs, &mut x_d).unwrap();
    mkz.solve(&rhs, &mut x_m).unwrap();
    klu.solve(&rhs, &mut x_k).unwrap();

    assert!(check_residual(&a, &x_d, &rhs, false) < 1e-12);
    assert!(check_residual(&a, &x_m, &rhs, false) < 1e-12);
    assert!(check_residual(&a, &x_k, &rhs, false) < 1e-12);
}

#[test]
fn dense_qr_and_eigenvalues() {
    // Least squares: fit y = 2 + 3x
    let a = vec![1.0, 0.0, 1.0, 1.0, 1.0, 2.0, 1.0, 3.0];
    let b = vec![2.0, 5.0, 8.0, 11.0];
    let qr = HouseholderQr::factor(4, 2, &a).unwrap();
    let x = qr.solve_lstsq(&b, 1e-12).unwrap();
    assert!((x[0] - 2.0).abs() < 1e-12);
    assert!((x[1] - 3.0).abs() < 1e-12);

    // Non-symmetric real matrix with complex conjugate + real eigenvalues:
    // diag([-1, 2], [[ -3, 4 ], [ -4, -3 ]]) -> eigs = -1, 2, -3+4i, -3-4i
    let mat = vec![
        -1.0, 0.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 0.0, -3.0, 4.0, 0.0, 0.0, -4.0, -3.0,
    ];
    let mut eigs = real_eigenvalues(4, &mat).unwrap();
    eigs.sort_by(|a, b| a.re.total_cmp(&b.re).then_with(|| a.im.total_cmp(&b.im)));
    assert!((eigs[0].re - (-3.0)).abs() < 1e-10 && (eigs[0].im - (-4.0)).abs() < 1e-10);
    assert!((eigs[1].re - (-3.0)).abs() < 1e-10 && (eigs[1].im - 4.0).abs() < 1e-10);
    assert!((eigs[2].re - (-1.0)).abs() < 1e-10 && eigs[2].im.abs() < 1e-10);
    assert!((eigs[3].re - 2.0).abs() < 1e-10 && eigs[3].im.abs() < 1e-10);

    // Symmetric Jacobi eigensolver
    let sym = vec![2.0, 1.0, 1.0, 2.0];
    let (mut vals, _) = sym_eigen(2, &sym).unwrap();
    vals.sort_by(|a, b| a.total_cmp(b));
    assert!((vals[0] - 1.0).abs() < 1e-12);
    assert!((vals[1] - 3.0).abs() < 1e-12);
}
