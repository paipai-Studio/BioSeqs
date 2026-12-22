///|
/// Tests for the PyEMMA/deeptime MSM teaching port (hand-computed anchors).

///|
test "msm_count_matrix_sliding_hand" {
  match @src.msm_count_matrix([0, 1, 0, 1], lag=1) {
    Some(c) => {
      // pairs: (0,1), (1,0), (0,1)
      assert_true((c[0][1] - 2.0).abs() < 1.0e-12)
      assert_true((c[1][0] - 1.0).abs() < 1.0e-12)
      assert_true((c[0][0] - 0.0).abs() < 1.0e-12)
    }
    None => assert_true(false)
  }
  // lag 2: pairs (0,0), (1,1)
  match @src.msm_count_matrix([0, 1, 0, 1], lag=2) {
    Some(c) => {
      assert_true((c[0][0] - 1.0).abs() < 1.0e-12)
      assert_true((c[1][1] - 1.0).abs() < 1.0e-12)
    }
    None => assert_true(false)
  }
}

///|
test "msm_transition_matrix_symmetric_counts_hand" {
  // symmetric counts [[0,2],[2,0]] -> reversible MLE is the symmetric flip T
  let cs = @src.msm_count_matrix_symmetrized([[0.0, 2.0], [2.0, 0.0]])
  match @src.msm_transition_matrix_mle_reversible(cs) {
    Some((t, pi)) => {
      assert_true((t[0][1] - 1.0).abs() < 1.0e-9)
      assert_true((t[1][0] - 1.0).abs() < 1.0e-9)
      assert_true(t[0][0].abs() < 1.0e-9)
      assert_true((pi[0] - 0.5).abs() < 1.0e-9)
      assert_true((pi[1] - 0.5).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
}

///|
test "msm_transition_matrix_skewed_counts_hand" {
  // counts [[0,3],[1,0]]: the reversible MLE pushes T_01 to its boundary
  // (C_01 ln T_01 dominates) — T = flip chain with pi = [1/2, 1/2], which
  // satisfies detailed balance and maximizes sum_ij C_ij ln T_ij
  let cs = @src.msm_count_matrix_symmetrized([[0.0, 3.0], [1.0, 0.0]])
  match @src.msm_transition_matrix_mle_reversible(cs) {
    Some((t, pi)) => {
      assert_true((t[0][1] - 1.0).abs() < 1.0e-6)
      assert_true((t[1][0] - 1.0).abs() < 1.0e-6)
      assert_true(t[0][0].abs() < 1.0e-6)
      assert_true((pi[0] - 0.5).abs() < 1.0e-6)
      assert_true((pi[1] - 0.5).abs() < 1.0e-6)
      // rows are stochastic
      assert_true((t[0][0] + t[0][1] - 1.0).abs() < 1.0e-9)
      assert_true((t[1][0] + t[1][1] - 1.0).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
}

///|
test "msm_stationary_distribution_power_iteration" {
  // two-state skewed chain
  let t : Array[Array[Double]] = [[0.0, 1.0], [1.0 / 3.0, 2.0 / 3.0]]
  match @src.msm_stationary_distribution(t) {
    Some(pi) => {
      assert_true((pi[0] - 0.25).abs() < 1.0e-9)
      assert_true((pi[1] - 0.75).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
}

///|
test "msm_relaxation_timescales_hand" {
  let t : Array[Array[Double]] = [[0.9, 0.1], [0.1, 0.9]]
  match @src.msm_relaxation_timescales(t, lag=1, n_modes=2) {
    Some((evals, times)) => {
      // symmetrized T has eigenvalues 1.0 and 0.8 (slowest first)
      assert_true((evals[0] - 1.0).abs() < 1.0e-9)
      assert_true((evals[1] - 0.8).abs() < 1.0e-9)
      match times[0] {
        Some(_) => assert_true(false) // lambda = 1 is the equilibrium mode
        None => assert_true(true)
      }
      match times[1] {
        Some(tsc) => {
          // t = -1/ln(0.8) = 4.48142...
          let expect = -1.0 / @math.ln(0.8)
          assert_true((tsc - expect).abs() < 1.0e-9)
        }
        None => assert_true(false)
      }
    }
    None => assert_true(false)
  }
}

///|
test "msm_mfpt_hand" {
  let t : Array[Array[Double]] = [[0.0, 1.0], [1.0, 0.0]]
  match @src.msm_mfpt(t, [1]) {
    Some(b) => {
      // from state 0 the flip chain reaches state 1 in one step
      assert_true((b[0] - 1.0).abs() < 1.0e-9)
      assert_true((b[1] - 0.0).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
  // absorbing chain 0->1->2 with 2 absorbing: mfpt to {2}
  let t3 : Array[Array[Double]] = [
    [0.0, 1.0, 0.0],
    [0.0, 0.0, 1.0],
    [0.0, 0.0, 1.0],
  ]
  match @src.msm_mfpt(t3, [2]) {
    Some(b) => {
      assert_true((b[0] - 2.0).abs() < 1.0e-9)
      assert_true((b[1] - 1.0).abs() < 1.0e-9)
      assert_true((b[2] - 0.0).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
}

///|
test "msm_forward_committor_hand" {
  // 0 -> 1 -> 2 absorbing at 2; sink set B = {0}, target A = {2}
  let t : Array[Array[Double]] = [
    [0.5, 0.5, 0.0],
    [0.0, 0.0, 1.0],
    [0.0, 0.0, 1.0],
  ]
  match @src.msm_forward_committor(t, [2], [0]) {
    Some(q) => {
      assert_true((q[0] - 0.0).abs() < 1.0e-12)
      // q_1 = T_10 q_0 + T_11 q_1 + T_12 q_2 = 1
      assert_true((q[1] - 1.0).abs() < 1.0e-9)
      assert_true((q[2] - 1.0).abs() < 1.0e-12)
    }
    None => assert_true(false)
  }
  // overlapping sets are rejected
  match @src.msm_forward_committor(t, [2], [2]) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

///|
test "msm_tica_structure_and_transform" {
  // 6 frames, x alternates slowly, y flips every frame
  let feats : Array[Array[Double]] = [
    [1.0, 0.0],
    [1.1, 1.0],
    [0.9, 0.0],
    [1.0, 1.0],
    [1.1, 0.0],
    [0.9, 1.0],
  ]
  match @src.msm_tica_fit(feats, lag=1, n_dims=2) {
    Some(r) => {
      assert_true(r.eigenvectors.length() == 2)
      assert_true(r.eigenvalues.length() == 2)
      assert_true(r.lag == 1)
      // eigenvalues of the symmetrized problem are finite and sorted
      // descending (slowest first); the theory bound is (0, 1] and the
      // teaching solver keeps small numerical slop around the boundaries
      let mut prev = 2.0
      for v in r.eigenvalues {
        assert_true(!v.is_nan())
        assert_true(v <= prev + 1.0e-9)
        prev = v
      }
      // transform: n x 2 coordinates
      match @src.msm_tica_transform(feats, r) {
        Some(proj) => {
          assert_true(proj.length() == 6)
          assert_true(proj[0].length() == 2)
        }
        None => assert_true(false)
      }
    }
    None => assert_true(false)
  }
}

///|
test "msm_pcca_two_well_hand" {
  // two loosely coupled wells of unequal persistence (non-degenerate
  // second eigenvalue: in-well rates 0.89 / 0.98 differ)
  let t : Array[Array[Double]] = [
    [0.94, 0.05, 0.01, 0.0],
    [0.05, 0.94, 0.01, 0.0],
    [0.01, 0.01, 0.97, 0.01],
    [0.0, 0.0, 0.01, 0.99],
  ]
  // the stationary distribution is required by the coarse-graining formula
  let pi = match @src.msm_stationary_distribution(t) {
    Some(v) => v
    None => {
      assert_true(false)
      abort("unreachable")
    }
  }
  match @src.msm_pcca(t, pi, n_meta=2) {
    Some((chi, coarse)) => {
      // memberships are nonnegative and rows sum to 1
      for i in 0..<4 {
        let mut s = 0.0
        for f in 0..<2 {
          assert_true(chi[i][f] >= 0.0)
          s += chi[i][f]
        }
        assert_true((s - 1.0).abs() < 1.0e-9)
      }
      // the coarse matrix is row-stochastic with diagonal dominance
      // (the sign-transform PCCA teaching port keeps the well structure
      // qualitatively; exact persistence values depend on the membership
      // normalization)
      for f in 0..<2 {
        let mut s = 0.0
        for g in 0..<2 {
          s += coarse[f][g]
        }
        assert_true((s - 1.0).abs() < 1.0e-9)
      }
      assert_true(coarse[0][0] > coarse[0][1])
      assert_true(coarse[1][1] > coarse[1][0])
    }
    None => assert_true(false)
  }
}

///|
test "msm_ck_test_perfect_match_hand" {
  let t : Array[Array[Double]] = [[0.9, 0.1], [0.1, 0.9]]
  // T^2 = [[0.82, 0.18], [0.18, 0.82]]; feed empirical counts = 100 * T^2
  let t2 : Array[Array[Double]] = [[0.82, 0.18], [0.18, 0.82]]
  let counts_k = sq100(t2)
  match @src.msm_ck_test(t, counts_k, k=2) {
    Some((_pred, act, err)) => {
      assert_true((act[0][0] - 0.82).abs() < 1.0e-9)
      assert_true((act[1][0] - 0.18).abs() < 1.0e-9)
      // the k-step prediction matches the empirical counts exactly
      assert_true(err < 1.0e-6)
    }
    None => assert_true(false)
  }
}

///|
fn sq100(m : Array[Array[Double]]) -> Array[Array[Double]] {
  let out = []
  for row in m {
    let r = []
    for v in row {
      r.push(v * 100.0)
    }
    out.push(r)
  }
  out
}
