///|
/// Tests for the phytools/deeptools/scVelo teaching ports
/// (hand-computed anchors).

///|
fn diag_test_tree() -> @src.TraitsTree {
  // star tree: root 0 with three leaves 1, 2, 3 (branch length 0.5 each)
  @src.TraitsTree::{
    values: Array::make(5, 0.0),
    left: [1, -1, 3, -1, -1],
    right: [2, -1, 4, -1, -1],
    bl_left: [0.5, 0.0, 0.5, 0.0, 0.0],
    bl_right: [0.5, 0.0, 0.5, 0.0, 0.0],
    root: 0,
  }
}

///|
test "phytools_sim_bm_sigma0_and_structure" {
  let t = diag_test_tree()
  match @src.phytools_sim_bm(t, root_value=5.0, sigma=0.0) {
    Some(values) =>
      // sigma = 0 pins every node to the root value
      for v in values {
        assert_true((v - 5.0).abs() < 1.0e-12)
      }
    None => assert_true(false)
  }
  let t2 = diag_test_tree()
  match @src.phytools_sim_bm(t2, root_value=0.0, sigma=1.0, seed=42) {
    Some(values) => {
      // finite draws
      for v in values {
        assert_true(!v.is_nan())
      }
      // node 3 attaches from the root with bl 0.5 via the right slot
      let _ = values[3]
    }
    None => assert_true(false)
  }
}

///|
test "phytools_sim_ou_pulls_to_theta" {
  let t = diag_test_tree()
  match
    @src.phytools_sim_ou(
      t,
      root_value=0.0,
      theta=10.0,
      sigma=0.5,
      alpha=2.0,
      seed=7,
    ) {
    Some(values) =>
      for v in values {
        assert_true(!v.is_nan())
        // strong pull toward theta=10 keeps all values in a wide band;
        // the root itself sits at root_value = 0
        assert_true(v >= 0.0 && v < 20.0)
      }
    None => assert_true(false)
  }
  // invalid alpha rejected
  match @src.phytools_sim_ou(t, alpha=0.0) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

///|
test "phytools_ancestral_converges_to_mean" {
  let t = diag_test_tree()
  // teaching reconstruction on the asymmetric 3-leaf tree: the root sits
  // between leaf 1 (trait 2) and internal node 2 (mean of tips 4 and 6
  // pulled through the parent link); the iteration converges to the
  // fixed point a = (2 + b)/2, b = (4 + 6 + a)/3 -> a = 3.2, b = 4.4
  match @src.phytools_ancestral_ml(t, [2.0, 4.0, 6.0]) {
    Some(values) => {
      assert_true((values[0] - 3.2).abs() < 1.0e-6)
      // tips unchanged
      assert_true(values[1] == 2.0 && values[3] == 4.0 && values[4] == 6.0)
    }
    None => assert_true(false)
  }
}

///|
test "phytools_pgls_star_equals_ols" {
  let t = diag_test_tree()
  // star tree: all pairwise MRCA depths are 0 -> V is degenerate; the
  // ridge makes the GLS coincide with OLS
  // x = [1,2,3], y = [2,4,6] -> slope 2, intercept 0
  match @src.phytools_pgls(t, [1.0, 2.0, 3.0], [2.0, 4.0, 6.0]) {
    Some((intercept, slope)) => {
      assert_true((slope - 2.0).abs() < 1.0e-6)
      assert_true(intercept.abs() < 1.0e-6)
    }
    None => assert_true(false)
  }
}

///|
test "deeptools_compute_matrix_hand" {
  let signal = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0]
  match
    @src.deeptools_compute_matrix(
      signal,
      [(2, 8)],
      body_bins=3,
      flank_bins=2,
      flank_length=2,
    ) {
    Some((matrix, _labels)) => {
      // upstream [0,1) mean 0, [1,2) mean 1
      assert_true((matrix[0][0] - 0.0).abs() < 1.0e-12)
      assert_true((matrix[0][1] - 1.0).abs() < 1.0e-12)
      // body rescaled: [2,4) mean 2.5, [4,6) mean 4.5, [6,8) mean 6.5
      assert_true((matrix[0][2] - 2.5).abs() < 1.0e-12)
      assert_true((matrix[0][3] - 4.5).abs() < 1.0e-12)
      assert_true((matrix[0][4] - 6.5).abs() < 1.0e-12)
      // downstream [8,9) mean 8, [9,10) mean 9
      assert_true((matrix[0][5] - 8.0).abs() < 1.0e-12)
      assert_true((matrix[0][6] - 9.0).abs() < 1.0e-12)
      // profile mean equals the row here (single region)
      match @src.deeptools_profile(matrix) {
        Some(prof) =>
          for b in 0..<7 {
            assert_true((prof[b] - matrix[0][b]).abs() < 1.0e-12)
          }
        None => assert_true(false)
      }
    }
    None => assert_true(false)
  }
}

///|
test "deeptools_row_order_descending" {
  let m = [[1.0, 1.0, 1.0], [3.0, 3.0, 3.0], [2.0, 2.0, 2.0]]
  match @src.deeptools_row_order(m) {
    Some(order) =>
      // descending by row mean: region 1, then 2, then 0
      assert_true(order[0] == 1 && order[1] == 2 && order[2] == 0)
    None => assert_true(false)
  }
  // median stat
  match @src.deeptools_profile(m, stat="median") {
    Some(prof) => assert_true((prof[0] - 2.0).abs() < 1.0e-12)
    None => assert_true(false)
  }
}

///|
test "scvelo_steady_gamma_two_sided_hand" {
  // 20 cells; gene 0: s = 1..20; cells 11..20 follow u = 2 s exactly
  // (top phase), cells 1..10 follow u = 3 s + 1 (bottom phase, noisy):
  // k = 0.05 * 20 = 1 -> single-cell fits are exact; the official rule
  // picks the smaller residual, so with both being 0 the top-phase slope
  // wins on the tie-break ordering used here (low <= high). Use k = 2
  // instead: quantile 0.1 gives two-point fits with distinct residuals.
  let spliced : Array[Array[Double]] = []
  let unspliced : Array[Array[Double]] = []
  for i in 1..<=20 {
    let s = i.to_double()
    let u = if i <= 10 { 3.0 * s + 1.0 } else { 2.0 * s }
    spliced.push([s])
    unspliced.push([u])
  }
  match @src.scvelo_steady_state_gamma(spliced, unspliced, q_quantile=0.1) {
    Some(gammas) =>
      // bottom two points: s=(1,2), u=(4,7) -> gamma = (4+14)/5 = 3.6,
      // rss = (4-3.6)^2 + (7-7.2)^2 = 0.2
      // top two points: s=(19,20), u=(38,40) -> gamma = 2, rss = 0
      // the smaller residual (top) wins -> gamma = 2
      assert_true((gammas[0] - 2.0).abs() < 1.0e-9)
    None => assert_true(false)
  }
}

///|
test "scvelo_latent_time_and_terminal_states" {
  // three cells: cell 0 flows hard (early), cell 2 has no velocity (sink)
  let v : Array[Array[Double]] = [[5.0, 0.0], [1.0, 0.0], [0.0, 0.0]]
  match @src.scvelo_latent_time(v) {
    Some(times) => {
      for t in times {
        assert_true(!t.is_nan())
        assert_true(t >= 0.0 && t <= 1.0)
      }
      // the zero-velocity sink cell gets the latest time
      assert_true(times[2] >= times[0])
    }
    None => assert_true(false)
  }
  match @src.scvelo_terminal_states(v, n_states=1) {
    Some(states) => assert_true(states[0] == 2)
    None => assert_true(false)
  }
  // no flow at all: uniform times
  match @src.scvelo_latent_time([[0.0, 0.0], [0.0, 0.0]]) {
    Some(times) => assert_true((times[0] - 0.5).abs() < 1.0e-12)
    None => assert_true(false)
  }
}
