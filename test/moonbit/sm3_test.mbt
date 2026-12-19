///|
/// Tests for the family GEE / QIC teaching ports (hand-computed
/// anchors).

///|
test "sm_gee_poisson_independence_glm_hand" {
  // independence Poisson GEE = Poisson GLM IRLS: single log-linked
  // column x=[1,2,3], y=[1,2,3] solves sum x (y - exp(beta x)) = 0,
  // i.e. 3t^3 + 2t^2 + t = 14 with t = exp(beta) -> t = 1.4182798,
  // beta = 0.3494447492; one observation per cluster keeps the
  // sandwich non-degenerate
  match
    @src.sm_gee_fit_family(
      [1.0, 2.0, 3.0],
      [[1.0], [2.0], [3.0]],
      [1, 2, 3],
      family=Poisson,
      working=Independence,
    ) {
    Some(r) => {
      assert_true((r.beta[0] - 0.3494447492).abs() < 1.0e-8)
      assert_true(r.scale == 1.0)
      let t = @math.exp(r.beta[0])
      // mu_i = exp(beta x_i) = t^{x_i}
      assert_true((r.mu[0] - @math.pow(t, 1.0)).abs() < 1.0e-6)
      assert_true((r.mu[1] - @math.pow(t, 2.0)).abs() < 1.0e-6)
      assert_true((r.mu[2] - @math.pow(t, 3.0)).abs() < 1.0e-6)
      assert_true(r.bse_robust[0] > 0.0)
      assert_true(r.bse_naive[0] > 0.0)
    }
    None => assert_true(false)
  }
}

///|
test "sm_gee_binomial_convergence_bounds" {
  // logit Binomial GEE on the alternating (non-separable) binary
  // profile y=[1,0,1,0]: the fit converges (iterations 10 vs 40
  // agree), means stay strictly inside (0,1), the official scale=1
  // default holds and the slope stays bounded
  let fit10 = @src.sm_gee_fit_family(
    [1.0, 0.0, 1.0, 0.0],
    [[1.0, 1.0], [1.0, 2.0], [1.0, 3.0], [1.0, 4.0]],
    [1, 1, 2, 2],
    family=Binomial,
    working=Independence,
    max_iter=10,
  )
  let fit40 = @src.sm_gee_fit_family(
    [1.0, 0.0, 1.0, 0.0],
    [[1.0, 1.0], [1.0, 2.0], [1.0, 3.0], [1.0, 4.0]],
    [1, 1, 2, 2],
    family=Binomial,
    working=Independence,
    max_iter=40,
  )
  match (fit10, fit40) {
    (Some(a), Some(b)) => {
      assert_true((a.beta[0] - b.beta[0]).abs() < 1.0e-4)
      assert_true((a.beta[1] - b.beta[1]).abs() < 1.0e-4)
      assert_true(b.beta[1].abs() < 5.0)
      assert_true(b.scale == 1.0)
      for i in 0..<4 {
        assert_true(b.mu[i] > 0.01 && b.mu[i] < 0.99)
      }
    }
    _ => assert_true(false)
  }
}

///|
test "sm_gee_gaussian_family_equivalence" {
  // the Gaussian family path must reproduce the original Gaussian GEE
  // fit exactly (same score/information algebra); both fits run at
  // the same tight tolerance
  let y : Array[Double] = [1.0, 3.0, 2.0, 5.0]
  let x : Array[Array[Double]] = [
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 3.0],
    [1.0, 4.0],
  ]
  match
    (
      @src.sm_gee_fit(y, x, [1, 1, 2, 2], working=Exchangeable),
      @src.sm_gee_fit_family(
        y,
        x,
        [1, 1, 2, 2],
        family=Gaussian,
        working=Exchangeable,
        ctol=1.0e-10,
      ),
    ) {
    (Some(a), Some(b)) => {
      assert_true((a.beta[0] - b.beta[0]).abs() < 1.0e-9)
      assert_true((a.beta[1] - b.beta[1]).abs() < 1.0e-9)
      assert_true((a.scale - b.scale).abs() < 1.0e-9)
      assert_true((a.bse_robust[1] - b.bse_robust[1]).abs() < 1.0e-9)
      assert_true((a.bse_naive[1] - b.bse_naive[1]).abs() < 1.0e-9)
    }
    _ => assert_true(false)
  }
}

///|
test "sm_gee_qic_gaussian_hand" {
  // x=[1,2,3], y=[1,3,4]: beta = (-1/3, 3/2), mu = (7/6, 8/3, 25/6)
  // Gaussian QL = int_y^mu (y-t) dt = -1/72, -1/18, -1/72 -> -1/12
  // naive = (1/6) B with B = [[7/3,-1],[-1,1/2]]; robust sandwich
  // trace(naive^-1 robust) = 1/2 (hand-computed)
  // qic = -2(-1/12) + 2(1/2) = 7/6; qicu = 1/6 + 4 = 25/6
  let naive = [[7.0 / 18.0, -1.0 / 6.0], [-1.0 / 6.0, 1.0 / 12.0]]
  let robust = [[2.0 / 27.0, -1.0 / 36.0], [-1.0 / 36.0, 1.0 / 72.0]]
  match
    @src.sm_gee_qic(
      [1.0, 3.0, 4.0],
      [7.0 / 6.0, 8.0 / 3.0, 25.0 / 6.0],
      family=Gaussian,
      naive~,
      robust~,
    ) {
    Some((ql, qic, qicu)) => {
      assert_true((ql - -1.0 / 12.0).abs() < 1.0e-9)
      assert_true((qic - 7.0 / 6.0).abs() < 1.0e-9)
      assert_true((qicu - 25.0 / 6.0).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
}

///|
test "sm_gee_qic_poisson_hand" {
  // Poisson QL: y=2 to mu=2 integrates to zero; y=0 to mu=1 gives
  // int_0^1 (0-t)/t dt = -1 -> ql = -1
  // qic = 2 + 2 trace([[2]]) with naive=[[0.5]] -> 2 + 8 = 10
  // qicu = 2 + 2*1 = 4
  match
    @src.sm_gee_qic([2.0, 0.0], [2.0, 1.0], family=Poisson, naive=[[0.5]], robust=[
      [2.0],
    ]) {
    Some((ql, qic, qicu)) => {
      assert_true((ql - -1.0).abs() < 1.0e-9)
      assert_true((qic - 10.0).abs() < 1.0e-9)
      assert_true((qicu - 4.0).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
}

///|
test "sm_gee_unstructured_matches_exchangeable" {
  // two clusters of two: the single position pair (0,1) collects the
  // same standardized residual products as the exchangeable estimate,
  // so alpha must agree exactly and beta stays close
  let y : Array[Double] = [1.0, 3.0, 2.0, 5.0]
  let x : Array[Array[Double]] = [
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 3.0],
    [1.0, 4.0],
  ]
  match
    (
      @src.sm_gee_fit(y, x, [1, 1, 2, 2], working=Exchangeable),
      @src.sm_gee_fit(y, x, [1, 1, 2, 2], working=Unstructured),
    ) {
    (Some(a), Some(b)) => {
      assert_true((a.alpha - b.alpha).abs() < 1.0e-9)
      assert_true((a.beta[1] - b.beta[1]).abs() < 1.0e-6)
      assert_true(b.bse_robust[1] > 0.0)
    }
    _ => assert_true(false)
  }
}

///|
test "sm_gee_stationary_lag_table" {
  // two clusters of three: the Stationary structure estimates one
  // correlation per lag depth and keeps the fit well-behaved
  match
    @src.sm_gee_fit(
      [1.0, 2.4, 3.1, 2.0, 3.2, 4.3],
      [[1.0, 1.0], [1.0, 2.0], [1.0, 3.0], [1.0, 1.0], [1.0, 2.0], [1.0, 3.0]],
      [1, 1, 1, 2, 2, 2],
      working=Stationary,
      max_iter=30,
    ) {
    Some(r) => {
      assert_true(r.n_iter >= 1)
      assert_true(r.alpha.abs() <= 0.95)
      for a in 0..<2 {
        assert_true(r.bse_robust[a] > 0.0)
        assert_true(r.bse_robust[a].is_finite())
      }
    }
    None => assert_true(false)
  }
}

///|
test "sm_gee_bc0_mancl_derouen" {
  // the Mancl-DeRouen correction rescales each cluster's sandwich
  // contribution through (I - H)^{-1} on the raw residuals (official
  // _bc_covmat): the result stays finite and positive on this
  // balanced two-cluster design
  match
    @src.sm_gee_fit(
      [1.0, 3.0, 2.0, 5.0],
      [[1.0, 1.0], [1.0, 2.0], [1.0, 3.0], [1.0, 4.0]],
      [1, 1, 2, 2],
      working=Exchangeable,
      cov_bc0=true,
    ) {
    Some(r) => {
      assert_true(r.bse_bc0.length() == 2)
      assert_true(r.bse_bc0[1] > 0.0)
      assert_true(r.bse_bc0[1].is_finite())
      assert_true(r.bse_bc0[0] > 0.0)
      assert_true(r.bse_bc0[0].is_finite())
    }
    None => assert_true(false)
  }
  // the family path shares the same bc0 helper
  match
    @src.sm_gee_fit_family(
      [1.0, 3.0, 2.0, 5.0],
      [[1.0, 1.0], [1.0, 2.0], [1.0, 3.0], [1.0, 4.0]],
      [1, 1, 2, 2],
      family=Gaussian,
      working=Exchangeable,
      cov_bc0=true,
      ctol=1.0e-10,
    ) {
    Some(r) => {
      assert_true(r.bse_bc0[1] > 0.0)
      assert_true(r.bse_bc0[1].is_finite())
    }
    None => assert_true(false)
  }
}
