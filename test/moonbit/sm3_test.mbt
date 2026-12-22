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

///|
test "sm_gee_offset_gaussian_hand" {
  // offset absorbs the additive term: y = 3x + off with X = [1, x]
  // has the exact GEE solution beta = (0, 3) with zero residuals, so
  // any working structure keeps it (Independence here)
  let y : Array[Double] = [3.0, 7.0, 9.0, 13.0]
  let x : Array[Array[Double]] = [
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 3.0],
    [1.0, 4.0],
  ]
  match @src.sm_gee_fit(y, x, [1, 1, 2, 2], offset=Some([0.0, 1.0, 0.0, 1.0])) {
    Some(r) => {
      assert_true(r.beta[0].abs() < 1.0e-8)
      assert_true((r.beta[1] - 3.0).abs() < 1.0e-8)
    }
    None => assert_true(false)
  }
  // wrong-length offset is rejected
  assert_true(
    @src.sm_gee_fit(y, x, [1, 1, 2, 2], offset=Some([0.0, 1.0])) is None,
  )
}

///|
test "sm_gee_exposure_poisson_hand" {
  // y = exposure * exp(0.5 x) is fit exactly by the log-linked
  // Poisson GEE with eta = beta x + log(exposure): the residuals
  // vanish at beta = 0.5
  let y : Array[Double] = [
    2.0 * @math.exp(0.5),
    3.0 * @math.exp(1.0),
    2.0 * @math.exp(0.5),
    3.0 * @math.exp(1.0),
  ]
  let x : Array[Array[Double]] = [[1.0], [2.0], [1.0], [2.0]]
  match
    @src.sm_gee_fit_family(
      y,
      x,
      [1, 1, 2, 2],
      family=Poisson,
      exposure=Some([2.0, 3.0, 2.0, 3.0]),
    ) {
    Some(r) => assert_true((r.beta[0] - 0.5).abs() < 1.0e-6)
    None => assert_true(false)
  }
  // non-positive exposure is rejected
  assert_true(
    @src.sm_gee_fit_family(
      y,
      x,
      [1, 1, 2, 2],
      family=Poisson,
      exposure=Some([0.0, 3.0, 2.0, 3.0]),
    )
    is None,
  )
}

///|
test "sm_gee_weights_gaussian_hand" {
  // case weights follow the official solve convention (w enters the
  // solve right-hand sides): the Independence Gaussian solution is
  // the weighted LS beta = (X'WX)^{-1} X'Wy with
  // X'WX = [[5,11],[11,31]], X'Wy = (14, 40) -> beta = (-3/17, 23/17)
  // and the official weighted Pearson scale
  // scale = Σw r² N/(Σw (N−p)) = (102/289)·4/10 = 204/1445
  let y : Array[Double] = [1.0, 3.0, 4.0, 5.0]
  let x : Array[Array[Double]] = [
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 3.0],
    [1.0, 4.0],
  ]
  match
    @src.sm_gee_fit(y, x, [1, 1, 2, 2], weights=Some([2.0, 1.0, 1.0, 1.0])) {
    Some(r) => {
      assert_true((r.beta[0] - -3.0 / 17.0).abs() < 1.0e-8)
      assert_true((r.beta[1] - 23.0 / 17.0).abs() < 1.0e-8)
      assert_true((r.scale - 204.0 / 1445.0).abs() < 1.0e-10)
      assert_true(r.bse_robust[1] > 0.0)
    }
    None => assert_true(false)
  }
}

///|
test "sm_gee_ar1_time_default_equivalence" {
  // the official Autoregressive default time is the within-cluster
  // position, so an explicit grid time = [0,1,2,3] must reproduce the
  // no-time fit exactly (alpha, beta and the robust bse); a different
  // time geometry stays inside the clamp and keeps the fit finite
  let y : Array[Double] = [1.0, 2.4, 3.1, 5.0, 2.0, 3.2, 4.3, 6.1]
  let x : Array[Array[Double]] = [
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 3.0],
    [1.0, 4.0],
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 3.0],
    [1.0, 4.0],
  ]
  match
    (
      @src.sm_gee_fit(y, x, [1, 1, 1, 1, 2, 2, 2, 2], working=Ar1),
      @src.sm_gee_fit(
        y,
        x,
        [1, 1, 1, 1, 2, 2, 2, 2],
        working=Ar1,
        time=Some([0.0, 1.0, 2.0, 3.0, 0.0, 1.0, 2.0, 3.0]),
      ),
    ) {
    (Some(a), Some(b)) => {
      assert_true((a.alpha - b.alpha).abs() < 1.0e-9)
      assert_true((a.beta[1] - b.beta[1]).abs() < 1.0e-9)
      assert_true((a.bse_robust[1] - b.bse_robust[1]).abs() < 1.0e-9)
    }
    _ => assert_true(false)
  }
  match
    @src.sm_gee_fit(
      y,
      x,
      [1, 1, 1, 1, 2, 2, 2, 2],
      working=Ar1,
      time=Some([0.0, 2.0, 4.0, 6.0, 0.0, 2.0, 4.0, 6.0]),
    ) {
    Some(r) => {
      // the official nogrid bracket keeps the dependence parameter in
      // [0, 1 - 1e-6); the teaching clamp is gone, so the raw estimate
      // may exceed the old 0.95 cap on strongly correlated data
      assert_true(r.alpha >= 0.0 && r.alpha < 1.0)
      assert_true(r.beta[1].is_finite())
      assert_true(r.bse_robust[1] > 0.0)
    }
    None => assert_true(false)
  }
}

///|
test "sm_gee_nested_variance_components" {
  // distinct labels per observation leave the level columns without
  // support: the active-column design keeps only the intercept, so
  // vcomp[1..] are exactly zero; shared labels with a strong level
  // effect push the level component above the residual component
  let x : Array[Array[Double]] = [
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 3.0],
    [1.0, 4.0],
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 3.0],
    [1.0, 4.0],
  ]
  match
    @src.sm_gee_fit_family(
      [1.0, 2.4, 3.1, 5.0, 2.0, 3.2, 4.3, 6.1],
      x,
      [1, 1, 1, 1, 2, 2, 2, 2],
      working=Nested,
      dep_data=Some([[1], [2], [3], [4], [5], [6], [7], [8]]),
    ) {
    Some(r) => {
      assert_true(r.vcomp.length() == 2)
      assert_true(r.vcomp[1] == 0.0)
      assert_true(r.vcomp[0] >= 0.0)
    }
    None => assert_true(false)
  }
  match
    @src.sm_gee_fit_family(
      [5.0, 5.1, 1.0, 1.1, 7.0, 7.1, 2.0, 2.1],
      [
        [1.0, 1.0],
        [1.0, -1.0],
        [1.0, -1.0],
        [1.0, 1.0],
        [1.0, 1.0],
        [1.0, -1.0],
        [1.0, -1.0],
        [1.0, 1.0],
      ],
      [1, 1, 1, 1, 2, 2, 2, 2],
      working=Nested,
      dep_data=Some([[1], [1], [2], [2], [1], [1], [2], [2]]),
    ) {
    Some(r) => {
      assert_true(r.vcomp.length() == 2)
      assert_true(r.vcomp[0] >= 0.0)
      assert_true(r.vcomp[1] > r.vcomp[0])
      assert_true(r.bse_robust[1] > 0.0)
    }
    None => assert_true(false)
  }
  // missing dep_data is rejected
  assert_true(
    @src.sm_gee_fit_family(
      [1.0, 2.4, 3.1, 5.0, 2.0, 3.2, 4.3, 6.1],
      x,
      [1, 1, 1, 1, 2, 2, 2, 2],
      working=Nested,
    )
    is None,
  )
}

///|
test "sm_gee_gor_binomial_perfect" {
  // perfectly associated binary clusters: the observed 2x2 tables pool
  // to [[2,0],[0,2]] whose zero cells make the raw pooled odds ratio
  // NaN upstream (ln(0) = −inf, var = inf, 0·inf = NaN), and the
  // official isfinite reset then keeps dep_params at exactly 1 — no
  // smoothing, no clamping, the fit runs with an independence-like
  // odds ratio of 1, the means stay in (0,1) and the sandwich is
  // non-degenerate
  let y : Array[Double] = [1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0]
  let x : Array[Array[Double]] = [
    [1.0],
    [1.0],
    [1.0],
    [1.0],
    [1.0],
    [1.0],
    [1.0],
    [1.0],
  ]
  match
    @src.sm_gee_fit_family(
      y,
      x,
      [1, 1, 2, 2, 3, 3, 4, 4],
      family=Binomial,
      working=GlobalOddsRatio,
    ) {
    Some(r) => {
      assert_true(r.alpha == 1.0)
      for i in 0..<8 {
        assert_true(r.mu[i] > 0.0 && r.mu[i] < 1.0)
      }
      assert_true(r.bse_robust[0] > 0.0)
    }
    None => assert_true(false)
  }
  // GlobalOddsRatio needs the Binomial family, and the Gaussian
  // identity path rejects it outright
  assert_true(
    @src.sm_gee_fit_family(
      y,
      x,
      [1, 1, 2, 2, 3, 3, 4, 4],
      family=Gaussian,
      working=GlobalOddsRatio,
    )
    is None,
  )
  assert_true(
    @src.sm_gee_fit(y, x, [1, 1, 2, 2, 3, 3, 4, 4], working=GlobalOddsRatio)
    is None,
  )
}

///|
test "sm_gee_score_test_hand" {
  // y = 2·x1 exactly on 3 clusters of 2 with x1 = (1,2) per cluster
  // and an intercept column: constraining beta1 = 0 fits beta0 = 3
  // (the mean), the unconstrained-space score at (3, 0) is (0, 3),
  // scale = 6/4, ncov1 = [[6,9],[9,15]], cmat/scale² = [[0,0],[0,4/3]]
  // and every cross term vanishes, so score_cov = 4/3 and the
  // statistic is (3/1.5)²·(4/3)⁻¹ = 3 with df = 1, whose exact upper
  // tail is erfc(√1.5) = 0.08326451666355036 (the official
  // 1 − chi2.cdf(3, 1); the Wilson-Hilferty approximation gave 0.0793)
  // Constraining beta0 = 0 instead leaves zero residuals, so the
  // score vanishes and the statistic is exactly 0 with p = 1
  let y : Array[Double] = [2.0, 4.0, 2.0, 4.0, 2.0, 4.0]
  let x : Array[Array[Double]] = [
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 1.0],
    [1.0, 2.0],
  ]
  let groups : Array[Int32] = [1, 1, 2, 2, 3, 3]
  match @src.sm_gee_score_test(y, x, groups, lhs=[[0.0, 1.0]], rhs=[0.0]) {
    Some((stat, df, pv)) => {
      assert_true((stat - 3.0).abs() < 1.0e-8)
      assert_true(df == 1)
      assert_true((pv - 0.08326451666355036).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
  // a perfect fit (y = 2·x1 exactly, zero residuals) makes the
  // Pearson scale vanish, so the teaching port rejects the degenerate
  // score test outright — the official block algebra would carry 0/0
  // through with no defined limit
  assert_true(
    @src.sm_gee_score_test(y, x, groups, lhs=[[1.0, 0.0]], rhs=[0.0]) is None,
  )
  // dependent lhs rows are rejected
  assert_true(
    @src.sm_gee_score_test(y, x, groups, lhs=[[1.0, 0.0], [2.0, 0.0]], rhs=[
      0.0, 0.0,
    ])
    is None,
  )
  // Unstructured is now supported (the association state travels
  // through the results object as the official cov_struct does): the
  // reduced fit puts the alternating residuals through the free
  // correlation table alpha = −1, whose singular working matrix is
  // recovered by the solve-side projection; the block algebra then
  // collapses to scov = B22 = 4/3 (the cluster x1 score vanishes) and
  // the statistic is (3/1.5)²·(4/3)⁻¹ = 3 exactly, with the exact
  // upper tail pv = erfc(√1.5)
  match
    @src.sm_gee_score_test(
      y,
      x,
      groups,
      lhs=[[0.0, 1.0]],
      rhs=[0.0],
      working=Unstructured,
    ) {
    Some((stat, df, pv)) => {
      assert_true((stat - 3.0).abs() < 1.0e-9)
      assert_true(df == 1)
      assert_true((pv - 0.0832645166634173).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
  // the Ar1 path shares the same machinery and the same degenerate
  // zero-residual rejection on this data
  assert_true(
    @src.sm_gee_score_test(
      y,
      x,
      groups,
      lhs=[[1.0, 0.0]],
      rhs=[0.0],
      working=Ar1,
    )
    is None,
  )
}

///|
test "sm_gee_alpha_unclamped_official" {
  // the association parameters are estimated unclamped (the official
  // updates never clamp dep_params; a singular or non-positive-definite
  // working covariance is recovered by the solve-side projection, the
  // official covariance_matrix_solve semantics), so the raw estimates
  // may exceed the former teaching cap of 0.95.
  // AR(1) on the strongly correlated panel: the raw estimate is
  // 0.9915152824763411 (bracket-bounded below 1) and the robust bse
  // shifts to 0.011786661858642404 from the clamped-era values
  match
    @src.sm_gee_fit(
      [1.0, 2.4, 3.1, 5.0, 2.0, 3.2, 4.3, 6.1],
      [
        [1.0, 1.0],
        [1.0, 2.0],
        [1.0, 3.0],
        [1.0, 4.0],
        [1.0, 1.0],
        [1.0, 2.0],
        [1.0, 3.0],
        [1.0, 4.0],
      ],
      [1, 1, 1, 1, 2, 2, 2, 2],
      working=Ar1,
    ) {
    Some(r) => {
      // the AR(1) alpha is a golden-section minimizer over the IRLS
      // residual pairs (the official brent bracket) and the outer loop
      // stops on |Δβ| < ctol = 1e-8, so the reported value is only
      // reproducible to ~1e-8 across backends: the wasm-gc build lands
      // on 0.9915152824763411 while the JS build (Math.pow) lands on
      // 0.9915152787438077 (a 3.7e-9 gap), and shifting ctol over
      // 1e-6..1e-12 moves alpha by ~1e-7. A 1e-6 band still pins the
      // unclamped estimate (the former teaching cap 0.95 sits >0.04
      // away) while staying robust to this backend-specific ULP drift
      // instead of asserting to the optimizer's own precision.
      assert_true((r.alpha - 0.9915152824763411).abs() < 1.0e-6)
      assert_true(r.alpha < 1.0)
      // the robust bse is a downstream function of the same converged IRLS
      // solution (beta, scale and the association state), so it carries the
      // identical ~1e-7 backend drift budget: pin it in a 1e-6 band instead
      // of the optimizer's own 1e-8 precision so the CI JS build does not
      // trip on a sub-1e-9 ULP difference.
      assert_true((r.bse_robust[1] - 0.011786661858642404).abs() < 1.0e-6)
    }
    None => assert_true(false)
  }
  // negative exchangeable correlation y = 2x - 3 with an alternating
  // within-cluster perturbation: the OLS start beta = (-3, 2) leaves
  // residuals (+0.2, -0.2, -0.2, +0.2), so alpha = -0.08/(2*0.08) =
  // -0.5 and the robust bse is sqrt(0.08); the hand-computed beta
  // stays exactly (−3, 2)
  match
    @src.sm_gee_fit(
      [-0.8, 0.8, -1.2, 1.2],
      [[1.0, 1.0], [1.0, 2.0], [1.0, 1.0], [1.0, 2.0]],
      [1, 1, 2, 2],
      working=Exchangeable,
    ) {
    Some(r) => {
      assert_true((r.alpha - -0.5).abs() < 1.0e-9)
      assert_true((r.beta[1] - 2.0).abs() < 1.0e-9)
      assert_true((r.bse_robust[1] - 0.2828427124746199).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
  // positive exchangeable correlation: OLS beta = (3, 0.2), residuals
  // (-2, -2, 2, 2), alpha = 8/(2*8) = 0.5
  match
    @src.sm_gee_fit(
      [1.0, 1.2, 5.0, 5.2],
      [[1.0, 0.0], [1.0, 1.0], [1.0, 0.0], [1.0, 1.0]],
      [1, 1, 2, 2],
      working=Exchangeable,
    ) {
    Some(r) => {
      assert_true((r.alpha - 0.5).abs() < 1.0e-9)
      assert_true((r.beta[1] - 0.2).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
  // unstructured with a strong positional pattern on two clusters of
  // three: the free correlation estimates reach the non-positive-
  // definite region and the solve-side projection keeps the fit alive
  // with finite standard errors
  match
    @src.sm_gee_fit_family(
      [2.0, 2.0, 0.0, 4.0, 4.0, 2.0],
      [[1.0], [1.0], [1.0], [1.0], [1.0], [1.0]],
      [1, 1, 1, 2, 2, 2],
      family=Gaussian,
      working=Unstructured,
      max_iter=30,
    ) {
    Some(r) => {
      assert_true((r.alpha - 0.8042521494252178).abs() < 1.0e-9)
      assert_true((r.bse_robust[0] - 0.7071067811865476).abs() < 1.0e-9)
      assert_true(r.bse_robust[0].is_finite())
    }
    None => assert_true(false)
  }
}

///|
test "sm_gee_stationary_weights_official" {
  // the official Stationary.update_grid/update_nogrid carry no weights
  // handling at all: the lag correlation estimate stays unweighted
  // even under case weights, while the mean structure and the Pearson
  // scale keep them. The anchor recomputes the official unweighted
  // lag-1 formula from the reported means and scale,
  //   alpha_1 = Σ_c Σ_t r_std[c,t]·r_std[c,t+1] / (pairs · scale)
  // with r_std = y − mu (Gaussian identity: V = 1) and 6 lag-1 pairs
  // over three clusters of three, and matches the reported alpha; a
  // weighted estimate would break the identity because the weighted
  // pairs (1·2, 2·3, ... weights 1,3,2) are not what the formula sums
  let y : Array[Double] = [1.0, 2.5, 3.5, 2.0, 3.4, 4.6, 3.0, 4.2, 5.4]
  let x : Array[Array[Double]] = [
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 3.0],
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 3.0],
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 3.0],
  ]
  match
    @src.sm_gee_fit_family(
      y,
      x,
      [1, 1, 1, 2, 2, 2, 3, 3, 3],
      family=Gaussian,
      working=Stationary,
      weights=Some([1.0, 3.0, 2.0, 2.0, 1.0, 3.0, 3.0, 2.0, 1.0]),
    ) {
    Some(r) => {
      let rstd = Array::make(9, 0.0)
      for i in 0..<9 {
        rstd[i] = y[i] - r.mu[i]
      }
      let mut num = 0.0
      for c in 0..<3 {
        for t in 0..<2 {
          num += rstd[3 * c + t] * rstd[3 * c + t + 1]
        }
      }
      let alpha1 = num / (6.0 * r.scale)
      assert_true((alpha1 - r.alpha).abs() < 1.0e-4)
      // the weighted Pearson scale itself differs from the unweighted
      // one, confirming the weights still act on the mean/scale side
      let mut wsum = 0.0
      let mut ssq = 0.0
      for i in 0..<9 {
        wsum += [1.0, 3.0, 2.0, 2.0, 1.0, 3.0, 3.0, 2.0, 1.0][i]
        ssq += [1.0, 3.0, 2.0, 2.0, 1.0, 3.0, 3.0, 2.0, 1.0][i] *
          rstd[i] *
          rstd[i]
      }
      let scale_check = ssq * 9.0 / (wsum * 7.0)
      assert_true((r.scale - scale_check).abs() < 1.0e-8)
      assert_true(r.bse_robust[1].is_finite())
    }
    None => assert_true(false)
  }
}

///|
test "sm_gee_gor_unsmoothed_crude_one" {
  // four clusters (1,1),(1,0),(0,1),(0,0): the observed table pools to
  // [[1,1],[1,1]] and the raw official pooled odds ratio is exactly
  // exp(0) = 1 with no smoothing (lor = 0, var = 4, single-table
  // weight = 1). The dep_params start at 1, and because the intercept
  // IRLS start puts every mean at 0.5, the expected table is the
  // symmetric [[0.25,0.25],[0.25,0.25]] whose odds ratio is also
  // exactly 1, so the multiplicative update keeps dep_params at 1
  // through every iteration; with odds ratio 1 the working covariance
  // E[YY'] − μμ' vanishes and the solve-side PSD projection recovers
  // an independence-like fit with mu = 0.5
  match
    @src.sm_gee_fit_family(
      [1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0],
      [[1.0], [1.0], [1.0], [1.0], [1.0], [1.0], [1.0], [1.0]],
      [1, 1, 2, 2, 3, 3, 4, 4],
      family=Binomial,
      working=GlobalOddsRatio,
    ) {
    Some(r) => {
      assert_true(r.alpha == 1.0)
      assert_true(r.mu[0] == 0.5)
      assert_true(r.bse_robust[0] > 0.0)
    }
    None => assert_true(false)
  }
}

///|
test "sm_gee_score_test_df2_exponential" {
  // q=2 constraint (beta0 = beta1 = 0) on the 3-column design with
  // x1 = (3,1,2) not affine in {1, x2 = (0,1,2)} so the full-space
  // information stays regular: the reduced fit is y ~ x2 with
  // beta_r = x2'y/x2'x2 = 13.3/10 = 1.33 exactly, the weighted Pearson
  // scale is 4.367, and the block-algebra statistic (verified against
  // an independent recomputation of the official formula) is
  // 2.323966644247861 with df = 2; the chi-square upper tail at df = 2
  // is the exponential identity sf = exp(-stat/2), so the p-value must
  // satisfy it to machine precision — the exact-CDF path through the
  // regularized incomplete gamma honors the identity while the old
  // Wilson-Hilferty approximation would not
  let y : Array[Double] = [2.5, 1.2, 2.8, 2.6, 1.1, 2.7]
  let x : Array[Array[Double]] = [
    [1.0, 3.0, 0.0],
    [1.0, 1.0, 1.0],
    [1.0, 2.0, 2.0],
    [1.0, 3.0, 0.0],
    [1.0, 1.0, 1.0],
    [1.0, 2.0, 2.0],
  ]
  match
    @src.sm_gee_score_test(
      y,
      x,
      [1, 1, 2, 2, 3, 3],
      lhs=[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
      rhs=[0.0, 0.0],
    ) {
    Some((stat, df, pv)) => {
      assert_true((stat - 2.323966644247861).abs() < 1.0e-9)
      assert_true(df == 2)
      assert_true((pv - 0.3128650529565).abs() < 1.0e-9)
      assert_true((pv - @math.exp(-0.5 * stat)).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
}

///|
test "sm_gee_score_test_rank_deficient" {
  // rank-deficient L (two rows, rank 1): the constraint beta0 = 1
  // through L=[[1,0],[2,0]], rhs=[1,2] — the minimum-norm particular
  // solution is param0 = (1, 0) by hand (Lᵀ(LLᵀ)⁺R with LLᵀ =
  // [[1,2],[2,4]] of eigenvalues (5, 0)), the official truncated SVD
  // would divide by the zero singular value and carry NaN through.
  // The reduced fit is (y−1) regressed on x: beta = 21/15 = 1.4
  // exactly, so mu = (2.4, 3.8), the residuals are (−0.4, 0.2) per
  // cluster, the weighted Pearson scale is 0.3, and the cluster score
  // in the constrained direction x1 vanishes (−0.4+0.4 = 0) so every
  // cross term of the block algebra vanishes and
  // scov = B22 = 0.12/0.09 with score2 = −0.6/0.3 = −2, giving the
  // statistic 4/1.333333 = 3 exactly at the effective rank df = 1
  // (verified against an independent recomputation); the exact
  // chi-square upper tail is erfc(√1.5) again
  match
    @src.sm_gee_score_test(
      [2.0, 4.0, 2.0, 4.0, 2.0, 4.0],
      [[1.0, 1.0], [1.0, 2.0], [1.0, 1.0], [1.0, 2.0], [1.0, 1.0], [1.0, 2.0]],
      [1, 1, 2, 2, 3, 3],
      lhs=[[1.0, 0.0], [2.0, 0.0]],
      rhs=[1.0, 2.0],
    ) {
    Some((stat, df, pv)) => {
      assert_true((stat - 3.0).abs() < 1.0e-8)
      assert_true(df == 1)
      assert_true((pv - 0.0832645166634173).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
  // an all-zero constraint direction (L = 0) has no effective rank
  // and is rejected
  assert_true(
    @src.sm_gee_score_test(
      [2.0, 4.0, 2.0, 4.0, 2.0, 4.0],
      [[1.0, 1.0], [1.0, 2.0], [1.0, 1.0], [1.0, 2.0], [1.0, 1.0], [1.0, 2.0]],
      [1, 1, 2, 2, 3, 3],
      lhs=[[0.0, 0.0], [0.0, 0.0]],
      rhs=[0.0, 0.0],
    )
    is None,
  )
}

///|
test "sm_gee_score_test_all_structures" {
  // the score test supports every working structure (the official
  // score_test puts no cov_struct restriction on the block algebra —
  // the association state travels inside the fitted results object,
  // mirrored here by the alpha_pos/alpha_lag/vcomp/nest_scale fields)
  // GlobalOddsRatio on alternating binary data with the slope
  // constrained to zero: the zero-cell crude OR resets dep_params to
  // 1, the projected working covariance collapses to an
  // independence-like solve with w-scaled residuals, the cluster x1
  // score is 0.25·(1·(−50)+2·50) = 12.5 so cmat = [[0,0],[0,468.75]]
  // and score[1] = −37.5, giving stat = 37.5²/468.75 = 3 at df = 1
  match
    @src.sm_gee_score_test(
      [1.0, 0.0, 1.0, 0.0, 1.0, 0.0],
      [[1.0, 1.0], [1.0, 2.0], [1.0, 1.0], [1.0, 2.0], [1.0, 1.0], [1.0, 2.0]],
      [1, 1, 2, 2, 3, 3],
      lhs=[[0.0, 1.0]],
      rhs=[0.0],
      family=Binomial,
      working=GlobalOddsRatio,
    ) {
    Some((stat, df, pv)) => {
      assert_true((stat - 3.0).abs() < 1.0e-8)
      assert_true(df == 1)
      assert_true((pv - 0.0832645166634173).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
  // Nested on the orthogonal panel design with single-level labels:
  // the variance components travel through the results object and the
  // statistic stays finite with the exact-CDF p-value
  match
    @src.sm_gee_score_test(
      [1.0, 2.5, 3.5, 2.0, 3.4, 4.6],
      [[1.0, 1.0], [1.0, 2.0], [1.0, 3.0], [1.0, 1.0], [1.0, 2.0], [1.0, 3.0]],
      [1, 1, 1, 2, 2, 2],
      lhs=[[0.0, 1.0]],
      rhs=[0.0],
      working=Nested,
      dep_data=Some([[1], [1], [2], [2], [1], [1]]),
    ) {
    Some((stat, df, pv)) => {
      assert_true((stat - 1.9727770992911307).abs() < 1.0e-9)
      assert_true(df == 1)
      assert_true((pv - 0.16015339683652896).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
  // Stationary: same machinery with the per-lag table
  match
    @src.sm_gee_score_test(
      [1.0, 2.5, 3.5, 2.0, 3.4, 4.6],
      [[1.0, 1.0], [1.0, 2.0], [1.0, 3.0], [1.0, 1.0], [1.0, 2.0], [1.0, 3.0]],
      [1, 1, 1, 2, 2, 2],
      lhs=[[0.0, 1.0]],
      rhs=[0.0],
      working=Stationary,
    ) {
    Some((stat, df, pv)) => {
      assert_true((stat - 0.012967007281974322).abs() < 1.0e-9)
      assert_true(df == 1)
      assert_true((pv - 0.9093386531437314).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
  // a q = p constraint would leave a zero-column reduced design (the
  // official reduced exog has no columns either) and is rejected
  assert_true(
    @src.sm_gee_score_test(
      [1.0, 0.0, 1.0, 0.0, 1.0, 0.0],
      [[1.0], [1.0], [1.0], [1.0], [1.0], [1.0]],
      [1, 1, 2, 2, 3, 3],
      lhs=[[1.0]],
      rhs=[0.0],
      family=Binomial,
      working=GlobalOddsRatio,
    )
    is None,
  )
}
