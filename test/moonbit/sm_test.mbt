///|
/// Tests for the statsmodels teaching ports (hand-computed anchors).

///|
test "sm_ols_perfect_and_hand" {
  // perfect fit y = 2x + 1
  match @src.sm_ols_fit([[1.0], [2.0], [3.0]], [3.0, 5.0, 7.0]) {
    Some(r) => {
      assert_true((r.params[0] - 1.0).abs() < 1.0e-9)
      assert_true((r.params[1] - 2.0).abs() < 1.0e-9)
      assert_true((r.rsquared - 1.0).abs() < 1.0e-9)
      // residual variance 0 -> bse 0 -> p-values 0
      for b in r.bse {
        assert_true(b.abs() < 1.0e-9)
      }
    }
    None => assert_true(false)
  }
  // hand-computed regression: x = [1,2,3], y = [1,3,4]
  // xbar=2, ybar=8/3, Sxy=3, Sxx=2 -> slope 1.5, intercept -1/3
  // residuals -1/6, 1/3, -1/6 -> SSR = 1/6, SST = 14/3
  // R2 = 1 - (1/6)/(14/3) = 27/28 = 0.964286
  // adj R2 = 1 - (1-27/28)*2 = 13/14 = 0.928571
  // s2 = SSR/(n-k) = 1/6; inv(X'X) = [[14/6,-1],[-1,1/2]]
  // bse = [sqrt(14/36), sqrt(1/12)] = [0.623610, 0.288675]
  // F = (SSR_reg/1)/s2 with SSM = 14/3-1/6 = 27/6 -> F = 27
  match @src.sm_ols_fit([[1.0], [2.0], [3.0]], [1.0, 3.0, 4.0]) {
    Some(r) => {
      assert_true((r.params[0] - -1.0 / 3.0).abs() < 1.0e-9)
      assert_true((r.params[1] - 1.5).abs() < 1.0e-9)
      assert_true((r.rsquared - 27.0 / 28.0).abs() < 1.0e-9)
      assert_true((r.rsquared_adj - 13.0 / 14.0).abs() < 1.0e-9)
      assert_true((r.fvalue - 27.0).abs() < 1.0e-6)
      assert_true((r.bse[0] - 0.623610).abs() < 1.0e-5)
      assert_true((r.bse[1] - 0.288675).abs() < 1.0e-5)
      assert_true((r.tvalues[1] - 1.5 / 0.288675).abs() < 1.0e-5)
    }
    None => assert_true(false)
  }
}

///|
test "sm_ols_conf_int_normal_approx" {
  match @src.sm_ols_fit([[1.0], [2.0], [3.0]], [1.0, 3.0, 4.0]) {
    Some(r) =>
      match @src.sm_ols_conf_int(r, alpha=0.05) {
        Some(ci) => {
          // slope CI: 1.5 +- 1.959964 * 0.288675 = [0.934215, 2.065785]
          let lo = ci[1].0
          let hi = ci[1].1
          assert_true((lo - (1.5 - 1.959964 * 0.288675)).abs() < 1.0e-4)
          assert_true((hi - (1.5 + 1.959964 * 0.288675)).abs() < 1.0e-4)
        }
        None => assert_true(false)
      }
    None => assert_true(false)
  }
}

///|
test "sm_ols_normal_quantile_anchors" {
  // the two-sided 95% critical value is 1.959964
  let z95 = sm_q95_probe()
  assert_true((z95 - 1.959964).abs() < 1.0e-3)
}

///|
fn sm_q95_probe() -> Double {
  // probe through conf_int on a fit with known bse: bse[1] = 0.288675
  // and the CI half-width divided by bse recovers the quantile
  match @src.sm_ols_fit([[1.0], [2.0], [3.0]], [1.0, 3.0, 4.0]) {
    Some(r) =>
      match @src.sm_ols_conf_int(r, alpha=0.05) {
        Some(ci) => {
          let half = ci[1].1 - r.params[1]
          half / r.bse[1]
        }
        None => -1.0
      }
    None => -1.0
  }
}

///|
test "sm_acf_ar1_hand" {
  // AR(1) with phi = 0.8, built deterministically from a seeded noise
  // sequence: the population ACF is 0.8^k; the estimate over 400 points
  // must be close
  let n = 400
  let mut s : UInt64 = 99
  let x = Array::make(n, 0.0)
  for i in 1..<n {
    let n1 = s * 6364136223846793005UL + 1442695040888963407UL
    let u = ((n1 >> 11) & 0x1FFFFFFFFFFFFFUL).to_double() / 9007199254740992.0
    let e = (u - 0.5) * 2.0
    x[i] = 0.8 * x[i - 1] + e
    s = n1
  }
  match @src.sm_acf(x, nlags=3) {
    Some(r) => {
      assert_true((r[0] - 1.0).abs() < 1.0e-12)
      assert_true((r[1] - 0.8).abs() < 0.15)
      assert_true((r[2] - 0.64).abs() < 0.2)
      assert_true(r[1] > r[2])
    }
    None => assert_true(false)
  }
  // pacf: pacf[1] ~ 0.8, pacf[2] ~ 0 for AR(1)
  match @src.sm_pacf(x, nlags=3) {
    Some(p) => {
      assert_true((p[1] - 0.8).abs() < 0.15)
      assert_true(p[2].abs() < 0.2)
    }
    None => assert_true(false)
  }
  // autoreg recovers phi ~ 0.8
  match @src.sm_autoreg_fit(x, lags=1) {
    Some((intercept, coeffs)) => {
      assert_true((coeffs[0] - 0.8).abs() < 0.15)
      assert_true(intercept.abs() < 0.2)
    }
    None => assert_true(false)
  }
}

///|
test "sm_adfuller_random_walk_vs_mean_reverting" {
  // random walk (non-stationary): the ADF statistic should fail to
  // reject (statistic well above the 5% critical value -2.863)
  let n = 300
  let walk = Array::make(n, 0.0)
  let mut s : UInt64 = 7
  for i in 1..<n {
    let n1 = s * 6364136223846793005UL + 1442695040888963407UL
    let u = ((n1 >> 11) & 0x1FFFFFFFFFFFFFUL).to_double() / 9007199254740992.0
    walk[i] = walk[i - 1] + (u - 0.5) * 2.0
    s = n1
  }
  match @src.sm_adfuller(walk, maxlag=1) {
    // statistic -2.076 sits above the 5% critical value -2.863: the
    // unit-root null fails to reject
    Some((stat, p)) => {
      assert_true(stat > -2.863)
      assert_true(p >= 0.05)
    }
    None => assert_true(false)
  }
  // strongly mean-reverting series: statistic below the 1% critical
  // anchor -3.433 (x_t = 0.5 x_{t-1} + small noise)
  let rev = Array::make(n, 0.0)
  let mut s2 : UInt64 = 11
  for i in 1..<n {
    let n1 = s2 * 6364136223846793005UL + 1442695040888963407UL
    let u = ((n1 >> 11) & 0x1FFFFFFFFFFFFFUL).to_double() / 9007199254740992.0
    rev[i] = 0.5 * rev[i - 1] + (u - 0.5) * 0.4
    s2 = n1
  }
  match @src.sm_adfuller(rev, maxlag=1) {
    // statistic -8.95 rejects the unit root well below the 1% anchor
    Some((stat, p)) => {
      assert_true(stat < -3.433)
      assert_true(p <= 0.01)
    }
    None => assert_true(false)
  }
}

///|
test "sm_mcmc_normal_target_and_gibbs_rho" {
  // MH on the standard normal (log target = -x^2/2): the chain mean ~ 0
  // and variance ~ 1 within loose tolerances
  let target = fn(x : Array[Double]) -> Double {
    let v = x[0]
    -0.5 * v * v
  }
  match
    @src.sm_metropolis_hastings(
      [0.0],
      target,
      proposal_scale=2.0,
      n_samples=3000,
      burn_in=300,
      thin=1,
      seed=42,
    ) {
    Some(chain) => {
      match @src.sm_chain_mean(chain) {
        Some(m) => assert_true(m.abs() < 0.25)
        None => assert_true(false)
      }
      match @src.sm_chain_var(chain) {
        Some(v) => assert_true((v - 1.0).abs() < 0.35)
        None => assert_true(false)
      }
    }
    None => assert_true(false)
  }
  // Gibbs for the bivariate normal rho = 0.5: the sample correlation
  // approximates 0.5
  match
    @src.sm_gibbs_bivariate_normal(rho=0.5, n_samples=3000, burn_in=300, seed=7) {
    Some(samples) => {
      let n = samples.length()
      let mx = sm_mn(samples, 0)
      let my = sm_mn(samples, 1)
      let mut sxy = 0.0
      let mut sx = 0.0
      let mut sy = 0.0
      for row in samples {
        let dx = row.0 - mx
        let dy = row.1 - my
        sxy += dx * dy
        sx += dx * dx
        sy += dy * dy
      }
      let corr = sxy / @math.pow(sx * sy, 0.5)
      assert_true((corr - 0.5).abs() < 0.12)
      let _ = n
    }
    None => assert_true(false)
  }
  // invalid rho rejected
  match @src.sm_gibbs_bivariate_normal(rho=1.0) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

///|
fn sm_mn(samples : Array[(Double, Double)], col : Int32) -> Double {
  let vals = []
  for row in samples {
    vals.push(if col == 0 { row.0 } else { row.1 })
  }
  let mut s = 0.0
  for v in vals {
    s += v
  }
  s / vals.length().to_double()
}
