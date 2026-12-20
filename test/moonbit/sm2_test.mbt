///|
/// Tests for the statsmodels deep-layer teaching ports (hand-computed
/// anchors). Data: x=[1,2,3], y=[1,3,4] gives beta=(-1/3, 3/2) with
/// residuals (-1/6, 1/3, -1/6), leverages (5/6, 1/3, 5/6).

///|
test "sm_robust_hc0_hc1_hand" {
  // meat_HC0 = Σ e_i² x_i x_i' = [[1/6, 1/3],[1/3, 13/18]]
  // HC0 = B M B with B = [[7/3,-1],[-1,1/2]] -> [[2/27, -1/36],[-1/36, 1/72]]
  // bse = [sqrt(2/27), sqrt(1/72)] = [0.272166, 0.117851]
  match
    @src.sm_ols_robust_cov([[1.0], [2.0], [3.0]], [1.0, 3.0, 4.0], kind=Hc0) {
    Some(r) => {
      assert_true((r.bse[0] - 0.272166).abs() < 1.0e-5)
      assert_true((r.bse[1] - 0.117851).abs() < 1.0e-5)
      assert_true((r.cov[0][1] - -1.0 / 36.0).abs() < 1.0e-9)
      assert_true((r.params[1] - 1.5).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
  // HC1 = n/(n-p) HC0 = 3 HC0 -> bse scaled by sqrt(3)
  match
    @src.sm_ols_robust_cov([[1.0], [2.0], [3.0]], [1.0, 3.0, 4.0], kind=Hc1) {
    Some(r) => {
      assert_true((r.bse[0] - 0.272166 * 1.7320508075688772).abs() < 1.0e-5)
      assert_true((r.bse[1] - 0.117851 * 1.7320508075688772).abs() < 1.0e-5)
    }
    None => assert_true(false)
  }
}

///|
test "sm_robust_hc2_hc3_hand" {
  // het scales: HC2 e²/(1-h) with h=(5/6,1/3,5/6) -> (1/6,1/6,1/6);
  // symmetric data makes HC2 = (1/6) B -> bse = [sqrt(7/18), sqrt(1/12)]
  match
    @src.sm_ols_robust_cov([[1.0], [2.0], [3.0]], [1.0, 3.0, 4.0], kind=Hc2) {
    Some(r) => {
      assert_true((r.bse[0] - 0.623610).abs() < 1.0e-5)
      assert_true((r.bse[1] - 0.288675).abs() < 1.0e-5)
    }
    None => assert_true(false)
  }
  // HC3 scales e²/(1-h)² = (1, 1/4, 1); meat = [[9/4, 9/2],[9/2, 11]]
  // HC3 = [[9/4, -1],[-1, 1/2]] -> bse = [1.5, sqrt(1/2)]
  match
    @src.sm_ols_robust_cov([[1.0], [2.0], [3.0]], [1.0, 3.0, 4.0], kind=Hc3) {
    Some(r) => {
      assert_true((r.bse[0] - 1.5).abs() < 1.0e-5)
      assert_true((r.bse[1] - 0.707107).abs() < 1.0e-5)
    }
    None => assert_true(false)
  }
}

///|
test "sm_robust_hac_bartlett_uniform_hand" {
  // maxlags=0 degenerates to HC0 (no lag terms)
  match
    @src.sm_ols_robust_cov(
      [[1.0], [2.0], [3.0]],
      [1.0, 3.0, 4.0],
      kind=Hac,
      maxlags=0,
    ) {
    Some(r) => {
      assert_true((r.bse[0] - 0.272166).abs() < 1.0e-5)
      assert_true((r.bse[1] - 0.117851).abs() < 1.0e-5)
    }
    None => assert_true(false)
  }
  // Bartlett w_1 = 1/2; S = Ω0 + (1/2)(Ω1 + Ω1') with
  // Ω1 = [[-1/9, -1/6],[-5/18, -4/9]] -> S = [[1/18, 1/9],[1/9, 5/18]]
  // cov = [[5/81, -1/36],[-1/36, 1/72]] -> bse = [0.248452, 0.117851]
  match
    @src.sm_ols_robust_cov(
      [[1.0], [2.0], [3.0]],
      [1.0, 3.0, 4.0],
      kind=Hac,
      maxlags=1,
    ) {
    Some(r) => {
      assert_true((r.bse[0] - 0.248452).abs() < 1.0e-5)
      assert_true((r.bse[1] - 0.117851).abs() < 1.0e-5)
    }
    None => assert_true(false)
  }
  // uniform kernel w_1 = 1: S = [[-1/18, -1/9],[-1/9, -1/6]]
  // cov[0][0] = 4/81 -> bse[0] = 0.222222
  match
    @src.sm_ols_robust_cov(
      [[1.0], [2.0], [3.0]],
      [1.0, 3.0, 4.0],
      kind=Hac,
      maxlags=1,
      kernel_bartlett=false,
    ) {
    Some(r) => {
      assert_true((r.bse[0] - 0.222222).abs() < 1.0e-5)
      assert_true((r.bse[1] - 0.117851).abs() < 1.0e-5)
    }
    None => assert_true(false)
  }
}

///|
test "sm_arima_css_residuals_hand" {
  // e_t = y_t - c - φ y_{t-1} - θ e_{t-1} with missing past = 0:
  // y=[2,3,4], φ=0.5, θ=0.3, c=1 ->
  // e_0 = 1, e_1 = 3-1-1-0.3 = 0.7, e_2 = 4-1-1.5-0.21 = 1.29
  match
    @src.sm_arima_css_residuals([2.0, 3.0, 4.0], [0.5], [0.3], intercept=1.0) {
    Some(e) => {
      assert_true((e[0] - 1.0).abs() < 1.0e-12)
      assert_true((e[1] - 0.7).abs() < 1.0e-12)
      assert_true((e[2] - 1.29).abs() < 1.0e-12)
    }
    None => assert_true(false)
  }
  // too-short series rejected
  match @src.sm_arima_css_residuals([1.0], [0.5], [0.3]) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

///|
test "sm_arima_fit_ar1_recover_and_forecast" {
  // AR(1) with phi = 0.8 built deterministically (seed 99): the CSS fit
  // must recover phi in a band around 0.8
  let n = 400
  let mut s : UInt64 = 99
  let x = Array::make(n, 0.0)
  for i in 1..<n {
    let n1 = s * 6364136223846793005UL + 1442695040888963407UL
    let u = ((n1 >> 11) & 0x1FFFFFFFFFFFFFUL).to_double() / 9007199254740992.0
    x[i] = 0.8 * x[i - 1] + (u - 0.5) * 2.0
    s = n1
  }
  match @src.sm_arima_fit(x, p=1, d=0, q=0) {
    Some(fit) => {
      assert_true(fit.phi[0] > 0.7 && fit.phi[0] < 0.9)
      assert_true(fit.sigma2 > 0.0)
      // one-step forecast identity for the pure AR(1): f_1 = c + phi y_T
      match @src.sm_arima_forecast(fit, steps=2) {
        Some(fc) => {
          let expect = fit.intercept + fit.phi[0] * x[n - 1]
          assert_true((fc[0] - expect).abs() < 1.0e-9)
          // second step recurses with a zero future residual
          let expect2 = fit.intercept + fit.phi[0] * fc[0]
          assert_true((fc[1] - expect2).abs() < 1.0e-9)
          // the mean of a stationary AR(1) is c/(1-phi): forecasts pull
          // toward it
          let mu = fit.intercept / (1.0 - fit.phi[0])
          assert_true((fc[1] - mu).abs() < (fc[0] - mu).abs())
        }
        None => assert_true(false)
      }
    }
    None => assert_true(false)
  }
  // differenced series follows a positively correlated AR(1) around
  // 0.5; the original series is the cumulative sum so d=1 is the
  // correct integration and the fitted phi must come out positive
  let n2 = 120
  let dy = Array::make(n2, 0.0)
  let mut s : UInt64 = 13
  for i in 0..<n2 {
    let n1 = s * 6364136223846793005UL + 1442695040888963407UL
    let u = ((n1 >> 11) & 0x1FFFFFFFFFFFFFUL).to_double() / 9007199254740992.0
    dy[i] = if i == 0 {
      0.5
    } else {
      0.5 + 0.3 * (dy[i - 1] - 0.5) + (u - 0.5) * 0.4
    }
    s = n1
  }
  let y2 = Array::make(n2, 0.0)
  let mut acc = 0.0
  for i in 0..<n2 {
    acc += dy[i]
    y2[i] = acc
  }
  match @src.sm_arima_fit(y2, p=1, d=1, q=0) {
    Some(fit) => {
      assert_true(fit.order_d == 1)
      // no constant by the official default rule for d > 0
      assert_true(fit.intercept == 0.0)
      assert_true(fit.phi[0] > 0.05)
      match @src.sm_arima_forecast(fit, steps=2) {
        Some(fc) => {
          // d=1 integration: fc[0] = w_1 + y_T and fc[1] = fc[0] + w_2
          // with the differenced recursion w_{k+1} = phi w_k (no
          // constant, zero future residuals)
          let w1 = fit.phi[0] * dy[n2 - 1]
          assert_true((fc[0] - (y2[n2 - 1] + w1)).abs() < 1.0e-9)
          assert_true((fc[1] - (fc[0] + fit.phi[0] * w1)).abs() < 1.0e-9)
        }
        None => assert_true(false)
      }
    }
    None => assert_true(false)
  }
}

///|
test "sm_kalman_local_level_hand" {
  // y=[1,2], sigma2=1/1, mu0=0, p0=1 (known initialization):
  // t=0: F=3, v=1, K=2/3 -> filtered 2/3, P|t=2/3
  // t=1: P_pred=5/3, F=8/3, v=4/3, K=5/8 -> filtered 3/2, P|t=5/8
  match
    @src.sm_local_level_filter(
      [1.0, 2.0],
      sigma2_eps=1.0,
      sigma2_eta=1.0,
      mu0=0.0,
      p0=1.0,
    ) {
    Some(r) => {
      assert_true((r.filtered[0] - 2.0 / 3.0).abs() < 1.0e-12)
      assert_true((r.filtered[1] - 1.5).abs() < 1.0e-12)
      assert_true((r.fvar[0] - 3.0).abs() < 1.0e-12)
      assert_true((r.fvar[1] - 8.0 / 3.0).abs() < 1.0e-12)
      assert_true((r.pvar[1] - 0.625).abs() < 1.0e-12)
      // RTS: smoothed[1] = filtered[1]; J_0 = (2/3)/(5/3) = 2/5 and
      // smoothed[0] = 2/3 + (2/5)(3/2 - 2/3) = 1
      assert_true((r.smoothed[1] - 1.5).abs() < 1.0e-12)
      assert_true((r.smoothed[0] - 1.0).abs() < 1.0e-12)
      // llf = -0.5 [2 ln 2π + ln 3 + ln(8/3) + 1/3 + 2/3] = -3.377598
      assert_true((r.llf - -3.377598).abs() < 1.0e-5)
    }
    None => assert_true(false)
  }
}

///|
test "sm_local_level_em_recovers_variances" {
  // local level series with sigma2_eta = 0.01, sigma2_eps = 0.25
  let n = 300
  let mut s : UInt64 = 5
  let mut state = 0.0
  let y = Array::make(n, 0.0)
  for t in 0..<n {
    // eta ~ N(0, 0.1)
    let n1 = s * 6364136223846793005UL + 1442695040888963407UL
    let u1 = ((n1 >> 11) & 0x1FFFFFFFFFFFFFUL).to_double() / 9007199254740992.0
    let n2 = n1 * 6364136223846793005UL + 1442695040888963407UL
    let u2 = ((n2 >> 11) & 0x1FFFFFFFFFFFFFUL).to_double() / 9007199254740992.0
    let z1 = @math.pow(
        -2.0 * @math.ln(if u1 <= 0.0 { 1.0e-12 } else { u1 }),
        0.5,
      ) *
      @math.cos(2.0 * 3.141592653589793 * u2)
    let z2 = @math.pow(
        -2.0 * @math.ln(if u2 <= 0.0 { 1.0e-12 } else { u2 }),
        0.5,
      ) *
      @math.cos(2.0 * 3.141592653589793 * u1)
    state = state + 0.1 * z1
    y[t] = state + 0.5 * z2
    s = n2
  }
  // EM from flat starts
  match
    @src.sm_local_level_em(y, sigma2_eps0=1.0, sigma2_eta0=1.0, max_iter=30) {
    Some((eps, eta, llf_final, iters)) => {
      // recovered variances fall in wide bands around the truth
      assert_true(eps > 0.1 && eps < 0.9)
      assert_true(eta > 0.002 && eta < 0.2)
      assert_true(iters >= 1)
      // EM raises the likelihood over the flat initial parameters
      match @src.sm_local_level_filter(y, sigma2_eps=1.0, sigma2_eta=1.0) {
        Some(init) => assert_true(llf_final >= init.llf - 1.0e-9)
        None => assert_true(false)
      }
    }
    None => assert_true(false)
  }
}

///|
test "sm_gee_independence_equals_ols" {
  // two clusters of two; the independence working structure has the
  // OLS fixed point: y=[1,3,2,5] on [1,x] with x=[1,2,3,4] gives
  // beta = (0, 1.1) and scale = SSR/df = 2.7/2 = 1.35
  match
    @src.sm_gee_fit(
      [1.0, 3.0, 2.0, 5.0],
      [[1.0, 1.0], [1.0, 2.0], [1.0, 3.0], [1.0, 4.0]],
      [1, 1, 2, 2],
      working=Independence,
    ) {
    Some(r) => {
      assert_true((r.beta[0] - 0.0).abs() < 1.0e-9)
      assert_true((r.beta[1] - 1.1).abs() < 1.0e-9)
      assert_true((r.scale - 1.35).abs() < 1.0e-9)
      assert_true(r.alpha == 0.0)
      assert_true(r.n_iter >= 1)
      // finite standard errors
      for a in 0..<2 {
        assert_true(r.bse_naive[a] > 0.0)
        assert_true(r.bse_robust[a] > 0.0)
      }
    }
    None => assert_true(false)
  }
}

///|
test "sm_gee_exchangeable_iterates" {
  // exchangeable working correlation: alpha estimated from the
  // within-cluster residual pairs and clamped into [-0.95, 0.95];
  // the beta stays close to the OLS solution on this balanced design
  match
    @src.sm_gee_fit(
      [1.0, 3.0, 2.0, 5.0],
      [[1.0, 1.0], [1.0, 2.0], [1.0, 3.0], [1.0, 4.0]],
      [1, 1, 2, 2],
      working=Exchangeable,
      max_iter=30,
    ) {
    Some(r) => {
      assert_true(r.alpha <= 0.95 && r.alpha >= -0.95)
      assert_true((r.beta[1] - 1.1).abs() < 0.5)
      assert_true(r.bse_robust[1] > 0.0)
      // the Liang-Zeger sandwich has no general ordering against the
      // naive covariance: the within-cluster residual correlation is
      // negative on this construction, so the robust slope SE comes
      // out smaller than the model-based one
      assert_true(r.bse_robust[1] < r.bse_naive[1])
    }
    None => assert_true(false)
  }
  // AR(1) working structure on the same data
  match
    @src.sm_gee_fit(
      [1.0, 3.0, 2.0, 5.0],
      [[1.0, 1.0], [1.0, 2.0], [1.0, 3.0], [1.0, 4.0]],
      [1, 1, 2, 2],
      working=Ar1,
    ) {
    Some(r) => {
      assert_true(r.alpha.abs() <= 0.95)
      assert_true((r.beta[1] - 1.1).abs() < 0.5)
    }
    None => assert_true(false)
  }
}

///|
test "sm_arima_kalman_loglik_hand" {
  // exact Harvey state-space log-likelihood, hand-computed with the
  // stationary initialization P0 = sigma2/(1 - phi^2) for AR(1) and
  // the Lyapunov solution P0 = [[1.25, 0.5], [0.5, 0.25]] for MA(1):
  // AR(1) y=[1,2], phi=0.5: P0 = 4/3, F = (4/3, 1), v = (1, 1.5),
  // llf = -1/2 [ln(8pi/3) + 3/4 + ln(2pi) + 9/4];
  // MA(1) y=[1,2], theta=0.5: F = (1.25, 1.05), v = (1, 1.6),
  // llf = -1/2 [ln(2.5pi) + 4/5 + ln(2.1pi) + 2.56/1.05]
  match @src.sm_arima_kalman_loglik([1.0, 2.0], [0.5], [], sigma2=1.0) {
    Some(v) => assert_true((v - -3.4817181026352358).abs() < 1.0e-9)
    None => assert_true(false)
  }
  match @src.sm_arima_kalman_loglik([1.0, 2.0], [], [0.5], sigma2=1.0) {
    Some(v) => assert_true((v - -3.5928915431987853).abs() < 1.0e-9)
    None => assert_true(false)
  }
  // a non-stationary AR candidate diverges the Lyapunov iteration and
  // is rejected (the official enforce_stationarity effect)
  assert_true(
    @src.sm_arima_kalman_loglik([1.0, 2.0, 3.0], [1.2], [], sigma2=1.0) is None,
  )
  // a non-positive variance is rejected
  assert_true(
    @src.sm_arima_kalman_loglik([1.0, 2.0], [0.5], [], sigma2=0.0) is None,
  )
}

///|
test "sm_arima_fit_exact_statespace" {
  // the state-space MLE starts at the CSS solution and never leaves
  // the likelihood below it: llf_exact >= exact llf at the CSS
  // parameters (Nelder-Mead monotonicity), the residuals are the
  // one-step innovations (SSR consistency) and the forecast tail
  // carries them
  let y : Array[Double] = [
    1.0, 1.8, 2.1, 3.4, 3.1, 4.2, 5.3, 5.1, 6.4, 7.5, 7.2, 8.3,
  ]
  match
    (
      @src.sm_arima_fit(y, p=1, d=0, q=0),
      @src.sm_arima_fit_exact(y, p=1, d=0, q=0),
    ) {
    (Some(css), Some(ex)) => {
      // ML and CSS estimates of a strongly identified AR(1) agree
      assert_true((ex.phi[0] - css.phi[0]).abs() < 0.1)
      let llf_at_css = @src.sm_arima_kalman_loglik(
        y,
        css.phi,
        css.theta,
        sigma2=css.sigma2,
        intercept=css.intercept,
      )
      match llf_at_css {
        Some(v) => assert_true(ex.llf >= v - 1.0e-12)
        None => assert_true(false)
      }
      assert_true(ex.sigma2 > 0.0)
      assert_true(ex.aic.is_finite())
      assert_true(ex.bic.is_finite())
      assert_true(ex.resid.length() == y.length())
      let mut ssr = 0.0
      for v in ex.resid {
        ssr += v * v
      }
      assert_true((ssr - ex.ssr).abs() < 1.0e-8)
      match @src.sm_arima_forecast(ex, steps=2) {
        Some(fc) => {
          assert_true(fc.length() == 2)
          assert_true(fc[0].is_finite())
        }
        None => assert_true(false)
      }
    }
    _ => assert_true(false)
  }
  // a constant plus weak alternating noise keeps the intercept near 5
  // with a bounded AR coefficient
  let yc : Array[Double] = [
    5.3, 4.6, 5.7, 4.9, 5.5, 4.4, 5.2, 5.8, 4.7, 5.6, 4.5, 5.1,
  ]
  match @src.sm_arima_fit_exact(yc, p=1, d=0, q=0) {
    Some(ex) => {
      assert_true(ex.intercept > 4.3 && ex.intercept < 5.7)
      assert_true(ex.phi[0] > -0.9 && ex.phi[0] < 0.9)
      assert_true(ex.sigma2 > 0.0)
    }
    None => assert_true(false)
  }
  // an integrated series keeps the differencing-scale recursion and
  // the original-scale integration tail
  match @src.sm_arima_fit_exact([1.0, 1.4, 1.5, 2.3, 3.0, 2.8, 3.9], p=1, d=1) {
    Some(ex) => {
      assert_true(ex.order_d == 1)
      assert_true(ex.tail_orig.length() == 1)
      assert_true(ex.phi[0].is_finite())
      match @src.sm_arima_forecast(ex, steps=2) {
        Some(fc) => assert_true(fc.length() == 2)
        None => assert_true(false)
      }
    }
    None => assert_true(false)
  }
}
