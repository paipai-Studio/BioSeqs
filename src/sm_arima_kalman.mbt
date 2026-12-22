///|
/// statsmodels ARIMA state-space alignment (`ARIMA.fit(method=
/// 'statespace')` over `SARIMAX`, teaching port). This upgrades the
/// CSS pseudo-likelihood path to the official default exact MLE.
///
/// Official semantics confirmed against the statsmodels 0.15 sources
/// (`tsa/arima/model.py`, `tsa/statespace/sarimax.py`): the default
/// fit method is `statespace` — a SARIMAX Kalman-filter maximum
/// likelihood over the Harvey (1989) representation with
/// `enforce_stationarity=True`, `enforce_invertibility=True`,
/// `concentrate_scale=False` (the error variance stays in the
/// parameter vector) and no exogenous regressors. The ARMA(p, q) block
/// uses k_states = k_posdef states with
///   r = max(k_ar, k_ma + 1)
///   T = companion form (first column phi_1..phi_r, unit
///       super-diagonal),
///   Z = [1, 0, ...],
///   R = [1, theta_1..theta_q, 0...]',
///   Q = sigma2
/// and, because enforce_stationarity keeps the ARMA block stationary,
/// a stationary initialization a0 = 0 with P0 solving the discrete
/// Lyapunov equation P0 = T P0 T' + sigma2 R R'. The approximate
/// diffuse initialization of the differencing states sets
/// loglikelihood_burn = k_diff, so the reported likelihood is exactly
/// the likelihood of the d-times differenced series — the teaching
/// port filters the differenced series directly (identical likelihood
/// up to the parameter-independent differencing Jacobian).
/// `start_params` comes from the official conditional-sum-of-squares
/// initializer, which is precisely the CSS fit, and the maximization
/// runs a Nelder-Mead simplex over [constant?, phi, theta, sigma2]
/// (teaching level against the official scipy L-BFGS-B on the
/// transformed parameter space). Stationarity is enforced the official
/// way in effect: non-stationary AR candidates make the Lyapunov
/// iteration diverge and are rejected with a penalty, which keeps the
/// search inside the stationary region; invertibility is not enforced
/// (it does not affect the filter stability, only parameter
/// uniqueness, documented). The residuals are the one-step-ahead
/// innovations v_t = y_t - c - a_t|t-1 (official resid = endog -
/// fittedvalues), and AIC/BIC use the exact Gaussian likelihood with
/// k_params = ar + ma + trend + variance.
///
/// |T| eigenvalues < 1 convergence is checked numerically: the
/// Lyapunov iteration must settle below 1e-13 within 500 sweeps or
/// the candidate is rejected (teaching level against the official
/// `solve_discrete_lyapunov`).

///|
/// Exact Gaussian log-likelihood of the ARMA(p, q) recursion on the
/// (differenced) series through the Harvey state-space Kalman filter
/// with stationary initialization (official `SARIMAX` statespace
/// likelihood, teaching port). Returns None for degenerate inputs or
/// non-stationary AR candidates (official enforce_stationarity effect).
pub fn sm_arima_kalman_loglik(
  dy : Array[Double],
  phi : Array[Double],
  theta : Array[Double],
  sigma2~ : Double,
  intercept~ : Double = 0.0,
) -> Double? {
  let n = dy.length()
  if n < 1 || sigma2 <= 0.0 {
    return None
  }
  let p = phi.length()
  let q = theta.length()
  let r = if p > q + 1 { p } else { q + 1 }
  let r_m1 = r - 1
  // T: first column phi_1..phi_r, unit super-diagonal
  let t = sq_mat(r, r, 0.0)
  for i in 0..<p {
    if i < r {
      t[i][0] = phi[i]
    }
  }
  for i in 0..<r_m1 {
    t[i][i + 1] = 1.0
  }
  // R = [1, theta_1..theta_q, 0...]'
  let sel = Array::make(r, 0.0)
  sel[0] = 1.0
  for i in 0..<q {
    sel[i + 1] = theta[i]
  }
  // stationary initialization: P0 = T P0 T' + sigma2 R R'
  let mut pmat = sq_mat(r, r, 0.0)
  for i in 0..<r {
    pmat[i][i] = sigma2
  }
  let mut stable = false
  for _it in 0..<500 {
    let pn = sq_mat(r, r, 0.0)
    for s in 0..<r {
      for tt in 0..<r {
        let mut acc = 0.0
        for u in 0..<r {
          let tsu = t[s][u]
          if tsu != 0.0 {
            for v in 0..<r {
              acc += tsu * pmat[u][v] * t[tt][v]
            }
          }
        }
        pn[s][tt] = acc + sigma2 * sel[s] * sel[tt]
      }
    }
    let mut dmax = 0.0
    for s in 0..<r {
      for tt in 0..<r {
        let d = (pn[s][tt] - pmat[s][tt]).abs()
        if d > dmax {
          dmax = d
        }
      }
    }
    pmat = pn
    if dmax < 1.0e-13 {
      stable = true
      break
    }
  }
  if !stable {
    return None
  }
  // Kalman filter with a0 = 0
  let mut a = Array::make(r, 0.0)
  let mut llf = 0.0
  for i in 0..<n {
    let f = pmat[0][0]
    if f <= 0.0 {
      return None
    }
    let v = dy[i] - intercept - a[0]
    llf -= 0.5 * (@math.ln(6.283185307179586 * f) + v * v / f)
    // updated state and covariance
    for s in 0..<r {
      a[s] += pmat[s][0] / f * v
    }
    let pnew = sq_mat(r, r, 0.0)
    for s in 0..<r {
      for tt in 0..<r {
        pnew[s][tt] = pmat[s][tt] - pmat[s][0] * pmat[tt][0] / f
      }
    }
    // prediction step: a_{t+1|t} = T a_{t|t}
    let an = Array::make(r, 0.0)
    for s in 0..<r {
      let mut acc = 0.0
      for u in 0..<r {
        acc += t[s][u] * a[u]
      }
      an[s] = acc
    }
    a = an
    let pn = sq_mat(r, r, 0.0)
    for s in 0..<r {
      for tt in 0..<r {
        let mut acc = 0.0
        for u in 0..<r {
          let tsu = t[s][u]
          if tsu != 0.0 {
            for v2 in 0..<r {
              acc += tsu * pnew[u][v2] * t[tt][v2]
            }
          }
        }
        pn[s][tt] = acc + sigma2 * sel[s] * sel[tt]
      }
    }
    pmat = pn
  }
  Some(llf)
}

///|
/// ARIMA(p, d, q) fit by exact state-space maximum likelihood
/// (official `ARIMA(y, order=(p,d,q)).fit()` — method='statespace' —
/// teaching port). The starting parameters are the CSS solution (the
/// official `start_params` initializer) and a Nelder-Mead simplex
/// maximizes the exact Harvey Kalman log-likelihood over
/// [constant?, phi, theta, sigma2] (teaching level against the
/// official L-BFGS-B on the transformed space; invertibility is not
/// enforced, documented). The reported llf/AIC/BIC are exact Gaussian
/// values with k_params = ar + ma + trend + variance, the residuals
/// are the one-step innovations and the forecast tails carry them.
/// Returns None for degenerate inputs.
pub fn sm_arima_fit_exact(
  y : Array[Double],
  p~ : Int32 = 0,
  d~ : Int32 = 0,
  q~ : Int32 = 0,
  include_const~ : Bool? = None,
  max_iter~ : Int32 = 300,
) -> SmArimaFit? {
  if d < 0 || p < 0 || q < 0 || y.length() < d + 3 {
    return None
  }
  if p == 0 && q == 0 {
    return None
  }
  let const_on = match include_const {
    Some(b) => b
    None => d == 0
  }
  let dy = match sm_arima_diff(y, d) {
    Some(v) => v
    None => return None
  }
  let m = dy.length()
  if m <= p + q + 1 {
    return None
  }
  // official start_params: the CSS solution
  let css = match sm_arima_fit(y, p~, d~, q~, include_const~, max_iter~) {
    Some(v) => v
    None => return None
  }
  // maximize the exact Kalman log-likelihood over
  // [constant?, phi, theta, sigma2]
  let objective = fn(v : Array[Double]) -> Double {
    let mut idx = 0
    let c = if const_on {
      let t = v[idx]
      idx += 1
      t
    } else {
      0.0
    }
    let phi = []
    for j in 0..<p {
      phi.push(v[idx + j])
    }
    let theta = []
    for j in 0..<q {
      theta.push(v[idx + p + j])
    }
    let s2 = v[idx + p + q]
    match sm_arima_kalman_loglik(dy, phi, theta, sigma2=s2, intercept=c) {
      Some(ll) => -ll
      None => 1.0e300
    }
  }
  let x0 : Array[Double] = []
  if const_on {
    x0.push(css.intercept)
  }
  for j in 0..<p {
    x0.push(css.phi[j])
  }
  for j in 0..<q {
    x0.push(css.theta[j])
  }
  x0.push(if css.sigma2 > 1.0e-6 { css.sigma2 } else { 1.0e-6 })
  let best = match sm_nm_minimize(objective, x0, max_iter~) {
    Some(v) => v
    None => return None
  }
  let mut idx = 0
  let c = if const_on {
    let t = best[idx]
    idx += 1
    t
  } else {
    0.0
  }
  let phi = []
  for j in 0..<p {
    phi.push(best[idx + j])
  }
  let theta = []
  for j in 0..<q {
    theta.push(best[idx + p + j])
  }
  let sigma2 = best[idx + p + q]
  let llf = match sm_arima_kalman_loglik(dy, phi, theta, sigma2~, intercept=c) {
    Some(v) => v
    None => return None
  }
  // one-step innovations for the residual report and the MA forecast
  // tail (official resid = endog - fittedvalues)
  let r = if p > q + 1 { p } else { q + 1 }
  let r_m1 = r - 1
  let t = sq_mat(r, r, 0.0)
  for i in 0..<p {
    if i < r {
      t[i][0] = phi[i]
    }
  }
  for i in 0..<r_m1 {
    t[i][i + 1] = 1.0
  }
  let sel = Array::make(r, 0.0)
  sel[0] = 1.0
  for i in 0..<q {
    sel[i + 1] = theta[i]
  }
  let mut pmat = sq_mat(r, r, 0.0)
  for i in 0..<r {
    pmat[i][i] = sigma2
  }
  for _it in 0..<500 {
    let pn = sq_mat(r, r, 0.0)
    for s in 0..<r {
      for tt in 0..<r {
        let mut acc = 0.0
        for u in 0..<r {
          let tsu = t[s][u]
          if tsu != 0.0 {
            for v in 0..<r {
              acc += tsu * pmat[u][v] * t[tt][v]
            }
          }
        }
        pn[s][tt] = acc + sigma2 * sel[s] * sel[tt]
      }
    }
    let mut dmax = 0.0
    for s in 0..<r {
      for tt in 0..<r {
        let dd = (pn[s][tt] - pmat[s][tt]).abs()
        if dd > dmax {
          dmax = dd
        }
      }
    }
    pmat = pn
    if dmax < 1.0e-13 {
      break
    }
  }
  let mut a = Array::make(r, 0.0)
  let e : Array[Double] = []
  let mut ssr = 0.0
  for i in 0..<m {
    let v = dy[i] - c - a[0]
    e.push(v)
    ssr += v * v
    for s in 0..<r {
      a[s] += pmat[s][0] / pmat[0][0] * v
    }
    let pnew = sq_mat(r, r, 0.0)
    for s in 0..<r {
      for tt in 0..<r {
        pnew[s][tt] = pmat[s][tt] - pmat[s][0] * pmat[tt][0] / pmat[0][0]
      }
    }
    // prediction step: a_{t+1|t} = T a_{t|t}
    let an = Array::make(r, 0.0)
    for s in 0..<r {
      let mut acc = 0.0
      for u in 0..<r {
        acc += t[s][u] * a[u]
      }
      an[s] = acc
    }
    a = an
    let pn = sq_mat(r, r, 0.0)
    for s in 0..<r {
      for tt in 0..<r {
        let mut acc = 0.0
        for u in 0..<r {
          let tsu = t[s][u]
          if tsu != 0.0 {
            for v2 in 0..<r {
              acc += tsu * pnew[u][v2] * t[tt][v2]
            }
          }
        }
        pn[s][tt] = acc + sigma2 * sel[s] * sel[tt]
      }
    }
    pmat = pn
  }
  let npar = p + q + (if const_on { 1 } else { 0 }) + 1
  let aic = -2.0 * llf + 2.0 * npar.to_double()
  let bic = -2.0 * llf + @math.ln(m.to_double()) * npar.to_double()
  // forecast tails on the differenced scale with the innovations
  let tail_len = if p > q { p } else { q }
  let tail_dy = []
  let start = if m > tail_len { m - tail_len } else { 0 }
  for t2 in start..<m {
    tail_dy.push(dy[t2])
  }
  let tail_e = []
  let start_e = if m > q { m - q } else { 0 }
  for t2 in start_e..<m {
    tail_e.push(e[t2])
  }
  let tail_orig = []
  if d > 0 {
    for t2 in (y.length() - d)..<y.length() {
      tail_orig.push(y[t2])
    }
  }
  Some({
    phi,
    theta,
    intercept: c,
    sigma2,
    ssr,
    llf,
    aic,
    bic,
    resid: e,
    order_p: p,
    order_d: d,
    order_q: q,
    tail_dy,
    tail_e,
    tail_orig,
  })
}
