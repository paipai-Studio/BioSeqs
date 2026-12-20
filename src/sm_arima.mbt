///|
/// statsmodels ARIMA alignment (`statsmodels.tsa.arima.model.ARIMA`,
/// teaching port).
///
/// Official semantics (statsmodels 0.15 doc-level alignment): the model
/// estimated is "regression with ARIMA errors",
/// `Y_t - δ_0 - δ_1 t - X_t β = ε_t` and
/// `(1-L)^d Φ(L) ε_t = Θ(L) η_t`. The default trend is a constant when
/// `d == 0` and no trend for models with integration (`trend=None`
/// official default; the teaching port exposes `include_const` with the
/// same default rule). The official default fit is exact MLE via the
/// innovations algorithm (`method='innovations_mle'`); the teaching
/// port minimizes the conditional sum of squares (CSS) with a
/// Nelder-Mead simplex, documented as a teaching-level approximation.
/// AIC/BIC use the CSS Gaussian pseudo-likelihood (documented).
/// `forecast` recurses on the differenced scale with future residuals
/// at their expected value 0 and integrates the result back to the
/// original scale.

///|
/// ARIMA CSS fit result.
pub(all) struct SmArimaFit {
  /// AR coefficients phi_1..phi_p
  phi : Array[Double]
  /// MA coefficients theta_1..theta_q
  theta : Array[Double]
  /// intercept on the differenced scale (0 when no constant)
  intercept : Double
  /// residual variance SSR/m
  sigma2 : Double
  /// conditional residual sum of squares
  ssr : Double
  /// exact Kalman log-likelihood for the state-space fit
  /// (`sm_arima_fit_exact`); the CSS pseudo-likelihood value for the
  /// CSS fit
  llf : Double
  /// CSS pseudo-likelihood AIC (teaching level)
  aic : Double
  /// CSS pseudo-likelihood BIC (teaching level)
  bic : Double
  /// conditional residuals over the differenced series
  resid : Array[Double]
  /// AR order
  order_p : Int32
  /// integration order
  order_d : Int32
  /// MA order
  order_q : Int32
  /// trailing differenced values for recursive forecasts
  tail_dy : Array[Double]
  /// trailing conditional residuals for the MA recursion
  tail_e : Array[Double]
  /// trailing original-scale values (length d) for integration back
  tail_orig : Array[Double]
}

///|
/// Difference the series d times.
fn sm_arima_diff(y : Array[Double], d : Int32) -> Array[Double]? {
  let mut cur = []
  for v in y {
    cur.push(v)
  }
  for _step in 0..<d {
    if cur.length() < 2 {
      return None
    }
    let nxt = []
    for t in 1..<cur.length() {
      nxt.push(cur[t] - cur[t - 1])
    }
    cur = nxt
  }
  Some(cur)
}

///|
/// Binomial coefficient C(n, k) for small n (teaching helper).
fn sm_arima_binom(n : Int32, k : Int32) -> Double {
  let kk = if k > n - k { n - k } else { k }
  let mut r = 1.0
  for i in 0..<kk {
    r = r * (n - i).to_double() / (i + 1).to_double()
  }
  r
}

///|
/// Conditional residuals of the ARMA recursion: for each t (starting
/// with unavailable past values treated as zero, the CSS convention),
/// `e_t = y_t - c - Σ φ_j y_{t-j} - Σ θ_j e_{t-j}`.
pub fn sm_arima_css_residuals(
  y : Array[Double],
  phi : Array[Double],
  theta : Array[Double],
  intercept~ : Double = 0.0,
) -> Array[Double]? {
  let m = y.length()
  let p = phi.length()
  let q = theta.length()
  let start = if p > q { p } else { q }
  if m <= start {
    return None
  }
  let e : Array[Double] = []
  for t in 0..<m {
    let mut v = y[t] - intercept
    for j in 0..<p {
      if t - j - 1 >= 0 {
        v -= phi[j] * y[t - j - 1]
      }
    }
    for j in 0..<q {
      if t - j - 1 >= 0 {
        v -= theta[j] * e[t - j - 1]
      }
    }
    e.push(v)
  }
  Some(e)
}

///|
/// Nelder-Mead simplex minimizer (teaching helper, bounded iterations).
fn sm_nm_minimize(
  f : (Array[Double]) -> Double,
  x0 : Array[Double],
  max_iter~ : Int32 = 400,
) -> Array[Double]? {
  let n = x0.length()
  if n == 0 {
    return None
  }
  let verts : Array[Array[Double]] = []
  let base = []
  for v in x0 {
    base.push(v)
  }
  verts.push(base)
  for i in 0..<n {
    let v = []
    for j in 0..<n {
      let step = if i == j { 0.05 + 0.05 * x0[j].abs() } else { 0.0 }
      v.push(x0[j] + step)
    }
    verts.push(v)
  }
  let vals = Array::make(n + 1, 0.0)
  for i in 0..<=n {
    vals[i] = f(verts[i])
  }
  for _it in 0..<max_iter {
    // order vertices by value (insertion sort over index array)
    let idx = Array::make(n + 1, 0)
    for i in 0..<=n {
      idx[i] = i
    }
    for a in 1..<=n {
      let key = vals[idx[a]]
      let mut b = a - 1
      let ai = idx[a]
      while b >= 0 && vals[idx[b]] > key {
        idx[b + 1] = idx[b]
        b -= 1
      }
      idx[b + 1] = ai
    }
    let sorted : Array[Array[Double]] = []
    for i in 0..<=n {
      sorted.push(verts[idx[i]])
    }
    let svals = Array::make(n + 1, 0.0)
    for i in 0..<=n {
      svals[i] = vals[idx[i]]
    }
    if svals[n] - svals[0] < 1.0e-14 {
      break
    }
    // centroid of the best n vertices
    let cen = Array::make(n, 0.0)
    for i in 0..<n {
      for j in 0..<n {
        cen[j] += sorted[i][j] / n.to_double()
      }
    }
    // reflection
    let xr = Array::make(n, 0.0)
    for j in 0..<n {
      xr[j] = cen[j] + (cen[j] - sorted[n][j])
    }
    let fr = f(xr)
    if fr < svals[0] {
      // expansion
      let xe = Array::make(n, 0.0)
      for j in 0..<n {
        xe[j] = cen[j] + 2.0 * (cen[j] - sorted[n][j])
      }
      let fe = f(xe)
      if fe < fr {
        sorted[n] = xe
        svals[n] = fe
      } else {
        sorted[n] = xr
        svals[n] = fr
      }
    } else if fr < svals[n - 1] {
      sorted[n] = xr
      svals[n] = fr
    } else {
      // contraction (outside or inside)
      let xc = Array::make(n, 0.0)
      for j in 0..<n {
        xc[j] = cen[j] + 0.5 * (sorted[n][j] - cen[j])
      }
      let fc = f(xc)
      let accepted = if fr < svals[n] { fc <= fr } else { fc < svals[n] }
      if accepted {
        sorted[n] = xc
        svals[n] = fc
      } else {
        // shrink toward the best vertex
        for i in 1..<=n {
          for j in 0..<n {
            sorted[i][j] = sorted[0][j] + 0.5 * (sorted[i][j] - sorted[0][j])
          }
          svals[i] = f(sorted[i])
        }
      }
    }
    for i in 0..<=n {
      verts[i] = sorted[i]
      vals[i] = svals[i]
    }
  }
  let mut bi = 0
  for i in 1..<=n {
    if vals[i] < vals[bi] {
      bi = i
    }
  }
  Some(verts[bi])
}

///|
/// ARIMA(p, d, q) fit by conditional least squares (official
/// `ARIMA(y, order=(p,d,q)).fit()` teaching port). The constant follows
/// the official trend default: present when d == 0 unless overridden by
/// `include_const` (None keeps the official rule). Returns None for
/// degenerate inputs.
pub fn sm_arima_fit(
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
  // objective: conditional sum of squares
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
    match sm_arima_css_residuals(dy, phi, theta, intercept=c) {
      Some(e) => {
        let mut s = 0.0
        for r in e {
          s += r * r
        }
        s
      }
      None => 1.0e300
    }
  }
  // start: intercept at the series mean, AR/MA at zero
  let mean = sq_mean(dy)
  let x0 : Array[Double] = []
  if const_on {
    x0.push(mean)
  }
  for _j in 0..<(p + q) {
    x0.push(0.0)
  }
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
  let e = match sm_arima_css_residuals(dy, phi, theta, intercept=c) {
    Some(v) => v
    None => return None
  }
  let mut ssr = 0.0
  for r in e {
    ssr += r * r
  }
  let sigma2 = ssr / m.to_double()
  let npar = p + q + (if const_on { 1 } else { 0 }) + 1
  let llf = if sigma2 > 0.0 {
    -0.5 * m.to_double() * (@math.ln(2.0 * 3.141592653589793 * sigma2) + 1.0)
  } else {
    -1.0e300
  }
  let aic = -2.0 * llf + 2.0 * npar.to_double()
  let bic = -2.0 * llf + @math.ln(m.to_double()) * npar.to_double()
  // tails for the forecast recursion
  let tail_len = if p > q { p } else { q }
  let tail_dy = []
  let start = if m > tail_len { m - tail_len } else { 0 }
  for t in start..<m {
    tail_dy.push(dy[t])
  }
  let tail_e = []
  let start_e = if m > q { m - q } else { 0 }
  for t in start_e..<m {
    tail_e.push(e[t])
  }
  let tail_orig = []
  if d > 0 {
    for t in (y.length() - d)..<y.length() {
      tail_orig.push(y[t])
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

///|
/// Recursive forecast on the original scale (official
/// `ARIMAResults.forecast(steps)` semantics): the differenced-scale
/// recursion uses expected future residuals 0; integration back to the
/// original scale inverts the d-th difference from the trailing values.
pub fn sm_arima_forecast(
  fit : SmArimaFit,
  steps~ : Int32 = 1,
) -> Array[Double]? {
  if steps < 1 {
    return None
  }
  let p = fit.phi.length()
  let q = fit.theta.length()
  let hist = []
  for v in fit.tail_dy {
    hist.push(v)
  }
  let eh = []
  for v in fit.tail_e {
    eh.push(v)
  }
  let dfc : Array[Double] = []
  for _s in 0..<steps {
    let mut v = fit.intercept
    for j in 0..<p {
      v += fit.phi[j] * hist[hist.length() - p + j]
    }
    for j in 0..<q {
      v -= fit.theta[j] * eh[eh.length() - q + j]
    }
    hist.push(v)
    eh.push(0.0)
    dfc.push(v)
  }
  if fit.order_d == 0 {
    return Some(dfc)
  }
  // integrate back: y_{n+s} = w_s - Σ_{j=0..d-1} (-1)^{d-j} C(d,j) y
  let orig = []
  for v in fit.tail_orig {
    orig.push(v)
  }
  let out : Array[Double] = []
  for s in 0..<steps {
    let w = dfc[s]
    let mut v = w
    let dd = fit.order_d
    let m = orig.length()
    for j in 0..<dd {
      let sign = if (dd - j) % 2 == 0 { 1.0 } else { -1.0 }
      v -= sign * sm_arima_binom(dd, j) * orig[m - dd + j]
    }
    orig.push(v)
    out.push(v)
  }
  Some(out)
}
