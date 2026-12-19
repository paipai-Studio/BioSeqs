///|
/// statsmodels time-series alignment (`statsmodels.tsa.stattools`,
/// teaching port).
///
/// Official semantics (statsmodels doc-level alignment):
/// - `acf(x, nlags, adjusted=False)`: `r_k = sum_t (x_t - xbar)(x_{t+k}
///   - xbar) / sum_t (x_t - xbar)^2` (the default divides by the total
///   variance, not by the per-lag count).
/// - `pacf(x, nlags, method='ywm')`: Yule-Walker partial autocorrelations
///   via the Durbin-Levinson recursion.
/// - `acorr_ljungbox`: `Q = n(n+2) sum_k r_k^2 / (n - k)` with `p` from
///   the chi-square distribution with `lag_count` degrees of freedom
///   (teaching port uses the Wilson-Hilferty chi-square approximation —
///   documented).
/// - `adfuller`: regression `dx_t = c + gamma x_{t-1} + sum_j phi_j
///   dx_{t-j}` by OLS over lagged differences; the ADF statistic is
///   `t = gamma / se(gamma)`; the teaching port compares against the
///   standard MacKinnon 5%/1% critical values for the constant-only
///   regression (-2.863 / -3.433), documented as the `regression='c'`
///   case.

///|
/// Autocorrelation function (official `acf` with `adjusted=False`).
/// Returns `nlags + 1` values (r_0 = 1 first), or None for a too-short
/// series.
pub fn sm_acf(x : Array[Double], nlags~ : Int32 = 10) -> Array[Double]? {
  let n = x.length()
  if n < 2 || nlags < 0 || nlags >= n {
    return None
  }
  let mu = sq_mean(x)
  let variance = sq_mean2(x, x) / n.to_double() - mu * mu
  if variance <= 0.0 {
    return None
  }
  let out = []
  out.push(1.0)
  for k in 1..<=nlags {
    let mut s = 0.0
    for t in 0..<(n - k) {
      s += (x[t] - mu) * (x[t + k] - mu)
    }
    out.push(s / (variance * n.to_double()))
  }
  Some(out)
}

///|
/// Partial autocorrelation function via the Durbin-Levinson recursion
/// (official `pacf(..., method='ywm')`). Returns `nlags + 1` values with
/// pacf[0] = 1, or None for a too-short series.
pub fn sm_pacf(x : Array[Double], nlags~ : Int32 = 10) -> Array[Double]? {
  let n = x.length()
  if n < 3 || nlags < 1 || nlags >= n - 1 {
    return None
  }
  let r = match sm_acf(x, nlags~) {
    Some(v) => v
    None => return None
  }
  let out = []
  out.push(1.0)
  // Durbin-Levinson
  let phi_prev = sq_mat(nlags + 1, nlags + 1, 0.0)
  for k in 1..<=nlags {
    let mut num = r[k]
    let mut den = 1.0
    for j in 1..<k {
      num -= phi_prev[k - 1][j] * r[k - j]
      den -= phi_prev[k - 1][j] * r[j]
    }
    let phi_k = num / (if den.abs() > 1.0e-12 { den } else { 1.0e-12 })
    out.push(phi_k)
    for j in 1..<k {
      phi_prev[k][j] = phi_prev[k - 1][j] - phi_k * phi_prev[k - 1][k - j]
    }
    phi_prev[k][k] = phi_k
  }
  Some(out)
}

///|
/// Ljung-Box Q statistic over lags 1..nlags (official `acorr_ljungbox`
/// data layer) with the Wilson-Hilferty chi-square approximation for the
/// p-value (documented teaching approximation): `Q = n(n+2) sum_k r_k^2
/// / (n-k)`, df = nlags. Returns (Q, pvalue), or None for a too-short
/// series.
pub fn sm_ljung_box(
  x : Array[Double],
  nlags~ : Int32 = 10,
) -> (Double, Double)? {
  let n = x.length()
  if n < 2 || nlags < 1 || nlags >= n {
    return None
  }
  let r = match sm_acf(x, nlags~) {
    Some(v) => v
    None => return None
  }
  let mut q = 0.0
  for k in 1..<=nlags {
    q += r[k] * r[k] / (n - k).to_double()
  }
  q = n.to_double() * (n + 2).to_double() * q
  // Wilson-Hilferty: chi2_df ~ df * (1 - 2/(9df) + z sqrt(2/(9df)))^3
  // with z the standard normal; invert approximately by using the p
  // from the normal of the transformed statistic
  let df = nlags.to_double()
  let zh = @math.pow(q / df, 1.0 / 3.0)
  let zval = (zh - (1.0 - 2.0 / (9.0 * df))) / @math.pow(2.0 / (9.0 * df), 0.5)
  let p = 1.0 - sm_norm_cdf(zval)
  if p < 0.0 {
    return Some((q, 0.0))
  }
  Some((q, p))
}

///|
/// Augmented Dickey-Fuller test (official `adfuller` with
/// `regression='c'`, teaching port): OLS of `dx_t` on a constant,
/// `x_{t-1}` and `maxlag` lagged differences; the statistic is
/// `t(gamma)` and the p-value comes from the MacKinnon 5%/1% critical
/// values (-2.863 / -3.433) mapped linearly between the two anchors
/// (documented teaching approximation). Returns (statistic, pvalue) or
/// None for a too-short series.
pub fn sm_adfuller(x : Array[Double], maxlag~ : Int32 = 1) -> (Double, Double)? {
  let n = x.length()
  if n < 4 + maxlag {
    return None
  }
  // build the regression: rows t = maxlag+1 .. n-1
  let rows = n - maxlag - 1
  if rows < 3 {
    return None
  }
  let xd = []
  let yd = []
  for t in (maxlag + 1)..<n {
    // dx_t = x_t - x_{t-1}
    let row = [1.0]
    row.push(x[t - 1])
    for j in 1..<=maxlag {
      row.push(x[t - j] - x[t - j - 1])
    }
    xd.push(row)
    yd.push(x[t] - x[t - 1])
  }
  // inline OLS over the design rows [1, x_{t-1}, dx lags] (self-contained
  // dense solve; the design already carries its own constant column)
  let kk = xd[0].length()
  let xtx = sq_mat(kk, kk, 0.0)
  let xty = Array::make(kk, 0.0)
  for a in 0..<kk {
    for b in 0..<kk {
      let mut s = 0.0
      for i in 0..<rows {
        s += xd[i][a] * xd[i][b]
      }
      xtx[a][b] = s
    }
  }
  for a in 0..<kk {
    let mut s = 0.0
    for i in 0..<rows {
      s += xd[i][a] * yd[i]
    }
    xty[a] = s
  }
  let inv = match sm_mat_inv(xtx) {
    Some(v) => v
    None => return None
  }
  let beta = Array::make(kk, 0.0)
  for a in 0..<kk {
    let mut s = 0.0
    for b in 0..<kk {
      s += inv[a][b] * xty[b]
    }
    beta[a] = s
  }
  let mut ssr = 0.0
  for i in 0..<rows {
    let mut pred = 0.0
    for a in 0..<kk {
      pred += beta[a] * xd[i][a]
    }
    let r = yd[i] - pred
    ssr += r * r
  }
  let df_res = rows - kk
  if df_res <= 0 {
    return None
  }
  let s2 = ssr / df_res.to_double()
  // gamma is the coefficient at column index 1 (constant, x_{t-1}, dx lags)
  let gamma = beta[1]
  let se = @math.pow(if inv[1][1] > 0.0 { s2 * inv[1][1] } else { 0.0 }, 0.5)
  let stat = if se > 0.0 { gamma / se } else { 0.0 }
  // piecewise-linear mapping over the MacKinnon critical anchors
  let crit1 = -3.433
  let crit5 = -2.863
  let crit10 = -2.567
  let p = if stat <= crit1 {
    0.01
  } else if stat >= crit10 {
    0.10
  } else if stat <= crit5 {
    0.01 + 0.04 * (stat - crit1) / (crit5 - crit1)
  } else {
    0.05 + 0.05 * (stat - crit5) / (crit10 - crit5)
  }
  Some((stat, p))
}

///|
/// AR(p) fit by conditional least squares (official
/// `AutoReg(x, lags).fit()` semantics): regress x_t on x_{t-1} ..
/// x_{t-p} with an intercept. Returns (intercept, coefficients 1..p), or
/// None for a too-short series.
pub fn sm_autoreg_fit(
  x : Array[Double],
  lags~ : Int32 = 1,
) -> (Double, Array[Double])? {
  let n = x.length()
  if n < lags + 3 || lags < 1 {
    return None
  }
  let xd = []
  let yd = []
  for t in lags..<n {
    let row = []
    for j in 1..<=lags {
      row.push(x[t - j])
    }
    xd.push(row)
    yd.push(x[t])
  }
  let res = match sm_ols_fit(xd, yd) {
    Some(v) => v
    None => return None
  }
  // params[0] is the intercept, params[1..] are the AR coefficients
  let coeffs = []
  for a in 1..<res.params.length() {
    coeffs.push(res.params[a])
  }
  Some((res.params[0], coeffs))
}
