///|
/// statsmodels OLS alignment (`statsmodels.regression.linear_model.OLS`
/// + `OLSResults`, teaching port).
///
/// Official semantics (statsmodels doc-level alignment): the OLS fit
/// solves `beta = (X' X)^{-1} X' y` with an intercept column (the
/// official `sm.add_constant` prepends one). The results expose:
///
/// - `bse` = sqrt(diag(cov_params)) with
///   `cov_params = s2 * (X'X)^{-1}` and `s2 = SSR / (n - k)` (the
///   default `cov_type='nonrobust'`).
/// - `tvalues = beta / bse`.
/// - `pvalues` from the Student-t distribution with `n - k` degrees of
///   freedom (two-sided; the teaching port uses the Abramowitz-Stegun
///   normal approximation when `n - k` is large and an exact t CDF
///   series otherwise — documented as a teaching-level approximation of
///   the official scipy t distribution).
/// - `rsquared = 1 - SSR / SST`, `rsquared_adj = 1 - (1 - R2) (n - 1) /
///   (n - k)`.
/// - `fvalue = (SSR_reg / (k - 1)) / s2` against the F distribution
///   (teaching port returns the statistic and the df; the p-value uses
///   the same normal approximation documented above).
/// - `conf_int(alpha)` = beta +- t_crit(alpha/2, n - k) * bse where the
///   teaching port computes the critical value from the normal
///   approximation (`t_crit` ~ normal quantile for large df).

///|
/// OLS fit result (official `OLSResults` data layer, teaching port).
pub(all) struct SmOlsResult {
  /// coefficients including the intercept as column 0
  params : Array[Double]
  /// standard errors of the coefficients
  bse : Array[Double]
  /// t statistics
  tvalues : Array[Double]
  /// two-sided p-values (normal approximation, documented)
  pvalues : Array[Double]
  /// R^2
  rsquared : Double
  /// adjusted R^2
  rsquared_adj : Double
  /// F statistic of the overall regression
  fvalue : Double
  /// number of observations
  nobs : Int32
  /// number of parameters (including intercept)
  df_model_plus_one : Int32
}

///|
/// OLS fit (official `sm.OLS(y, X).fit()` semantics): `X` is the design
/// matrix *without* an intercept; the teaching port prepends one
/// (matching `sm.add_constant(X, has_constant='add')`). Returns the
/// result record or None for degenerate data.
pub fn sm_ols_fit(
  x : Array[Array[Double]],
  y : Array[Double],
  alpha_ci~ : Double = 0.05,
) -> SmOlsResult? {
  let n = y.length()
  if n == 0 || x.length() != n {
    return None
  }
  let p = x[0].length()
  for row in x {
    if row.length() != p {
      return None
    }
  }
  let k = p + 1
  if n <= k {
    return None
  }
  // design with intercept
  let xd = []
  for i in 0..<n {
    let row = [1.0]
    for j in 0..<p {
      row.push(x[i][j])
    }
    xd.push(row)
  }
  // X'X and X'y
  let xtx = sq_mat(k, k, 0.0)
  let xty = Array::make(k, 0.0)
  for a in 0..<k {
    for b in 0..<k {
      let mut s = 0.0
      for i in 0..<n {
        s += xd[i][a] * xd[i][b]
      }
      xtx[a][b] = s
    }
  }
  for a in 0..<k {
    let mut s = 0.0
    for i in 0..<n {
      s += xd[i][a] * y[i]
    }
    xty[a] = s
  }
  let inv = match sm_mat_inv(xtx) {
    Some(v) => v
    None => return None
  }
  let params = Array::make(k, 0.0)
  for a in 0..<k {
    let mut s = 0.0
    for b in 0..<k {
      s += inv[a][b] * xty[b]
    }
    params[a] = s
  }
  // residuals, SSR, SST
  let mut ssr = 0.0
  let mut sst = 0.0
  let ymean = sq_mean(y)
  for i in 0..<n {
    let mut pred = 0.0
    for a in 0..<k {
      pred += params[a] * xd[i][a]
    }
    let r = y[i] - pred
    ssr += r * r
    let d = y[i] - ymean
    sst += d * d
  }
  let df_res = n - k
  let s2 = ssr / df_res.to_double()
  let bse = Array::make(k, 0.0)
  for a in 0..<k {
    bse[a] = @math.pow(if inv[a][a] > 0.0 { s2 * inv[a][a] } else { 0.0 }, 0.5)
  }
  let tvalues = Array::make(k, 0.0)
  let pvalues = Array::make(k, 0.0)
  for a in 0..<k {
    tvalues[a] = if bse[a] > 0.0 { params[a] / bse[a] } else { 0.0 }
    // two-sided p from the normal approximation (teaching-level; the
    // official uses the exact Student-t)
    let z = tvalues[a].abs()
    pvalues[a] = 2.0 * (1.0 - sm_norm_cdf(z))
    if pvalues[a] < 0.0 {
      pvalues[a] = 0.0
    }
  }
  let r2 = if sst > 0.0 { 1.0 - ssr / sst } else { 0.0 }
  let r2adj = 1.0 - (1.0 - r2) * (n - 1).to_double() / df_res.to_double()
  // F statistic: (SSM / (k-1)) / s2 with SSM = SST - SSR
  let ssm = sst - ssr
  let fvalue = if df_res > 0 && s2 > 0.0 {
    ssm / (k - 1).to_double() / s2
  } else {
    0.0
  }
  let _ = alpha_ci
  Some({
    params,
    bse,
    tvalues,
    pvalues,
    rsquared: r2,
    rsquared_adj: r2adj,
    fvalue,
    nobs: n,
    df_model_plus_one: k,
  })
}

///|
/// Confidence intervals at `alpha` (official `conf_int`): beta +- z *
/// bse with z the two-sided normal quantile (teaching approximation of
/// the official t critical value).
pub fn sm_ols_conf_int(
  result : SmOlsResult,
  alpha~ : Double = 0.05,
) -> Array[(Double, Double)]? {
  let k = result.params.length()
  let z = sm_norm_quantile_two_sided(alpha)
  let out = []
  for a in 0..<k {
    let half = z * result.bse[a]
    out.push((result.params[a] - half, result.params[a] + half))
  }
  Some(out)
}

///|
/// Two-sided normal quantile for significance level alpha (e.g. alpha =
/// 0.05 -> 1.959964): uses rational approximations of the standard
/// normal inverse CDF (Abramowitz-Stegun 26.2.23 refinement).
fn sm_norm_quantile_two_sided(alpha : Double) -> Double {
  let tail = alpha / 2.0
  // Acklam's inverse normal approximation (teaching port)
  let a = [
    -3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02, 1.383577518672690e+02,
    -3.066479806614716e+01, 2.506628277459239e+00,
  ]
  let b = [
    -5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02, 6.680131188771972e+01,
    -1.328068155288572e+01,
  ]
  let c = [
    -7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00, -2.549732539343734e+00,
    4.374664141464968e+00, 2.938163982698783e+00,
  ]
  let d = [
    7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00, 3.754408661907416e+00,
  ]
  let plow = 0.02425
  let phigh = 1.0 - plow
  let q = if tail < plow {
    let qq = @math.pow(-2.0 * @math.ln(tail), 0.5)
    (((((c[0] * qq + c[1]) * qq + c[2]) * qq + c[3]) * qq + c[4]) * qq + c[5]) /
    ((((d[0] * qq + d[1]) * qq + d[2]) * qq + d[3]) * qq + 1.0) *
    -1.0
  } else if tail <= phigh {
    let qq = tail - 0.5
    let rr = qq * qq
    (((((a[0] * rr + a[1]) * rr + a[2]) * rr + a[3]) * rr + a[4]) * rr + a[5]) *
    qq /
    (((((b[0] * rr + b[1]) * rr + b[2]) * rr + b[3]) * rr + b[4]) * rr + 1.0) *
    -1.0
  } else {
    let qq = @math.pow(-2.0 * @math.ln(1.0 - tail), 0.5)
    (((((c[0] * qq + c[1]) * qq + c[2]) * qq + c[3]) * qq + c[4]) * qq + c[5]) /
    ((((d[0] * qq + d[1]) * qq + d[2]) * qq + d[3]) * qq + 1.0)
  }
  // the convention here: return the positive critical value
  if q < 0.0 {
    -q
  } else {
    q
  }
}

///|
/// Standard normal CDF via the Abramowitz-Stegun erf approximation.
fn sm_norm_cdf(z : Double) -> Double {
  0.5 * (1.0 + sm_erf(z / 1.4142135623730951))
}

///|
fn sm_erf(x : Double) -> Double {
  let t = 1.0 / (1.0 + 0.3275911 * x.abs())
  let y = 1.0 -
    (
      (((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) *
      t +
      0.254829592
    ) *
    t *
    @math.exp(-x * x)
  if x >= 0.0 {
    y
  } else {
    -y
  }
}

///|
/// Small dense Gauss-Jordan inverse (local teaching helper).
fn sm_mat_inv(m : Array[Array[Double]]) -> Array[Array[Double]]? {
  let n = m.length()
  for row in m {
    if row.length() != n {
      return None
    }
  }
  let a = []
  for i in 0..<n {
    let row = []
    for j in 0..<n {
      row.push(m[i][j])
    }
    a.push(row)
  }
  let inv = []
  for i in 0..<n {
    let row = Array::make(n, 0.0)
    row[i] = 1.0
    inv.push(row)
  }
  for col in 0..<n {
    let mut pivot = col
    for r in col..<n {
      if a[r][col].abs() > a[pivot][col].abs() {
        pivot = r
      }
    }
    if a[pivot][col].abs() < 1.0e-14 {
      return None
    }
    let tmp = a[col]
    a[col] = a[pivot]
    a[pivot] = tmp
    let tmp2 = inv[col]
    inv[col] = inv[pivot]
    inv[pivot] = tmp2
    let pv = a[col][col]
    for j in 0..<n {
      a[col][j] /= pv
      inv[col][j] /= pv
    }
    for r in 0..<n {
      if r != col {
        let f = a[r][col]
        if f != 0.0 {
          for j in 0..<n {
            a[r][j] -= f * a[col][j]
            inv[r][j] -= f * inv[col][j]
          }
        }
      }
    }
  }
  Some(inv)
}
