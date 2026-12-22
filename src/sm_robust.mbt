///|
/// statsmodels robust covariance alignment (`OLSResults.cov_HC0/HC1/HC2/
/// HC3` + `get_robustcov_results(cov_type='HAC')`, teaching port).
///
/// Official semantics (statsmodels 0.15 doc-level alignment, formulas
/// quoted from the OLSResults page):
/// - HC0 (White 1980): `V = (X'X)^{-1} X' diag(e_i^2) X (X'X)^{-1}`,
///   het_scale = resid^2.
/// - HC1 (MacKinnon-White 1985): `V = n/(n-p) HC0`.
/// - HC2: het_scale = resid^2/(1 - h_ii) with h_ii = x_i (X'X)^{-1} x_i'.
/// - HC3: het_scale = resid^2/(1 - h_ii)^2.
/// - HAC (Newey-West 1987): `V = (X'X)^{-1} S (X'X)^{-1}` with
///   `S = Ω_0 + Σ_{l=1..maxlags} w_l (Ω_l + Ω_l')` over the scored
///   regressors z_t = x_t e_t; Bartlett weights w_l = 1 - l/(maxlags+1)
///   (the official default kernel) or uniform w_l = 1; the official
///   `use_correction` small-sample correction scales the meat by
///   n/(n-k) (teaching level).
/// Official `get_robustcov_results` defaults to HC1 when unspecified;
/// robust inference uses the normal distribution when `use_t` is None
/// (documented).

///|
/// Robust covariance kinds (official cov_type strings).
pub(all) enum SmRobustCov {
  Hc0
  Hc1
  Hc2
  Hc3
  Hac
}

///|
/// Robust covariance result: the parameter estimates, the full sandwich
/// matrix and the robust standard errors.
pub(all) struct SmRobustResult {
  /// parameter estimates (intercept first, from the OLS fit)
  params : Array[Double]
  /// robust covariance matrix k x k
  cov : Array[Array[Double]]
  /// robust standard errors sqrt(diag(cov))
  bse : Array[Double]
}

///|
/// Build the design rows [1, x_i] (official `sm.add_constant`).
fn sm_robust_design(x : Array[Array[Double]]) -> Array[Array[Double]]? {
  let xd = []
  for row in x {
    let r = [1.0]
    for v in row {
      r.push(v)
    }
    xd.push(r)
  }
  Some(xd)
}

///|
/// Robust covariance for the OLS regression `y ~ 1 + x` (official
/// `OLSResults.cov_HC*` for HC0/HC1/HC2/HC3 and `cov_type='HAC'` with
/// `maxlags`/Bartlett kernel for HAC). Returns None for degenerate data.
pub fn sm_ols_robust_cov(
  x : Array[Array[Double]],
  y : Array[Double],
  kind~ : SmRobustCov = Hc1,
  maxlags~ : Int32 = 1,
  kernel_bartlett~ : Bool = true,
  use_correction~ : Bool = false,
) -> SmRobustResult? {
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
  let xd = match sm_robust_design(x) {
    Some(v) => v
    None => return None
  }
  let fit = match sm_ols_fit(x, y) {
    Some(v) => v
    None => return None
  }
  // residuals e_i = y_i - x_i' beta recomputed from the fit
  let e = Array::make(n, 0.0)
  for i in 0..<n {
    let mut pred = 0.0
    for a in 0..<k {
      pred += fit.params[a] * xd[i][a]
    }
    e[i] = y[i] - pred
  }
  let xtx_inv = match sm_mat_inv(sq_mat_xtx(xd, n, k)) {
    Some(v) => v
    None => return None
  }
  // meat matrix: per-observation weights times x_i x_i' (HC family), or
  // the Newey-West weighted autocovariance sum of scored regressors
  let meat = sq_mat(k, k, 0.0)
  match kind {
    Hc0 =>
      for i in 0..<n {
        let w = e[i] * e[i]
        for a in 0..<k {
          for b in 0..<k {
            meat[a][b] += w * xd[i][a] * xd[i][b]
          }
        }
      }
    Hc1 => {
      let corr = n.to_double() / (n - k).to_double()
      for i in 0..<n {
        let w = e[i] * e[i] * corr
        for a in 0..<k {
          for b in 0..<k {
            meat[a][b] += w * xd[i][a] * xd[i][b]
          }
        }
      }
    }
    Hc2 | Hc3 => {
      let hc2 = kind is Hc2
      for i in 0..<n {
        let mut h = 0.0
        for a in 0..<k {
          for b in 0..<k {
            h += xd[i][a] * xtx_inv[a][b] * xd[i][b]
          }
        }
        let d = 1.0 - h
        let base = e[i] * e[i]
        let w = if hc2 {
          if d.abs() < 1.0e-14 {
            return None
          }
          base / d
        } else {
          if d.abs() < 1.0e-14 {
            return None
          }
          base / (d * d)
        }
        for a in 0..<k {
          for b in 0..<k {
            meat[a][b] += w * xd[i][a] * xd[i][b]
          }
        }
      }
    }
    Hac => {
      // scored regressors z_t = e_t x_t
      let z : Array[Array[Double]] = []
      for t in 0..<n {
        let row = []
        for a in 0..<k {
          row.push(e[t] * xd[t][a])
        }
        z.push(row)
      }
      // Ω_0
      for t in 0..<n {
        for a in 0..<k {
          for b in 0..<k {
            meat[a][b] += z[t][a] * z[t][b]
          }
        }
      }
      // lagged autocovariances with kernel weights, symmetrized
      for l in 1..<=maxlags {
        let w = if kernel_bartlett {
          1.0 - l.to_double() / (maxlags + 1).to_double()
        } else {
          1.0
        }
        let om = sq_mat(k, k, 0.0)
        for t in l..<n {
          for a in 0..<k {
            for b in 0..<k {
              om[a][b] += z[t][a] * z[t - l][b]
            }
          }
        }
        for a in 0..<k {
          for b in 0..<k {
            meat[a][b] += w * (om[a][b] + om[b][a])
          }
        }
      }
      if use_correction {
        let corr = n.to_double() / (n - k).to_double()
        for a in 0..<k {
          for b in 0..<k {
            meat[a][b] *= corr
          }
        }
      }
    }
  }
  // sandwich: V = B M B with B = (X'X)^{-1}
  let cov = sq_mat(k, k, 0.0)
  for a in 0..<k {
    for b in 0..<k {
      let mut s = 0.0
      for c in 0..<k {
        s += xtx_inv[a][c] * meat[c][b]
      }
      cov[a][b] = s
    }
  }
  let final_cov = sq_mat(k, k, 0.0)
  for a in 0..<k {
    for b in 0..<k {
      let mut s = 0.0
      for c in 0..<k {
        s += cov[a][c] * xtx_inv[c][b]
      }
      final_cov[a][b] = s
    }
  }
  let bse = Array::make(k, 0.0)
  for a in 0..<k {
    bse[a] = @math.pow(
      if final_cov[a][a] > 0.0 {
        final_cov[a][a]
      } else {
        0.0
      },
      0.5,
    )
  }
  Some({ params: fit.params, cov: final_cov, bse, })
}

///|
/// X'X for the design rows.
fn sq_mat_xtx(
  xd : Array[Array[Double]],
  _n : Int32,
  k : Int32,
) -> Array[Array[Double]] {
  let m = sq_mat(k, k, 0.0)
  let n = xd.length()
  for a in 0..<k {
    for b in 0..<k {
      let mut s = 0.0
      for i in 0..<n {
        s += xd[i][a] * xd[i][b]
      }
      m[a][b] = s
    }
  }
  m
}
