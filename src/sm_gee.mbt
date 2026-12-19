///|
/// statsmodels GEE alignment (`statsmodels.genmod.generalized_
/// estimating_equations.GEE`, teaching port over the Gaussian identity
/// link).
///
/// Official semantics (statsmodels 0.15 doc-level alignment): the
/// defaults are `family=Gaussian` and `cov_struct=Independence`; the
/// working correlation structures used here are Independence,
/// Exchangeable and Autoregressive (official `sm.cov_struct.*`). The
/// Gaussian identity-link GEE is the iteratively reweighted generalized
/// least squares over the cluster-blocked working covariance
/// V_i = σ² R_i(α):
///   β = (Σ X_i' R_i^{-1} X_i)^{-1} Σ X_i' R_i^{-1} y_i
/// with the Pearson scale estimate Σ(y−μ)²/(N−p) (official
/// `estimate_scale` for the Gaussian family). The default covariance
/// reporting is the Liang-Zeger (1986) robust sandwich (agreeing with
/// R's gee); the naive model-based covariance is only correct when the
/// working structure is correct (documented). The exchangeable/AR(1)
/// working parameters are estimated from the within-cluster residual
/// correlations (teaching level against the official
/// `cov_struct.update_state_params`); α is clamped to [−0.95, 0.95]
/// to keep R_i invertible (documented).

///|
/// Working correlation structure kinds (official cov_struct classes).
pub(all) enum SmGeeWorking {
  Independence
  Exchangeable
  Ar1
}

///|
/// GEE fit result: estimates plus naive and robust standard errors.
pub(all) struct SmGeeResult {
  /// regression coefficients (no implicit intercept column)
  beta : Array[Double]
  /// working correlation parameter (0 for independence)
  alpha : Double
  /// Pearson scale estimate (official estimate_scale)
  scale : Double
  /// naive model-based standard errors
  bse_naive : Array[Double]
  /// robust sandwich standard errors (Liang-Zeger default)
  bse_robust : Array[Double]
  /// iteration count
  n_iter : Int32
}

///|
/// Group the observation indices by cluster label preserving first
/// appearance order (official `cluster_list` semantics).
fn sm_gee_clusters(groups : Array[Int32]) -> Array[Array[Int32]] {
  let keys : Array[Int32] = []
  let out : Array[Array[Int32]] = []
  for i in 0..<groups.length() {
    let g = groups[i]
    let mut found = -1
    for c in 0..<keys.length() {
      if keys[c] == g {
        found = c
      }
    }
    if found < 0 {
      keys.push(g)
      out.push([i])
    } else {
      out[found].push(i)
    }
  }
  out
}

///|
/// Assemble the unscaled GEE blocks for a given (beta, alpha):
/// A0 = Σ X_i' R_i^{-1} X_i, rhs = Σ X_i' R_i^{-1} y_i and the
/// sandwich middle B0 = Σ (X_i' R_i^{-1} e_i)(X_i' R_i^{-1} e_i)'.
/// Returns None when a working covariance is singular.
fn sm_gee_assemble(
  x : Array[Array[Double]],
  y : Array[Double],
  clusters : Array[Array[Int32]],
  beta : Array[Double],
  alpha : Double,
  working : SmGeeWorking,
) -> (Array[Array[Double]], Array[Double], Array[Array[Double]])? {
  let p = x[0].length()
  let a0 = sq_mat(p, p, 0.0)
  let rhs = Array::make(p, 0.0)
  let b0 = sq_mat(p, p, 0.0)
  for cl in clusters {
    let m = cl.length()
    // working correlation R(α)
    let r = sq_mat(m, m, 0.0)
    for i in 0..<m {
      r[i][i] = 1.0
    }
    for i in 0..<m {
      for j in 0..<m {
        if i != j {
          match working {
            Independence => ()
            Exchangeable => r[i][j] = alpha
            Ar1 => r[i][j] = @math.pow(alpha, (i - j).abs().to_double())
          }
        }
      }
    }
    let rinv = match sm_mat_inv(r) {
      Some(v) => v
      None => return None
    }
    // transformed rows: Rinv x_c, Rinv y_c, Rinv e_c
    let wx = sq_mat(m, p, 0.0)
    let wy = Array::make(m, 0.0)
    let we = Array::make(m, 0.0)
    for i in 0..<m {
      let idx = cl[i]
      let mut e = 0.0
      for a in 0..<p {
        e += beta[a] * x[idx][a]
      }
      e = y[idx] - e
      for b in 0..<m {
        let jdx = cl[b]
        wy[i] += rinv[i][b] * y[jdx]
        we[i] += rinv[i][b] * e
        for a in 0..<p {
          wx[i][a] += rinv[i][b] * x[jdx][a]
        }
      }
    }
    // B0 middle block: Σ (X' Rinv e)(X' Rinv e)' as the outer product
    // of v_a = Σ_i we[i] x_{c[i]}[a]
    let v = Array::make(p, 0.0)
    for a in 0..<p {
      let mut s = 0.0
      for i in 0..<m {
        s += we[i] * x[cl[i]][a]
      }
      v[a] = s
    }
    for a in 0..<p {
      for b in 0..<p {
        b0[a][b] += v[a] * v[b]
      }
    }
    // rhs: Σ_i x_{c[i]}' (Rinv y)_i
    for a in 0..<p {
      let mut s = 0.0
      for i in 0..<m {
        s += x[cl[i]][a] * wy[i]
      }
      rhs[a] += s
    }
    // A0: Σ_i x_{c[i]}' (Rinv x_{c[i]})_i
    for a in 0..<p {
      for b in 0..<p {
        let mut s = 0.0
        for i in 0..<m {
          s += x[cl[i]][a] * wx[i][b]
        }
        a0[a][b] += s
      }
    }
  }
  Some((a0, rhs, b0))
}

///|
/// Gaussian identity-link GEE fit (official `GEE(y, X, groups).fit()`
/// teaching port). `x` carries no implicit intercept (the official GEE
/// expects the user to add one). Returns None for degenerate inputs.
pub fn sm_gee_fit(
  y : Array[Double],
  x : Array[Array[Double]],
  groups : Array[Int32],
  working~ : SmGeeWorking = Independence,
  max_iter~ : Int32 = 20,
  ctol~ : Double = 1.0e-8,
) -> SmGeeResult? {
  let n = y.length()
  if n == 0 || x.length() != n || groups.length() != n {
    return None
  }
  let p = x[0].length()
  if p == 0 {
    return None
  }
  for row in x {
    if row.length() != p {
      return None
    }
  }
  if n <= p {
    return None
  }
  let clusters = sm_gee_clusters(groups)
  // start from the OLS solution, computed through the independence
  // GEE blocks (the official GEE takes x as-is: no implicit intercept
  // column is added here, so `sm_ols_fit` cannot be reused for the
  // start)
  let zero = Array::make(p, 0.0)
  let init = match sm_gee_assemble(x, y, clusters, zero, 0.0, Independence) {
    Some(v) => v
    None => return None
  }
  let (a_init, rhs_init, _) = init
  let a_init_inv = match sm_mat_inv(a_init) {
    Some(v) => v
    None => return None
  }
  let beta : Array[Double] = []
  for a in 0..<p {
    let mut s = 0.0
    for b in 0..<p {
      s += a_init_inv[a][b] * rhs_init[b]
    }
    beta.push(s)
  }
  let mut alpha = 0.0
  let mut n_iter = 0
  for _it in 0..<max_iter {
    // residual scale for the working parameter update
    let mut ssr = 0.0
    for i in 0..<n {
      let mut mu = 0.0
      for a in 0..<p {
        mu += beta[a] * x[i][a]
      }
      let d = y[i] - mu
      ssr += d * d
    }
    let scale0 = ssr / (n - p).to_double()
    // working correlation parameter from within-cluster residual
    // correlations (teaching level)
    let mut num = 0.0
    let mut den = 0.0
    match working {
      Independence => ()
      Exchangeable =>
        for cl in clusters {
          if cl.length() >= 2 {
            for a in 0..<cl.length() {
              for b in (a + 1)..<cl.length() {
                let mut ma = 0.0
                let mut mb = 0.0
                for c in 0..<p {
                  ma += beta[c] * x[cl[a]][c]
                  mb += beta[c] * x[cl[b]][c]
                }
                num += (y[cl[a]] - ma) * (y[cl[b]] - mb)
                den += 1.0
              }
            }
          }
        }
      Ar1 =>
        for cl in clusters {
          for t in 0..<(cl.length() - 1) {
            let mut ma = 0.0
            let mut mb = 0.0
            for c in 0..<p {
              ma += beta[c] * x[cl[t]][c]
              mb += beta[c] * x[cl[t + 1]][c]
            }
            num += (y[cl[t]] - ma) * (y[cl[t + 1]] - mb)
            den += 1.0
          }
        }
    }
    if den > 0.0 && scale0 > 0.0 {
      alpha = num / (den * scale0)
      if alpha > 0.95 {
        alpha = 0.95
      } else if alpha < -0.95 {
        alpha = -0.95
      }
    } else {
      alpha = 0.0
    }
    // beta update: generalized least squares over the working blocks
    let blocks = match sm_gee_assemble(x, y, clusters, beta, alpha, working) {
      Some(v) => v
      None => return None
    }
    let (a0, rhs, _b0) = blocks
    let a0_inv = match sm_mat_inv(a0) {
      Some(v) => v
      None => return None
    }
    let beta_new = Array::make(p, 0.0)
    for a in 0..<p {
      let mut s = 0.0
      for b in 0..<p {
        s += a0_inv[a][b] * rhs[b]
      }
      beta_new[a] = s
    }
    let mut delta = 0.0
    for a in 0..<p {
      let d = (beta_new[a] - beta[a]).abs()
      if d > delta {
        delta = d
      }
      beta[a] = beta_new[a]
    }
    n_iter += 1
    if delta < ctol {
      break
    }
  }
  // final covariance reporting at the converged (beta, alpha)
  let blocks = match sm_gee_assemble(x, y, clusters, beta, alpha, working) {
    Some(v) => v
    None => return None
  }
  let (a0, _rhs, b0) = blocks
  let a0_inv = match sm_mat_inv(a0) {
    Some(v) => v
    None => return None
  }
  let mut ssr = 0.0
  for i in 0..<n {
    let mut mu = 0.0
    for a in 0..<p {
      mu += beta[a] * x[i][a]
    }
    let d = y[i] - mu
    ssr += d * d
  }
  let scale = ssr / (n - p).to_double()
  // naive: scale * A0^{-1}
  let naive = sq_mat(p, p, 0.0)
  for a in 0..<p {
    for b in 0..<p {
      naive[a][b] = scale * a0_inv[a][b]
    }
  }
  // robust: A0^{-1} B0 A0^{-1}
  let mid = sq_mat(p, p, 0.0)
  for a in 0..<p {
    for b in 0..<p {
      let mut s = 0.0
      for c in 0..<p {
        s += a0_inv[a][c] * b0[c][b]
      }
      mid[a][b] = s
    }
  }
  let robust = sq_mat(p, p, 0.0)
  for a in 0..<p {
    for b in 0..<p {
      let mut s = 0.0
      for c in 0..<p {
        s += mid[a][c] * a0_inv[c][b]
      }
      robust[a][b] = s
    }
  }
  let bse_naive = Array::make(p, 0.0)
  let bse_robust = Array::make(p, 0.0)
  for a in 0..<p {
    bse_naive[a] = @math.pow(
      if naive[a][a] > 0.0 {
        naive[a][a]
      } else {
        0.0
      },
      0.5,
    )
    bse_robust[a] = @math.pow(
      if robust[a][a] > 0.0 {
        robust[a][a]
      } else {
        0.0
      },
      0.5,
    )
  }
  Some({ beta, alpha, scale, bse_naive, bse_robust, n_iter, })
}
