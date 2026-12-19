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
/// `Unstructured` estimates a free correlation per within-cluster
/// position pair (teaching level: cross-cluster averaging of the
/// standardized residual products); `Stationary` estimates one value
/// per lag depth (official `cov_struct.Stationary` teaching port).
pub(all) enum SmGeeWorking {
  Independence
  Exchangeable
  Ar1
  Unstructured
  Stationary
}

///|
/// GEE fit result: estimates plus naive and robust standard errors.
pub(all) struct SmGeeResult {
  /// regression coefficients (no implicit intercept column)
  beta : Array[Double]
  /// working correlation parameter (0 for independence; the scalar
  /// estimate for Exchangeable/AR(1); the lag-1 estimate summary for
  /// Unstructured/Stationary)
  alpha : Double
  /// Pearson scale estimate (official estimate_scale)
  scale : Double
  /// naive model-based standard errors
  bse_naive : Array[Double]
  /// robust sandwich standard errors (Liang-Zeger default)
  bse_robust : Array[Double]
  /// Mancl-DeRouen (2001) bias-reduced standard errors (official
  /// cov_type='bias_reduced'); empty unless cov_bc0=true
  bse_bc0 : Array[Double]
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
/// Assemble the unscaled GEE blocks for a given (beta, alpha lookup):
/// A0 = Σ X_i' R_i^{-1} X_i, rhs = Σ X_i' R_i^{-1} y_i and the
/// sandwich middle B0 = Σ (X_i' R_i^{-1} e_i)(X_i' R_i^{-1} e_i)'.
/// `alpha_of(i, j)` returns the working correlation between cluster
/// positions i and j (0 for Independence). Returns None when a working
/// covariance is singular.
fn sm_gee_assemble(
  x : Array[Array[Double]],
  y : Array[Double],
  clusters : Array[Array[Int32]],
  beta : Array[Double],
  alpha_of : (Int32, Int32) -> Double,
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
            _ => r[i][j] = alpha_of(i, j)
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
    // residuals per observation, then the transformed rows; the
    // sandwich/score rows consume the residual of the *b-th*
    // observation ((R^{-1} e)_i = Σ_b rinv[i][b]·e_b)
    let ea = Array::make(m, 0.0)
    for i in 0..<m {
      let idx = cl[i]
      let mut e = 0.0
      for a in 0..<p {
        e += beta[a] * x[idx][a]
      }
      ea[i] = y[idx] - e
    }
    let wy = Array::make(m, 0.0)
    let we = Array::make(m, 0.0)
    for i in 0..<m {
      for b in 0..<m {
        let jdx = cl[b]
        wy[i] += rinv[i][b] * y[jdx]
        we[i] += rinv[i][b] * ea[b]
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
/// Clamp the working correlation parameter into [−0.95, 0.95] to keep
/// R invertible (teaching level, documented).
fn sm_gee_clamp_alpha(v : Double) -> Double {
  if v > 0.95 {
    0.95
  } else if v < -0.95 {
    -0.95
  } else {
    v
  }
}

///|
/// Build the working correlation lookup from the estimated parameters.
/// The closure captures immutable snapshots (MoonBit closures cannot
/// capture mutable bindings).
fn sm_gee_alpha_lookup(
  working : SmGeeWorking,
  alpha : Double,
  alpha_pos : Array[Array[Double]],
  alpha_lag : Array[Double],
) -> (Int32, Int32) -> Double {
  match working {
    Independence => fn(_i, _j) { 0.0 }
    Exchangeable => fn(_i, _j) { alpha }
    Ar1 => fn(i, j) { @math.pow(alpha, (i - j).abs().to_double()) }
    Unstructured =>
      fn(i, j) {
        if i < j {
          alpha_pos[i][j - i - 1]
        } else {
          alpha_pos[j][i - j - 1]
        }
      }
    Stationary => fn(i, j) { alpha_lag[(i - j).abs() - 1] }
  }
}

///|
/// Mancl-DeRouen (2001) bias-reduced covariance (official
/// cov_type='bias_reduced', `_bc_covmat` source alignment): per cluster
///   vinv_d = V^{-1} D (with V = diag(√V(μ)) R diag(√V(μ)), D = diag(V(μ))X)
///   H = (vinv_d · cov_naive · D')^T the m x m cluster leverage with
///       cov_naive = scale·A0^{-1} (the scale factors cancel)
///   aresid = (I − H)^{-1} resid   (raw residuals)
///   srt = D' V^{-1} aresid
///   bcm += srt srt'
/// and cov_bc = cov_naive · bcm · cov_naive = A0^{-1} Σ(srt srt') A0^{-1}
/// after the scale cancellation. Singular leverages fall back to the
/// identity (documented teaching fallback).
fn sm_gee_bc0_bse(
  x : Array[Array[Double]],
  y : Array[Double],
  clusters : Array[Array[Int32]],
  beta : Array[Double],
  alpha_of : (Int32, Int32) -> Double,
  working : SmGeeWorking,
  a0_inv : Array[Array[Double]],
  family~ : SmGeeFamily = Gaussian,
) -> Array[Double]? {
  let p = x[0].length()
  let bcm = sq_mat(p, p, 0.0)
  for cl in clusters {
    let m = cl.length()
    // per-observation means, sdev and raw residuals; D = diag(V(μ))X
    let dmat = sq_mat(m, p, 0.0)
    let sdev = Array::make(m, 0.0)
    let resid = Array::make(m, 0.0)
    for i in 0..<m {
      let idx = cl[i]
      let mut eta = 0.0
      for a in 0..<p {
        eta += beta[a] * x[idx][a]
      }
      let mv = sm_gee_linkinv(family, eta)
      let bv = @math.pow(sm_gee_varf(family, mv), 0.5)
      sdev[i] = bv
      resid[i] = y[idx] - mv
      for a in 0..<p {
        dmat[i][a] = bv * bv * x[idx][a]
      }
    }
    let r = sq_mat(m, m, 0.0)
    for i in 0..<m {
      r[i][i] = 1.0
    }
    for i in 0..<m {
      for j in 0..<m {
        if i != j {
          match working {
            Independence => ()
            _ => r[i][j] = alpha_of(i, j)
          }
        }
      }
    }
    let rinv = match sm_mat_inv(r) {
      Some(v) => v
      None => return None
    }
    // vinv_d = V^{-1} dmat: (V^{-1} y)_k = (1/sdev_k) Σ_j Rinv[k][j] y_j/sdev_j
    let vinv_d = sq_mat(m, p, 0.0)
    for i in 0..<m {
      for k in 0..<m {
        let w = rinv[i][k] / sdev[k]
        for a in 0..<p {
          vinv_d[i][a] += w * dmat[k][a]
        }
      }
      for a in 0..<p {
        vinv_d[i][a] /= sdev[i]
      }
    }
    // cluster leverage H = (vinv_d · A0^{-1} · D')^T (m x m)
    let raw = sq_mat(m, p, 0.0)
    for i in 0..<m {
      for c in 0..<p {
        let mut s = 0.0
        for cc in 0..<p {
          s += vinv_d[i][cc] * a0_inv[cc][c]
        }
        raw[i][c] = s
      }
    }
    let hraw = sq_mat(m, m, 0.0)
    for i in 0..<m {
      for j in 0..<m {
        let mut s = 0.0
        for a in 0..<p {
          s += raw[i][a] * dmat[j][a]
        }
        // official hmat = (raw @ dmat^T)^T
        hraw[j][i] = s
      }
    }
    let adj = sq_mat(m, m, 0.0)
    for i in 0..<m {
      for j in 0..<m {
        adj[i][j] = (if i == j { 1.0 } else { 0.0 }) - hraw[i][j]
      }
    }
    let adjinv = match sm_mat_inv(adj) {
      Some(v) => v
      None => {
        let ident = sq_mat(m, m, 0.0)
        for i in 0..<m {
          ident[i][i] = 1.0
        }
        ident
      }
    }
    let aresid = Array::make(m, 0.0)
    for i in 0..<m {
      let mut s = 0.0
      for j in 0..<m {
        s += adjinv[i][j] * resid[j]
      }
      aresid[i] = s
    }
    // srt = D' V^{-1} aresid
    let vinv_ar = Array::make(m, 0.0)
    for i in 0..<m {
      let mut s = 0.0
      for k in 0..<m {
        s += rinv[i][k] * aresid[k] / sdev[k]
      }
      vinv_ar[i] = s / sdev[i]
    }
    let srt = Array::make(p, 0.0)
    for a in 0..<p {
      let mut s = 0.0
      for k in 0..<m {
        s += dmat[k][a] * vinv_ar[k]
      }
      srt[a] = s
    }
    for a in 0..<p {
      for b in 0..<p {
        bcm[a][b] += srt[a] * srt[b]
      }
    }
  }
  // cov_bc = A0^{-1} bcm A0^{-1}
  let mid = sq_mat(p, p, 0.0)
  for a in 0..<p {
    for b in 0..<p {
      let mut s = 0.0
      for c in 0..<p {
        s += a0_inv[a][c] * bcm[c][b]
      }
      mid[a][b] = s
    }
  }
  let cov = sq_mat(p, p, 0.0)
  for a in 0..<p {
    for b in 0..<p {
      let mut s = 0.0
      for c in 0..<p {
        s += mid[a][c] * a0_inv[c][b]
      }
      cov[a][b] = s
    }
  }
  let bse = Array::make(p, 0.0)
  for a in 0..<p {
    bse[a] = @math.pow(if cov[a][a] > 0.0 { cov[a][a] } else { 0.0 }, 0.5)
  }
  Some(bse)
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
  cov_bc0~ : Bool = false,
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
  let init = match
    sm_gee_assemble(
      x,
      y,
      clusters,
      zero,
      sm_gee_alpha_lookup(Independence, 0.0, [], []),
      Independence,
    ) {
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
  // Unstructured position-pair / Stationary lag tables rebuilt each
  // iteration from the residuals
  let mut alpha_pos : Array[Array[Double]] = []
  let mut alpha_lag : Array[Double] = []
  let mut n_iter = 0
  for _it in 0..<max_iter {
    // residuals and Pearson scale at the current beta
    let e = Array::make(n, 0.0)
    let mut ssr = 0.0
    for i in 0..<n {
      let mut mu = 0.0
      for a in 0..<p {
        mu += beta[a] * x[i][a]
      }
      e[i] = y[i] - mu
      ssr += e[i] * e[i]
    }
    let scale0 = ssr / (n - p).to_double()
    // working correlation parameter estimates from within-cluster
    // residual correlations (teaching level)
    let mut num = 0.0
    let mut den = 0.0
    match working {
      Independence => ()
      Exchangeable =>
        for cl in clusters {
          if cl.length() >= 2 {
            for a in 0..<cl.length() {
              for b in (a + 1)..<cl.length() {
                num += e[cl[a]] * e[cl[b]]
                den += 1.0
              }
            }
          }
        }
      Ar1 =>
        for cl in clusters {
          for t in 0..<(cl.length() - 1) {
            num += e[cl[t]] * e[cl[t + 1]]
            den += 1.0
          }
        }
      Unstructured => {
        // free correlation per within-cluster position pair, averaged
        // over the clusters long enough to carry both positions
        let mut m_max = 0
        for cl in clusters {
          if cl.length() > m_max {
            m_max = cl.length()
          }
        }
        let tab : Array[Array[Double]] = []
        for a in 0..<m_max {
          tab.push(Array::make(m_max - 1 - a, 0.0))
        }
        for a in 0..<m_max {
          for b in (a + 1)..<m_max {
            let mut num2 = 0.0
            let mut den2 = 0.0
            for cl in clusters {
              if cl.length() > b {
                num2 += e[cl[a]] * e[cl[b]]
                den2 += 1.0
              }
            }
            let v = if den2 > 0.0 && scale0 > 0.0 {
              sm_gee_clamp_alpha(num2 / (den2 * scale0))
            } else {
              0.0
            }
            tab[a][b - a - 1] = v
          }
        }
        alpha_pos = tab
        alpha = if m_max >= 2 { alpha_pos[0][0] } else { 0.0 }
      }
      Stationary => {
        // one correlation per lag depth, averaged over the pairs
        let mut m_max = 0
        for cl in clusters {
          if cl.length() > m_max {
            m_max = cl.length()
          }
        }
        let lag = Array::make(if m_max > 1 { m_max - 1 } else { 1 }, 0.0)
        for d in 1..<m_max {
          let mut num2 = 0.0
          let mut den2 = 0.0
          for cl in clusters {
            for t in 0..<(cl.length() - d) {
              num2 += e[cl[t]] * e[cl[t + d]]
              den2 += 1.0
            }
          }
          lag[d - 1] = if den2 > 0.0 && scale0 > 0.0 {
            sm_gee_clamp_alpha(num2 / (den2 * scale0))
          } else {
            0.0
          }
        }
        alpha_lag = lag
        alpha = if m_max >= 2 { alpha_lag[0] } else { 0.0 }
      }
    }
    if working is Exchangeable || working is Ar1 {
      if den > 0.0 && scale0 > 0.0 {
        alpha = sm_gee_clamp_alpha(num / (den * scale0))
      } else {
        alpha = 0.0
      }
    }
    // beta update: generalized least squares over the working blocks
    let alpha_of = sm_gee_alpha_lookup(working, alpha, alpha_pos, alpha_lag)
    let blocks = match
      sm_gee_assemble(x, y, clusters, beta, alpha_of, working) {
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
  let alpha_of = sm_gee_alpha_lookup(working, alpha, alpha_pos, alpha_lag)
  let blocks = match sm_gee_assemble(x, y, clusters, beta, alpha_of, working) {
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
  // optional Mancl-DeRouen bias-reduced standard errors
  let bse_bc0 = if cov_bc0 {
    match sm_gee_bc0_bse(x, y, clusters, beta, alpha_of, working, a0_inv) {
      Some(v) => v
      None => return None
    }
  } else {
    []
  }
  Some({ beta, alpha, scale, bse_naive, bse_robust, bse_bc0, n_iter, })
}
