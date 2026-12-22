///|
/// statsmodels GEE alignment (`statsmodels.genmod.generalized_
/// estimating_equations.GEE`, teaching port over the Gaussian identity
/// link).
///
/// Official semantics (statsmodels 0.15 doc-level alignment): the
/// defaults are `family=Gaussian` and `cov_struct=Independence`; the
/// working correlation structures used here are Independence,
/// Exchangeable, Autoregressive, Unstructured, Stationary, Nested and
/// GlobalOddsRatio (official `sm.cov_struct.*`). The
/// Gaussian identity-link GEE is the iteratively reweighted generalized
/// least squares over the cluster-blocked working covariance
/// V_i = σ² R_i(α):
///   β = (Σ X_i' R_i^{-1} X_i)^{-1} Σ X_i' R_i^{-1} y_i
/// with the Pearson scale estimate Σ(y−μ)²/(N−p) (official
/// `estimate_scale` for the Gaussian family). The default covariance
/// reporting is the Liang-Zeger (1986) robust sandwich (agreeing with
/// R's gee); the naive model-based covariance is only correct when the
/// working structure is correct (documented). The working parameters
/// are estimated from the within-cluster residual correlations
/// (teaching level against the official `cov_struct.update`) and are
/// never clamped; when the assembled R_i is singular or not positive
/// definite the solve recovers through the official
/// `covariance_matrix_solve` semantics — a Cholesky attempt, then the
/// `cov_nearest` clipped projection with the threshold doubling from
/// 1e-2 over 20 attempts, then the diagonal fallback (`sm_gee_psd_inv`).

///|
/// Working correlation structure kinds (official cov_struct classes).
/// `Unstructured` estimates a free correlation per within-cluster
/// position pair (teaching level: cross-cluster averaging of the
/// standardized residual products); `Stationary` estimates one value
/// per lag depth (official `cov_struct.Stationary` teaching port);
/// `Nested` carries the official variance-component estimate (the
/// labels come through `dep_data`); `GlobalOddsRatio` is only valid
/// for the Binomial family path (official categorical cov_struct over
/// binary indicators, teaching port).
pub(all) enum SmGeeWorking {
  Independence
  Exchangeable
  Ar1
  Unstructured
  Stationary
  Nested
  GlobalOddsRatio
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
  /// cov_type='bias_reduced'); empty unless cov_bc=true
  bse_bc0 : Array[Double]
  /// Nested variance components (official `cov_struct.Nested`,
  /// intercept column first: vcomp[0] is the residual component);
  /// empty unless working=Nested
  vcomp : Array[Double]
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
/// A0 = Σ X_i' R_i^{-1} W_i X_i, rhs = Σ X_i' R_i^{-1} W_i (y−off)_i
/// and the sandwich middle B0 = Σ (X_i' R_i^{-1} w e_i)(…)' following
/// the official weighting convention (the case weights enter the
/// solve right-hand sides only, the outer dmat stays unweighted).
/// `alpha_of(ci, i, j)` returns the working correlation between
/// cluster ci positions i and j (0 for Independence). `off` carries
/// the eta offset (offset + log(exposure)). Returns None when a
/// working covariance is singular.
fn sm_gee_assemble(
  x : Array[Array[Double]],
  y : Array[Double],
  clusters : Array[Array[Int32]],
  beta : Array[Double],
  alpha_of : (Int32, Int32, Int32) -> Double,
  working : SmGeeWorking,
  off : Array[Double],
  w : Array[Double],
) -> (Array[Array[Double]], Array[Double], Array[Array[Double]])? {
  let p = x[0].length()
  let a0 = sq_mat(p, p, 0.0)
  let rhs = Array::make(p, 0.0)
  let b0 = sq_mat(p, p, 0.0)
  for ci in 0..<clusters.length() {
    let cl = clusters[ci]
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
            _ => r[i][j] = alpha_of(ci, i, j)
          }
        }
      }
    }
    let rinv = match sm_gee_psd_inv(r) {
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
      let mut e = off[idx]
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
        let wb = w[jdx]
        wy[i] += rinv[i][b] * wb * (y[jdx] - off[jdx])
        we[i] += rinv[i][b] * wb * ea[b]
        for a in 0..<p {
          wx[i][a] += rinv[i][b] * wb * x[jdx][a]
        }
      }
    }
    // B0 middle block: Σ (X' Rinv w e)(X' Rinv w e)' as the outer
    // product of v_a = Σ_i we[i] x_{c[i]}[a]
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
    // rhs: Σ_i x_{c[i]}' (Rinv w (y−off))_i
    for a in 0..<p {
      let mut s = 0.0
      for i in 0..<m {
        s += x[cl[i]][a] * wy[i]
      }
      rhs[a] += s
    }
    // A0: Σ_i x_{c[i]}' (Rinv w x_{c[i]})_i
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
/// Cholesky positivity check of a symmetric matrix (the official
/// covariance_matrix_solve attempts `cho_factor` and reacts to
/// LinAlgError): a non-positive or non-finite pivot means the working
/// covariance is singular or not positive definite and needs the
/// cov_nearest projection.
fn sm_gee_cho_ok(vmat : Array[Array[Double]]) -> Bool {
  let n = vmat.length()
  let l = sq_mat(n, n, 0.0)
  for i in 0..<n {
    for j in 0..<=i {
      let mut acc = vmat[i][j]
      for k in 0..<j {
        acc -= l[i][k] * l[j][k]
      }
      if i == j {
        if acc <= 1.0e-12 || !acc.is_finite() {
          return false
        }
        l[i][i] = acc.sqrt()
      } else {
        if l[j][j] == 0.0 {
          return false
        }
        l[i][j] = acc / l[j][j]
      }
    }
  }
  true
}

///|
/// Working covariance solve (official `CovStruct.covariance_matrix_solve`
/// teaching port): the matrix is factored as-is first; when that fails
/// because the matrix is singular or not positive definite, it is
/// projected to the nearest such matrix by clipping the eigenvalues at
/// a threshold that starts at 1e-2 and doubles over 20 attempts
/// (official `cov_nearest(method='clipped')`), and the last resort is
/// the diagonal matrix (official fallback). Returns the inverse or
/// None for degenerate inputs. This replaces the earlier teaching-level
/// clamping of the association parameter — the official updates leave
/// the dependence parameter unclamped and let the solve recover.
fn sm_gee_psd_inv(vmat : Array[Array[Double]]) -> Array[Array[Double]]? {
  let n = vmat.length()
  if sm_gee_cho_ok(vmat) {
    return sm_mat_inv(vmat)
  }
  let mut threshold = 1.0e-2
  for _try in 0..<20 {
    let (eig, vec) = rop_jacobi_eigen(vmat)
    let fixed = sq_mat(n, n, 0.0)
    for i in 0..<n {
      for j in 0..<n {
        let mut acc = 0.0
        for k in 0..<n {
          let lk = if eig[k] < threshold { threshold } else { eig[k] }
          acc += vec[i][k] * lk * vec[j][k]
        }
        fixed[i][j] = acc
      }
    }
    if sm_gee_cho_ok(fixed) {
      return sm_mat_inv(fixed)
    }
    threshold *= 2.0
  }
  let diag = sq_mat(n, n, 0.0)
  for i in 0..<n {
    diag[i][i] = vmat[i][i]
  }
  sm_mat_inv(diag)
}

///|
/// Build the working correlation lookup from the estimated parameters.
/// The closure takes (cluster index, within-cluster position i, j) so
/// the Nested branch can map positions back to the observation labels
/// in `dep_data`. The closures capture immutable snapshots (MoonBit
/// closures cannot capture mutable bindings).
fn sm_gee_alpha_lookup(
  working : SmGeeWorking,
  alpha : Double,
  alpha_pos : Array[Array[Double]],
  alpha_lag : Array[Double],
  vcomp : Array[Double],
  nest_scale : Double,
  dep_data : Array[Array[Int32]],
  clusters : Array[Array[Int32]],
) -> (Int32, Int32, Int32) -> Double {
  match working {
    Independence => fn(_ci, _i, _j) { 0.0 }
    Exchangeable => fn(_ci, _i, _j) { alpha }
    Ar1 => fn(_ci, i, j) { @math.pow(alpha, (i - j).abs().to_double()) }
    Unstructured =>
      fn(_ci, i, j) {
        if i < j {
          alpha_pos[i][j - i - 1]
        } else {
          alpha_pos[j][i - j - 1]
        }
      }
    Stationary => fn(_ci, i, j) { alpha_lag[(i - j).abs() - 1] }
    Nested =>
      fn(ci, i, j) {
        // official covariance_matrix: vmat = c[ilabel]/scale with
        // c = [scale, cumsum(vcomp)] and ilabel = ncm + 1 for a pair
        // sharing ncm nesting levels (the diagonal uses c[0] = scale)
        let cl = clusters[ci]
        let oi = cl[i]
        let oj = cl[j]
        let mut ncm = 0
        for t in 0..<dep_data[0].length() {
          if dep_data[oi][t] == dep_data[oj][t] {
            ncm += 1
          }
        }
        let mut s = nest_scale
        for t in 0..<=ncm {
          s += vcomp[t]
        }
        s / nest_scale
      }
    GlobalOddsRatio => fn(_ci, _i, _j) { alpha }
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
  alpha_of : (Int32, Int32, Int32) -> Double,
  working : SmGeeWorking,
  a0_inv : Array[Array[Double]],
  family~ : SmGeeFamily = Gaussian,
  off~ : Array[Double] = [],
  w~ : Array[Double] = [],
) -> Array[Double]? {
  let p = x[0].length()
  let bcm = sq_mat(p, p, 0.0)
  let has_w = w.length() == y.length() && w.length() > 0
  for ci in 0..<clusters.length() {
    let cl = clusters[ci]
    let m = cl.length()
    // per-observation means, sdev and raw residuals; D = diag(V(μ))X
    let dmat = sq_mat(m, p, 0.0)
    let sdev = Array::make(m, 0.0)
    let resid = Array::make(m, 0.0)
    for i in 0..<m {
      let idx = cl[i]
      let mut eta = off[idx]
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
            _ => r[i][j] = alpha_of(ci, i, j)
          }
        }
      }
    }
    let rinv = match sm_gee_psd_inv(r) {
      Some(v) => v
      None => return None
    }
    // vinv_d = V^{-1} dmat: (V^{-1} y)_k = (1/sdev_k) Σ_j Rinv[k][j] y_j/sdev_j
    let vinv_d = sq_mat(m, p, 0.0)
    for i in 0..<m {
      for k in 0..<m {
        let rk = rinv[i][k] / sdev[k]
        for a in 0..<p {
          vinv_d[i][a] += rk * dmat[k][a]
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
    // srt = D' V^{-1} aresid with the case weights applied per
    // observation (official f * D'V⁻¹aresid intent; the raw numpy
    // broadcast is broken upstream, the teaching port uses the
    // observation-level product)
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
        let wk = if has_w { w[cl[k]] } else { 1.0 }
        s += wk * dmat[k][a] * vinv_ar[k]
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
/// expects the user to add one). Optional arguments follow the
/// official model arguments: `offset` enters the linear predictor,
/// `exposure` adds log(exposure), `weights` are case weights (the
/// official solve convention keeps the outer dmat unweighted). The
/// official weights support across the association updates is
/// heterogeneous and reproduced here as-is: Exchangeable and
/// Unstructured weight the pair products (upstream the numpy broadcast
/// is broken, the teaching port applies the intended symmetric
/// w_a·w_b weighting), Stationary has no weights handling at all
/// upstream so its estimate stays unweighted, and Ar1/Nested emit the
/// official NotImplementedWarning and use the unweighted estimate.
/// `time`
/// is the observation-level AR(1) time index (official `Autoregressive`
/// default is the within-cluster position) and `dep_data` carries the
/// nesting labels for working=Nested (official `dep_data`).
/// GlobalOddsRatio is not supported on the Gaussian identity path
/// (the official structure is a categorical cov_struct). Returns None
/// for degenerate inputs.
pub fn sm_gee_fit(
  y : Array[Double],
  x : Array[Array[Double]],
  groups : Array[Int32],
  working~ : SmGeeWorking = Independence,
  max_iter~ : Int32 = 20,
  ctol~ : Double = 1.0e-8,
  cov_bc0~ : Bool = false,
  offset~ : Array[Double]? = None,
  exposure~ : Array[Double]? = None,
  weights~ : Array[Double]? = None,
  time~ : Array[Double]? = None,
  dep_data~ : Array[Array[Int32]]? = None,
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
  match working {
    GlobalOddsRatio => return None
    Nested => {
      let dd = match dep_data {
        Some(v) => v
        None => return None
      }
      if dd.length() != n {
        return None
      }
      for row in dd {
        if row.length() != dd[0].length() {
          return None
        }
      }
    }
    _ => ()
  }
  // eta offset = offset + log(exposure)
  let off = Array::make(n, 0.0)
  match offset {
    Some(v) =>
      if v.length() == n {
        for i in 0..<n {
          off[i] = v[i]
        }
      } else {
        return None
      }
    None => ()
  }
  match exposure {
    Some(v) =>
      if v.length() == n {
        for i in 0..<n {
          if v[i] <= 0.0 {
            return None
          }
          off[i] += @math.ln(v[i])
        }
      } else {
        return None
      }
    None => ()
  }
  let w = match weights {
    Some(v) =>
      if v.length() == n {
        for i in 0..<n {
          if v[i] < 0.0 {
            return None
          }
        }
        v
      } else {
        return None
      }
    None => Array::make(n, 1.0)
  }
  let mut wsum = 0.0
  for i in 0..<n {
    wsum += w[i]
  }
  // AR(1) time index: the official default is the within-cluster
  // position; a supplied observation-level time array replaces it
  let time_arr : Array[Double] = match time {
    Some(v) => if v.length() == n { v } else { return None }
    None => {
      let t = Array::make(n, 0.0)
      for cl in sm_gee_clusters(groups) {
        for i in 0..<cl.length() {
          t[cl[i]] = i.to_double()
        }
      }
      t
    }
  }
  let clusters = sm_gee_clusters(groups)
  // start from the OLS solution of the offset-adjusted response,
  // computed through the independence GEE blocks (the official GEE
  // takes x as-is: no implicit intercept column is added here, so
  // `sm_ols_fit` cannot be reused for the start)
  let zero = Array::make(p, 0.0)
  let indep_of = sm_gee_alpha_lookup(Independence, 0.0, [], [], [], 0.0, [], [])
  let init = match
    sm_gee_assemble(x, y, clusters, zero, indep_of, Independence, off, w) {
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
  // iteration from the residuals; Nested carries the variance
  // components and the associated scale
  let mut alpha_pos : Array[Array[Double]] = []
  let mut alpha_lag : Array[Double] = []
  let mut vcomp : Array[Double] = []
  let mut nest_scale = 1.0
  let mut n_iter = 0
  for _it in 0..<max_iter {
    // residuals and weighted Pearson scale at the current beta
    // (official estimate_scale: Σf·r²·N/(Σf·(N−p)))
    let e = Array::make(n, 0.0)
    let mut ssr = 0.0
    for i in 0..<n {
      let mut mu = off[i]
      for a in 0..<p {
        mu += beta[a] * x[i][a]
      }
      e[i] = y[i] - mu
      ssr += w[i] * e[i] * e[i]
    }
    let scale0 = ssr * n.to_double() / (wsum * (n - p).to_double())
    // working correlation parameter estimates from within-cluster
    // residual correlations (teaching level); case weights enter the
    // pair products where the official update supports them
    let mut num = 0.0
    let mut den = 0.0
    match working {
      Independence => ()
      Exchangeable =>
        for cl in clusters {
          if cl.length() >= 2 {
            for a in 0..<cl.length() {
              for b in (a + 1)..<cl.length() {
                let wp = w[cl[a]] * w[cl[b]]
                num += wp * e[cl[a]] * e[cl[b]]
                den += wp
              }
            }
          }
        }
      Ar1 =>
        // official _update_nogrid: weighted nonlinear least squares
        // over every within-cluster pair with its time distance (the
        // case weights are not applied upstream)
        alpha = sm_gee_ar1_alpha_nogrid(e, clusters, time_arr)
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
                let wp = w[cl[a]] * w[cl[b]]
                num2 += wp * e[cl[a]] * e[cl[b]]
                den2 += wp
              }
            }
            let v = if den2 > 0.0 && scale0 > 0.0 {
              num2 / (den2 * scale0)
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
        // one correlation per lag depth, averaged over the pairs; the
        // official update_grid/update_nogrid carry no weights handling
        // at all, so the estimate stays unweighted even under case
        // weights (the mean structure and scale still use them)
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
            num2 / (den2 * scale0)
          } else {
            0.0
          }
        }
        alpha_lag = lag
        alpha = if m_max >= 2 { alpha_lag[0] } else { 0.0 }
      }
      Nested => {
        // official Nested.update: least squares of the residual
        // products on the 0/1 shared-level design, clipped at zero
        match sm_gee_nested_vcomp(e, clusters, dep_data.unwrap(), p) {
          Some((vc, sc)) => {
            vcomp = vc
            nest_scale = if sc > 0.0 { sc } else { 1.0 }
          }
          None => return None
        }
        alpha = if nest_scale > 0.0 && vcomp.length() > 0 {
          vcomp[0] / nest_scale
        } else {
          0.0
        }
      }
      GlobalOddsRatio => ()
    }
    if working is Exchangeable {
      if den > 0.0 && scale0 > 0.0 {
        alpha = num / (den * scale0)
      } else {
        alpha = 0.0
      }
    }
    // beta update: generalized least squares over the working blocks
    let alpha_of = sm_gee_alpha_lookup(
      working,
      alpha,
      alpha_pos,
      alpha_lag,
      vcomp,
      nest_scale,
      dep_data.unwrap_or([]),
      clusters,
    )
    let blocks = match
      sm_gee_assemble(x, y, clusters, beta, alpha_of, working, off, w) {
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
  let alpha_of = sm_gee_alpha_lookup(
    working,
    alpha,
    alpha_pos,
    alpha_lag,
    vcomp,
    nest_scale,
    dep_data.unwrap_or([]),
    clusters,
  )
  let blocks = match
    sm_gee_assemble(x, y, clusters, beta, alpha_of, working, off, w) {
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
    let mut mu = off[i]
    for a in 0..<p {
      mu += beta[a] * x[i][a]
    }
    let d = y[i] - mu
    ssr += w[i] * d * d
  }
  let scale = ssr * n.to_double() / (wsum * (n - p).to_double())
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
    match
      sm_gee_bc0_bse(x, y, clusters, beta, alpha_of, working, a0_inv, off~, w~) {
      Some(v) => v
      None => return None
    }
  } else {
    []
  }
  Some({ beta, alpha, scale, bse_naive, bse_robust, bse_bc0, vcomp, n_iter, })
}
