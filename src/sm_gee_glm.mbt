///|
/// statsmodels GEE family alignment (`GEE` over `sm.families.Gaussian /
/// Binomial / Poisson` + `GEEResults.qic`, teaching port).
///
/// Official semantics (statsmodels 0.15 doc-level alignment): the GEE
/// mean structure follows the marginal GLM `g(μ) = Xβ` with
/// marginal variance `V(μ)` per family — Gaussian (identity link,
/// V=1), Binomial (logit link, V=μ(1−μ)) and Poisson (log link, V=μ).
/// With the working correlation R_i(α) and B_i = diag(√V(μ)) the
/// Gauss-Seidel step (official `params_niter=1`) is
///   β ← β + (Σ X' B R⁻¹ B X)⁻¹ Σ X' B R⁻¹ r,   r = (y−μ)/√V(μ)
/// (the scale cancels between the score and the information). The
/// official scale default is 1 for the Binomial and Poisson families
/// and the Pearson X²/(N−p) for Gaussian (documented). The working
/// parameters are estimated from the standardized residual products
/// (teaching level). `sm_gee_qic` follows Pan (2001): the
/// quasi-likelihood is Wedderburn's integral
///   QL = Σ ∫_{y_i}^{μ_i} (y_i − t)/V(t) dt
/// evaluated numerically by a trapezoid rule with the official default
/// `n_step=1000` points, and QIC = −2QL + 2·trace(Ω⁻¹ V̂_R) with Ω the
/// naive (model-based) covariance and V̂_R the robust sandwich; QICu =
/// −2QL + 2p. Only QIC differences across models on the same data are
/// meaningful (documented).

///|
/// GEE exponential families (official `sm.families.*` subset).
pub(all) enum SmGeeFamily {
  Gaussian
  Binomial
  Poisson
}

///|
/// Family GEE fit result.
pub(all) struct SmGeeFamilyResult {
  /// regression coefficients
  beta : Array[Double]
  /// working correlation parameter summary (the scalar correlation
  /// estimate; the Nested residual-component correlation; the global
  /// odds ratio for GlobalOddsRatio)
  alpha : Double
  /// fitted marginal means g⁻¹(Xβ + offset)
  mu : Array[Double]
  /// scale: weighted Pearson·N/(Σw·(N−p)) for Gaussian, 1 for
  /// Binomial/Poisson (official fit default)
  scale : Double
  /// naive model-based standard errors
  bse_naive : Array[Double]
  /// robust sandwich standard errors (Liang-Zeger default)
  bse_robust : Array[Double]
  /// Mancl-DeRouen bias-reduced standard errors (empty unless
  /// cov_bc0=true)
  bse_bc0 : Array[Double]
  /// Nested variance components (official `cov_struct.Nested`,
  /// intercept column first: vcomp[0] is the residual component);
  /// empty unless working=Nested
  vcomp : Array[Double]
  /// Unstructured free-correlation table (within-cluster position
  /// pairs averaged over the clusters); empty unless working=
  /// Unstructured — carried so downstream consumers (the score test's
  /// full-space assemble) can rebuild the exact association state of
  /// the fit, mirroring the official results object that holds the
  /// fitted cov_struct instance
  alpha_pos : Array[Array[Double]]
  /// Stationary per-lag correlation table; empty unless
  /// working=Stationary (same downstream purpose as alpha_pos)
  alpha_lag : Array[Double]
  /// Nested associated scale Σr²/(N−p) from the variance-component
  /// estimation (1.0 for the other structures; it differs from the
  /// Gaussian Pearson scale by the estimate_scale N factor)
  nest_scale : Double
  /// iteration count of the working-correlation loop
  n_iter : Int32
}

///|
/// Inverse link with clamping (teaching level: Binomial means stay in
/// [1e-10, 1−1e-10] and Poisson linear predictors in [−30, 30] so the
/// variance stays positive).
fn sm_gee_linkinv(family : SmGeeFamily, eta : Double) -> Double {
  match family {
    Gaussian => eta
    Binomial => {
      let e = if eta >= 0.0 {
        1.0 / (1.0 + @math.exp(-eta))
      } else {
        @math.exp(eta) / (1.0 + @math.exp(eta))
      }
      if e < 1.0e-10 {
        1.0e-10
      } else if e > 1.0 - 1.0e-10 {
        1.0 - 1.0e-10
      } else {
        e
      }
    }
    Poisson => {
      let e = if eta > 30.0 {
        @math.exp(30.0)
      } else if eta < -30.0 {
        @math.exp(-30.0)
      } else {
        @math.exp(eta)
      }
      if e < 1.0e-10 {
        1.0e-10
      } else {
        e
      }
    }
  }
}

///|
/// Family variance function V(μ) (official `family.variance`).
fn sm_gee_varf(family : SmGeeFamily, mu : Double) -> Double {
  match family {
    Gaussian => 1.0
    Binomial => mu * (1.0 - mu)
    Poisson => mu
  }
}

///|
/// Assemble the family GEE blocks for a given (beta, alpha lookup):
/// A0 = Σ X' B R⁻¹ W B X, score = Σ X' B R⁻¹ W r and the sandwich
/// middle B0 = Σ score_c score_c' with B = diag(√V(μ)) per cluster and
/// r the standardized residuals; the official weighting convention
/// keeps the outer dmat unweighted (W enters the solve right-hand
/// sides only). The GlobalOddsRatio branch builds the full working
/// covariance V = E[YY'] − μμ' from the current odds ratio (official
/// `get_eyy`, a covariance rather than a correlation) and skips the B
/// factor. `off` carries the eta offset (offset + log(exposure)).
/// Returns None for singular working covariances.
fn sm_gee_glm_assemble(
  x : Array[Array[Double]],
  y : Array[Double],
  clusters : Array[Array[Int32]],
  beta : Array[Double],
  alpha_of : (Int32, Int32, Int32) -> Double,
  working : SmGeeWorking,
  family : SmGeeFamily,
  off : Array[Double],
  w : Array[Double],
  gor_or~ : Double = 1.0,
) -> (Array[Array[Double]], Array[Double], Array[Array[Double]])? {
  let p = x[0].length()
  let a0 = sq_mat(p, p, 0.0)
  let score = Array::make(p, 0.0)
  let b0 = sq_mat(p, p, 0.0)
  for ci in 0..<clusters.length() {
    let cl = clusters[ci]
    let m = cl.length()
    let mu : Array[Double] = []
    let b : Array[Double] = []
    let rr : Array[Double] = []
    for i in 0..<m {
      let idx = cl[i]
      let mut eta = off[idx]
      for a in 0..<p {
        eta += beta[a] * x[idx][a]
      }
      let mv = sm_gee_linkinv(family, eta)
      let bv = @math.pow(sm_gee_varf(family, mv), 0.5)
      mu.push(mv)
      b.push(bv)
      rr.push((y[idx] - mv) / bv)
    }
    if working is GlobalOddsRatio {
      // working covariance V = E[YY'] − μμ' from the current odds
      // ratio (official get_eyy closed form; the diagonal uses the
      // nominal indicator convention E[Y²] = μ)
      let vmat = sq_mat(m, m, 0.0)
      for i in 0..<m {
        for j in 0..<m {
          let ey = if i == j {
            mu[i]
          } else {
            sm_gee_gor_get_eyy(mu[i], mu[j], gor_or)
          }
          vmat[i][j] = ey - mu[i] * mu[j]
        }
      }
      let vinv = match sm_gee_psd_inv(vmat) {
        Some(v) => v
        None => return None
      }
      // solve with the case weights on the right-hand sides (official
      // convention: the outer dmat = diag(V(μ))X stays unweighted)
      let wr = Array::make(m, 0.0)
      let wbx = sq_mat(m, p, 0.0)
      for i in 0..<m {
        for k in 0..<m {
          let jdx = cl[k]
          wr[i] += vinv[i][k] * w[jdx] * (y[jdx] - mu[k])
          for a in 0..<p {
            wbx[i][a] += vinv[i][k] *
              w[jdx] *
              sm_gee_varf(family, mu[k]) *
              x[jdx][a]
          }
        }
      }
      let sc = Array::make(p, 0.0)
      for a in 0..<p {
        let mut s = 0.0
        for i in 0..<m {
          s += x[cl[i]][a] * sm_gee_varf(family, mu[i]) * wr[i]
        }
        sc[a] = s
      }
      for a in 0..<p {
        for bb in 0..<p {
          b0[a][bb] += sc[a] * sc[bb]
        }
        score[a] += sc[a]
        for bb in 0..<p {
          let mut s2 = 0.0
          for i in 0..<m {
            s2 += x[cl[i]][a] * sm_gee_varf(family, mu[i]) * wbx[i][bb]
          }
          a0[a][bb] += s2
        }
      }
      continue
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
    let wr = Array::make(m, 0.0)
    let wbx = sq_mat(m, p, 0.0)
    for i in 0..<m {
      for k in 0..<m {
        let jdx = cl[k]
        let wk = w[jdx]
        wr[i] += rinv[i][k] * wk * rr[k]
        for a in 0..<p {
          wbx[i][a] += rinv[i][k] * wk * b[k] * x[jdx][a]
        }
      }
    }
    // per-cluster score vector: the sandwich middle is the outer
    // product of the CLUSTER score, not the global accumulator
    let sc = Array::make(p, 0.0)
    for a in 0..<p {
      let mut s = 0.0
      for i in 0..<m {
        s += x[cl[i]][a] * b[i] * wr[i]
      }
      sc[a] = s
    }
    for a in 0..<p {
      for bb in 0..<p {
        b0[a][bb] += sc[a] * sc[bb]
      }
      score[a] += sc[a]
      for bb in 0..<p {
        let mut s2 = 0.0
        for i in 0..<m {
          s2 += x[cl[i]][a] * b[i] * wbx[i][bb]
        }
        a0[a][bb] += s2
      }
    }
  }
  Some((a0, score, b0))
}

///|
/// Family GEE fit (official `GEE(y, X, groups, family=..., cov_struct=
/// ...).fit()` teaching port): a Gauss-Seidel loop over the mean
/// structure with the working correlation updated from the
/// standardized within-cluster residual correlations. Binomial/Poisson
/// keep the official scale=1 default; Gaussian uses the weighted
/// Pearson scale (official estimate_scale: Σf·r²·N/(Σf·(N−p))).
/// Optional arguments follow the official model arguments: `offset`
/// enters the linear predictor, `exposure` adds log(exposure),
/// `weights` are case weights (official solve convention). The official
/// weights support across the association updates is heterogeneous and
/// reproduced here as-is: Exchangeable and Unstructured multiply the
/// pair products by the case weights (upstream the numpy broadcast is
/// broken, the teaching port applies the intended symmetric w_a·w_b
/// weighting), Stationary has no weights handling at all upstream so
/// its estimate stays unweighted, and Ar1/Nested/GlobalOddsRatio emit
/// the official NotImplementedWarning and use the unweighted estimate.
/// `time` is the observation-level AR(1) time index and
/// `dep_data` carries the nesting labels for working=Nested.
/// GlobalOddsRatio requires the Binomial family (the official
/// categorical structure over binary indicators). Returns None for
/// degenerate inputs.
pub fn sm_gee_fit_family(
  y : Array[Double],
  x : Array[Array[Double]],
  groups : Array[Int32],
  family~ : SmGeeFamily = Gaussian,
  working~ : SmGeeWorking = Independence,
  max_iter~ : Int32 = 60,
  ctol~ : Double = 1.0e-6,
  cov_bc0~ : Bool = false,
  offset~ : Array[Double]? = None,
  exposure~ : Array[Double]? = None,
  weights~ : Array[Double]? = None,
  time~ : Array[Double]? = None,
  dep_data~ : Array[Array[Int32]]? = None,
) -> SmGeeFamilyResult? {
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
    GlobalOddsRatio =>
      match family {
        Binomial => ()
        _ => return None
      }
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
  match family {
    Binomial =>
      for v in y {
        if v < 0.0 || v > 1.0 {
          return None
        }
      }
    Poisson =>
      for v in y {
        if v < 0.0 {
          return None
        }
      }
    Gaussian => ()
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
  // observed crude odds ratio for the GlobalOddsRatio multiplicative
  // update (official initialize: dep_params starts at the crude OR)
  let crude_or = if working is GlobalOddsRatio {
    sm_gee_gor_crude_or(y, clusters)
  } else {
    1.0
  }
  // start from beta = 0 and iterate the independence blocks to
  // convergence first (equivalent to the GLM IRLS fit; official
  // `first_dep_update` guidance)
  let beta : Array[Double] = Array::make(p, 0.0)
  let indep_of = sm_gee_alpha_lookup(Independence, 0.0, [], [], [], 0.0, [], [])
  for _step in 0..<40 {
    let blocks = match
      sm_gee_glm_assemble(
        x,
        y,
        clusters,
        beta,
        indep_of,
        Independence,
        family,
        off,
        w,
      ) {
      Some(v) => v
      None => return None
    }
    let (a0, score, _b0) = blocks
    let a0_inv = match sm_mat_inv(a0) {
      Some(v) => v
      None => return None
    }
    let mut delta = 0.0
    for a in 0..<p {
      let mut s = 0.0
      for b in 0..<p {
        s += a0_inv[a][b] * score[b]
      }
      let d = s.abs()
      if d > delta {
        delta = d
      }
      beta[a] += s
    }
    if delta < 1.0e-10 {
      break
    }
  }
  let mut alpha = if working is GlobalOddsRatio { crude_or } else { 0.0 }
  // Unstructured position-pair / Stationary lag tables rebuilt each
  // iteration; Nested carries the variance components
  let mut alpha_pos : Array[Array[Double]] = []
  let mut alpha_lag : Array[Double] = []
  let mut vcomp : Array[Double] = []
  let mut nest_scale = 1.0
  let mut n_iter = 0
  for _it in 0..<max_iter {
    // standardized residuals and the weighted scale at the current beta
    let r_std = Array::make(n, 0.0)
    let mu_cur = Array::make(n, 0.0)
    let mut pearson = 0.0
    for i in 0..<n {
      let mut eta = off[i]
      for a in 0..<p {
        eta += beta[a] * x[i][a]
      }
      let mu = sm_gee_linkinv(family, eta)
      mu_cur[i] = mu
      let bv = @math.pow(sm_gee_varf(family, mu), 0.5)
      r_std[i] = (y[i] - mu) / bv
      pearson += w[i] * r_std[i] * r_std[i]
    }
    let scale_cur = match family {
      Gaussian => pearson * n.to_double() / (wsum * (n - p).to_double())
      Binomial | Poisson => 1.0
    }
    // working parameter from the standardized residual products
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
                num += wp * r_std[cl[a]] * r_std[cl[b]]
                den += wp
              }
            }
          }
        }
      Ar1 =>
        // official _update_nogrid: weighted nonlinear least squares
        // over every within-cluster pair with its time distance (the
        // case weights are not applied upstream)
        alpha = sm_gee_ar1_alpha_nogrid(r_std, clusters, time_arr)
      Unstructured => {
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
                num2 += wp * r_std[cl[a]] * r_std[cl[b]]
                den2 += wp
              }
            }
            tab[a][b - a - 1] = if den2 > 0.0 {
              num2 / (den2 * scale_cur)
            } else {
              0.0
            }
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
              num2 += r_std[cl[t]] * r_std[cl[t + d]]
              den2 += 1.0
            }
          }
          lag[d - 1] = if den2 > 0.0 { num2 / (den2 * scale_cur) } else { 0.0 }
        }
        alpha_lag = lag
        alpha = if m_max >= 2 { alpha_lag[0] } else { 0.0 }
      }
      Nested => {
        // official Nested.update: least squares of the residual
        // products on the 0/1 shared-level design, clipped at zero
        // (unweighted, matching the official warning)
        match sm_gee_nested_vcomp(r_std, clusters, dep_data.unwrap(), p) {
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
      GlobalOddsRatio => {
        // official GlobalOddsRatio.update: pool the expected 2x2
        // tables implied by the current means and odds ratio, then
        // apply the multiplicative correction dep *= crude/expected
        let tables : Array[(Double, Double, Double, Double)] = []
        let mut t00 = 0.0
        let mut t01 = 0.0
        let mut t10 = 0.0
        let mut t11 = 0.0
        for cl in clusters {
          let m = cl.length()
          for i1 in 0..<m {
            for i2 in 0..<i1 {
              let mi = mu_cur[cl[i1]]
              let mj = mu_cur[cl[i2]]
              let ey = sm_gee_gor_get_eyy(mi, mj, alpha)
              t11 += ey
              t10 += mi - ey
              t01 += mj - ey
              t00 += 1.0 - mi - mj + ey
            }
          }
        }
        tables.push((t00, t01, t10, t11))
        let cor_expval = sm_gee_gor_pooled_or(tables)
        alpha *= crude_or / cor_expval
        // official update: a non-finite dependence parameter resets to
        // 1 (upstream with a ConvergenceWarning); there is no further
        // clamping — an exploding ratio is recovered by the solve-side
        // PSD projection instead
        if alpha.is_nan() || alpha.is_inf() {
          alpha = 1.0
        }
      }
    }
    if working is Exchangeable {
      if den > 0.0 && scale_cur > 0.0 {
        alpha = num / (den * scale_cur)
      } else {
        alpha = 0.0
      }
    }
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
      sm_gee_glm_assemble(
        x,
        y,
        clusters,
        beta,
        alpha_of,
        working,
        family,
        off,
        w,
        gor_or=alpha,
      ) {
      Some(v) => v
      None => return None
    }
    let (a0, score, _b0) = blocks
    let a0_inv = match sm_mat_inv(a0) {
      Some(v) => v
      None => return None
    }
    let mut delta = 0.0
    for a in 0..<p {
      let mut s = 0.0
      for b in 0..<p {
        s += a0_inv[a][b] * score[b]
      }
      let d = s.abs()
      if d > delta {
        delta = d
      }
      beta[a] += s
    }
    n_iter += 1
    if delta < ctol {
      break
    }
  }
  // final means and covariance reporting
  let mu = Array::make(n, 0.0)
  let mut pearson = 0.0
  for i in 0..<n {
    let mut eta = off[i]
    for a in 0..<p {
      eta += beta[a] * x[i][a]
    }
    let mv = sm_gee_linkinv(family, eta)
    mu[i] = mv
    let bv = @math.pow(sm_gee_varf(family, mv), 0.5)
    let r = (y[i] - mv) / bv
    pearson += w[i] * r * r
  }
  let scale = match family {
    Gaussian => pearson * n.to_double() / (wsum * (n - p).to_double())
    Binomial | Poisson => 1.0
  }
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
    sm_gee_glm_assemble(
      x,
      y,
      clusters,
      beta,
      alpha_of,
      working,
      family,
      off,
      w,
      gor_or=alpha,
    ) {
    Some(v) => v
    None => return None
  }
  let (a0, _score, b0) = blocks
  let a0_inv = match sm_mat_inv(a0) {
    Some(v) => v
    None => return None
  }
  let naive = sq_mat(p, p, 0.0)
  for a in 0..<p {
    for b in 0..<p {
      naive[a][b] = scale * a0_inv[a][b]
    }
  }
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
  let bse_bc0 = if cov_bc0 {
    match
      sm_gee_bc0_bse(
        x,
        y,
        clusters,
        beta,
        alpha_of,
        working,
        a0_inv,
        family~,
        off~,
        w~,
      ) {
      Some(v) => v
      None => return None
    }
  } else {
    []
  }
  Some({
    beta,
    alpha,
    mu,
    scale,
    bse_naive,
    bse_robust,
    bse_bc0,
    vcomp,
    alpha_pos,
    alpha_lag,
    nest_scale,
    n_iter,
  })
}

///|
/// QIC / QICu per Pan (2001) (official `GEEResults.qic` teaching
/// port): quasi-likelihood by the numerical Wedderburn integral and
/// the trace correction trace(Ω⁻¹ V̂_R). Returns (ql, qic, qicu).
/// Only QIC differences across models fitted on the same data are
/// meaningful (documented).
pub fn sm_gee_qic(
  y : Array[Double],
  mu : Array[Double],
  family~ : SmGeeFamily = Gaussian,
  naive~ : Array[Array[Double]] = [],
  robust~ : Array[Array[Double]] = [],
  n_step~ : Int32 = 1000,
) -> (Double, Double, Double)? {
  let n = y.length()
  if n == 0 || mu.length() != n {
    return None
  }
  // quasi-likelihood by the trapezoid rule over [y_i, mu_i]
  let mut ql = 0.0
  for i in 0..<n {
    let yi = y[i]
    let mi = mu[i]
    let width = mi - yi
    let steps = if n_step < 1 { 1 } else { n_step }
    let h = width / steps.to_double()
    // binomial variance vanishes at the endpoints; clamp interior
    // evaluation points away from 0/1 (Poisson at 0 yields the finite
    // limit −1)
    let mut acc = 0.0
    for k in 0..<=steps {
      let t = yi + h * k.to_double()
      let tc = match family {
        Binomial =>
          if t < 1.0e-10 {
            1.0e-10
          } else if t > 1.0 - 1.0e-10 {
            1.0 - 1.0e-10
          } else {
            t
          }
        Poisson => if t < 1.0e-10 { 1.0e-10 } else { t }
        Gaussian => t
      }
      let f = (yi - tc) / sm_gee_varf(family, tc)
      let w = if k == 0 || k == steps { 0.5 } else { 1.0 }
      acc += w * f
    }
    ql += acc * h
  }
  // qic = −2 ql + 2 trace(naive^{-1} robust); qicu = −2 ql + 2p
  let p = naive.length()
  if p == 0 || robust.length() != p {
    return None
  }
  let naive_inv = match sm_mat_inv(naive) {
    Some(v) => v
    None => return None
  }
  let mut tr = 0.0
  for a in 0..<p {
    let mut s = 0.0
    for b in 0..<p {
      s += naive_inv[a][b] * robust[b][a]
    }
    tr += s
  }
  let qic = -2.0 * ql + 2.0 * tr
  let qicu = -2.0 * ql + 2.0 * p.to_double()
  Some((ql, qic, qicu))
}
