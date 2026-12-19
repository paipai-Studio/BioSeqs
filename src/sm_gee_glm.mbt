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
  /// working correlation parameter summary
  alpha : Double
  /// fitted marginal means g⁻¹(Xβ)
  mu : Array[Double]
  /// scale: Pearson/(N−p) for Gaussian, 1 for Binomial/Poisson
  /// (official fit default)
  scale : Double
  /// naive model-based standard errors
  bse_naive : Array[Double]
  /// robust sandwich standard errors (Liang-Zeger default)
  bse_robust : Array[Double]
  /// Mancl-DeRouen bias-reduced standard errors (empty unless
  /// cov_bc0=true)
  bse_bc0 : Array[Double]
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
/// A0 = Σ X' B R⁻¹ B X, score = Σ X' B R⁻¹ r and the sandwich middle
/// B0 = Σ score_c score_c' with B = diag(√V(μ)) per cluster and
/// r the standardized residuals. Returns None for singular working
/// covariances.
fn sm_gee_glm_assemble(
  x : Array[Array[Double]],
  y : Array[Double],
  clusters : Array[Array[Int32]],
  beta : Array[Double],
  alpha_of : (Int32, Int32) -> Double,
  working : SmGeeWorking,
  family : SmGeeFamily,
) -> (Array[Array[Double]], Array[Double], Array[Array[Double]])? {
  let p = x[0].length()
  let a0 = sq_mat(p, p, 0.0)
  let score = Array::make(p, 0.0)
  let b0 = sq_mat(p, p, 0.0)
  for cl in clusters {
    let m = cl.length()
    let mu : Array[Double] = []
    let b : Array[Double] = []
    let rr : Array[Double] = []
    for i in 0..<m {
      let idx = cl[i]
      let mut eta = 0.0
      for a in 0..<p {
        eta += beta[a] * x[idx][a]
      }
      let mv = sm_gee_linkinv(family, eta)
      let bv = @math.pow(sm_gee_varf(family, mv), 0.5)
      mu.push(mv)
      b.push(bv)
      rr.push((y[idx] - mv) / bv)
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
    let wr = Array::make(m, 0.0)
    let wbx = sq_mat(m, p, 0.0)
    for i in 0..<m {
      for k in 0..<m {
        let jdx = cl[k]
        wr[i] += rinv[i][k] * rr[k]
        for a in 0..<p {
          wbx[i][a] += rinv[i][k] * b[k] * x[jdx][a]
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
/// keep the official scale=1 default; Gaussian uses the Pearson scale.
/// Returns None for degenerate inputs.
pub fn sm_gee_fit_family(
  y : Array[Double],
  x : Array[Array[Double]],
  groups : Array[Int32],
  family~ : SmGeeFamily = Gaussian,
  working~ : SmGeeWorking = Independence,
  max_iter~ : Int32 = 60,
  ctol~ : Double = 1.0e-6,
  cov_bc0~ : Bool = false,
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
  let clusters = sm_gee_clusters(groups)
  // start from beta = 0 and iterate the independence blocks to
  // convergence first (equivalent to the GLM IRLS fit; official
  // `first_dep_update` guidance)
  let beta : Array[Double] = Array::make(p, 0.0)
  let indep_of : (Int32, Int32) -> Double = fn(_i, _j) { 0.0 }
  for _step in 0..<40 {
    let blocks = match
      sm_gee_glm_assemble(x, y, clusters, beta, indep_of, Independence, family) {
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
  let mut alpha = 0.0
  let mut alpha_pos : Array[Array[Double]] = []
  let mut alpha_lag : Array[Double] = []
  let mut n_iter = 0
  for _it in 0..<max_iter {
    // standardized residuals and the scale at the current beta
    let r_std = Array::make(n, 0.0)
    let mut pearson = 0.0
    for i in 0..<n {
      let mut eta = 0.0
      for a in 0..<p {
        eta += beta[a] * x[i][a]
      }
      let mu = sm_gee_linkinv(family, eta)
      let bv = @math.pow(sm_gee_varf(family, mu), 0.5)
      r_std[i] = (y[i] - mu) / bv
      pearson += r_std[i] * r_std[i]
    }
    let scale_cur = match family {
      Gaussian => pearson / (n - p).to_double()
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
                num += r_std[cl[a]] * r_std[cl[b]]
                den += 1.0
              }
            }
          }
        }
      Ar1 =>
        for cl in clusters {
          for t in 0..<(cl.length() - 1) {
            num += r_std[cl[t]] * r_std[cl[t + 1]]
            den += 1.0
          }
        }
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
                num2 += r_std[cl[a]] * r_std[cl[b]]
                den2 += 1.0
              }
            }
            tab[a][b - a - 1] = if den2 > 0.0 {
              sm_gee_clamp_alpha(num2 / (den2 * scale_cur))
            } else {
              0.0
            }
          }
        }
        alpha_pos = tab
        alpha = if m_max >= 2 { alpha_pos[0][0] } else { 0.0 }
      }
      Stationary => {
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
          lag[d - 1] = if den2 > 0.0 {
            sm_gee_clamp_alpha(num2 / (den2 * scale_cur))
          } else {
            0.0
          }
        }
        alpha_lag = lag
        alpha = if m_max >= 2 { alpha_lag[0] } else { 0.0 }
      }
    }
    if working is Exchangeable || working is Ar1 {
      if den > 0.0 {
        alpha = sm_gee_clamp_alpha(num / (den * scale_cur))
      } else {
        alpha = 0.0
      }
    }
    let alpha_of = sm_gee_alpha_lookup(working, alpha, alpha_pos, alpha_lag)
    let blocks = match
      sm_gee_glm_assemble(x, y, clusters, beta, alpha_of, working, family) {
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
    let mut eta = 0.0
    for a in 0..<p {
      eta += beta[a] * x[i][a]
    }
    let mv = sm_gee_linkinv(family, eta)
    mu[i] = mv
    let bv = @math.pow(sm_gee_varf(family, mv), 0.5)
    let r = (y[i] - mv) / bv
    pearson += r * r
  }
  let scale = match family {
    Gaussian => pearson / (n - p).to_double()
    Binomial | Poisson => 1.0
  }
  let alpha_of = sm_gee_alpha_lookup(working, alpha, alpha_pos, alpha_lag)
  let blocks = match
    sm_gee_glm_assemble(x, y, clusters, beta, alpha_of, working, family) {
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
      sm_gee_bc0_bse(x, y, clusters, beta, alpha_of, working, a0_inv, family~) {
      Some(v) => v
      None => return None
    }
  } else {
    []
  }
  Some({ beta, alpha, mu, scale, bse_naive, bse_robust, bse_bc0, n_iter, })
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
