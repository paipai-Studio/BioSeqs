///|
/// MOFA-style multi-view factor analysis (`mu.tl.mofa` alignment,
/// teaching port).
///
/// The official `muon.tl.mofa` delegates to the mofapy2 package (stochastic
/// variational inference with ARD priors over per-view/per-factor weights
/// and noise). A MoonBit port cannot bundle mofapy2, so this is a
/// deterministic EM teaching port of the core generative model:
///
///   Y_m = Z W_m^T + E_m,  E_m ~ N(0, sigma_m^2),  W_m ~ N(0, 1/alpha_mk)
///
/// per view m, with a shared latent factor matrix Z (n x K) and ARD
/// relevance terms alpha_mk updated as p_m / ||W_m[:, k]||^2. Iterations:
///
/// - E-step: Z = A (sum_m W_m W_m^T / sigma_m^2)^{-1} with
///   A = sum_m Y_m W_m / sigma_m^2
/// - M-step: W_m = (Z^T Z + sigma_m^2 diag(alpha_m))^{-1} Z^T Y_m,
///   sigma_m^2 = ||Y_m - Z W_m^T||^2 / (n * p_m)
/// - alpha_mk = p_m / (||W_m[:, k]||^2 + eps)
///
/// Variance explained per view is `1 - sigma_m^2 / var(Y_m)`. Convergence
/// tracks the total residual change. Z is initialized from the first
/// view's top-K principal component scores (power iteration). This is a
/// documented teaching-level approximation of the official variational
/// posterior (no SVI, no spike-slab sparsity).
///
/// MoonBit caveats: views are centered per feature before fitting; all
/// matrices are dense; the K x K solves use Gauss-Jordan elimination
/// with a small ridge for stability.

///|
/// MOFA teaching-port result.
pub struct MuMofaResult {
  /// Latent factors (n x K).
  factors : Array[Array[Double]]
  /// Per view: weights (p_m x K).
  weights : Array[Array[Array[Double]]]
  /// Per view: fraction of variance explained.
  variance_explained : Array[Double]
  /// Per view: final noise variance sigma_m^2.
  noise_variances : Array[Double]
  /// Number of EM iterations run.
  iterations : Int32
  /// Converged flag (tolerance reached before max_iter).
  converged : Bool
}

///|
fn muon_mat_t(a : Array[Array[Double]]) -> Array[Array[Double]] {
  let n = a.length()
  let p = a[0].length()
  let out = []
  for j in 0..<p {
    let row = []
    for i in 0..<n {
      row.push(a[i][j])
    }
    out.push(row)
  }
  out
}

///|
fn muon_mat_mul(
  a : Array[Array[Double]],
  b : Array[Array[Double]],
) -> Array[Array[Double]]? {
  let n = a.length()
  let p = a[0].length()
  if b.length() != p {
    return None
  }
  let q = b[0].length()
  let out = []
  for i in 0..<n {
    let row = Array::make(q, 0.0)
    for j in 0..<q {
      let mut s = 0.0
      for t in 0..<p {
        s += a[i][t] * b[t][j]
      }
      row[j] = s
    }
    out.push(row)
  }
  Some(out)
}

///|
/// Gauss-Jordan inverse with ridge regularization (teaching port, small
/// square matrices).
fn muon_mat_inv(
  m : Array[Array[Double]],
  ridge : Double,
) -> Array[Array[Double]]? {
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
  for i in 0..<n {
    a[i][i] += ridge
  }
  let inv = []
  for i in 0..<n {
    let row = Array::make(n, 0.0)
    row[i] = 1.0
    inv.push(row)
  }
  for col in 0..<n {
    // pivot
    let mut pivot = col
    for r in col..<n {
      if a[r][col].abs() > a[pivot][col].abs() {
        pivot = r
      }
    }
    if a[pivot][col].abs() < 1.0e-12 {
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

///|
/// Top-K PC scores of a centered matrix via power iteration with
/// deflation (teaching port for Z initialization).
fn muon_pc_scores(x : Array[Array[Double]], k : Int32) -> Array[Array[Double]]? {
  let n = x.length()
  let p = x[0].length()
  if n < 2 || k < 1 || k > p {
    return None
  }
  let means = Array::make(p, 0.0)
  for j in 0..<p {
    let col = []
    for i in 0..<n {
      col.push(x[i][j])
    }
    means[j] = sq_mean(col)
  }
  // cov matrix
  let cov = sq_mat(p, p, 0.0)
  for a in 0..<p {
    for b in 0..<p {
      let mut s = 0.0
      for i in 0..<n {
        s += (x[i][a] - means[a]) * (x[i][b] - means[b])
      }
      cov[a][b] = s / (n - 1).to_double()
    }
  }
  let loadings : Array[Array[Double]] = []
  for _f in 0..<k {
    let v = Array::make(p, 0.0)
    for j in 0..<p {
      v[j] = 1.0 / p.to_double()
    }
    let mut lam = 0.0
    let mut found = false
    for _it in 0..<300 {
      let w = Array::make(p, 0.0)
      for a in 0..<p {
        let mut s = 0.0
        for b in 0..<p {
          s += cov[a][b] * v[b]
        }
        w[a] = s
      }
      let norm = @math.pow(sq_mean2(w, w), 0.5)
      if norm <= 1.0e-15 {
        break
      }
      for a in 0..<p {
        v[a] = w[a] / norm
      }
      lam = norm
      found = true
    }
    if !found {
      break
    }
    loadings.push(v.copy())
    // deflate: cov -= lam * v v^T
    for a in 0..<p {
      for b in 0..<p {
        cov[a][b] -= lam * v[a] * v[b]
      }
    }
  }
  if loadings.length() == 0 {
    return None
  }
  // scores: centered X @ loadings (p x k), one loading per factor
  let kk = loadings.length()
  let lt = []
  for f in 0..<kk {
    let row = []
    for i in 0..<n {
      let mut s = 0.0
      for j in 0..<p {
        s += (x[i][j] - means[j]) * loadings[f][j]
      }
      row.push(s)
    }
    lt.push(row)
  }
  // scores as n x kk
  let scores = []
  for i in 0..<n {
    let row = []
    for f in 0..<kk {
      row.push(lt[f][i])
    }
    scores.push(row)
  }
  Some(scores)
}

///|
/// Fit the MOFA teaching model. `views` is a list of n x p_m count/value
/// matrices (n common observations), each centered per feature inside the
/// fit. Returns `None` when no view is given, the observation counts
/// disagree, n < 2, or a numerical breakdown occurs.
pub fn muon_mofa_fit(
  views : Array[Array[Array[Double]]],
  n_factors~ : Int32 = 5,
  max_iter~ : Int32 = 200,
  tol~ : Double = 1.0e-6,
) -> MuMofaResult? {
  let m = views.length()
  if m == 0 {
    return None
  }
  let n = views[0].length()
  if n < 2 {
    return None
  }
  for v in views {
    if v.length() != n {
      return None
    }
  }
  let k = n_factors
  if k < 1 {
    return None
  }
  // center each view per feature
  let centered : Array[Array[Array[Double]]] = []
  let pms : Array[Int32] = []
  let yvars : Array[Double] = []
  for v in views {
    let p = v[0].length()
    pms.push(p)
    let c = []
    for i in 0..<n {
      let row = Array::make(p, 0.0)
      for j in 0..<p {
        let col = []
        for i2 in 0..<n {
          col.push(v[i2][j])
        }
        let mu = sq_mean(col)
        row[j] = v[i][j] - mu
      }
      c.push(row)
    }
    // total variance of the centered view
    let mut tot = 0.0
    for i in 0..<n {
      for j in 0..<p {
        tot += c[i][j] * c[i][j]
      }
    }
    yvars.push(tot / (n * p).to_double())
    centered.push(c)
  }
  // init Z from the first view's PCs
  let z : Array[Array[Double]] = match muon_pc_scores(centered[0], k) {
    Some(scores) => scores
    None => return None
  }
  let kk = z[0].length()
  // init W_m from Y_m^T Z via least squares (no ARD shrinkage initially)
  let weights : Array[Array[Array[Double]]] = []
  let sigma2 : Array[Double] = []
  for mi in 0..<m {
    let p = pms[mi]
    let zt = muon_mat_t(z)
    let ztz = match muon_mat_mul(zt, z) {
      Some(v) => v
      None => return None
    }
    let ztzi = match muon_mat_inv(ztz, 1.0e-8) {
      Some(v) => v
      None => return None
    }
    let zty = match muon_mat_mul(zt, centered[mi]) {
      Some(v) => v
      None => return None
    }
    let w_full = match muon_mat_mul(ztzi, zty) {
      Some(v) => v
      None => return None
    }
    // w_full is kk x n; want W_m = (Y_m Z (Z^T Z)^-1)^T = p x kk
    let w = []
    for j in 0..<p {
      let row = []
      for f in 0..<kk {
        row.push(w_full[f][j])
      }
      w.push(row)
    }
    weights.push(w)
    // initial sigma_m^2
    let mut resid = 0.0
    for i in 0..<n {
      for j in 0..<p {
        let mut pred = 0.0
        for f in 0..<kk {
          pred += z[i][f] * w[j][f]
        }
        let d = centered[mi][i][j] - pred
        resid += d * d
      }
    }
    sigma2.push(resid / (n * p).to_double())
  }
  // EM loop with ARD
  let mut converged = false
  let mut it = 0
  for iter in 0..<max_iter {
    it = iter + 1
    // E-step: Z = A M^-1, A = sum_m Y_m W_m / sigma_m^2 (n x kk),
    // M = sum_m W_m^T W_m / sigma_m^2 + I (kk x kk)
    let a = []
    for _i in 0..<n {
      a.push(Array::make(kk, 0.0))
    }
    let mmat = sq_mat(kk, kk, 0.0)
    for mi in 0..<m {
      let p = pms[mi]
      let s2 = if sigma2[mi] > 1.0e-12 { sigma2[mi] } else { 1.0e-12 }
      for i in 0..<n {
        for f in 0..<kk {
          let mut s = 0.0
          for j in 0..<p {
            s += centered[mi][i][j] * weights[mi][j][f]
          }
          a[i][f] += s / s2
        }
      }
      // W^T W
      for f1 in 0..<kk {
        for f2 in 0..<kk {
          let mut s = 0.0
          for j in 0..<p {
            s += weights[mi][j][f1] * weights[mi][j][f2]
          }
          mmat[f1][f2] += s / s2
        }
      }
    }
    for f in 0..<kk {
      mmat[f][f] += 1.0
    }
    let minv = match muon_mat_inv(mmat, 1.0e-10) {
      Some(v) => v
      None => return None
    }
    let znew = []
    for i in 0..<n {
      let row = Array::make(kk, 0.0)
      for f2 in 0..<kk {
        let mut s = 0.0
        for f1 in 0..<kk {
          s += a[i][f1] * minv[f1][f2]
        }
        row[f2] = s
      }
      znew.push(row)
    }
    // M-step: W_m = (Z^T Z + sigma_m^2 diag(alpha_m))^-1 Z^T Y_m with
    // alpha_mk = p_m / (||W_m[:,k]||^2 + eps); sigma update; ARD update
    let mut delta = 0.0
    let zt = muon_mat_t(znew)
    let ztz = match muon_mat_mul(zt, znew) {
      Some(v) => v
      None => return None
    }
    for mi in 0..<m {
      let p = pms[mi]
      let s2 = if sigma2[mi] > 1.0e-12 { sigma2[mi] } else { 1.0e-12 }
      // alpha per factor from the current W
      let alpha = Array::make(kk, 0.0)
      for f in 0..<kk {
        let mut s = 0.0
        for j in 0..<p {
          s += weights[mi][j][f] * weights[mi][j][f]
        }
        alpha[f] = p.to_double() / (s + 1.0e-8)
      }
      // regularized inverse
      let reg = sq_mat(kk, kk, 0.0)
      for f1 in 0..<kk {
        for f2 in 0..<kk {
          reg[f1][f2] = ztz[f1][f2] / s2 +
            (if f1 == f2 { alpha[f1] } else { 0.0 })
        }
      }
      let regi = match muon_mat_inv(reg, 1.0e-10) {
        Some(v) => v
        None => return None
      }
      let zty = match muon_mat_mul(zt, centered[mi]) {
        Some(v) => v
        None => return None
      }
      let w_full = match muon_mat_mul(regi, zty) {
        Some(v) => v
        None => return None
      }
      // note: solving reg W = Z^T Y / sigma^2 => divide RHS by sigma^2
      let w = []
      for j in 0..<p {
        let row = []
        for f in 0..<kk {
          row.push(w_full[f][j] / s2)
        }
        w.push(row)
      }
      // residual
      let mut resid = 0.0
      for i in 0..<n {
        for j in 0..<p {
          let mut pred = 0.0
          for f in 0..<kk {
            pred += znew[i][f] * w[j][f]
          }
          let d = centered[mi][i][j] - pred
          resid += d * d
        }
      }
      let s2new = resid / (n * p).to_double()
      delta += (s2new - sigma2[mi]).abs()
      sigma2[mi] = s2new
      weights[mi] = w
    }
    for i in 0..<n {
      z[i] = znew[i]
    }
    if delta / m.to_double() < tol {
      converged = true
      break
    }
  }
  // variance explained
  let ve = []
  for mi in 0..<m {
    let yv = if yvars[mi] > 1.0e-12 { yvars[mi] } else { 1.0 }
    ve.push(1.0 - sigma2[mi] / yv)
  }
  Some({
    factors: z,
    weights,
    variance_explained: ve,
    noise_variances: sigma2,
    iterations: it,
    converged,
  })
}
