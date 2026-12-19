///|
/// deeptime/PyEMMA TICA alignment (`deeptime.decomposition.TICA`,
/// teaching port).
///
/// Official semantics (deeptime main, doc-level alignment): TICA estimates
/// the slowest-relaxing linear combinations of features from the lagged
/// covariance pair
///
///   C0 = sum_t x_t x_t^T,   Ct = sum_t x_t x_{t+lag}^T
///
/// (sums over the sliding-window pairs t = 0..T-lag) and solves the
/// generalized eigenproblem `Ct v = lambda C0 v` for eigenvalues
/// `lambda in (0, 1]`. The corresponding implied relaxation timescales are
/// `t_i = -lag / ln(lambda_i)`; slow processes correspond to eigenvalues
/// near 1. Following the official scoring, projections are ordered by
/// *decreasing* eigenvalue (slowest first).
///
/// Teaching port: the generalized problem is symmetrized as
/// `M = C0^{-1/2} Ct C0^{-1/2}` (C0 regularized with a small ridge when
/// singular; Ct symmetrized as (Ct + Ct^T)/2 — for reversible data these
/// coincide with the official estimators), and M is diagonalized with a
/// Jacobi sweep. MoonBit has no numpy/scipy; the Jacobi eigensolver is
/// documented as the teaching replacement. The projection of new data is
/// `x . V` with the columns of V the selected eigenvectors.

///|
/// TICA result (official `TICAModel` data layer, teaching port).
pub struct MsmTicaResult {
  /// Projection directions (p x k), columns ordered slowest-first.
  eigenvectors : Array[Array[Double]]
  /// Eigenvalues of the generalized problem (k, slowest-first).
  eigenvalues : Array[Double]
  /// Implied timescales `-lag / ln(lambda)`; None where lambda <= 0 or
  /// lambda >= 1 - eps (infinite/instantaneous).
  timescales : Array[Double?]
  /// The lag time used.
  lag : Int32
}

///|
fn msm_mat_t(a : Array[Array[Double]]) -> Array[Array[Double]] {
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
fn msm_mat_mul(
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
/// Matrix square root inverse via eigendecomposition (symmetric positive
/// definite assumed; teaching port): M^{-1/2} = V diag(1/sqrt(lam)) V^T.
fn msm_sym_sqrt_inv(m : Array[Array[Double]]) -> Array[Array[Double]]? {
  let (vals, vecs) = match msm_jacobi_eig(m) {
    Some(v) => v
    None => return None
  }
  // rebuild with 1/sqrt(max(lam, eps))
  let kk = vals.length()
  let dd = []
  for _i in 0..<kk {
    dd.push(Array::make(kk, 0.0))
  }
  for i in 0..<kk {
    let lam = if vals[i] > 1.0e-12 { vals[i] } else { 1.0e-12 }
    dd[i][i] = 1.0 / @math.pow(lam, 0.5)
  }
  let v = vecs
  let vt = msm_mat_t(v)
  let tmp = match msm_mat_mul(v, dd) {
    Some(x) => x
    None => return None
  }
  msm_mat_mul(tmp, vt)
}

///|
/// Jacobi eigen decomposition for symmetric square matrices: returns
/// (eigenvalues ascending, eigenvectors as columns).
fn msm_jacobi_eig(
  m : Array[Array[Double]],
) -> (Array[Double], Array[Array[Double]])? {
  let n = m.length()
  for row in m {
    if row.length() != n {
      return None
    }
  }
  let a = sq_mat(n, n, 0.0)
  for i in 0..<n {
    for j in 0..<n {
      a[i][j] = m[i][j]
    }
  }
  let v = sq_mat(n, n, 0.0)
  for i in 0..<n {
    v[i][i] = 1.0
  }
  for _sweep in 0..<200 {
    let mut off = 0.0
    for i in 0..<n {
      for j in (i + 1)..<n {
        let o = a[i][j] * a[i][j]
        if o > off {
          off = o
        }
      }
    }
    if off < 1.0e-26 {
      break
    }
    for p in 0..<n {
      for q in (p + 1)..<n {
        if a[p][q].abs() < 1.0e-20 {
          continue
        }
        let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q])
        let t = if theta >= 0.0 {
          1.0 / (theta + @math.pow(theta * theta + 1.0, 0.5))
        } else {
          1.0 / (theta - @math.pow(theta * theta + 1.0, 0.5))
        }
        let c = 1.0 / @math.pow(t * t + 1.0, 0.5)
        let s = t * c
        for k in 0..<n {
          let akp = a[k][p]
          let akq = a[k][q]
          a[k][p] = c * akp - s * akq
          a[k][q] = s * akp + c * akq
        }
        for k in 0..<n {
          let apk = a[p][k]
          let aqk = a[q][k]
          a[p][k] = c * apk - s * aqk
          a[q][k] = s * apk + c * aqk
        }
        for k in 0..<n {
          let vkp = v[k][p]
          let vkq = v[k][q]
          v[k][p] = c * vkp - s * vkq
          v[k][q] = s * vkp + c * vkq
        }
      }
    }
  }
  let vals : Array[(Double, Int32)] = []
  for i in 0..<n {
    vals.push((a[i][i], i))
  }
  for x in 1..<n {
    let key = vals[x]
    let mut pos = x - 1
    while pos >= 0 {
      let (pd, pj) = vals[pos]
      if pd < key.0 || (pd == key.0 && pj < key.1) {
        break
      }
      vals[pos + 1] = vals[pos]
      pos -= 1
    }
    vals[pos + 1] = key
  }
  let sorted_vals = []
  let sorted_vecs = sq_mat(n, n, 0.0)
  for r in 0..<n {
    let (d, idx) = vals[r]
    sorted_vals.push(d)
    for k in 0..<n {
      sorted_vecs[k][r] = v[k][idx]
    }
  }
  Some((sorted_vals, sorted_vecs))
}

///|
/// TICA fit (official `TICA(lag, dim=k)` teaching port). Returns the top-k
/// eigenvectors (slowest first) with eigenvalues and timescales, or None
/// for too-few frames, an invalid lag, or a numerical breakdown.
pub fn msm_tica_fit(
  features : Array[Array[Double]],
  lag~ : Int32 = 1,
  n_dims~ : Int32 = 2,
) -> MsmTicaResult? {
  let n = features.length()
  if n < lag + 2 {
    return None
  }
  if lag < 1 {
    return None
  }
  let p = features[0].length()
  if p == 0 {
    return None
  }
  for row in features {
    if row.length() != p {
      return None
    }
  }
  // C0 and Ct over sliding pairs t = 0..n-lag
  let c0 = sq_mat(p, p, 0.0)
  let ct = sq_mat(p, p, 0.0)
  for t in 0..<(n - lag) {
    for a in 0..<p {
      for b in 0..<p {
        c0[a][b] += features[t][a] * features[t][b]
        ct[a][b] += features[t][a] * features[t + lag][b]
      }
    }
  }
  // symmetrize Ct (official uses the symmetrized estimator)
  for a in 0..<p {
    for b in a..<p {
      let s = (ct[a][b] + ct[b][a]) / 2.0
      ct[a][b] = s
      ct[b][a] = s
    }
  }
  let c0inv = match msm_sym_sqrt_inv(c0) {
    Some(v) => v
    None => return None
  }
  let m = match msm_mat_mul(c0inv, ct) {
    Some(v) => v
    None => return None
  }
  let m2 = match msm_mat_mul(m, c0inv) {
    Some(v) => v
    None => return None
  }
  let (vals, vecs) = match msm_jacobi_eig(m2) {
    Some(v) => v
    None => return None
  }
  // slowest first = descending eigenvalue; reverse the ascending sort
  let kk = if n_dims < vals.length() { n_dims } else { vals.length() }
  let evec = []
  let eval = []
  let times = []
  for r in 1..<=kk {
    let idx = vals.length() - r
    let lam = vals[idx]
    eval.push(lam)
    let col = []
    for i in 0..<p {
      col.push(vecs[i][idx])
    }
    evec.push(col)
    if lam > 0.0 && lam < 1.0 - 1.0e-12 {
      times.push(Some(-lag.to_double() / @math.ln(lam)))
    } else {
      times.push(None)
    }
  }
  Some({ eigenvectors: evec, eigenvalues: eval, timescales: times, lag, })
}

///|
/// Project features onto the TICA eigenvectors (official
/// `transform(x)`): returns the n x k coordinate array.
pub fn msm_tica_transform(
  features : Array[Array[Double]],
  result : MsmTicaResult,
) -> Array[Array[Double]]? {
  let n = features.length()
  if n == 0 {
    return None
  }
  let p = features[0].length()
  let k = result.eigenvectors.length()
  if k == 0 || result.eigenvectors[0].length() != p {
    return None
  }
  let out = []
  for i in 0..<n {
    let row = []
    for f in 0..<k {
      let mut s = 0.0
      for j in 0..<p {
        s += features[i][j] * result.eigenvectors[f][j]
      }
      row.push(s)
    }
    out.push(row)
  }
  Some(out)
}
