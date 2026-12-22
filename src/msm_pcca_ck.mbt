///|
/// deeptime PCCA and Chapman-Kolmogorov testing (`deeptime.markov.msm`
/// / PyEMMA `cktest`, teaching ports).
///
/// PCCA (Perron-cluster cluster analysis, teaching port of the official
/// `pcca`): coarse-grain a reversible MSM into `n_meta` metastable sets.
/// The official PCCA+ produces soft memberships via the Roebitz-Weber
/// rotation optimization; this teaching port implements the widely used
/// hard-assignment variant: the dominant non-equilibrium eigenvector of
/// the symmetrized T is mean-centered and sign-binarized into two sets,
/// giving a row-stochastic 0/1 membership matrix, and the coarse
/// transition matrix follows the documented PCCA identity
/// `T_coarse = (chi^T diag(pi) T chi) diag(1 / (chi^T pi))` (exact for a
/// stationary `pi`). Documented teaching-level boundaries: `n_meta` must
/// be 2 (the official API supports arbitrary numbers of metastable sets),
/// and memberships are hard rather than soft.
///
/// Chapman-Kolmogorov test (PyEMMA `cktest`, data layer only): for a
/// lag-multiple k, compare the k-step transition prediction `T^k` against
/// the empirical lag-k counts row-normalized. The test object exposes
/// per-state (pred, act) distributions and the absolute deviation.

///|
/// PCCA memberships (teaching port, see module doc). Returns
/// (membership n x 2, coarse transition matrix 2 x 2) or None when the
/// matrix is too small, `n_meta != 2`, or the eigensolver fails.
pub fn msm_pcca(
  t : Array[Array[Double]],
  pi : Array[Double],
  n_meta~ : Int32 = 2,
) -> (Array[Array[Double]], Array[Array[Double]])? {
  let n = t.length()
  if n == 0 || pi.length() != n || n_meta != 2 {
    return None
  }
  let tsym = sq_mat(n, n, 0.0)
  for i in 0..<n {
    for j in 0..<n {
      tsym[i][j] = (t[i][j] + t[j][i]) / 2.0
    }
  }
  let (vals, vecs) = match msm_jacobi_eig(tsym) {
    Some(v) => v
    None => return None
  }
  // dominant non-equilibrium eigenvector: descending order, skipping the
  // equilibrium mode (lambda = 1 with numerical slop) and constant
  // vectors (numerical duplicates of the equilibrium mode)
  let mut found : Array[Double]? = None
  for r in 1..<=n {
    let idx = vals.length() - r
    let lam = vals[idx]
    if lam >= 1.0 - 1.0e-8 {
      continue
    }
    let col = []
    for i in 0..<n {
      col.push(vecs[i][idx])
    }
    // skip constant eigenvectors
    let mut mn = col[0]
    let mut mx = col[0]
    for v in col {
      if v < mn {
        mn = v
      }
      if v > mx {
        mx = v
      }
    }
    if mx - mn < 1.0e-12 {
      continue
    }
    found = Some(col)
    break
  }
  let col = match found {
    Some(c) => c
    None => return None
  }
  // hard assignment by the centered sign of the dominant eigenvector
  let mu = sq_mean(col)
  let chi = []
  for i in 0..<n {
    let row = Array::make(2, 0.0)
    if col[i] - mu >= 0.0 {
      row[0] = 1.0
    } else {
      row[1] = 1.0
    }
    chi.push(row)
  }
  // coarse transition matrix: (chi^T diag(pi) T chi) diag(1 / (chi^T pi))
  let weights = Array::make(2, 0.0)
  for f in 0..<2 {
    let mut s = 0.0
    for i in 0..<n {
      s += pi[i] * chi[i][f]
    }
    weights[f] = s
  }
  let coarse = sq_mat(2, 2, 0.0)
  for f1 in 0..<2 {
    for f2 in 0..<2 {
      let mut s = 0.0
      for i in 0..<n {
        for j in 0..<n {
          s += chi[i][f1] * pi[i] * t[i][j] * chi[j][f2]
        }
      }
      if weights[f1] > 0.0 {
        coarse[f1][f2] = s / weights[f1]
      }
    }
  }
  Some((chi, coarse))
}

///|
/// Chapman-Kolmogorov test at one lag multiple (PyEMMA `cktest` data
/// layer, teaching port): prediction `T^k` (per-state distributions)
/// against the empirical k-lag count matrix row-normalized. Returns
/// (pred, act, error) where error = sum_ij |pred_ij - act_ij|, or None
/// when the counts are empty or the matrix power fails.
pub fn msm_ck_test(
  t : Array[Array[Double]],
  counts_k : Array[Array[Double]],
  k~ : Int32 = 2,
) -> (Array[Array[Double]], Array[Array[Double]], Double)? {
  let n = t.length()
  if n == 0 || counts_k.length() != n || k < 1 {
    return None
  }
  // empirical row-normalized k-lag transition matrix
  let act = sq_mat(n, n, 0.0)
  for i in 0..<n {
    let mut s = 0.0
    for j in 0..<n {
      s += counts_k[i][j]
    }
    if s > 0.0 {
      for j in 0..<n {
        act[i][j] = counts_k[i][j] / s
      }
    }
  }
  // T^k by repeated multiplication
  let mut pred = t.copy()
  for _step in 1..<k {
    let nxt = match msm_mat_mul(pred, t) {
      Some(v) => v
      None => return None
    }
    pred = nxt
  }
  let mut err = 0.0
  for i in 0..<n {
    for j in 0..<n {
      let d = pred[i][j] - act[i][j]
      err += if d >= 0.0 { d } else { -d }
    }
  }
  Some((pred, act, err))
}
