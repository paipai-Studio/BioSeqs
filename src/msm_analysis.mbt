///|
/// deeptime/PyEMMA MSM analysis (`deeptime.markov.msm.MarkovStateModel`
/// teaching port): relaxation timescales, mean first passage times, and
/// the forward committor.
///
/// Official semantics:
/// - relaxation timescale of mode i: `t_i = -lag / ln(lambda_i)` for the
///   transition-matrix eigenvalues lambda_i in (0, 1); lambda = 1 gives
///   the infinite equilibrium mode and lambda <= 0 is not relaxational
///   (both map to None). The teaching port estimates the eigenvalues from
///   the symmetrized matrix (T + T^T)/2 via a Jacobi sweep — exact for
///   reversible T whose eigenvalues are real, documented as the teaching
///   replacement for the official Arnoldi iteration.
/// - mean first passage time (MFPT) from state i to the target set A:
///   B_i = 0 for i in A, and B_i = 1 + sum_j T_ij B_j otherwise; solved
///   with Gaussian elimination (the official uses a linear solve on the
///   same system, restricted to the connected communicating class).
/// - forward committor q_A (probability to reach A before B): q = 1 on A,
///   q = 0 on B, and q_i = sum_j T_ij q_j on the remainder; same linear
///   solve.

///|
/// Relaxation timescales from the symmetrized transition matrix (n
/// eigenvalues, slowest first: value 1 excluded by construction of the
/// order). Returns (eigenvalues, timescales) with None for non-relaxing
/// modes.
pub fn msm_relaxation_timescales(
  t : Array[Array[Double]],
  lag~ : Int32 = 1,
  n_modes~ : Int32 = 5,
) -> (Array[Double], Array[Double?])? {
  let n = t.length()
  if n == 0 {
    return None
  }
  let tsym = sq_mat(n, n, 0.0)
  for i in 0..<n {
    for j in 0..<n {
      tsym[i][j] = (t[i][j] + t[j][i]) / 2.0
    }
  }
  let (vals, _vecs) = match msm_jacobi_eig(tsym) {
    Some(v) => v
    None => return None
  }
  // slowest first = descending eigenvalues
  let eval = []
  let times = []
  let kk = if n_modes < vals.length() { n_modes } else { vals.length() }
  for r in 1..<=kk {
    let idx = vals.length() - r
    let lam = vals[idx]
    eval.push(lam)
    if lam > 0.0 && lam < 1.0 - 1.0e-12 {
      times.push(Some(-lag.to_double() / @math.ln(lam)))
    } else {
      times.push(None)
    }
  }
  Some((eval, times))
}

///|
/// Mean first passage times from every state to the target set (official
/// `mfpt`): linear solve B_i = 1 + sum_j T_ij B_j over i not in target,
/// B_i = 0 on the target.
pub fn msm_mfpt(
  t : Array[Array[Double]],
  target : Array[Int32],
) -> Array[Double]? {
  let n = t.length()
  if n == 0 {
    return None
  }
  let in_target = Array::make(n, false)
  for s in target {
    if s < 0 || s >= n {
      return None
    }
    in_target[s] = true
  }
  // unknown indices = states not in target
  let unknown : Array[Int32] = []
  for i in 0..<n {
    if !in_target[i] {
      unknown.push(i)
    }
  }
  let m = unknown.length()
  // solve (I - Q) B = 1 over the unknowns, where Q = T restricted to them
  let a = sq_mat(m, m, 0.0)
  let rhs = Array::make(m, 1.0)
  for r in 0..<m {
    for c in 0..<m {
      a[r][c] = if r == c {
        1.0 - t[unknown[r]][unknown[c]]
      } else {
        -t[unknown[r]][unknown[c]]
      }
    }
  }
  // Gaussian elimination with partial pivoting (rhs transformed alongside)
  for col in 0..<m {
    let mut pivot = col
    for r in col..<m {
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
    let tmpb = rhs[col]
    rhs[col] = rhs[pivot]
    rhs[pivot] = tmpb
    let tmpu = unknown[col]
    unknown[col] = unknown[pivot]
    unknown[pivot] = tmpu
    let pv = a[col][col]
    for j in 0..<m {
      a[col][j] /= pv
    }
    rhs[col] /= pv
    for r in 0..<m {
      if r != col {
        let f = a[r][col]
        if f != 0.0 {
          for j in 0..<m {
            a[r][j] -= f * a[col][j]
          }
          rhs[r] -= f * rhs[col]
        }
      }
    }
  }
  // after full Gauss-Jordan the solution sits in the transformed rhs
  let out = Array::make(n, 0.0)
  for r in 0..<m {
    out[unknown[r]] = rhs[r]
  }
  // target states have MFPT 0
  for s in target {
    out[s] = 0.0
  }
  Some(out)
}

///|
/// Forward committor (official `committor_forward`): probability of
/// reaching the A set before the B set. Returns None when A and B
/// overlap or are empty.
pub fn msm_forward_committor(
  t : Array[Array[Double]],
  set_a : Array[Int32],
  set_b : Array[Int32],
) -> Array[Double]? {
  let n = t.length()
  if n == 0 {
    return None
  }
  let in_a = Array::make(n, false)
  let in_b = Array::make(n, false)
  for s in set_a {
    if s < 0 || s >= n {
      return None
    }
    in_a[s] = true
  }
  for s in set_b {
    if s < 0 || s >= n {
      return None
    }
    in_b[s] = true
  }
  for i in 0..<n {
    if in_a[i] && in_b[i] {
      return None
    }
  }
  let unknown : Array[Int32] = []
  for i in 0..<n {
    if !in_a[i] && !in_b[i] {
      unknown.push(i)
    }
  }
  let m = unknown.length()
  // q_i = sum_{j unknown} T_ij q_j + sum_{j in A} T_ij
  let a = sq_mat(m, m, 0.0)
  let rhs = Array::make(m, 0.0)
  for r in 0..<m {
    let i = unknown[r]
    for c in 0..<m {
      let j = unknown[c]
      a[r][c] = if r == c { 1.0 - t[i][j] } else { -t[i][j] }
    }
    let mut s = 0.0
    for j in set_a {
      s += t[i][j]
    }
    rhs[r] = s
  }
  // Gauss-Jordan
  for col in 0..<m {
    let mut pivot = col
    for r in col..<m {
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
    let trhs = rhs[col]
    rhs[col] = rhs[pivot]
    rhs[pivot] = trhs
    let tmpu = unknown[col]
    unknown[col] = unknown[pivot]
    unknown[pivot] = tmpu
    let pv = a[col][col]
    for j in 0..<m {
      a[col][j] /= pv
    }
    rhs[col] /= pv
    for r in 0..<m {
      if r != col {
        let f = a[r][col]
        if f != 0.0 {
          for j in 0..<m {
            a[r][j] -= f * a[col][j]
          }
          rhs[r] -= f * rhs[col]
        }
      }
    }
  }
  let out = Array::make(n, 0.0)
  for s in set_a {
    out[s] = 1.0
  }
  for r in 0..<m {
    out[unknown[r]] = rhs[r]
  }
  Some(out)
}
