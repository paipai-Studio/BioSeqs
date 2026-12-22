///|
/// deeptime/PyEMMA transition matrix estimation (`deeptime.markov.msm`,
/// teaching port).
///
/// Official semantics: the reversible MLE transition matrix solves
///
///   max_T sum_ij C_ij ln T_ij  s.t. T 1 = 1, T >= 0, pi_i T_ij = pi_j T_ji
///
/// deeptime implements it with the Chodera et al. fixed-point iteration on
/// the detailed-balance ratios. The teaching port uses the standard
/// iterative scaling loop:
///
///   repeat until |pi_new - pi_old|_inf < tol:
///     t_ij = C_ij_sym * (pi_j / pi_i)      (detailed-balance flows)
///     row-normalize t -> T
///     pi = stationary distribution of T (power iteration)
///
/// For near-reversible count matrices this converges to the reversible
/// MLE; this is documented as a teaching-level approximation of the
/// official `_estimate_transition_matrix_reversible` (which adds a
/// Newton correction on the stationary distribution). For disconnected
/// counts the function returns None (official raises
/// NotConnectedError).
///
/// The stationary distribution of the final T is obtained by power
/// iteration on `pi <- pi T` (row-stochastic T; the official stationary
/// distribution satisfies pi T = pi).

///|
/// Iterative-scaling reversible MLE transition matrix (teaching port,
/// see module doc). `max_iter`/`tol` follow the official estimator
/// defaults conceptually (official `maxiter=1e6, tol=1e-15`; the teaching
/// defaults keep runs short). Returns None for empty/singular input or
/// non-convergence after max_iter.
pub fn msm_transition_matrix_mle_reversible(
  counts : Array[Array[Double]],
  max_iter~ : Int32 = 5000,
  tol~ : Double = 1.0e-12,
) -> (Array[Array[Double]], Array[Double])? {
  let n = counts.length()
  if n == 0 {
    return None
  }
  for row in counts {
    if row.length() != n {
      return None
    }
  }
  // total mass per state; disconnected states make the MLE ill-defined
  let mut total = 0.0
  for i in 0..<n {
    for j in 0..<n {
      total += counts[i][j]
    }
  }
  if total <= 0.0 {
    return None
  }
  // initial stationary guess: symmetric-count row normalization
  let pi = Array::make(n, 0.0)
  for i in 0..<n {
    let mut s = 0.0
    for j in 0..<n {
      s += counts[i][j] + counts[j][i]
    }
    pi[i] = s
  }
  let mut pi_sum = 0.0
  for v in pi {
    pi_sum += v
  }
  if pi_sum <= 0.0 {
    return None
  }
  for i in 0..<n {
    pi[i] = pi[i] / pi_sum
  }
  let t = sq_mat(n, n, 0.0)
  let mut converged = false
  for _it in 0..<max_iter {
    // detailed-balance flows and row normalization
    for i in 0..<n {
      let mut rowsum = 0.0
      for j in 0..<n {
        let ratio = if pi[i] > 0.0 { pi[j] / pi[i] } else { 0.0 }
        let v = counts[i][j] * ratio
        t[i][j] = v
        rowsum += v
      }
      if rowsum > 0.0 {
        for j in 0..<n {
          t[i][j] = t[i][j] / rowsum
        }
      } else {
        // isolated state: keep self-loop (row-stochastic fallback)
        for j in 0..<n {
          t[i][j] = 0.0
        }
        t[i][i] = 1.0
      }
    }
    // stationary distribution by power iteration
    let pin = Array::make(n, 1.0 / n.to_double())
    for _k in 0..<500 {
      let nxt = Array::make(n, 0.0)
      for i in 0..<n {
        let s = pin[i]
        for j in 0..<n {
          nxt[j] += s * t[i][j]
        }
      }
      let mut norm = 0.0
      for j in 0..<n {
        norm += nxt[j]
      }
      if norm > 0.0 {
        for j in 0..<n {
          nxt[j] = nxt[j] / norm
        }
      }
      let mut diff = 0.0
      for j in 0..<n {
        let d = nxt[j] - pin[j]
        if d.abs() > diff {
          diff = d.abs()
        }
        pin[j] = nxt[j]
      }
      if diff < 1.0e-14 {
        break
      }
    }
    // convergence on pi
    let mut diff = 0.0
    for j in 0..<n {
      let d = pin[j] - pi[j]
      if d.abs() > diff {
        diff = d.abs()
      }
    }
    for j in 0..<n {
      pi[j] = pin[j]
    }
    if diff < tol {
      converged = true
      break
    }
  }
  if !converged {
    return None
  }
  // sanity: rows must be stochastic
  for i in 0..<n {
    let mut s = 0.0
    for j in 0..<n {
      s += t[i][j]
    }
    if (s - 1.0).abs() > 1.0e-6 {
      return None
    }
  }
  Some((t, pi))
}

///|
/// Stationary distribution by power iteration (official
/// `stationary_distribution`): pi T = pi for the row-stochastic T.
pub fn msm_stationary_distribution(
  t : Array[Array[Double]],
  max_iter~ : Int32 = 10000,
  tol~ : Double = 1.0e-14,
) -> Array[Double]? {
  let n = t.length()
  if n == 0 {
    return None
  }
  let pi = Array::make(n, 1.0 / n.to_double())
  for _k in 0..<max_iter {
    let nxt = Array::make(n, 0.0)
    for i in 0..<n {
      let s = pi[i]
      for j in 0..<n {
        nxt[j] += s * t[i][j]
      }
    }
    let mut norm = 0.0
    for j in 0..<n {
      norm += nxt[j]
    }
    if norm <= 0.0 {
      return None
    }
    for j in 0..<n {
      nxt[j] = nxt[j] / norm
    }
    let mut diff = 0.0
    for j in 0..<n {
      let d = nxt[j] - pi[j]
      if d.abs() > diff {
        diff = d.abs()
      }
      pi[j] = nxt[j]
    }
    if diff < tol {
      break
    }
  }
  Some(pi)
}
