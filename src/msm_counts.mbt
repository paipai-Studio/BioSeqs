///|
/// deeptime/PyEMMA MSM counting (`deeptime.markov.tools.estimation`,
/// teaching port).
///
/// Official semantics: given discrete trajectories and a lag time, the
/// sliding-window count matrix has
/// `C[i, j] = #{t : traj[t] == i and traj[t + lag] == j}` (the default
/// `count_mode="sliding"` of deeptime/PyEMMA). The reversible MLE uses the
/// symmetrized counts `C_sym = C + C^T`.

///|
/// Sliding-window lagged count matrix (official `count_matrix` with
/// `count_mode="sliding"`).
pub fn msm_count_matrix(
  traj : Array[Int32],
  n_states~ : Int32 = 0,
  lag~ : Int32 = 1,
) -> Array[Array[Double]]? {
  let ns = if n_states > 0 {
    n_states
  } else {
    let mut mx = -1
    for s in traj {
      if s > mx {
        mx = s
      }
      if s < 0 {
        return None
      }
    }
    mx + 1
  }
  if ns <= 0 || lag < 1 {
    return None
  }
  let n = traj.length()
  if n < lag + 1 {
    return None
  }
  for s in traj {
    if s >= ns {
      return None
    }
  }
  let out = sq_mat(ns, ns, 0.0)
  for t in 0..<(n - lag) {
    out[traj[t]][traj[t + lag]] += 1.0
  }
  Some(out)
}

///|
/// Symmetrize counts (official `estimation.count_matrix(..., symmetrize)
/// ` / `C + C^T`).
pub fn msm_count_matrix_symmetrized(
  c : Array[Array[Double]],
) -> Array[Array[Double]] {
  let n = c.length()
  let out = sq_mat(n, n, 0.0)
  for i in 0..<n {
    for j in 0..<n {
      out[i][j] = c[i][j] + c[j][i]
    }
  }
  out
}
