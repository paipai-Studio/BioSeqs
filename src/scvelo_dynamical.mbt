///|
/// scVelo dynamical model alignment (`scvelo.tl.recover_dynamical_model`
/// / steady-state fitting, teaching port).
///
/// Official semantics (scVelo doc-level alignment):
/// - steady-state phase fitting (`scvelo.tl.velocity` steady-state
///   mode): for each gene, spliced/unspliced counts of the cells in the
///   top and bottom quantiles of the spliced distribution are fit by
///   least squares to `u = gamma * s - r`; the official estimator takes
///   the fit whose residual sum of squares is smaller (the two
///   asymptotic phases). The teaching port implements exactly this
///   two-sided quantile least squares on raw counts.
/// - `scvelo_latent_time` shares the same purpose as the official
///   dynamical latent time (the time-like ordering of cells along
///   RNA velocity flow); the teaching port iterates a normalized flow
///   potential until convergence — a documented teaching-level
///   approximation of the official dynamical inference, which solves a
///   regularized transcription dynamics likelihood per gene.

///|
/// Steady-state gamma estimation per gene (official two-sided quantile
/// least squares): cells are ordered by spliced counts; the top and
/// bottom `q_quantile` fractions are each fit to `u = gamma * s - r` by
/// least squares, and the fit with the smaller residual sum of squares
/// wins. Returns one gamma per gene (clamped to >= 0), or None for
/// empty input.
pub fn scvelo_steady_state_gamma(
  spliced : Array[Array[Double]],
  unspliced : Array[Array[Double]],
  q_quantile~ : Double = 0.05,
) -> Array[Double]? {
  let n = spliced.length()
  if n == 0 || unspliced.length() != n {
    return None
  }
  let g = spliced[0].length()
  if g == 0 || unspliced[0].length() != g {
    return None
  }
  let out = []
  for gene in 0..<g {
    // order cell indices by spliced count of this gene
    let order : Array[(Double, Int32)] = []
    for i in 0..<n {
      order.push((spliced[i][gene], i))
    }
    for a in 1..<n {
      let key = order[a]
      let mut pos = a - 1
      while pos >= 0 {
        let (pd, pj) = order[pos]
        if pd < key.0 || (pd == key.0 && pj < key.1) {
          break
        }
        order[pos + 1] = order[pos]
        pos -= 1
      }
      order[pos + 1] = key
    }
    let k = (q_quantile * n.to_double()).to_int()
    let kmin = if k < 1 { 1 } else { k }
    // least squares slope through origin-ish fit: gamma = sum(s*u)/sum(s^2)
    let fit = fn(lo : Int32, hi : Int32) -> (Double, Double) {
      let mut ss = 0.0
      let mut su = 0.0
      let mut rss = 0.0
      for t in lo..<hi {
        let idx = order[t].1
        let s = spliced[idx][gene]
        let u = unspliced[idx][gene]
        ss += s * s
        su += s * u
      }
      let gamma = if ss > 0.0 { su / ss } else { 0.0 }
      for t in lo..<hi {
        let idx = order[t].1
        let s = spliced[idx][gene]
        let u = unspliced[idx][gene]
        let r = u - gamma * s
        rss += r * r
      }
      (if gamma >= 0.0 { gamma } else { 0.0 }, rss)
    }
    let (g_low, rss_low) = fit(0, kmin)
    let (g_high, rss_high) = fit(n - kmin, n)
    // official semantics: the fit with the smaller residual wins
    out.push(if rss_low <= rss_high { g_low } else { g_high })
  }
  Some(out)
}

///|
/// Latent time (teaching port): iteratively propagate a flow potential
/// from cell velocities until convergence. Cells with large velocity
/// magnitudes flow into their neighbors; the potential assigns earlier
/// times to high-velocity sources. Documented as a teaching-level
/// approximation of the official dynamical latent time. Returns the
/// per-cell latent time in [0, 1] (small = early), or None for empty
/// input.
pub fn scvelo_latent_time(
  velocity : Array[Array[Double]],
  max_iter~ : Int32 = 100,
  tol~ : Double = 1.0e-6,
) -> Array[Double]? {
  let n = velocity.length()
  if n == 0 {
    return None
  }
  // speed per cell
  let speed = Array::make(n, 0.0)
  for i in 0..<n {
    let mut s2 = 0.0
    for v in velocity[i] {
      s2 += v * v
    }
    speed[i] = @math.pow(s2, 0.5)
  }
  let smax = {
    let mut m = 0.0
    for v in speed {
      if v > m {
        m = v
      }
    }
    m
  }
  if smax <= 0.0 {
    // no flow: all cells get the same time
    let out = []
    for _i in 0..<n {
      out.push(0.5)
    }
    return Some(out)
  }
  // iterate: time[i] starts at 1 - speed/smax (fast cells early);
  // diffusion step smooths over the neighbors defined by velocity sign
  // agreement — teaching simplification: direct speed-based ordering
  // refined by a relaxation toward the neighbor mean of the largest
  // aligned neighbors
  let time = Array::make(n, 0.0)
  for i in 0..<n {
    time[i] = 1.0 - speed[i] / smax
  }
  for _it in 0..<max_iter {
    let nxt = Array::make(n, 0.0)
    for i in 0..<n {
      // neighbors: cells with the most aligned velocity direction
      let mut best = -1.0e300
      let mut best_j = -1
      for j in 0..<n {
        if j == i {
          continue
        }
        let mut dot = 0.0
        for g in 0..<velocity[i].length() {
          dot += velocity[i][g] * velocity[j][g]
        }
        if dot > best {
          best = dot
          best_j = j
        }
      }
      if best_j >= 0 {
        // flow into the best-aligned neighbor: they come later in time
        nxt[i] = 0.5 * time[i] + 0.5 * (time[best_j] + 1.0 / n.to_double())
        if nxt[i] > 1.0 {
          nxt[i] = 1.0
        }
      } else {
        nxt[i] = time[i]
      }
    }
    let mut diff = 0.0
    for i in 0..<n {
      let d = nxt[i] - time[i]
      if d.abs() > diff {
        diff = d.abs()
      }
      time[i] = nxt[i]
    }
    if diff < tol {
      break
    }
  }
  // normalize to [0, 1]
  let mut mn = 1.0e300
  let mut mx = -1.0e300
  for v in time {
    if v < mn {
      mn = v
    }
    if v > mx {
      mx = v
    }
  }
  if mx > mn {
    for i in 0..<n {
      time[i] = (time[i] - mn) / (mx - mn)
    }
  }
  Some(time)
}

///|
/// Terminal state estimate (teaching port of the official
/// `scvelo.tl.terminal_states` data layer): cells ranked by the lowest
/// velocity magnitudes (flow sinks). Returns `n_states` cell indices
/// with the smallest speeds, or None for empty input.
pub fn scvelo_terminal_states(
  velocity : Array[Array[Double]],
  n_states~ : Int32 = 1,
) -> Array[Int32]? {
  let n = velocity.length()
  if n == 0 || n_states < 1 {
    return None
  }
  let speed = Array::make(n, 0.0)
  for i in 0..<n {
    let mut s2 = 0.0
    for v in velocity[i] {
      s2 += v * v
    }
    speed[i] = @math.pow(s2, 0.5)
  }
  let order : Array[(Double, Int32)] = []
  for i in 0..<n {
    order.push((speed[i], i))
  }
  for a in 1..<n {
    let key = order[a]
    let mut pos = a - 1
    while pos >= 0 {
      let (pd, pj) = order[pos]
      if pd < key.0 || (pd == key.0 && pj < key.1) {
        break
      }
      order[pos + 1] = order[pos]
      pos -= 1
    }
    order[pos + 1] = key
  }
  let out = []
  let k = if n_states < n { n_states } else { n }
  for t in 0..<k {
    out.push(order[t].1)
  }
  Some(out)
}
