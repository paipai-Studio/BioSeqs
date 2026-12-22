///|
/// Squidpy Ripley's statistics (`sq.gr.ripley` alignment).
///
/// Official semantics (squidpy 1.8 `gr/_ripley.py`, source-aligned):
///
/// - support: `max_dist = sqrt(area / 2)` where `area` is the convex hull
///   area of all coordinates (official `ConvexHull.volume`); the support is
///   `linspace(0, max_dist, n_steps=50)`.
/// - mode "F": distances from a uniform Spatial Poisson Point Process
///   sample (drawn inside the hull, `n_observations=1000` points) to the
///   cluster points (`n_neigh=2` nearest), accumulated as an empirical CDF
///   over the support (official `_f_g_function` = cumulative histogram
///   with a leading zero).
/// - mode "G": distances from the points *outside* the cluster to the
///   cluster points (`n_neigh=2` nearest), same empirical CDF.
/// - mode "L": for each cluster,
///   `K(t) = (ordered non-self pairs with distance <= t) / N / (N / area)`
///   with N the *total* point count (official `_l_function` passes N), and
///   `L(t) = sqrt(K(t) / pi)`.
/// - p-values: `n_simulations=100` PPP simulations; `p = (# sim >= obs) /
///   (n_simulations + 1)` folded with `min(p, 1 - p)`.
///
/// Teaching port: hull area via shoelace on the monotone-chain hull, PPP
/// via rejection sampling with a deterministic LCG (MoonBit has no numpy
/// RNG; observable semantics match for the same sample set). Pair counting
/// is O(n^2) per threshold instead of a KD-tree.

///|
pub struct SqRipleyResult {
  /// Per cluster: the statistic over the support bins.
  stat : Array[Array[Double]]
  /// Per simulation: the statistic over the support bins.
  sims_stat : Array[Array[Double]]
  /// Support bins (official `bins` = the linspace support).
  bins : Array[Double]
  /// Per cluster: folded p-values over the support bins.
  pvalues : Array[Array[Double]]
  /// The mode used ("F", "G" or "L").
  mode : String
  /// Cluster labels in the order used by `stat`/`pvalues`.
  labels : Array[String]
}

///|
fn sq_hull_area(coords : Array[(Double, Double)]) -> Double {
  let n = coords.length()
  if n < 3 {
    return 0.0
  }
  // Andrew monotone chain (cross products via oriented area)
  let idx = Array::make(n, 0)
  for i in 0..<n {
    idx[i] = i
  }
  // sort by (x, y)
  for a in 1..<n {
    let key = idx[a]
    let (kx, ky) = coords[key]
    let mut pos = a - 1
    while pos >= 0 {
      let (px, py) = coords[idx[pos]]
      if px < kx || (px == kx && py <= ky) {
        break
      }
      idx[pos + 1] = idx[pos]
      pos -= 1
    }
    idx[pos + 1] = key
  }
  let cross = fn(o : Int32, a : Int32, b : Int32) -> Double {
    let (ox, oy) = coords[idx[o]]
    let (ax, ay) = coords[idx[a]]
    let (bx, by) = coords[idx[b]]
    (ax - ox) * (by - oy) - (ay - oy) * (bx - ox)
  }
  let lower : Array[Int32] = []
  for i in 0..<n {
    while lower.length() >= 2 &&
          cross(lower[lower.length() - 2], lower[lower.length() - 1], i) <= 0.0 {
      let _ = lower.pop()
    }
    lower.push(idx[i])
  }
  let upper : Array[Int32] = []
  for i2 in 1..<=n {
    let i = if i2 == n { n - 1 } else { i2 }
    // second pass in reverse order
    let rev = n - 1 - i
    while upper.length() >= 2 &&
          cross(upper[upper.length() - 2], upper[upper.length() - 1], rev) <=
          0.0 {
      let _ = upper.pop()
    }
    upper.push(rev)
  }
  let hull : Array[Int32] = []
  for v in lower {
    hull.push(v)
  }
  for u in upper {
    hull.push(u)
  }
  // hull is hull[0..lower-1] ++ upper; shoelace over the closed polygon
  let m = hull.length()
  if m < 3 {
    return 0.0
  }
  let mut area = 0.0
  for a in 0..<m {
    let b = (a + 1) % m
    let (ax, ay) = coords[hull[a]]
    let (bx, by) = coords[hull[b]]
    area += ax * by - bx * ay
  }
  (area / 2.0).abs()
}

///|
/// Deterministic LCG uniform in [0, 1) (Numerical Recipes constants).
fn sq_lcg_uniform(state : UInt64) -> (Double, UInt64) {
  let next = state * 6364136223846793005UL + 1442695040888963407UL
  let frac = ((next >> 11) & 0x1FFFFFFFFFFFFFUL).to_double() /
    9007199254740992.0
  (frac, next)
}

///|
fn sq_point_in_hull(
  coords : Array[(Double, Double)],
  hull : Array[Int32],
  x : Double,
  y : Double,
) -> Bool {
  let m = hull.length()
  if m < 3 {
    return false
  }
  let mut sign = 0
  for a in 0..<m {
    let b = (a + 1) % m
    let (ax, ay) = coords[hull[a]]
    let (bx, by) = coords[hull[b]]
    let c = (bx - ax) * (y - ay) - (by - ay) * (x - ax)
    if c > 1.0e-12 {
      if sign == -1 {
        return false
      }
      sign = 1
    } else if c < -1.0e-12 {
      if sign == 1 {
        return false
      }
      sign = -1
    }
  }
  true
}

///|
fn sq_ppp_sample(
  coords : Array[(Double, Double)],
  hull : Array[Int32],
  n_obs : Int32,
  seed : UInt64,
) -> Array[(Double, Double)] {
  let mut xmin = coords[0].0
  let mut xmax = coords[0].0
  let mut ymin = coords[0].1
  let mut ymax = coords[0].1
  for p in coords {
    if p.0 < xmin {
      xmin = p.0
    }
    if p.0 > xmax {
      xmax = p.0
    }
    if p.1 < ymin {
      ymin = p.1
    }
    if p.1 > ymax {
      ymax = p.1
    }
  }
  let out : Array[(Double, Double)] = []
  let mut state : UInt64 = seed
  let mut got = 0
  while got < n_obs {
    let (u1, s1) = sq_lcg_uniform(state)
    let (u2, s2) = sq_lcg_uniform(s1)
    state = s2
    let x = xmin + u1 * (xmax - xmin)
    let y = ymin + u2 * (ymax - ymin)
    if sq_point_in_hull(coords, hull, x, y) {
      out.push((x, y))
      got += 1
    }
  }
  out
}

///|
/// Empirical CDF over the support (official `_f_g_function`): bin counts
/// with right-open bins (last bin closed), cumulative fraction, leading 0.
fn sq_f_g_function(
  dists : Array[Double],
  support : Array[Double],
) -> Array[Double] {
  let n_bins = support.length() - 1
  let counts = Array::make(n_bins, 0)
  for d in dists {
    let mut b = n_bins - 1
    let mut found = false
    for i in 0..<n_bins {
      if d >= support[i] && d < support[i + 1] {
        b = i
        found = true
        break
      }
    }
    if !found && d >= support[n_bins] {
      b = n_bins - 1
    }
    if found || d >= support[n_bins] {
      counts[b] += 1
    }
  }
  let total = dists.length().to_double()
  let out = []
  out.push(0.0)
  let mut acc = 0
  for i in 0..<n_bins {
    acc += counts[i]
    out.push(if total > 0.0 { acc.to_double() / total } else { 0.0 })
  }
  out
}

///|
/// Squidpy `sq.gr.ripley` (teaching port). `coords` are the spatial
/// coordinates, `cluster_labels` the categorical cluster per point, `mode`
/// one of "F", "G", "L". `n_neigh`, `n_simulations`, `n_observations`,
/// `n_steps`, `seed` follow the official parameters. Returns `None` for
/// fewer than 3 points, an unknown mode, or a mismatched label vector.
pub fn sq_gr_ripley(
  coords : Array[(Double, Double)],
  cluster_labels : Array[String],
  mode~ : String = "F",
  n_neigh~ : Int32 = 2,
  n_simulations~ : Int32 = 100,
  n_observations~ : Int32 = 1000,
  n_steps~ : Int32 = 50,
  seed~ : UInt64 = 42,
) -> SqRipleyResult? {
  let n = coords.length()
  if n < 3 || n != cluster_labels.length() {
    return None
  }
  if mode != "F" && mode != "G" && mode != "L" {
    return None
  }
  // label codes
  let codes : Map[String, Int32] = Map([], capacity=4)
  let classes : Array[String] = []
  let cidx = Array::make(n, 0)
  for i in 0..<n {
    let lab = cluster_labels[i]
    match codes.get(lab) {
      Some(c) => cidx[i] = c
      None => {
        let c = classes.length()
        codes[lab] = c
        classes.push(lab)
        cidx[i] = c
      }
    }
  }
  let k = classes.length()
  let area = sq_hull_area(coords)
  let max_dist = @math.pow(area / 2.0, 0.5)
  let support = sq_linspace(0.0, max_dist, n_steps)
  let obs_stat : Array[Array[Double]] = []
  for c in 0..<k {
    let coord_c : Array[(Double, Double)] = []
    let coord_out : Array[(Double, Double)] = []
    for i in 0..<n {
      if cidx[i] == c {
        coord_c.push(coords[i])
      } else {
        coord_out.push(coords[i])
      }
    }
    match mode {
      "F" => {
        let random = sq_ppp_sample(
          coords,
          hull_indices(coords),
          n_observations,
          seed + c.to_uint64(),
        )
        let dists : Array[Double] = []
        for p in random {
          let knn = sq_knn_dists(p, coord_c, n_neigh)
          for v in knn {
            dists.push(v)
          }
        }
        obs_stat.push(sq_f_g_function(dists, support))
      }
      "G" => {
        let dists : Array[Double] = []
        for p in coord_out {
          let knn = sq_knn_dists(p, coord_c, n_neigh)
          for v in knn {
            dists.push(v)
          }
        }
        obs_stat.push(sq_f_g_function(dists, support))
      }
      _ => {
        // "L": per cluster, ordered non-self pairs with distance <= t
        let nc = coord_c.length()
        let vals = []
        for t in support {
          let mut pairs = 0
          for a in 0..<nc {
            for b in 0..<nc {
              if a != b {
                let (ax, ay) = coord_c[a]
                let (bx, by) = coord_c[b]
                if @math.pow(sq_dist2(ax, ay, bx, by), 0.5) <= t {
                  pairs += 1
                }
              }
            }
          }
          let intensity = n.to_double() / area
          let kk = pairs.to_double() / n.to_double() / intensity
          vals.push(@math.pow(kk / 3.141592653589793, 0.5))
        }
        obs_stat.push(vals)
      }
    }
  }
  // simulations
  let sims_stat : Array[Array[Double]] = []
  let pvalues = sq_mat(k, support.length(), 0.0)
  for p in 0..<n_simulations {
    let pseed = seed + (1000 + p).to_uint64()
    let random = sq_ppp_sample(
      coords,
      hull_indices(coords),
      n_observations,
      pseed,
    )
    let stat_i : Array[Double] = match mode {
      "F" => {
        let dists : Array[Double] = []
        for q in random {
          let knn = sq_knn_dists(q, random, 1)
          for v in knn {
            dists.push(v)
          }
        }
        sq_f_g_function(dists, support)
      }
      "G" => {
        let dists : Array[Double] = []
        for q in coords {
          let knn = sq_knn_dists(q, random, 1)
          for v in knn {
            dists.push(v)
          }
        }
        sq_f_g_function(dists, support)
      }
      _ => {
        let vals = []
        for t in support {
          let mut pairs = 0
          let np = random.length()
          for a in 0..<np {
            for b in 0..<np {
              if a != b {
                let (ax, ay) = random[a]
                let (bx, by) = random[b]
                if @math.pow(sq_dist2(ax, ay, bx, by), 0.5) <= t {
                  pairs += 1
                }
              }
            }
          }
          let intensity = n.to_double() / area
          let kk = pairs.to_double() / n.to_double() / intensity
          vals.push(@math.pow(kk / 3.141592653589793, 0.5))
        }
        vals
      }
    }
    sims_stat.push(stat_i)
    for c in 0..<k {
      for b in 0..<support.length() {
        if stat_i[b] >= obs_stat[c][b] {
          pvalues[c][b] += 1.0
        }
      }
    }
  }
  for c in 0..<k {
    for b in 0..<support.length() {
      let raw = pvalues[c][b] / (n_simulations + 1).to_double()
      pvalues[c][b] = if raw < 1.0 - raw { raw } else { 1.0 - raw }
    }
  }
  Some({
    stat: obs_stat,
    sims_stat,
    bins: support,
    pvalues,
    mode,
    labels: classes,
  })
}

///|
/// Convex hull vertex indices via the monotone-chain construction in
/// `sq_hull_area` (shared by the PPP sampler).
fn hull_indices(coords : Array[(Double, Double)]) -> Array[Int32] {
  let n = coords.length()
  if n < 3 {
    let out = []
    for i in 0..<n {
      out.push(i)
    }
    return out
  }
  let idx = Array::make(n, 0)
  for i in 0..<n {
    idx[i] = i
  }
  for a in 1..<n {
    let key = idx[a]
    let (kx, ky) = coords[key]
    let mut pos = a - 1
    while pos >= 0 {
      let (px, py) = coords[idx[pos]]
      if px < kx || (px == kx && py <= ky) {
        break
      }
      idx[pos + 1] = idx[pos]
      pos -= 1
    }
    idx[pos + 1] = key
  }
  let cross = fn(o : Int32, a : Int32, b : Int32) -> Double {
    let (ox, oy) = coords[idx[o]]
    let (ax, ay) = coords[idx[a]]
    let (bx, by) = coords[idx[b]]
    (ax - ox) * (by - oy) - (ay - oy) * (bx - ox)
  }
  let lower : Array[Int32] = []
  for i in 0..<n {
    while lower.length() >= 2 &&
          cross(lower[lower.length() - 2], lower[lower.length() - 1], i) <= 0.0 {
      let _ = lower.pop()
    }
    lower.push(idx[i])
  }
  let upper : Array[Int32] = []
  for i2 in 0..<n {
    let rev = n - 1 - i2
    while upper.length() >= 2 &&
          cross(upper[upper.length() - 2], upper[upper.length() - 1], rev) <=
          0.0 {
      let _ = upper.pop()
    }
    upper.push(rev)
  }
  let hull : Array[Int32] = []
  for v in lower {
    hull.push(v)
  }
  for u in upper {
    hull.push(u)
  }
  hull
}

///|
/// Distances to the `m` nearest points of `targets` (ascending).
fn sq_knn_dists(
  p : (Double, Double),
  targets : Array[(Double, Double)],
  m : Int32,
) -> Array[Double] {
  let sel : Array[(Double, Int32)] = []
  for j in 0..<targets.length() {
    let (tx, ty) = targets[j]
    let key = (@math.pow(sq_dist2(p.0, p.1, tx, ty), 0.5), j)
    let mut pos = sel.length()
    while pos > 0 {
      let (pd, pj) = sel[pos - 1]
      if pd < key.0 || (pd == key.0 && pj <= key.1) {
        break
      }
      pos -= 1
    }
    sel.insert(pos, key)
    if sel.length() > m {
      let _ = sel.pop()
    }
  }
  let out = []
  let lim = if m < sel.length() { m } else { sel.length() }
  for i in 0..<lim {
    out.push(sel[i].0)
  }
  out
}
