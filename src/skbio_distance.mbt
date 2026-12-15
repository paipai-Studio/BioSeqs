///|
/// scikit-bio distance-based statistical tests.
///
/// Port of `skbio.stats.distance.anosim` (Analysis of Similarities) and
/// `skbio.stats.distance.permanova` (PERMANOVA). Both compute a deterministic
/// test statistic from a distance matrix and a group assignment, plus a
/// permutation-based p-value. The permutation uses a deterministic LCG +
/// Fisher-Yates shuffle, so the statistic matches scikit-bio exactly while the
/// p-value is a valid permutation p-value (but not bit-identical to numpy's
/// RNG).

///|
pub struct AnosimResult {
  statistic : Double
  p_value : Double
  n : Int32
  num_groups : Int32
}

///|
pub struct PermanovaResult {
  statistic : Double
  p_value : Double
  n : Int32
  num_groups : Int32
}

///|
fn skbd_nan() -> Double {
  0.0 / 0.0
}

///|
/// Condensed (upper-triangle off-diagonal) form of a square distance matrix.
fn skbd_condensed(matrix : Array[Array[Double]]) -> Array[Double] {
  let n = matrix.length()
  let out : Array[Double] = Array(capacity=0)
  for i = 0; i < n; i = i + 1 {
    for j = i + 1; j < n; j = j + 1 {
      out.push(matrix[i][j])
    }
  }
  out
}

///|
/// Number of distinct group labels.
fn skbd_num_groups(grouping : Array[Int32]) -> Int32 {
  let seen : Array[Int32] = Array(capacity=0)
  for g in grouping {
    let mut found = false
    for s in seen {
      if s == g {
        found = true
        break
      }
    }
    if !found {
      seen.push(g)
    }
  }
  seen.length()
}

///|
/// Average-rank of a vector (scipy.stats.rankdata with method="average").
fn skbd_rankdata_average(values : Array[Double]) -> Array[Double] {
  let n = values.length()
  let ranks = Array::make(n, 0.0)
  let idx = Array::make(n, 0)
  for i = 0; i < n; i = i + 1 {
    idx[i] = i
  }
  // sort indices by value (insertion sort)
  for i = 1; i < n; i = i + 1 {
    let key = values[idx[i]]
    let ki = idx[i]
    let mut j = i - 1
    while j >= 0 && values[idx[j]] > key {
      idx[j + 1] = idx[j]
      j = j - 1
    }
    idx[j + 1] = ki
  }
  let mut i = 0
  while i < n {
    let mut j = i
    while j + 1 < n && values[idx[j + 1]] == values[idx[i]] {
      j = j + 1
    }
    let avg = (i + j).to_double() / 2.0 + 1.0
    let mut k = i
    while k <= j {
      ranks[idx[k]] = avg
      k = k + 1
    }
    i = j + 1
  }
  ranks
}

///|
fn skbd_lcg(seed : Int32) -> Int32 {
  (seed * 1103515245 + 12345) & 0x7FFFFFFF
}

///|
/// ANOSIM R statistic from pre-ranked condensed distances + grouping.
fn skbd_anosim_r(ranks : Array[Double], grouping : Array[Int32]) -> Double {
  let n = grouping.length()
  let mut r_w_sum = 0.0
  let mut r_w_n = 0
  let mut r_b_sum = 0.0
  let mut r_b_n = 0
  let mut p = 0
  for i = 0; i < n; i = i + 1 {
    for j = i + 1; j < n; j = j + 1 {
      if grouping[i] == grouping[j] {
        r_w_sum = r_w_sum + ranks[p]
        r_w_n = r_w_n + 1
      } else {
        r_b_sum = r_b_sum + ranks[p]
        r_b_n = r_b_n + 1
      }
      p = p + 1
    }
  }
  let r_w = r_w_sum / r_w_n.to_double()
  let r_b = r_b_sum / r_b_n.to_double()
  (r_b - r_w) / (n.to_double() * (n - 1).to_double() / 4.0)
}

///|
/// Analysis of Similarities (ANOSIM).
pub fn skbio_anosim(
  dm : Array[Array[Double]],
  grouping : Array[Int32],
  permutations : Int32,
  seed : Int32,
) -> AnosimResult {
  let n = dm.length()
  let ranks = skbd_rankdata_average(skbd_condensed(dm))
  let obs = skbd_anosim_r(ranks, grouping)
  let mut count_better = 0
  let mut rng = seed
  for _p = 0; _p < permutations; _p = _p + 1 {
    let g = grouping.copy()
    let mut i = n - 1
    while i > 0 {
      rng = skbd_lcg(rng)
      let j = rng % (i + 1)
      let t = g[i]
      g[i] = g[j]
      g[j] = t
      i = i - 1
    }
    if skbd_anosim_r(ranks, g) >= obs {
      count_better = count_better + 1
    }
  }
  let p_value = if permutations == 0 {
    skbd_nan()
  } else {
    (count_better + 1).to_double() / (permutations + 1).to_double()
  }
  AnosimResult::{
    statistic: obs,
    p_value,
    n,
    num_groups: skbd_num_groups(grouping),
  }
}

///|
/// PERMANOVA within-group sum of squares (upper-triangle convention). A fixed
/// factor of 2 cancels in the final F ratio, matching scikit-bio.
fn skbd_permanova_s_w(
  dm : Array[Array[Double]],
  grouping : Array[Int32],
) -> Double {
  let n = dm.length()
  let mut s_w = 0.0
  let seen : Array[Int32] = Array(capacity=0)
  for g in grouping {
    let mut dup = false
    for s in seen {
      if s == g {
        dup = true
        break
      }
    }
    if dup {
      continue
    }
    seen.push(g)
    // count size and accumulate within-group sum of squared distances
    let mut size = 0
    for h in grouping {
      if h == g {
        size = size + 1
      }
    }
    let mut sum = 0.0
    for i = 0; i < n; i = i + 1 {
      for j = i + 1; j < n; j = j + 1 {
        if grouping[i] == g && grouping[j] == g {
          sum = sum + dm[i][j] * dm[i][j]
        }
      }
    }
    if size > 0 {
      s_w = s_w + sum / size.to_double()
    }
  }
  s_w
}

///|
/// PERMANOVA pseudo-F statistic from a distance matrix + grouping.
fn skbd_permanova_f(
  dm : Array[Array[Double]],
  grouping : Array[Int32],
) -> Double {
  let n = dm.length()
  let g = skbd_num_groups(grouping)
  let mut s_t = 0.0
  for i = 0; i < n; i = i + 1 {
    for j = i + 1; j < n; j = j + 1 {
      s_t = s_t + dm[i][j] * dm[i][j]
    }
  }
  s_t = s_t / n.to_double()
  let s_w = skbd_permanova_s_w(dm, grouping)
  let s_a = s_t - s_w
  let f = s_a / (g - 1).to_double() / (s_w / (n - g).to_double())
  f
}

///|
/// PERMANOVA.
pub fn skbio_permanova(
  dm : Array[Array[Double]],
  grouping : Array[Int32],
  permutations : Int32,
  seed : Int32,
) -> PermanovaResult {
  let n = dm.length()
  let obs = skbd_permanova_f(dm, grouping)
  let g = skbd_num_groups(grouping)
  let mut count_better = 0
  let mut rng = seed
  for _p = 0; _p < permutations; _p = _p + 1 {
    let grp = grouping.copy()
    let mut i = n - 1
    while i > 0 {
      rng = skbd_lcg(rng)
      let j = rng % (i + 1)
      let t = grp[i]
      grp[i] = grp[j]
      grp[j] = t
      i = i - 1
    }
    let f_perm = skbd_permanova_f(dm, grp)
    if f_perm >= obs {
      count_better = count_better + 1
    }
  }
  let p_value = if permutations == 0 {
    skbd_nan()
  } else {
    (count_better + 1).to_double() / (permutations + 1).to_double()
  }
  PermanovaResult::{ statistic: obs, p_value, n, num_groups: g, }
}

///|
pub struct PermdispResult {
  statistic : Double
  p_value : Double
  n : Int32
  num_groups : Int32
}

///|
/// Grouped distance-to-centroid arrays used by the one-way ANOVA.
fn skbd_permdisp_distances(
  pc : Array[Array[Double]],
  grouping : Array[Int32],
) -> Array[Array[Double]] {
  let n = pc.length()
  let d = if n > 0 { pc[0].length() } else { 0 }
  let seen : Array[Int32] = Array(capacity=0)
  let result : Array[Array[Double]] = Array(capacity=0)
  for g in grouping {
    let mut dup = false
    for s in seen {
      if s == g {
        dup = true
        break
      }
    }
    if dup {
      continue
    }
    seen.push(g)
    let members : Array[Int32] = Array(capacity=0)
    for i = 0; i < n; i = i + 1 {
      if grouping[i] == g {
        members.push(i)
      }
    }
    let ng = members.length()
    let centroid = Array::make(d, 0.0)
    for j = 0; j < d; j = j + 1 {
      let mut s = 0.0
      for m in members {
        s = s + pc[m][j]
      }
      centroid[j] = s / ng.to_double()
    }
    let dists : Array[Double] = Array(capacity=0)
    for m in members {
      let mut sq = 0.0
      for j = 0; j < d; j = j + 1 {
        let diff = pc[m][j] - centroid[j]
        sq = sq + diff * diff
      }
      dists.push(sq.sqrt())
    }
    result.push(dists)
  }
  result
}

///|
/// One-way ANOVA F-statistic over the grouped distances.
fn skbd_one_way_anova_f(dist_grouped : Array[Array[Double]]) -> Double {
  let a = dist_grouped.length()
  let mut grand_sum = 0.0
  let mut grand_n = 0
  for g in dist_grouped {
    for v in g {
      grand_sum = grand_sum + v
      grand_n = grand_n + 1
    }
  }
  let grand_mean = grand_sum / grand_n.to_double()
  let mut ss_between = 0.0
  let mut ss_within = 0.0
  for g in dist_grouped {
    let ng = g.length()
    let mut s = 0.0
    for v in g {
      s = s + v
    }
    let mean_g = s / ng.to_double()
    ss_between = ss_between +
      ng.to_double() * (mean_g - grand_mean) * (mean_g - grand_mean)
    for v in g {
      ss_within = ss_within + (v - mean_g) * (v - mean_g)
    }
  }
  let df_between = a - 1
  let df_within = grand_n - a
  ss_between / df_between.to_double() / (ss_within / df_within.to_double())
}

///|
fn skbd_permdisp_f(
  pc : Array[Array[Double]],
  grouping : Array[Int32],
) -> Double {
  skbd_one_way_anova_f(skbd_permdisp_distances(pc, grouping))
}

///|
/// PERMDISP (permutational multivariate dispersion, centroid test).
pub fn skbio_permdisp(
  dm : Array[Array[Double]],
  grouping : Array[Int32],
  permutations : Int32,
  seed : Int32,
) -> PermdispResult {
  let n = dm.length()
  // principal coordinates via PCoA (Gower centering + eigen)
  let b = skbio_center_distance_matrix(dm)
  let (raw_evals, raw_evecs) = eigh_symmetric(b, n)
  let (evals, evecs) = linalg_sort_eigen(raw_evals, raw_evecs, n)
  let mut d = 0
  while d < n && evals[d] > 1.0e-12 {
    d = d + 1
  }
  let pc : Array[Array[Double]] = Array(capacity=0)
  for i = 0; i < n; i = i + 1 {
    let row = Array::make(d, 0.0)
    for j = 0; j < d; j = j + 1 {
      row[j] = evecs[i][j] * evals[j].sqrt()
    }
    pc.push(row)
  }
  let obs = skbd_permdisp_f(pc, grouping)
  let mut count_better = 0
  let mut rng = seed
  for _p = 0; _p < permutations; _p = _p + 1 {
    let g = grouping.copy()
    let mut i = n - 1
    while i > 0 {
      rng = skbd_lcg(rng)
      let j = rng % (i + 1)
      let t = g[i]
      g[i] = g[j]
      g[j] = t
      i = i - 1
    }
    if skbd_permdisp_f(pc, g) >= obs {
      count_better = count_better + 1
    }
  }
  let p_value = if permutations == 0 {
    skbd_nan()
  } else {
    (count_better + 1).to_double() / (permutations + 1).to_double()
  }
  PermdispResult::{
    statistic: obs,
    p_value,
    n,
    num_groups: skbd_num_groups(grouping),
  }
}

///|
pub struct BioenvResult {
  best_subsets : Array[Array[Int32]]
  correlations : Array[Double]
}

///|
/// Column standardization (center then divide by sample std, ddof=1).
fn skbd_standardize(a : Array[Array[Double]]) -> Array[Array[Double]] {
  let n = a.length()
  let p = if n > 0 { a[0].length() } else { 0 }
  let means = Array::make(p, 0.0)
  for j = 0; j < p; j = j + 1 {
    let mut s = 0.0
    for i = 0; i < n; i = i + 1 {
      s = s + a[i][j]
    }
    means[j] = s / n.to_double()
  }
  let stds = Array::make(p, 0.0)
  for j = 0; j < p; j = j + 1 {
    let mut s = 0.0
    for i = 0; i < n; i = i + 1 {
      let d = a[i][j] - means[j]
      s = s + d * d
    }
    stds[j] = (s / (n - 1).to_double()).sqrt()
  }
  let out : Array[Array[Double]] = Array(capacity=0)
  for i = 0; i < n; i = i + 1 {
    let row = Array::make(p, 0.0)
    for j = 0; j < p; j = j + 1 {
      row[j] = (a[i][j] - means[j]) / stds[j]
    }
    out.push(row)
  }
  out
}

///|
/// Condensed Euclidean distance over a selected subset of columns.
fn skbd_euclidean_condensed(
  a : Array[Array[Double]],
  cols : Array[Int32],
) -> Array[Double] {
  let n = a.length()
  let out : Array[Double] = Array(capacity=0)
  for i = 0; i < n; i = i + 1 {
    for j = i + 1; j < n; j = j + 1 {
      let mut s = 0.0
      for c in cols {
        let d = a[i][c] - a[j][c]
        s = s + d * d
      }
      out.push(s.sqrt())
    }
  }
  out
}

///|
/// Spearman rank correlation (Pearson on average-ranked vectors).
fn skbd_spearman(x : Array[Double], y : Array[Double]) -> Double {
  skb_pearson(skbd_rankdata_average(x), skbd_rankdata_average(y))
}

///|
/// All k-element subsets of {0, .., n-1} (iterative combinations).
fn skbd_combs(n : Int32, k : Int32) -> Array[Array[Int32]] {
  let result : Array[Array[Int32]] = Array(capacity=0)
  let idx = Array::make(k, 0)
  for i = 0; i < k; i = i + 1 {
    idx[i] = i
  }
  while true {
    result.push(idx.copy())
    let mut i = k - 1
    while i >= 0 && idx[i] == n - k + i {
      i = i - 1
    }
    if i < 0 {
      break
    }
    idx[i] = idx[i] + 1
    let mut j = i + 1
    while j < k {
      idx[j] = idx[j - 1] + 1
      j = j + 1
    }
  }
  result
}

///|
/// BioEnv: for each subset size, find the environmental-variable subset whose
/// Euclidean distances best rank-correlate (Spearman) with the distance matrix.
pub fn skbio_bioenv(
  dm : Array[Array[Double]],
  data : Array[Array[Double]],
) -> BioenvResult {
  let p = if data.length() > 0 { data[0].length() } else { 0 }
  let data_std = skbd_standardize(data)
  let dm_flat = skbd_condensed(dm)
  let best_subsets : Array[Array[Int32]] = Array(capacity=0)
  let correlations : Array[Double] = Array(capacity=0)
  for k = 1; k <= p; k = k + 1 {
    let mut best_rho = -2.0
    let mut best_combo : Array[Int32] = []
    for combo in skbd_combs(p, k) {
      let eucl = skbd_euclidean_condensed(data_std, combo)
      let rho = skbd_spearman(dm_flat, eucl)
      if rho > best_rho {
        best_rho = rho
        best_combo = combo.copy()
      }
    }
    best_subsets.push(best_combo)
    correlations.push(best_rho)
  }
  BioenvResult::{ best_subsets, correlations, }
}

///|
/// Spatial median (L1 median) of a set of points via Weiszfeld iteration,
/// minimizing sum of Euclidean distances. Initialized at the centroid.
fn skbd_spatial_median(points : Array[Array[Double]]) -> Array[Double] {
  let n = points.length()
  let d = if n > 0 { points[0].length() } else { 0 }
  let m = Array::make(d, 0.0)
  for j = 0; j < d; j = j + 1 {
    let mut s = 0.0
    for p in points {
      s = s + p[j]
    }
    m[j] = s / n.to_double()
  }
  for _k = 0; _k < 60; _k = _k + 1 {
    let num = Array::make(d, 0.0)
    let mut denom = 0.0
    for p in points {
      let mut dist = 0.0
      for j = 0; j < d; j = j + 1 {
        let diff = p[j] - m[j]
        dist = dist + diff * diff
      }
      dist = dist.sqrt()
      let w = if dist < 1.0e-12 { 1.0e12 } else { 1.0 / dist }
      for j = 0; j < d; j = j + 1 {
        num[j] = num[j] + p[j] * w
      }
      denom = denom + w
    }
    if denom == 0.0 {
      break
    }
    let mut diff2 = 0.0
    for j = 0; j < d; j = j + 1 {
      let nm = num[j] / denom
      let diff = nm - m[j]
      diff2 = diff2 + diff * diff
      m[j] = nm
    }
    if diff2.sqrt() < 1.0e-9 {
      break
    }
  }
  m
}

///|
/// Grouped distance-to-spatial-median for PERMDISP's median variant.
fn skbd_permdisp_distances_median(
  pc : Array[Array[Double]],
  grouping : Array[Int32],
) -> Array[Array[Double]] {
  let n = pc.length()
  let d = if n > 0 { pc[0].length() } else { 0 }
  let seen : Array[Int32] = Array(capacity=0)
  let result : Array[Array[Double]] = Array(capacity=0)
  for g in grouping {
    let mut dup = false
    for s in seen {
      if s == g {
        dup = true
        break
      }
    }
    if dup {
      continue
    }
    seen.push(g)
    let members : Array[Int32] = Array(capacity=0)
    let points : Array[Array[Double]] = Array(capacity=0)
    for i = 0; i < n; i = i + 1 {
      if grouping[i] == g {
        members.push(i)
        points.push(pc[i])
      }
    }
    let median = skbd_spatial_median(points)
    let dists : Array[Double] = Array(capacity=0)
    for m in members {
      let mut sq = 0.0
      for j = 0; j < d; j = j + 1 {
        let diff = pc[m][j] - median[j]
        sq = sq + diff * diff
      }
      dists.push(sq.sqrt())
    }
    result.push(dists)
  }
  result
}

///|
/// PERMDISP with the spatial-median center (median variant of the dispersion
/// test). Otherwise identical to `skbio_permdisp` (permutation p-value,
/// two-sided).
pub fn skbio_permdisp_median(
  dm : Array[Array[Double]],
  grouping : Array[Int32],
  permutations : Int32,
  seed : Int32,
) -> PermdispResult {
  let n = dm.length()
  let b = skbio_center_distance_matrix(dm)
  let (raw_evals, raw_evecs) = eigh_symmetric(b, n)
  let (evals, evecs) = linalg_sort_eigen(raw_evals, raw_evecs, n)
  let mut d = 0
  while d < n && evals[d] > 1.0e-12 {
    d = d + 1
  }
  let pc : Array[Array[Double]] = Array(capacity=0)
  for i = 0; i < n; i = i + 1 {
    let row = Array::make(d, 0.0)
    for j = 0; j < d; j = j + 1 {
      row[j] = evecs[i][j] * evals[j].sqrt()
    }
    pc.push(row)
  }
  let obs = skbd_one_way_anova_f(skbd_permdisp_distances_median(pc, grouping))
  let mut count_better = 0
  let mut rng = seed
  for _p = 0; _p < permutations; _p = _p + 1 {
    let g = grouping.copy()
    let mut i = n - 1
    while i > 0 {
      rng = skbd_lcg(rng)
      let j = rng % (i + 1)
      let t = g[i]
      g[i] = g[j]
      g[j] = t
      i = i - 1
    }
    if skbd_one_way_anova_f(skbd_permdisp_distances_median(pc, g)) >= obs {
      count_better = count_better + 1
    }
  }
  let p_value = if permutations == 0 {
    skbd_nan()
  } else {
    (count_better + 1).to_double() / (permutations + 1).to_double()
  }
  PermdispResult::{
    statistic: obs,
    p_value,
    n,
    num_groups: skbd_num_groups(grouping),
  }
}

// ============================================================================
// MRPP（Multi-Response Permutation Procedure）
// ============================================================================

///|
pub struct MrppResult {
  group_delta_means : Array[Double]
  t_observed : Double
  chance_corrected_agreement : Double
  p_value : Double
  n_permutations : Int32
}

///|
/// 计算每个组的平均组内 pairwise distance。
fn skbd_mrpp_group_deltas(
  dm : Array[Array[Double]],
  grouping : Array[Int32],
) -> (Array[Double], Array[Int32]) {
  let n = dm.length()
  let levels : Array[Int32] = Array(capacity=0)
  for g in grouping {
    let mut dup = false
    for lv in levels {
      if lv == g {
        dup = true
        break
      }
    }
    if !dup {
      levels.push(g)
    }
  }
  let deltas : Array[Double] = Array(capacity=levels.length())
  let sizes : Array[Int32] = Array(capacity=levels.length())
  for lv in levels {
    let members : Array[Int32] = Array(capacity=0)
    for i = 0; i < n; i = i + 1 {
      if grouping[i] == lv {
        members.push(i)
      }
    }
    let ng = members.length()
    sizes.push(ng)
    if ng < 2 {
      deltas.push(0.0)
    } else {
      let mut sum_d = 0.0
      for a = 0; a < ng; a = a + 1 {
        for b = a + 1; b < ng; b = b + 1 {
          sum_d = sum_d + dm[members[a]][members[b]]
        }
      }
      let pairs = ng.to_double() * (ng.to_double() - 1.0) / 2.0
      deltas.push(if pairs > 0.0 { sum_d / pairs } else { 0.0 })
    }
  }
  (deltas, sizes)
}

///|
/// MRPP（Multi-Response Permutation Procedure）。
///
/// 检验组内距离是否显著小于随机期望。t_obs = Σ (nᵢ − 1) δᵢ，其中 δᵢ
/// 是组 i 的平均组内 pairwise distance。t 越小 → 组效应越强。因此
/// p-value = P(t_perm ≤ t_obs)（单尾）。
pub fn skbio_mrpp(
  dm : Array[Array[Double]],
  grouping : Array[Int32],
  permutations : Int32,
  seed : Int32,
) -> MrppResult {
  let n = dm.length()
  if n < 3 {
    return MrppResult::{
      group_delta_means: [],
      t_observed: 0.0 / 0.0,
      chance_corrected_agreement: 0.0 / 0.0,
      p_value: 0.0 / 0.0,
      n_permutations: 0,
    }
  }
  let (deltas, sizes) = skbd_mrpp_group_deltas(dm, grouping)
  let g = deltas.length()
  let mut t_obs = 0.0
  for i = 0; i < g; i = i + 1 {
    t_obs = t_obs + (sizes[i] - 1).to_double() * deltas[i]
  }
  let mut d_all = 0.0
  for i = 0; i < n; i = i + 1 {
    for j = i + 1; j < n; j = j + 1 {
      d_all = d_all + dm[i][j]
    }
  }
  let total_pairs = n.to_double() * (n.to_double() - 1.0) / 2.0
  let delta_overall = if total_pairs > 0.0 { d_all / total_pairs } else { 0.0 }
  let e_t0 = if n > g {
    (n.to_double() - g.to_double()) * delta_overall
  } else {
    0.0
  }
  let agreement = if e_t0 > 0.0 { 1.0 - t_obs / e_t0 } else { 0.0 }

  let mut count_le = 0
  let mut rng = seed
  for _p = 0; _p < permutations; _p = _p + 1 {
    let grp = grouping.copy()
    let mut i = n - 1
    while i > 0 {
      rng = skbd_lcg(rng)
      let j = rng % (i + 1)
      let t = grp[i]
      grp[i] = grp[j]
      grp[j] = t
      i = i - 1
    }
    let (d_perm, s_perm) = skbd_mrpp_group_deltas(dm, grp)
    let mut t_perm = 0.0
    for k = 0; k < d_perm.length(); k = k + 1 {
      t_perm = t_perm + (s_perm[k] - 1).to_double() * d_perm[k]
    }
    if t_perm <= t_obs {
      count_le = count_le + 1
    }
  }
  let p_value = if permutations == 0 {
    skbd_nan()
  } else {
    (count_le + 1).to_double() / (permutations + 1).to_double()
  }
  MrppResult::{
    group_delta_means: deltas,
    t_observed: t_obs,
    chance_corrected_agreement: agreement,
    p_value,
    n_permutations: permutations,
  }
}

// ============================================================================
// 第 25 项：DistanceMatrix phylip 风格 I/O（scikit-bio
// stats.distance.DistanceMatrix.read/write 对照）。诚实声明：环境离线无
// scikit-bio 源码，格式按 skbio 文档惯例实现教学级（首行样本数 + 每行
// `name<TAB>v1 ... vn` 全对称行；引号包裹名称含空格的场景不解析）。
// ============================================================================

///|
/// Fixed-decimal formatting: `v` rounded to `p` fraction digits, e.g.
/// (1.0, 6) → "1.000000", (-0.5, 6) → "-0.500000".
fn skbio_fmt_fixed(v : Double, p : Int32) -> String {
  let mut scale_i = 1
  for _k = 0; _k < p; _k = _k + 1 {
    scale_i = scale_i * 10
  }
  let scaled = v * scale_i.to_double()
  let rounded = if scaled < 0.0 { scaled - 0.5 } else { scaled + 0.5 }
  let r = rounded.to_int()
  let neg = r < 0
  let mag = if neg { -r } else { r }
  let int_part = mag / scale_i
  let frac = mag % scale_i
  let sb = StringBuilder()
  if neg {
    sb.write_char('-')
  }
  sb.write_string(int_part.to_string())
  if p > 0 {
    sb.write_char('.')
    // fraction digits, zero-padded to width p
    let digits : Array[Int32] = []
    let mut f = frac
    for _i = 0; _i < p; _i = _i + 1 {
      digits.push(f % 10)
      f = f / 10
    }
    for i = 0; i < p; i = i + 1 {
      sb.write_string(digits[p - 1 - i].to_string())
    }
  }
  sb.to_string()
}

///|
/// Serialize a distance matrix to the skbio phylip-style text format
/// (`DistanceMatrix.write`): first line = sample count, then one row per
/// sample `name<TAB>d(name, s1)<TAB>...<TAB>d(name, sn)` (full symmetric
/// row, fixed decimals). `names.length()` must equal `dm.length()` —
/// mismatch or empty matrix → empty string (teaching-grade sentinel).
pub fn skbio_dm_to_text(
  dm : Array[Array[Double]],
  names : Array[String],
  precision~ : Int32 = 6,
) -> String {
  let n = dm.length()
  if n == 0 || names.length() != n {
    return ""
  }
  let sb = StringBuilder()
  sb.write_string(n.to_string())
  sb.write_char('\n')
  for i = 0; i < n; i = i + 1 {
    sb.write_string(names[i])
    for j = 0; j < n; j = j + 1 {
      sb.write_char('\t')
      sb.write_string(skbio_fmt_fixed(dm[i][j], precision))
    }
    sb.write_char('\n')
  }
  sb.to_string()
}

///|
/// Split a line on tabs/spaces into trimmed, non-empty String tokens
/// (String.split yields lazy StringView iterators — normalized eagerly).
fn skbio_split_tokens(line : String) -> Array[String] {
  let out : Array[String] = []
  for seg in line.split("\t") {
    for part in seg.split(" ") {
      let t = part.trim().to_owned()
      if t != "" {
        out.push(t)
      }
    }
  }
  out
}

///|
/// Parse a distance matrix from the skbio phylip-style text format
/// (`DistanceMatrix.read`): first line = sample count, each subsequent
/// line = `name` followed by `n` whitespace/tab-separated values. Returns
/// `(names, matrix)`. Any structural mismatch (missing rows/values,
/// unparsable number) → empty pair `(empty, empty)` teaching-grade
/// sentinel. Diagonal-zero / symmetry are not enforced (teaching-grade
/// lenient read).
pub fn skbio_dm_from_text(
  text : String,
) -> (Array[String], Array[Array[Double]]) {
  let empty_names : Array[String] = []
  let empty_dm : Array[Array[Double]] = []
  let lines : Array[String] = []
  for raw in text.split("\n") {
    let trimmed = raw.trim()
    if trimmed != "" {
      lines.push(trimmed.to_owned())
    }
  }
  if lines.length() == 0 {
    return (empty_names, empty_dm)
  }
  let n = match parse_double(lines[0]) {
    Some(v) => v.to_int()
    None => return (empty_names, empty_dm)
  }
  if n <= 0 || lines.length() != n + 1 {
    return (empty_names, empty_dm)
  }
  let names : Array[String] = []
  let dm : Array[Array[Double]] = []
  for i = 1; i <= n; i = i + 1 {
    let toks = skbio_split_tokens(lines[i])
    if toks.length() != n + 1 {
      return (empty_names, empty_dm)
    }
    let row = Array::make(n, 0.0)
    for j = 0; j < n; j = j + 1 {
      match parse_double(toks[j + 1]) {
        Some(v) => row[j] = v
        None => return (empty_names, empty_dm)
      }
    }
    names.push(toks[0])
    dm.push(row)
  }
  (names, dm)
}

// ============================================================================
// 第 42 项：DistanceMatrix 类形态（scikit-bio DistanceMatrix 对照——
// ids + 对称矩阵三视图：index/name 取值 + condensed 上三角压缩）
// ============================================================================

///|
/// scikit-bio `DistanceMatrix` 对照（第 42 项）：`ids` + symmetric matrix。
/// Teaching-grade：无 hash 加速（O(1) 索引即数组直取，name 查找线性）、
/// 不可变惯例（构造后只读）。
pub(all) struct SkbioDistanceMatrix {
  ids : Array[String]
  matrix : Array[Array[Double]]
}

///|
/// Construct with uniqueness validation：`ids` 重复 → None、`matrix` 非
/// 方阵或行列数 ≠ ids.length → None（教学级哨兵）。对称性不强制（与
/// scikit-bio 一致——上三角被视为权威）。
pub fn skbio_distance_matrix_new(
  ids : Array[String],
  matrix : Array[Array[Double]],
) -> SkbioDistanceMatrix? {
  let n = ids.length()
  if n == 0 || matrix.length() != n {
    return None
  }
  let seen : Map[String, Bool] = Map([])
  for s in ids {
    match seen.get(s) {
      Some(_) => {
        return None
      }
      None => seen.set(s, true)
    }
  }
  for i = 0; i < n; i = i + 1 {
    if matrix[i].length() != n {
      return None
    }
  }
  Some({ ids, matrix })
}

///|
/// Number of ids.
pub fn SkbioDistanceMatrix::n(self : SkbioDistanceMatrix) -> Int32 {
  self.ids.length()
}

///|
/// Ids（副本只读用途）。
pub fn SkbioDistanceMatrix::id_list(self : SkbioDistanceMatrix) -> Array[String] {
  Array::from_iter(self.ids.iter())
}

///|
/// Name → index（未注册 → None）。
pub fn SkbioDistanceMatrix::index_of(
  self : SkbioDistanceMatrix,
  name : String,
) -> Int32? {
  for i = 0; i < self.ids.length(); i = i + 1 {
    if self.ids[i] == name {
      return Some(i)
    }
  }
  None
}

///|
/// Distance by indices（越界 → None）。
pub fn SkbioDistanceMatrix::get(
  self : SkbioDistanceMatrix,
  i : Int32,
  j : Int32,
) -> Double? {
  let n = self.ids.length()
  if i < 0 || j < 0 || i >= n || j >= n {
    return None
  }
  Some(self.matrix[i][j])
}

///|
/// Distance by names（任一名字未注册 → None）。
pub fn SkbioDistanceMatrix::get_by_names(
  self : SkbioDistanceMatrix,
  a : String,
  b : String,
) -> Double? {
  let ia = match self.index_of(a) {
    Some(i) => i
    None => return None
  }
  let ib = match self.index_of(b) {
    Some(j) => j
    None => return None
  }
  Some(self.matrix[ia][ib])
}

///|
/// Condensed upper-triangle form（行序：(0,1), (0,2), …, (0,n−1),
/// (1,2), …）——长度 n·(n−1)/2。n < 2 → 空数组。
pub fn SkbioDistanceMatrix::condensed(
  self : SkbioDistanceMatrix,
) -> Array[Double] {
  let n = self.ids.length()
  let out : Array[Double] = Array(capacity=0)
  for i = 0; i < n; i = i + 1 {
    for j = i + 1; j < n; j = j + 1 {
      out.push(self.matrix[i][j])
    }
  }
  out
}
