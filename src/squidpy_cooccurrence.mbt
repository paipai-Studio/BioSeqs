///|
/// Squidpy co-occurrence probability (`sq.gr.co_occurrence` alignment).
///
/// Official semantics (squidpy 1.8 `gr/_ppatterns.py`, source-aligned):
///
/// - distance support: when `interval` is an int `n`, thresholds are
///   `linspace(tmin, tmax, n)` with
///   `tmin = dist(argmin-sum point, 2nd argmin-sum point)` and
///   `tmax = dist(argmin-sum point, argmax-sum point) / 2`
///   (official `_find_min_max`); counting uses `interval[1:]`.
/// - counts[a][b][r] = number of point pairs (p in label a, q in label b)
///   with Euclidean distance <= threshold r (ordered, self-pairs excluded
///   when a == b; official cKDTree `count_neighbors` semantics).
/// - probabilities:
///   `row_sums[c][r] = sum_i counts[i][c][r]`,
///   `probs[c][r] = row_sums[c][r] / sum_c row_sums[c][r]`,
///   `occ[c][i][r] = counts[i][c][r] / (row_sums[c][r] * probs[c][r])`,
///   with NaN/Inf mapped to 0 (official `_occur_prob`; note the official
///   docstring says P(i|c,r)/P(i,r) but the implementation divides by
///   `probs[c][r]` — the implementation is authoritative, as in the
///   Biotite round-11 precedent).
///
/// Teaching port: O(k^2 n^2) pair counting instead of KD-trees; exact for
/// the threshold semantics above.

///|
fn sq_find_min_max(coords : Array[(Double, Double)]) -> (Double, Double) {
  let n = coords.length()
  // coord_sum per point
  let sums = Array::make(n, 0.0)
  for i in 0..<n {
    let (x, y) = coords[i]
    sums[i] = x + y
  }
  // two smallest sums and the largest sum
  let mut min_idx = -1
  let mut min_idx2 = -1
  let mut max_idx = 0
  for i in 0..<n {
    if sums[i] > sums[max_idx] {
      max_idx = i
    }
    if min_idx == -1 || sums[i] < sums[min_idx] {
      min_idx2 = min_idx
      min_idx = i
    } else if min_idx2 == -1 || sums[i] < sums[min_idx2] {
      min_idx2 = i
    }
  }
  let dist = fn(a : Int32, b : Int32) -> Double {
    let (ax, ay) = coords[a]
    let (bx, by) = coords[b]
    @math.pow(sq_dist2(ax, ay, bx, by), 0.5)
  }
  (dist(min_idx, min_idx2), dist(min_idx, max_idx) / 2.0)
}

///|
fn sq_linspace(lo : Double, hi : Double, n : Int32) -> Array[Double] {
  let out = []
  if n <= 1 {
    if n == 1 {
      out.push(lo)
    }
    return out
  }
  let step = (hi - lo) / (n - 1).to_double()
  for i in 0..<n {
    out.push(lo + step * i.to_double())
  }
  out
}

///|
/// Distance-threshold specification for co-occurrence (official `interval`
/// parameter: an int count of uniform thresholds, or explicit thresholds).
pub(all) enum SqCoInterval {
  /// `interval=n`: uniformly spaced `linspace(tmin, tmax, n)` thresholds
  /// (official int semantics).
  SqCoInt(Int32)
  /// Explicit threshold list (sorted ascending; official array semantics).
  SqCoVals(Array[Double])
}

///|
/// Squidpy `sq.gr.co_occurrence` (teaching port): returns
/// `(occ, interval)` where `occ[c][i][r]` is the conditional co-occurrence
/// probability of label i given label c at distance threshold
/// `interval[r]`. `interval` is either an explicit threshold array or an
/// integer count (uniformly spaced thresholds from `_find_min_max`, where
/// the returned array keeps all n thresholds and counting drops the first,
/// matching the official slicing). Returns `None` for empty coordinates,
/// an interval shorter than 2, or label vectors of mismatched length.
pub fn sq_gr_co_occurrence(
  coords : Array[(Double, Double)],
  cluster_labels : Array[String],
  interval~ : SqCoInterval = SqCoInt(50),
) -> (Array[Array[Array[Double]]], Array[Double], Array[String])? {
  let n = coords.length()
  if n == 0 || n != cluster_labels.length() {
    return None
  }
  let (codes, classes) = sq_label_codes(cluster_labels)
  let k = classes.length()
  if k < 1 {
    return None
  }
  let thresholds : Array[Double] = match interval {
    SqCoInt(cnt) => {
      if cnt < 2 {
        return None
      }
      let (tmin, tmax) = sq_find_min_max(coords)
      sq_linspace(tmin, tmax, cnt)
    }
    SqCoVals(vals) => {
      if vals.length() < 2 {
        return None
      }
      let sorted = vals.copy()
      sorted.sort()
      sorted
    }
  }
  // counting thresholds: drop the first (official `interval[1:]`)
  let used : Array[Double] = []
  for t in 1..<thresholds.length() {
    used.push(thresholds[t])
  }
  let n_thr = used.length()
  // points per cluster (official `- trees[a].n` subtracts the cluster's
  // own point count for the self-pair exclusion)
  let cluster_count = Array::make(k, 0)
  for p in 0..<n {
    cluster_count[codes[p]] += 1
  }
  // counts[a][b][r]
  let counts : Array[Array[Array[Double]]] = []
  for _a in 0..<k {
    let ab = []
    for _b in 0..<k {
      ab.push(Array::make(n_thr, 0.0))
    }
    counts.push(ab)
  }
  for a in 0..<k {
    for b in 0..<k {
      for r in 0..<n_thr {
        let thr = used[r]
        let mut c = 0.0
        for p in 0..<n {
          if codes[p] != a {
            continue
          }
          let (px, py) = coords[p]
          for q in 0..<n {
            if codes[q] != b {
              continue
            }
            let (qx, qy) = coords[q]
            if @math.pow(sq_dist2(px, py, qx, qy), 0.5) <= thr {
              c += 1.0
            }
          }
        }
        if a == b {
          // exclude the zero-distance self pairs (official `- trees[a].n`)
          c -= cluster_count[a].to_double()
        }
        counts[a][b][r] = c
      }
    }
  }
  // row_sums[c][r] = sum_i counts[i][c][r]
  let row_sums = sq_mat(k, n_thr, 0.0)
  for c in 0..<k {
    for r in 0..<n_thr {
      let mut s = 0.0
      for i in 0..<k {
        s += counts[i][c][r]
      }
      row_sums[c][r] = s
    }
  }
  // probs[c][r] = row_sums[c][r] / sum_c row_sums[c][r]
  let probs = sq_mat(k, n_thr, 0.0)
  for r in 0..<n_thr {
    let mut total = 0.0
    for c in 0..<k {
      total += row_sums[c][r]
    }
    if total > 0.0 {
      for c in 0..<k {
        probs[c][r] = row_sums[c][r] / total
      }
    }
  }
  // occ[c][i][r] = counts[i][c][r] / (row_sums[c][r] * probs[c][r]), NaN/Inf -> 0
  let occ : Array[Array[Array[Double]]] = []
  for _c in 0..<k {
    let ci = []
    for _i in 0..<k {
      ci.push(Array::make(n_thr, 0.0))
    }
    occ.push(ci)
  }
  for c in 0..<k {
    for i in 0..<k {
      for r in 0..<n_thr {
        let denom = row_sums[c][r] * probs[c][r]
        let v = if denom > 0.0 { counts[i][c][r] / denom } else { 0.0 }
        let vv = if v.is_nan() || v.is_inf() { 0.0 } else { v }
        occ[c][i][r] = vv
      }
    }
  }
  Some((occ, thresholds, classes))
}
