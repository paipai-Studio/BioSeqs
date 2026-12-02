/// Find k nearest intervals.
///
/// Bioframe equivalent: `closest()` with k parameter
/// (generalization of bedtools closest -k)

///|
/// Result of k-closest query
pub struct BfClosestKResult {
  query : BedInterval
  /// Up to k nearest intervals, sorted by distance (ascending)
  hits : Array[(BedInterval, Int32)]
}

///|
pub fn BfClosestKResult::query(self : BfClosestKResult) -> BedInterval {
  self.query
}

///|
pub fn BfClosestKResult::hits(
  self : BfClosestKResult,
) -> Array[(BedInterval, Int32)] {
  self.hits
}

///|
/// Compute genomic distance between two intervals on the same chromosome.
/// Returns 0 if overlapping, otherwise the gap size.
fn bf_interval_distance(a : BedInterval, b : BedInterval) -> Int32 {
  if a.chrom != b.chrom {
    return 2147483647 // max Int32 as "infinity"
  }
  if a.start < b.end && b.start < a.end {
    return 0
  }
  if a.end <= b.start {
    return b.start - a.end
  }
  a.start - b.end
}

///|
fn bf_closest_indexed(
  index : BfIntervalIndex,
  subject : Array[BedInterval],
  qi : BedInterval,
  k : Int32,
) -> Array[(BedInterval, Int32)] {
  let result : Array[(BedInterval, Int32)] = Array(capacity=0)
  if k <= 0 {
    return result
  }
  if !bf_interval_is_valid(qi) {
    return result
  }
  match index.lookup.get(qi.chrom) {
    None => return result
    Some(pos) => {
      let bucket_size = index.buckets[pos].starts.length()
      if bucket_size == 0 {
        return result
      }
      let max_w : Int32 = 1073741824
      let mut w : Int32 = if k > 1 { k } else { 1 }
      if w > max_w {
        w = max_w
      }
      let min_i32 : Int32 = -2147483647 - 1
      let max_i32 : Int32 = 2147483647
      let candidates : Array[(Int32, Int32)] = Array(capacity=0)
      let mut done = false
      while !done {
        let lo64 = qi.start.to_int64() - w.to_int64()
        let hi64 = qi.end.to_int64() + w.to_int64()
        let lo = if lo64 < min_i32.to_int64() {
          min_i32
        } else if lo64 > max_i32.to_int64() {
          max_i32
        } else {
          lo64.to_int()
        }
        let hi = if hi64 < min_i32.to_int64() {
          min_i32
        } else if hi64 > max_i32.to_int64() {
          max_i32
        } else {
          hi64.to_int()
        }
        let hits = index.query_closed(qi.chrom, lo, hi)
        candidates.clear()
        for j in hits {
          let d = bf_interval_distance(qi, subject[j])
          if d < 2147483647 {
            candidates.push((d, j))
          }
        }
        candidates.sort_by(fn(a, b) {
          if a.0 < b.0 {
            -1
          } else if a.0 > b.0 {
            1
          } else if a.1 < b.1 {
            -1
          } else if a.1 > b.1 {
            1
          } else {
            0
          }
        })
        if candidates.length() >= bucket_size || w >= max_w {
          done = true
        } else if candidates.length() >= k && w >= candidates[k - 1].0 {
          done = true
        }
        if !done {
          if w > max_w / 2 {
            w = max_w
          } else {
            w = w * 2
          }
        }
      }
      let n = if candidates.length() < k { candidates.length() } else { k }
      for t = 0; t < n; t = t + 1 {
        result.push((subject[candidates[t].1], candidates[t].0))
      }
    }
  }
  result
}

///|
/// For each interval in `query`, find the k nearest intervals in `subject`.
///
/// k: number of nearest neighbors to return (default 1)
/// Returns one result per query interval, each containing up to k (interval, distance) pairs.
pub fn bf_closest_k(
  query : Array[BedInterval],
  subject : Array[BedInterval],
  k~ : Int32 = 1,
) -> Array[BfClosestKResult] {
  let results : Array[BfClosestKResult] = Array(capacity=query.length())
  let index = bf_interval_index(subject)
  for qi in query {
    let sorted = bf_closest_indexed(index, subject, qi, k)
    results.push({ query: qi, hits: sorted, })
  }
  results
}

///|
/// For each query interval, return only the distances to k nearest (no interval objects).
pub fn bf_closest_k_distances(
  query : Array[BedInterval],
  subject : Array[BedInterval],
  k~ : Int32 = 1,
) -> Array[Array[Int32]] {
  let closest = bf_closest_k(query, subject, k~)
  let result : Array[Array[Int32]] = Array(capacity=0)
  for r in closest {
    let dists : Array[Int32] = Array(capacity=0)
    for h in r.hits {
      dists.push(h.1)
    }
    result.push(dists)
  }
  result
}
