/// Overlap mode classification.
///
/// Bioframe equivalent: different overlap semantics used in `overlap()`
/// with `how` parameter.
///
/// Four overlap modes:
/// - any: at least 1bp shared (default, most common)
/// - contained: A is fully contained within B (B.start <= A.start && A.end <= B.end)
/// - within: B is fully contained within A (A.start <= B.start && B.end <= A.end)
/// - strict: overlap but neither contains the other

///|
/// Check if two intervals share at least 1bp (any overlap)
pub fn bf_overlap_any(a : BedInterval, b : BedInterval) -> Bool {
  a.chrom == b.chrom && a.start < b.end && b.start < a.end
}

///|
/// Check if interval a is fully contained within interval b
pub fn bf_overlap_contained(a : BedInterval, b : BedInterval) -> Bool {
  a.chrom == b.chrom && b.start <= a.start && a.end <= b.end
}

///|
/// Check if interval b is fully contained within interval a
pub fn bf_overlap_within(a : BedInterval, b : BedInterval) -> Bool {
  a.chrom == b.chrom && a.start <= b.start && b.end <= a.end
}

///|
/// Check if intervals overlap but neither contains the other
pub fn bf_overlap_strict(a : BedInterval, b : BedInterval) -> Bool {
  bf_overlap_any(a, b) &&
  !bf_overlap_contained(a, b) &&
  !bf_overlap_within(a, b)
}

///|
fn bf_overlap_mode_match(
  a : BedInterval,
  b : BedInterval,
  mode : String,
) -> Bool {
  match mode {
    "any" => bf_overlap_any(a, b)
    "contained" => bf_overlap_contained(a, b)
    "within" => bf_overlap_within(a, b)
    "strict" => bf_overlap_strict(a, b)
    _ => bf_overlap_any(a, b)
  }
}

///|
/// Find all pairs (a, b) where a and b overlap with the given mode.
/// Returns array of (index_a, index_b) pairs in (a index, b index) order.
pub fn bf_overlap_pairs(
  a : Array[BedInterval],
  b : Array[BedInterval],
  mode~ : String = "any",
) -> Array[(Int32, Int32)] {
  let result : Array[(Int32, Int32)] = Array(capacity=0)
  if a.length() == 0 || b.length() == 0 {
    return result
  }
  let index = bf_interval_index(b)
  for i = 0; i < a.length(); i = i + 1 {
    if !bf_interval_is_valid(a[i]) {
      continue
    }
    let candidates = index.query_closed(a[i].chrom, a[i].start, a[i].end)
    for j in candidates {
      if bf_overlap_mode_match(a[i], b[j], mode) {
        result.push((i, j))
      }
    }
  }
  result
}

///|
/// Filter intervals in `a` that overlap with at least one in `b` using the given mode.
pub fn bf_overlap_filter(
  a : Array[BedInterval],
  b : Array[BedInterval],
  mode~ : String = "any",
) -> Array[BedInterval] {
  let result : Array[BedInterval] = Array(capacity=0)
  if a.length() == 0 || b.length() == 0 {
    return result
  }
  let index = bf_interval_index(b)
  for ai in a {
    if !bf_interval_is_valid(ai) {
      continue
    }
    let candidates = index.query_closed(ai.chrom, ai.start, ai.end)
    let mut found = false
    let mut k = 0
    while k < candidates.length() && !found {
      if bf_overlap_mode_match(ai, b[candidates[k]], mode) {
        found = true
      }
      k = k + 1
    }
    if found {
      result.push(ai)
    }
  }
  result
}

///|
/// Count overlaps for each interval in `a` with the given mode.
pub fn bf_count_overlaps(
  a : Array[BedInterval],
  b : Array[BedInterval],
  mode~ : String = "any",
) -> Array[Int32] {
  let result : Array[Int32] = Array(capacity=a.length())
  let index = bf_interval_index(b)
  for ai in a {
    if !bf_interval_is_valid(ai) {
      result.push(0)
      continue
    }
    let mut count : Int32 = 0
    let candidates = index.query_closed(ai.chrom, ai.start, ai.end)
    for j in candidates {
      if bf_overlap_mode_match(ai, b[j], mode) {
        count = count + 1
      }
    }
    result.push(count)
  }
  result
}

///|
/// Overlapping B indices for each A interval (`return_index` style).
pub fn bf_overlap_indices(
  a : Array[BedInterval],
  b : Array[BedInterval],
  mode~ : String = "any",
) -> Array[Array[Int32]] {
  let result : Array[Array[Int32]] = Array(capacity=a.length())
  let index = bf_interval_index(b)
  for ai in a {
    let hits : Array[Int32] = Array(capacity=0)
    if bf_interval_is_valid(ai) {
      let candidates = index.query_closed(ai.chrom, ai.start, ai.end)
      for j in candidates {
        if bf_overlap_mode_match(ai, b[j], mode) {
          hits.push(j)
        }
      }
    }
    result.push(hits)
  }
  result
}

///|
/// Weighted overlap counts: sum of B weights per A interval.
/// Falls back to plain counts when `weights` does not match `b.length()`.
pub fn bf_count_overlaps_weighted(
  a : Array[BedInterval],
  b : Array[BedInterval],
  weights~ : Array[Double] = [],
  mode~ : String = "any",
) -> Array[Double] {
  let indices = bf_overlap_indices(a, b, mode~)
  let out : Array[Double] = Array(capacity=indices.length())
  let use_weights = weights.length() == b.length()
  for i = 0; i < indices.length(); i = i + 1 {
    let mut sum = 0.0
    for j in indices[i] {
      sum = sum + (if use_weights { weights[j] } else { 1.0 })
    }
    out.push(sum)
  }
  out
}
