/// bioframe_bisect.mbt — Interval bisect with optional boundary tolerance.

///|
/// Bisect intervals at specified breakpoint positions.
pub fn bf_bisect(
  intervals : Array[BedInterval],
  breakpoints : Array[(String, Int32)],
) -> Array[BedInterval] {
  bf_bisect_impl(intervals, breakpoints, 0)
}

///|
/// Bisect with tolerance: breakpoints within `tolerance` bp of either endpoint
/// are ignored, avoiding very short fragments.
pub fn bf_bisect_tolerance(
  intervals : Array[BedInterval],
  breakpoints : Array[(String, Int32)],
  tolerance : Int32,
) -> Array[BedInterval] {
  bf_bisect_impl(intervals, breakpoints, tolerance)
}

///|
fn bf_bisect_impl(
  intervals : Array[BedInterval],
  breakpoints : Array[(String, Int32)],
  tolerance : Int32,
) -> Array[BedInterval] {
  let results : Array[BedInterval] = Array(capacity=0)
  for i = 0; i < intervals.length(); i = i + 1 {
    let iv = intervals[i]
    let bps : Array[Int32] = Array(capacity=0)
    for j = 0; j < breakpoints.length(); j = j + 1 {
      let (bp_chrom, bp_pos) = breakpoints[j]
      if bp_chrom == iv.chrom &&
        bp_pos > iv.start + tolerance &&
        bp_pos < iv.end - tolerance {
        bps.push(bp_pos)
      }
    }
    bps.sort_by(fn(a, b) { if a < b { -1 } else if a > b { 1 } else { 0 } })
    let mut prev = iv.start
    for j = 0; j < bps.length(); j = j + 1 {
      results.push(BedInterval::new(iv.chrom, prev, bps[j]))
      prev = bps[j]
    }
    results.push(BedInterval::new(iv.chrom, prev, iv.end))
  }
  results
}
