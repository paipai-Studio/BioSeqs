/// bioframe_sort.mbt — DataFrame-style sort and sanitize.
/// Items 5, 6: bf_sort, bf_sanitize

///|
/// Sort intervals by (chrom, start, end) in genomic order.
pub fn bf_sort(intervals : Array[BedInterval]) -> Array[BedInterval] {
  let arr = Array(capacity=intervals.length())
  for i = 0; i < intervals.length(); i = i + 1 {
    arr.push(intervals[i])
  }
  arr.sort_by(fn(a, b) {
    if a.chrom < b.chrom {
      -1
    } else if a.chrom > b.chrom {
      1
    } else if a.start < b.start {
      -1
    } else if a.start > b.start {
      1
    } else if a.end < b.end {
      -1
    } else if a.end > b.end {
      1
    } else {
      0
    }
  })
  arr
}

///|
/// Sanitize intervals: sort, merge overlapping, clamp to chromsizes.
/// Returns a clean, non-overlapping, sorted set of intervals.
pub fn bf_sanitize(
  intervals : Array[BedInterval],
  chromsizes : Array[BfChromSize],
) -> Array[BedInterval] {
  let cs_map_chroms : Array[String] = Array(capacity=0)
  let cs_map_lengths : Array[Int32] = Array(capacity=0)
  for i = 0; i < chromsizes.length(); i = i + 1 {
    cs_map_chroms.push(chromsizes[i].name)
    cs_map_lengths.push(chromsizes[i].length)
  }
  let clamped : Array[BedInterval] = Array(capacity=0)
  for i = 0; i < intervals.length(); i = i + 1 {
    let iv = intervals[i]
    let mut max_len : Int32 = iv.end
    for j = 0; j < cs_map_chroms.length(); j = j + 1 {
      if cs_map_chroms[j] == iv.chrom {
        max_len = cs_map_lengths[j]
      }
    }
    let s = if iv.start < 0 { 0 } else { iv.start }
    let e = if iv.end > max_len { max_len } else { iv.end }
    if e > s {
      clamped.push(BedInterval::new(iv.chrom, s, e))
    }
  }
  let results : Array[BedInterval] = []
  let sorted = bf_sort(clamped)
  let merged = bf_merge(sorted)
  for i = 0; i < merged.length(); i = i + 1 {
    let m = merged[i]
    results.push(BedInterval::new(m.chrom, m.start, m.end))
  }
  results
}
