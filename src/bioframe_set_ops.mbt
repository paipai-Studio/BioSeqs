/// bioframe_set_ops.mbt — DataFrame-style complement and subtract.
/// Items 2, 3: bf_complement, bf_subtract

///|
/// Compute complement of intervals within chromsizes.
/// Returns intervals covering the regions NOT in the input.
pub fn bf_complement(
  intervals : Array[BedInterval],
  chromsizes : Array[BfChromSize],
) -> Array[BedInterval] {
  let results : Array[BedInterval] = Array(capacity=0)
  if chromsizes.length() == 0 {
    return results
  }
  let index = bf_interval_index(intervals)
  for ci = 0; ci < chromsizes.length(); ci = ci + 1 {
    let cs = chromsizes[ci]
    let on_chrom = bf_index_sorted_intervals(index, intervals, cs.name)
    let mut pos : Int32 = 0
    for i = 0; i < on_chrom.length(); i = i + 1 {
      let iv = on_chrom[i]
      let s = if iv.start < 0 {
        0
      } else if iv.start > cs.length {
        cs.length
      } else {
        iv.start
      }
      let e = if iv.end < 0 {
        0
      } else if iv.end > cs.length {
        cs.length
      } else {
        iv.end
      }
      if e <= s {
        continue
      }
      if s > pos {
        results.push(BedInterval::new(cs.name, pos, s))
      }
      if e > pos {
        pos = e
      }
    }
    if pos < cs.length {
      results.push(BedInterval::new(cs.name, pos, cs.length))
    }
  }
  results
}

///|
/// Subtract intervals B from intervals A.
/// Returns regions in A that do not overlap any interval in B.
pub fn bf_subtract(
  left : Array[BedInterval],
  right : Array[BedInterval],
) -> Array[BedInterval] {
  let results : Array[BedInterval] = Array(capacity=left.length())
  if left.length() == 0 {
    return results
  }
  let index = bf_interval_index(right)
  for av in left {
    if !bf_interval_is_valid(av) || av.end <= av.start {
      continue
    }
    let candidates = index.query_closed(av.chrom, av.start, av.end)
    let cuts : Array[(Int32, Int32)] = Array(capacity=candidates.length())
    for j in candidates {
      let bv = right[j]
      if bv.end <= av.start || bv.start >= av.end {
        continue
      }
      let s = if bv.start > av.start { bv.start } else { av.start }
      let e = if bv.end < av.end { bv.end } else { av.end }
      if e > s {
        cuts.push((s, e))
      }
    }
    cuts.sort_by(fn(x, y) {
      if x.0 < y.0 {
        -1
      } else if x.0 > y.0 {
        1
      } else if x.1 < y.1 {
        -1
      } else if x.1 > y.1 {
        1
      } else {
        0
      }
    })
    let mut pos = av.start
    for c in cuts {
      if c.0 > pos {
        results.push(BedInterval::new(av.chrom, pos, c.0))
      }
      if c.1 > pos {
        pos = c.1
      }
    }
    if pos < av.end {
      results.push(BedInterval::new(av.chrom, pos, av.end))
    }
  }
  results
}
