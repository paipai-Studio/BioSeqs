/// bioframe_pairs_ops.mbt — BEDPE-level expand / coverage / merge.

///|
/// Expand both anchors of each pair, optionally clamped to chromsizes.
pub fn bf_pairs_expand(
  pairs : Array[BedpePair],
  pad : Int32,
  chromsizes~ : Array[(String, Int32)] = [],
) -> Array[BedpePair] {
  let bounds : Map[String, Int32] = Map([], capacity=chromsizes.length())
  for cs in chromsizes {
    bounds[cs.0] = cs.1
  }
  let out : Array[BedpePair] = Array(capacity=pairs.length())
  for p in pairs {
    let len1 = match bounds.get(p.chrom1) {
      Some(l) => l
      None => 2147483647
    }
    let len2 = match bounds.get(p.chrom2) {
      Some(l) => l
      None => 2147483647
    }
    let s1 = if p.start1 - pad < 0 { 0 } else { p.start1 - pad }
    let e1 = if p.end1 + pad > len1 { len1 } else { p.end1 + pad }
    let s2 = if p.start2 - pad < 0 { 0 } else { p.start2 - pad }
    let e2 = if p.end2 + pad > len2 { len2 } else { p.end2 + pad }
    out.push(
      BedpePair::new(
        p.chrom1,
        s1,
        e1,
        p.chrom2,
        s2,
        e2,
        name=p.name,
        score=p.score,
        strand1=p.strand1,
        strand2=p.strand2,
        fields=p.fields,
      ),
    )
  }
  out
}

///|
/// Coverage of each anchor of each pair by an interval set.
pub fn bf_pairs_coverage(
  pairs : Array[BedpePair],
  intervals : Array[BedInterval],
) -> Array[(Int32, Int32)] {
  let out : Array[(Int32, Int32)] = Array(capacity=pairs.length())
  for p in pairs {
    let anchors = [
      BedInterval::new(p.chrom1, p.start1, p.end1),
      BedInterval::new(p.chrom2, p.start2, p.end2),
    ]
    let cov = bf_coverage_per_interval(anchors, intervals)
    out.push((cov[0], cov[1]))
  }
  out
}

///|
/// Merge pairs whose two anchors are both within `min_dist` of the current
/// cluster. Anchor ranges are expanded to the cluster envelope; name/strands
/// and extra fields come from the first pair, score is the maximum.
pub fn bf_pairs_merge(
  pairs : Array[BedpePair],
  min_dist~ : Int32 = 0,
) -> Array[BedpePair] {
  if pairs.length() == 0 {
    return Array(capacity=0)
  }
  let sorted = pairs.copy()
  sorted.sort_by(fn(a, b) {
    if a.chrom1 < b.chrom1 {
      -1
    } else if a.chrom1 > b.chrom1 {
      1
    } else if a.start1 < b.start1 {
      -1
    } else if a.start1 > b.start1 {
      1
    } else if a.end1 < b.end1 {
      -1
    } else if a.end1 > b.end1 {
      1
    } else if a.chrom2 < b.chrom2 {
      -1
    } else if a.chrom2 > b.chrom2 {
      1
    } else if a.start2 < b.start2 {
      -1
    } else if a.start2 > b.start2 {
      1
    } else {
      0
    }
  })
  let out : Array[BedpePair] = Array(capacity=0)
  let mut first = sorted[0]
  let mut cur_chrom1 = first.chrom1
  let mut cur_start1 = first.start1
  let mut cur_end1 = first.end1
  let mut cur_chrom2 = first.chrom2
  let mut cur_start2 = first.start2
  let mut cur_end2 = first.end2
  let mut cur_score = first.score
  for i = 1; i < sorted.length(); i = i + 1 {
    let p = sorted[i]
    let near1 = p.chrom1 == cur_chrom1 && p.start1 <= cur_end1 + min_dist
    let near2 = p.chrom2 == cur_chrom2 && p.start2 <= cur_end2 + min_dist
    if near1 && near2 {
      if p.start1 < cur_start1 {
        cur_start1 = p.start1
      }
      if p.end1 > cur_end1 {
        cur_end1 = p.end1
      }
      if p.start2 < cur_start2 {
        cur_start2 = p.start2
      }
      if p.end2 > cur_end2 {
        cur_end2 = p.end2
      }
      if p.score > cur_score {
        cur_score = p.score
      }
    } else {
      out.push(
        BedpePair::new(
          cur_chrom1,
          cur_start1,
          cur_end1,
          cur_chrom2,
          cur_start2,
          cur_end2,
          name=first.name,
          score=cur_score,
          strand1=first.strand1,
          strand2=first.strand2,
          fields=first.fields,
        ),
      )
      first = p
      cur_chrom1 = p.chrom1
      cur_start1 = p.start1
      cur_end1 = p.end1
      cur_chrom2 = p.chrom2
      cur_start2 = p.start2
      cur_end2 = p.end2
      cur_score = p.score
    }
  }
  out.push(
    BedpePair::new(
      cur_chrom1,
      cur_start1,
      cur_end1,
      cur_chrom2,
      cur_start2,
      cur_end2,
      name=first.name,
      score=cur_score,
      strand1=first.strand1,
      strand2=first.strand2,
      fields=first.fields,
    ),
  )
  out
}
