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
fn bf_pairs_find(parent : Array[Int32], x : Int32) -> Int32 {
  let mut cur = x
  while parent[cur] != cur {
    cur = parent[cur]
  }
  cur
}

///|
/// Merge pairs whose two anchors are both within `min_dist` of each other.
/// Uses a connected-component (union-find) pass, so chains of near pairs merge
/// transitively. Each component becomes one pair with the envelope of all
/// anchors; name/strands/extra fields come from the lowest-indexed pair and
/// score is the component maximum.
pub fn bf_pairs_merge(
  pairs : Array[BedpePair],
  min_dist~ : Int32 = 0,
) -> Array[BedpePair] {
  let n = pairs.length()
  if n == 0 {
    return Array(capacity=0)
  }
  let parent : Array[Int32] = Array::make(n, 0)
  for i = 0; i < n; i = i + 1 {
    parent[i] = i
  }
  for i = 0; i < n; i = i + 1 {
    for j = i + 1; j < n; j = j + 1 {
      let a = pairs[i]
      let b = pairs[j]
      let near1 = a.chrom1 == b.chrom1 &&
        a.start1 <= b.end1 + min_dist &&
        b.start1 <= a.end1 + min_dist
      let near2 = a.chrom2 == b.chrom2 &&
        a.start2 <= b.end2 + min_dist &&
        b.start2 <= a.end2 + min_dist
      if near1 && near2 {
        let ra = bf_pairs_find(parent, i)
        let rb = bf_pairs_find(parent, j)
        if ra != rb {
          parent[rb] = ra
        }
      }
    }
  }
  let roots : Array[Int32] = Array(capacity=0)
  let comp_of : Array[Int32] = Array::make(n, -1)
  for i = 0; i < n; i = i + 1 {
    let r = bf_pairs_find(parent, i)
    let mut ci = -1
    for k = 0; k < roots.length(); k = k + 1 {
      if roots[k] == r {
        ci = k
        break
      }
    }
    if ci < 0 {
      ci = roots.length()
      roots.push(r)
    }
    comp_of[i] = ci
  }
  let out : Array[BedpePair] = Array(capacity=roots.length())
  for ci = 0; ci < roots.length(); ci = ci + 1 {
    let mut first = -1
    let mut chrom1 = ""
    let mut chrom2 = ""
    let mut s1 : Int32 = 0
    let mut e1 : Int32 = 0
    let mut s2 : Int32 = 0
    let mut e2 : Int32 = 0
    let mut score : Int32 = 0
    for i = 0; i < n; i = i + 1 {
      if comp_of[i] == ci {
        let p = pairs[i]
        if first < 0 {
          first = i
          chrom1 = p.chrom1
          chrom2 = p.chrom2
          s1 = p.start1
          e1 = p.end1
          s2 = p.start2
          e2 = p.end2
          score = p.score
        } else {
          if p.start1 < s1 {
            s1 = p.start1
          }
          if p.end1 > e1 {
            e1 = p.end1
          }
          if p.start2 < s2 {
            s2 = p.start2
          }
          if p.end2 > e2 {
            e2 = p.end2
          }
          if p.score > score {
            score = p.score
          }
        }
      }
    }
    let fp = pairs[first]
    out.push(
      BedpePair::new(
        chrom1,
        s1,
        e1,
        chrom2,
        s2,
        e2,
        name=fp.name,
        score~,
        strand1=fp.strand1,
        strand2=fp.strand2,
        fields=fp.fields,
      ),
    )
  }
  out
}
