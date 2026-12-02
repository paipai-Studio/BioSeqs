/// bioframe_index.mbt — Chromosome-bucketed interval index shared by the
/// Bioframe ops layer.
///
/// Intervals are grouped by chromosome, sorted by (start, end, input index),
/// and annotated with a prefix maximum end. Queries use binary search plus a
/// reverse scan that stops as soon as no earlier interval can overlap.
///
/// Both half-open (`query`) and closed (`query_closed`) probes are provided:
/// the ops layer uses the closed probe so that zero-length intervals and
/// containment modes remain correct; the half-open probe matches BED overlap
/// semantics and is used by coverage-style callers.

///|
struct BfIndexBucket {
  starts : Array[Int32]
  ends : Array[Int32]
  orig : Array[Int32]
  prefix_max_end : Array[Int32]
}

///|
pub struct BfIntervalIndex {
  chrom_order : Array[String]
  buckets : Array[BfIndexBucket]
  lookup : Map[String, Int32]
}

///|
fn bf_index_upper_bound_le(starts : Array[Int32], value : Int32) -> Int32 {
  let mut lo : Int32 = 0
  let mut hi : Int32 = starts.length()
  while lo < hi {
    let mid = (lo + hi) / 2
    if starts[mid] <= value {
      lo = mid + 1
    } else {
      hi = mid
    }
  }
  lo
}

///|
fn bf_index_upper_bound_lt(starts : Array[Int32], value : Int32) -> Int32 {
  let mut lo : Int32 = 0
  let mut hi : Int32 = starts.length()
  while lo < hi {
    let mid = (lo + hi) / 2
    if starts[mid] < value {
      lo = mid + 1
    } else {
      hi = mid
    }
  }
  lo
}

///|
/// Build an index over `intervals`. Input order is preserved via `orig`
/// indices, so query results can be returned in input order.
pub fn bf_interval_index(intervals : Array[BedInterval]) -> BfIntervalIndex {
  let chrom_order : Array[String] = Array(capacity=0)
  let groups : Array[Array[Int32]] = Array(capacity=0)
  let lookup : Map[String, Int32] = Map([], capacity=intervals.length())
  for i = 0; i < intervals.length(); i = i + 1 {
    let iv = intervals[i]
    if !bf_interval_is_valid(iv) {
      continue
    }
    let pos = match lookup.get(iv.chrom) {
      Some(p) => p
      None => {
        let p = chrom_order.length()
        chrom_order.push(iv.chrom)
        lookup[iv.chrom] = p
        groups.push(Array(capacity=0))
        p
      }
    }
    groups[pos].push(i)
  }
  let buckets : Array[BfIndexBucket] = Array(capacity=groups.length())
  for g in groups {
    g.sort_by(fn(ia, ib) {
      let a = intervals[ia]
      let b = intervals[ib]
      if a.start < b.start {
        -1
      } else if a.start > b.start {
        1
      } else if a.end < b.end {
        -1
      } else if a.end > b.end {
        1
      } else if ia < ib {
        -1
      } else if ia > ib {
        1
      } else {
        0
      }
    })
    let n = g.length()
    let starts = Array::make(n, 0)
    let ends = Array::make(n, 0)
    let orig = Array::make(n, 0)
    for k = 0; k < n; k = k + 1 {
      let iv = intervals[g[k]]
      starts[k] = iv.start
      ends[k] = iv.end
      orig[k] = g[k]
    }
    let prefix_max_end = Array::make(n, 0)
    if n > 0 {
      let mut mx = ends[0]
      for k = 0; k < n; k = k + 1 {
        if ends[k] > mx {
          mx = ends[k]
        }
        prefix_max_end[k] = mx
      }
    }
    buckets.push(BfIndexBucket::{ starts, ends, orig, prefix_max_end, })
  }
  BfIntervalIndex::{ chrom_order, buckets, lookup, }
}

///|
/// Indices of intervals whose half-open `[start, end)` overlaps `[start, end)`.
/// Results are sorted by the original input index.
pub fn BfIntervalIndex::query(
  self : BfIntervalIndex,
  chrom : String,
  start : Int32,
  end : Int32,
) -> Array[Int32] {
  let out : Array[Int32] = Array(capacity=0)
  if end <= start {
    return out
  }
  match self.lookup.get(chrom) {
    Some(pos) => {
      let b = self.buckets[pos]
      let hi = bf_index_upper_bound_lt(b.starts, end)
      let mut i = hi - 1
      while i >= 0 {
        if b.prefix_max_end[i] <= start {
          break
        }
        if b.ends[i] > start {
          out.push(b.orig[i])
        }
        i = i - 1
      }
      if out.length() > 1 {
        out.sort_by(fn(a, b) { if a < b { -1 } else if a > b { 1 } else { 0 } })
      }
    }
    None => ()
  }
  out
}

///|
/// Indices of intervals whose closed `[start, end]` intersects `[start, end]`.
/// This is a superset of half-open overlaps; callers must apply the exact
/// predicate afterwards. Results are sorted by the original input index.
pub fn BfIntervalIndex::query_closed(
  self : BfIntervalIndex,
  chrom : String,
  start : Int32,
  end : Int32,
) -> Array[Int32] {
  let out : Array[Int32] = Array(capacity=0)
  match self.lookup.get(chrom) {
    Some(pos) => {
      let b = self.buckets[pos]
      let hi = bf_index_upper_bound_le(b.starts, end)
      let mut i = hi - 1
      while i >= 0 {
        if b.prefix_max_end[i] < start {
          break
        }
        if b.ends[i] >= start {
          out.push(b.orig[i])
        }
        i = i - 1
      }
      if out.length() > 1 {
        out.sort_by(fn(a, b) { if a < b { -1 } else if a > b { 1 } else { 0 } })
      }
    }
    None => ()
  }
  out
}

///|
/// Intervals on `chrom` sorted by (start, end, original index).
pub fn bf_index_sorted_intervals(
  index : BfIntervalIndex,
  intervals : Array[BedInterval],
  chrom : String,
) -> Array[BedInterval] {
  let out : Array[BedInterval] = Array(capacity=0)
  match index.lookup.get(chrom) {
    Some(pos) => {
      let b = index.buckets[pos]
      for oi in b.orig {
        out.push(intervals[oi])
      }
    }
    None => ()
  }
  out
}

///|
/// Chromosomes present in the index, in first-seen order.
pub fn BfIntervalIndex::chroms(self : BfIntervalIndex) -> Array[String] {
  self.chrom_order.copy()
}

///|
/// Whether the index contains any interval on `chrom`.
pub fn BfIntervalIndex::has_chrom(
  self : BfIntervalIndex,
  chrom : String,
) -> Bool {
  match self.lookup.get(chrom) {
    Some(_) => true
    None => false
  }
}
