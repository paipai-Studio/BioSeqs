/// bioframe_union.mbt — Set union and non-reciprocal overlap helpers.
///
/// - `bf_union`: geometric union/intersection of two interval sets, with a
///   `source` column ("a", "b", "ab") for each emitted segment.
/// - `bf_overlap_nonreciprocal`: keep at most one partner per interval, so a
///   large interval overlapping many small ones produces one row instead of
///   a cartesian explosion.

///|
pub struct BfUnionRow {
  chrom : String
  start : Int32
  end : Int32
  source : String
}

///|
pub fn BfUnionRow::chrom(self : BfUnionRow) -> String {
  self.chrom
}

///|
pub fn BfUnionRow::start(self : BfUnionRow) -> Int32 {
  self.start
}

///|
pub fn BfUnionRow::end(self : BfUnionRow) -> Int32 {
  self.end
}

///|
pub fn BfUnionRow::source(self : BfUnionRow) -> String {
  self.source
}

///|
priv struct BfUnionEvent {
  chrom : String
  pos : Int32
  delta_a : Int32
  delta_b : Int32
  is_start : Bool
}

///|
fn bf_union_mode(how : String) -> String {
  if how == "inner" || how == "left" || how == "right" {
    how
  } else {
    "outer"
  }
}

///|
fn bf_union_source(active_a : Int32, active_b : Int32, mode : String) -> String {
  let has_a = active_a > 0
  let has_b = active_b > 0
  if mode == "inner" {
    if has_a && has_b {
      "ab"
    } else {
      ""
    }
  } else if mode == "left" {
    if has_a {
      if has_b {
        "ab"
      } else {
        "a"
      }
    } else {
      ""
    }
  } else if mode == "right" {
    if has_b {
      if has_a {
        "ab"
      } else {
        "b"
      }
    } else {
      ""
    }
  } else if has_a && has_b {
    "ab"
  } else if has_a {
    "a"
  } else if has_b {
    "b"
  } else {
    ""
  }
}

///|
fn bf_union_emit(
  out : Array[BfUnionRow],
  chrom : String,
  start : Int32,
  end : Int32,
  source : String,
) -> Unit {
  if start >= end || source == "" {
    return
  }
  if out.length() > 0 {
    let last = out[out.length() - 1]
    if last.chrom == chrom && last.end == start && last.source == source {
      out[out.length() - 1] = BfUnionRow::{
        chrom: last.chrom,
        start: last.start,
        end,
        source,
      }
      return
    }
  }
  out.push(BfUnionRow::{ chrom, start, end, source, })
}

///|
/// Geometric union of two interval sets.
///
/// - `inner`: only regions covered by both A and B (`source="ab"`).
/// - `outer`: all covered regions (`source` is "a", "b", or "ab").
/// - `left` / `right`: regions covered by A / B respectively.
///
/// Adjacent segments with the same source are coalesced. Zero-length input
/// intervals are ignored.
pub fn bf_union(
  a : Array[BedInterval],
  b : Array[BedInterval],
  how~ : String = "outer",
) -> Array[BfUnionRow] {
  let mode = bf_union_mode(how)
  let events : Array[BfUnionEvent] = Array(
    capacity=(a.length() + b.length()) * 2,
  )
  for iv in a {
    if bf_interval_is_valid(iv) && iv.end > iv.start {
      events.push(BfUnionEvent::{
        chrom: iv.chrom,
        pos: iv.start,
        delta_a: 1,
        delta_b: 0,
        is_start: true,
      })
      events.push(BfUnionEvent::{
        chrom: iv.chrom,
        pos: iv.end,
        delta_a: -1,
        delta_b: 0,
        is_start: false,
      })
    }
  }
  for iv in b {
    if bf_interval_is_valid(iv) && iv.end > iv.start {
      events.push(BfUnionEvent::{
        chrom: iv.chrom,
        pos: iv.start,
        delta_a: 0,
        delta_b: 1,
        is_start: true,
      })
      events.push(BfUnionEvent::{
        chrom: iv.chrom,
        pos: iv.end,
        delta_a: 0,
        delta_b: -1,
        is_start: false,
      })
    }
  }
  events.sort_by(fn(x, y) {
    if x.chrom < y.chrom {
      -1
    } else if x.chrom > y.chrom {
      1
    } else if x.pos < y.pos {
      -1
    } else if x.pos > y.pos {
      1
    } else if x.is_start == y.is_start {
      0
    } else if x.is_start {
      1
    } else {
      -1
    }
  })
  let out : Array[BfUnionRow] = Array(capacity=0)
  let mut active_a : Int32 = 0
  let mut active_b : Int32 = 0
  let mut prev_chrom = ""
  let mut prev_pos : Int32 = 0
  let mut i = 0
  while i < events.length() {
    let ev = events[i]
    if ev.chrom != prev_chrom {
      active_a = 0
      active_b = 0
      prev_chrom = ev.chrom
      prev_pos = ev.pos
    } else if prev_pos < ev.pos {
      let source = bf_union_source(active_a, active_b, mode)
      bf_union_emit(out, ev.chrom, prev_pos, ev.pos, source)
    }
    while i < events.length() &&
          events[i].chrom == prev_chrom &&
          events[i].pos == prev_pos {
      active_a = active_a + events[i].delta_a
      active_b = active_b + events[i].delta_b
      i = i + 1
    }
    prev_pos = ev.pos
  }
  out
}

///|
/// Non-reciprocal overlap pairs.
///
/// `keep="query"` keeps at most one B per A (lowest B index); `keep="subject"`
/// keeps at most one A per B (lowest A index); `keep="mutual"` keeps only
/// pairs that are each other's first match. Output is `(a_index, b_index)`.
pub fn bf_overlap_nonreciprocal(
  a : Array[BedInterval],
  b : Array[BedInterval],
  keep~ : String = "query",
) -> Array[(Int32, Int32)] {
  let out : Array[(Int32, Int32)] = Array(capacity=0)
  if a.length() == 0 || b.length() == 0 {
    return out
  }
  let mode = if keep == "subject" || keep == "mutual" { keep } else { "query" }
  if mode == "query" {
    let index = bf_interval_index(b)
    for i = 0; i < a.length(); i = i + 1 {
      let av = a[i]
      if !bf_interval_is_valid(av) {
        continue
      }
      let candidates = index.query_closed(av.chrom, av.start, av.end)
      let mut k = 0
      let mut best = -1
      while k < candidates.length() && best < 0 {
        let j = candidates[k]
        if bf_overlap_any(av, b[j]) {
          best = j
        }
        k = k + 1
      }
      if best >= 0 {
        out.push((i, best))
      }
    }
  } else if mode == "subject" {
    let index = bf_interval_index(a)
    for j = 0; j < b.length(); j = j + 1 {
      let bv = b[j]
      if !bf_interval_is_valid(bv) {
        continue
      }
      let candidates = index.query_closed(bv.chrom, bv.start, bv.end)
      let mut k = 0
      let mut best = -1
      while k < candidates.length() && best < 0 {
        let i = candidates[k]
        if bf_overlap_any(a[i], bv) {
          best = i
        }
        k = k + 1
      }
      if best >= 0 {
        out.push((best, j))
      }
    }
    out.sort_by(fn(x, y) {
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
  } else {
    let b_index = bf_interval_index(b)
    let best_b = Array::make(a.length(), -1)
    for i = 0; i < a.length(); i = i + 1 {
      let av = a[i]
      if !bf_interval_is_valid(av) {
        continue
      }
      let candidates = b_index.query_closed(av.chrom, av.start, av.end)
      let mut k = 0
      while k < candidates.length() && best_b[i] < 0 {
        let j = candidates[k]
        if bf_overlap_any(av, b[j]) {
          best_b[i] = j
        }
        k = k + 1
      }
    }
    let a_index = bf_interval_index(a)
    let best_a = Array::make(b.length(), -1)
    for j = 0; j < b.length(); j = j + 1 {
      let bv = b[j]
      if !bf_interval_is_valid(bv) {
        continue
      }
      let candidates = a_index.query_closed(bv.chrom, bv.start, bv.end)
      let mut k = 0
      while k < candidates.length() && best_a[j] < 0 {
        let i = candidates[k]
        if bf_overlap_any(a[i], bv) {
          best_a[j] = i
        }
        k = k + 1
      }
    }
    for i = 0; i < a.length(); i = i + 1 {
      let j = best_b[i]
      if j >= 0 && best_a[j] == i {
        out.push((i, j))
      }
    }
  }
  out
}
