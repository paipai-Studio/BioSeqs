/// bioframe_join.mbt — Bioframe-style interval joins.
///
/// `bf_overlap_join` returns one row per (A, B) overlap with configurable
/// join semantics (`inner`, `left`, `right`, `outer`), input-order control,
/// optional overlap coordinates, and optional index columns.
///
/// `bf_overlap_join_rows` applies the same join to schema/header based string
/// tables and resolves column-name collisions with suffixes.

///|
/// One row of an interval join. `b_index == -1` marks an unmatched row from a
/// left/right/outer join; `b` is then `None`.
pub struct BfOverlapHit {
  a_index : Int32
  b_index : Int32
  chrom : String
  start : Int32
  end : Int32
  a : BedInterval
  b : BedInterval?
}

///|
pub fn BfOverlapHit::a_index(self : BfOverlapHit) -> Int32 {
  self.a_index
}

///|
pub fn BfOverlapHit::b_index(self : BfOverlapHit) -> Int32 {
  self.b_index
}

///|
pub fn BfOverlapHit::chrom(self : BfOverlapHit) -> String {
  self.chrom
}

///|
pub fn BfOverlapHit::start(self : BfOverlapHit) -> Int32 {
  self.start
}

///|
pub fn BfOverlapHit::end(self : BfOverlapHit) -> Int32 {
  self.end
}

///|
pub fn BfOverlapHit::a(self : BfOverlapHit) -> BedInterval {
  self.a
}

///|
pub fn BfOverlapHit::b(self : BfOverlapHit) -> BedInterval? {
  self.b
}

///|
fn bf_join_mode(how : String) -> String {
  if how == "left" || how == "right" || how == "outer" {
    how
  } else {
    "inner"
  }
}

///|
fn bf_join_hit(
  a_index : Int32,
  b_index : Int32,
  a : BedInterval,
  b : BedInterval?,
  keep_side : String,
  return_index : Bool,
  return_overlap : Bool,
) -> BfOverlapHit {
  let (chrom, start, end) = match b {
    Some(bv) =>
      if return_overlap {
        (
          a.chrom,
          if a.start > bv.start {
            a.start
          } else {
            bv.start
          },
          if a.end < bv.end {
            a.end
          } else {
            bv.end
          },
        )
      } else if keep_side == "b" {
        (bv.chrom, bv.start, bv.end)
      } else {
        (a.chrom, a.start, a.end)
      }
    None =>
      if return_overlap {
        (a.chrom, -1, -1)
      } else {
        (a.chrom, a.start, a.end)
      }
  }
  BfOverlapHit::{
    a_index: if return_index {
      a_index
    } else {
      -1
    },
    b_index: if return_index {
      b_index
    } else {
      -1
    },
    chrom,
    start,
    end,
    a,
    b,
  }
}

///|
fn bf_join_sort(hits : Array[BfOverlapHit], mode : String) -> Unit {
  if mode == "right" {
    hits.sort_by(fn(x, y) {
      if x.b_index < y.b_index {
        -1
      } else if x.b_index > y.b_index {
        1
      } else if x.a_index < y.a_index {
        -1
      } else if x.a_index > y.a_index {
        1
      } else {
        0
      }
    })
  } else {
    hits.sort_by(fn(x, y) {
      if x.a_index < y.a_index {
        -1
      } else if x.a_index > y.a_index {
        1
      } else if x.b_index < y.b_index {
        -1
      } else if x.b_index > y.b_index {
        1
      } else {
        0
      }
    })
  }
}

///|
/// Join two interval sets.
///
/// - `how="inner"`: only overlapping pairs.
/// - `how="left"`: every A row, with `b_index == -1` when unmatched.
/// - `how="right"`: every B row, with `a_index == -1` when unmatched.
/// - `how="outer"`: inner rows plus unmatched A and B rows.
///
/// `return_overlap=true` makes `chrom/start/end` the intersection; otherwise
/// they describe the preserved side (A for inner/left/outer, B for right).
/// `return_index=false` sets both index fields to `-1`.
pub fn bf_overlap_join(
  a : Array[BedInterval],
  b : Array[BedInterval],
  how~ : String = "inner",
  keep_order~ : Bool = true,
  return_index~ : Bool = true,
  return_overlap~ : Bool = false,
) -> Array[BfOverlapHit] {
  let mode = bf_join_mode(how)
  let hits : Array[BfOverlapHit] = Array(capacity=0)
  if mode == "right" {
    let index = bf_interval_index(a)
    for j = 0; j < b.length(); j = j + 1 {
      let bv = b[j]
      if !bf_interval_is_valid(bv) {
        continue
      }
      let candidates = index.query_closed(bv.chrom, bv.start, bv.end)
      let mut matched = false
      for i in candidates {
        let av = a[i]
        if bf_overlap_any(av, bv) {
          matched = true
          hits.push(
            bf_join_hit(i, j, av, Some(bv), "b", return_index, return_overlap),
          )
        }
      }
      if !matched {
        hits.push(
          bf_join_hit(-1, j, bv, None, "b", return_index, return_overlap),
        )
      }
    }
  } else {
    let index = bf_interval_index(b)
    let b_matched = Array::make(b.length(), false)
    for i = 0; i < a.length(); i = i + 1 {
      let av = a[i]
      if !bf_interval_is_valid(av) {
        continue
      }
      let candidates = index.query_closed(av.chrom, av.start, av.end)
      let mut matched = false
      for j in candidates {
        let bv = b[j]
        if bf_overlap_any(av, bv) {
          matched = true
          b_matched[j] = true
          hits.push(
            bf_join_hit(i, j, av, Some(bv), "a", return_index, return_overlap),
          )
        }
      }
      if !matched && (mode == "left" || mode == "outer") {
        hits.push(
          bf_join_hit(i, -1, av, None, "a", return_index, return_overlap),
        )
      }
    }
    if mode == "outer" {
      for j = 0; j < b.length(); j = j + 1 {
        if !b_matched[j] && bf_interval_is_valid(b[j]) {
          hits.push(
            bf_join_hit(-1, j, b[j], None, "a", return_index, return_overlap),
          )
        }
      }
    }
  }
  if !keep_order {
    bf_join_sort(hits, mode)
  }
  hits
}

///|
fn bf_join_find_col(header : Array[String], names : Array[String]) -> Int32 {
  let mut i = 0
  while i < header.length() {
    let h = header[i].to_lower()
    for n in names {
      if h == n {
        return i
      }
    }
    i = i + 1
  }
  -1
}

///|
fn bf_join_row_interval(
  header : Array[String],
  row : Array[String],
) -> BedInterval {
  let ci = bf_join_find_col(header, ["chrom", "chr", "seqnames"])
  let si = bf_join_find_col(header, ["start", "chromstart", "pos1"])
  let ei = bf_join_find_col(header, ["end", "chromend", "pos2"])
  if ci < 0 ||
    si < 0 ||
    ei < 0 ||
    ci >= row.length() ||
    si >= row.length() ||
    ei >= row.length() {
    return BedInterval::new("", -1, -1)
  }
  BedInterval::new(row[ci], parse_int(row[si]), parse_int(row[ei]))
}

///|
fn bf_join_contains(header : Array[String], name : String) -> Bool {
  let mut i = 0
  while i < header.length() {
    if header[i] == name {
      return true
    }
    i = i + 1
  }
  false
}

///|
/// Join header-based string tables. Columns with the same name on both sides
/// get `suffix_a`/`suffix_b`; unmatched rows are padded with empty fields.
/// Returns `(output_header, output_rows)`.
pub fn bf_overlap_join_rows(
  a_header : Array[String],
  a_rows : Array[Array[String]],
  b_header : Array[String],
  b_rows : Array[Array[String]],
  how~ : String = "inner",
  keep_order~ : Bool = true,
  suffix_a~ : String = "_a",
  suffix_b~ : String = "_b",
) -> (Array[String], Array[Array[String]]) {
  let out_header : Array[String] = Array(
    capacity=a_header.length() + b_header.length(),
  )
  for col in a_header {
    if bf_join_contains(b_header, col) {
      out_header.push(col + suffix_a)
    } else {
      out_header.push(col)
    }
  }
  for col in b_header {
    if bf_join_contains(a_header, col) {
      out_header.push(col + suffix_b)
    } else {
      out_header.push(col)
    }
  }
  let a_intervals : Array[BedInterval] = Array(capacity=a_rows.length())
  for row in a_rows {
    a_intervals.push(bf_join_row_interval(a_header, row))
  }
  let b_intervals : Array[BedInterval] = Array(capacity=b_rows.length())
  for row in b_rows {
    b_intervals.push(bf_join_row_interval(b_header, row))
  }
  let hits = bf_overlap_join(
    a_intervals,
    b_intervals,
    how~,
    keep_order~,
    return_index=true,
    return_overlap=false,
  )
  let empty_a = Array::make(a_header.length(), "")
  let empty_b = Array::make(b_header.length(), "")
  let out_rows : Array[Array[String]] = Array(capacity=hits.length())
  for hit in hits {
    let row : Array[String] = Array(capacity=out_header.length())
    if hit.a_index >= 0 && hit.a_index < a_rows.length() {
      let fields = a_rows[hit.a_index]
      for f in fields {
        row.push(f)
      }
      for k = fields.length(); k < a_header.length(); k = k + 1 {
        row.push("")
      }
    } else {
      for f in empty_a {
        row.push(f)
      }
    }
    if hit.b_index >= 0 && hit.b_index < b_rows.length() {
      let fields = b_rows[hit.b_index]
      for f in fields {
        row.push(f)
      }
      for k = fields.length(); k < b_header.length(); k = k + 1 {
        row.push("")
      }
    } else {
      for f in empty_b {
        row.push(f)
      }
    }
    out_rows.push(row)
  }
  (out_header, out_rows)
}
