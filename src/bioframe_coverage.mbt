/// bioframe_coverage.mbt — Sparse coverage (bedGraph) from interval sets.
///
/// `bf_coverage_bedgraph` uses a differential-event sweep and emits only
/// segments with depth >= 1. Unlike `bf_coverage_signal`, memory is O(number
/// of event boundaries) instead of O(genome span), so it is safe for large
/// chromosomes.
///
/// Optional `bounds` clamps segments to chromosome lengths and drops intervals
/// on unknown chromosomes.

///|
pub struct BfCoverageSegment {
  chrom : String
  start : Int32
  end_ : Int32
  depth : Int32
}

///|
pub fn BfCoverageSegment::chrom(self : BfCoverageSegment) -> String {
  self.chrom
}

///|
pub fn BfCoverageSegment::start(self : BfCoverageSegment) -> Int32 {
  self.start
}

///|
pub fn BfCoverageSegment::end_(self : BfCoverageSegment) -> Int32 {
  self.end_
}

///|
pub fn BfCoverageSegment::depth(self : BfCoverageSegment) -> Int32 {
  self.depth
}

///|
priv struct BfCoverageEvent {
  chrom : String
  pos : Int32
  delta : Int32
}

///|
fn bf_coverage_emit(
  out : Array[BfCoverageSegment],
  chrom : String,
  start : Int32,
  end_ : Int32,
  depth : Int32,
) -> Unit {
  if start >= end_ || depth <= 0 {
    return
  }
  if out.length() > 0 {
    let last = out[out.length() - 1]
    if last.chrom == chrom && last.end_ == start && last.depth == depth {
      out[out.length() - 1] = BfCoverageSegment::{
        chrom: last.chrom,
        start: last.start,
        end_,
        depth,
      }
      return
    }
  }
  out.push(BfCoverageSegment::{ chrom, start, end_, depth, })
}

///|
/// Sparse depth segments (bedGraph style) for an interval set.
///
/// Overlapping intervals increase depth; adjacent segments with the same depth
/// are coalesced. Zero-length intervals are ignored.
pub fn bf_coverage_bedgraph(
  intervals : Array[BedInterval],
  bounds~ : Array[(String, Int32)] = [],
) -> Array[BfCoverageSegment] {
  let events : Array[BfCoverageEvent] = Array(capacity=intervals.length() * 2)
  let bound_map : Map[String, Int32] = Map([], capacity=bounds.length())
  for b in bounds {
    bound_map[b.0] = b.1
  }
  for iv in intervals {
    if !bf_interval_is_valid(iv) || iv.end <= iv.start {
      continue
    }
    let mut start = iv.start
    let mut end_ = iv.end
    if bounds.length() > 0 {
      match bound_map.get(iv.chrom) {
        None => continue
        Some(length) => if end_ > length { end_ = length }
      }
    }
    if start < 0 {
      start = 0
    }
    if end_ <= start {
      continue
    }
    events.push(BfCoverageEvent::{ chrom: iv.chrom, pos: start, delta: 1, })
    events.push(BfCoverageEvent::{ chrom: iv.chrom, pos: end_, delta: -1, })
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
    } else {
      0
    }
  })
  let out : Array[BfCoverageSegment] = Array(capacity=0)
  let mut active : Int32 = 0
  let mut prev_chrom = ""
  let mut prev_pos : Int32 = 0
  let mut i = 0
  while i < events.length() {
    let ev = events[i]
    if ev.chrom != prev_chrom {
      active = 0
      prev_chrom = ev.chrom
      prev_pos = ev.pos
    } else if prev_pos < ev.pos {
      bf_coverage_emit(out, ev.chrom, prev_pos, ev.pos, active)
    }
    while i < events.length() &&
          events[i].chrom == prev_chrom &&
          events[i].pos == prev_pos {
      active = active + events[i].delta
      i = i + 1
    }
    prev_pos = ev.pos
  }
  out
}

///|
/// Render bedGraph text: `chrom<TAB>start<TAB>end<TAB>depth` per line.
pub fn bf_coverage_bedgraph_text(segments : Array[BfCoverageSegment]) -> String {
  let sb = StringBuilder()
  for seg in segments {
    sb.write(seg.chrom)
    sb.write_char('\t')
    sb.write(seg.start.to_string())
    sb.write_char('\t')
    sb.write(seg.end_.to_string())
    sb.write_char('\t')
    sb.write(seg.depth.to_string())
    sb.write_char('\n')
  }
  sb.to_string()
}
