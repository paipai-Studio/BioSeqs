/// bioframe_interop.mbt — Conversions between bioframe BedInterval and the
/// project's GRanges / TidifiedGRanges / BedGraphRecord / BEDPE structures.
///
/// Coordinates follow the existing project conventions: BedInterval is
/// half-open, GRanges starts/ends are passed through directly (the GRanges
/// width helper adds one), and BEDPE contributes two intervals per pair.

///|
fn bf_strand_to_enum(s : String) -> Strand {
  if s == "+" {
    Strand::Plus
  } else if s == "-" {
    Strand::Minus
  } else {
    Strand::Star
  }
}

///|
fn bf_strand_to_string(s : Strand) -> String {
  match s {
    Strand::Plus => "+"
    Strand::Minus => "-"
    Strand::Star => "."
  }
}

///|
/// Convert intervals to GRanges, optionally with per-interval strands.
pub fn bf_intervals_to_granges(
  intervals : Array[BedInterval],
  strands~ : Array[String] = [],
) -> GRanges {
  let n = intervals.length()
  let seqnames : Array[String] = Array::make(n, "")
  let ranges : Array[(Int32, Int32)] = Array::make(n, (0, 0))
  let st : Array[Strand] = Array::make(n, Strand::Star)
  for i = 0; i < n; i = i + 1 {
    let iv = intervals[i]
    seqnames[i] = iv.chrom
    ranges[i] = (iv.start, iv.end)
    st[i] = if i < strands.length() {
      bf_strand_to_enum(strands[i])
    } else {
      Strand::Star
    }
  }
  granges(seqnames, ranges, st)
}

///|
pub fn bf_granges_to_intervals(gr : GRanges) -> Array[BedInterval] {
  let n = gr.seqnames.length()
  let out : Array[BedInterval] = Array(capacity=n)
  for i = 0; i < n; i = i + 1 {
    out.push(BedInterval::new(gr.seqnames[i], gr.starts[i], gr.ends[i]))
  }
  out
}

///|
pub fn bf_intervals_to_tidified(
  intervals : Array[BedInterval],
  strands~ : Array[String] = [],
) -> TidifiedGRanges {
  let n = intervals.length()
  let seqnames : Array[String] = Array::make(n, "")
  let starts : Array[Int32] = Array::make(n, 0)
  let ends : Array[Int32] = Array::make(n, 0)
  let st : Array[String] = Array::make(n, ".")
  for i = 0; i < n; i = i + 1 {
    let iv = intervals[i]
    seqnames[i] = iv.chrom
    starts[i] = iv.start
    ends[i] = iv.end
    if i < strands.length() {
      st[i] = strands[i]
    }
  }
  tgr_create(seqnames, starts, ends, st)
}

///|
pub fn bf_tidified_to_intervals(tgr : TidifiedGRanges) -> Array[BedInterval] {
  let n = tgr.seqnames.length()
  let out : Array[BedInterval] = Array(capacity=n)
  for i = 0; i < n; i = i + 1 {
    out.push(BedInterval::new(tgr.seqnames[i], tgr.starts[i], tgr.ends[i]))
  }
  out
}

///|
/// Flatten BEDPE pairs into two intervals per pair.
pub fn bf_bedpe_to_intervals(pairs : Array[BedpePair]) -> Array[BedInterval] {
  let out : Array[BedInterval] = Array(capacity=pairs.length() * 2)
  for p in pairs {
    out.push(BedInterval::new(p.chrom1, p.start1, p.end1))
    out.push(BedInterval::new(p.chrom2, p.start2, p.end2))
  }
  out
}

///|
/// Convert BEDGraph records to (interval, value) pairs.
pub fn bf_bedgraph_to_intervals(
  records : Array[BedGraphRecord],
) -> Array[(BedInterval, Double)] {
  let out : Array[(BedInterval, Double)] = Array(capacity=records.length())
  for r in records {
    out.push((BedInterval::new(r.chrom, r.chrom_start, r.chrom_end), r.value))
  }
  out
}

///|
/// Convert intervals to BEDGraph records; missing values default to 0.0.
pub fn bf_intervals_to_bedgraph(
  intervals : Array[BedInterval],
  values~ : Array[Double] = [],
) -> Array[BedGraphRecord] {
  let out : Array[BedGraphRecord] = Array(capacity=intervals.length())
  for i = 0; i < intervals.length(); i = i + 1 {
    let iv = intervals[i]
    let value = if i < values.length() { values[i] } else { 0.0 }
    out.push(BedGraphRecord::{
      chrom: iv.chrom,
      chrom_start: iv.start,
      chrom_end: iv.end,
      value,
    })
  }
  out
}

///|
/// Strand strings from a GRanges (one per interval).
pub fn bf_granges_strands(gr : GRanges) -> Array[String] {
  let out : Array[String] = Array(capacity=gr.strands.length())
  for s in gr.strands {
    out.push(bf_strand_to_string(s))
  }
  out
}
