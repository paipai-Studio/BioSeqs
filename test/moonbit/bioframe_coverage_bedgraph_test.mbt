///|
/// Tests for sparse coverage (bedGraph) from bioframe_coverage.mbt.

///|
test "bf_coverage_bedgraph: empty input" {
  let out = @src.bf_coverage_bedgraph([])
  assert_eq(out.length(), 0)
}

///|
test "bf_coverage_bedgraph: overlapping intervals produce depth layers" {
  let intervals = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 5, 15),
  ]
  let out = @src.bf_coverage_bedgraph(intervals)
  assert_eq(out.length(), 3)
  assert_eq(out[0].start, 0)
  assert_eq(out[0].end_, 5)
  assert_eq(out[0].depth, 1)
  assert_eq(out[1].start, 5)
  assert_eq(out[1].end_, 10)
  assert_eq(out[1].depth, 2)
  assert_eq(out[2].start, 10)
  assert_eq(out[2].end_, 15)
  assert_eq(out[2].depth, 1)
}

///|
test "bf_coverage_bedgraph: adjacent equal-depth segments coalesce" {
  let intervals = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 10, 20),
  ]
  let out = @src.bf_coverage_bedgraph(intervals)
  assert_eq(out.length(), 1)
  assert_eq(out[0].start, 0)
  assert_eq(out[0].end_, 20)
  assert_eq(out[0].depth, 1)
}

///|
test "bf_coverage_bedgraph: chromosomes are isolated and sorted" {
  let intervals = [
    @src.BedInterval::new("chr2", 0, 5),
    @src.BedInterval::new("chr1", 10, 20),
  ]
  let out = @src.bf_coverage_bedgraph(intervals)
  assert_eq(out.length(), 2)
  assert_eq(out[0].chrom, "chr1")
  assert_eq(out[0].start, 10)
  assert_eq(out[0].depth, 1)
  assert_eq(out[1].chrom, "chr2")
}

///|
test "bf_coverage_bedgraph: malformed intervals are ignored" {
  let intervals = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 20, 10),
    @src.BedInterval::new("", 0, 5),
    @src.BedInterval::new("chr1", -2, 5),
    @src.BedInterval::new("chr1", 7, 7),
  ]
  let out = @src.bf_coverage_bedgraph(intervals)
  assert_eq(out.length(), 1)
  assert_eq(out[0].start, 0)
  assert_eq(out[0].end_, 10)
  assert_eq(out[0].depth, 1)
}

///|
test "bf_coverage_bedgraph: bounds clamp and drop unknown chromosomes" {
  let intervals = [
    @src.BedInterval::new("chr1", 0, 120),
    @src.BedInterval::new("chrX", 0, 5),
  ]
  let out = @src.bf_coverage_bedgraph(intervals, bounds=[("chr1", 100)])
  assert_eq(out.length(), 1)
  assert_eq(out[0].start, 0)
  assert_eq(out[0].end_, 100)
}

///|
test "bf_coverage_bedgraph_text: tab-separated bedGraph" {
  let out = @src.bf_coverage_bedgraph([@src.BedInterval::new("chr1", 0, 10)])
  let text = @src.bf_coverage_bedgraph_text(out)
  assert_eq(text, "chr1\t0\t10\t1\n")
}

///|
test "bf_coverage_bedgraph matches per-base signal" {
  let intervals = [
    @src.BedInterval::new("chr1", 2, 5),
    @src.BedInterval::new("chr1", 4, 8),
  ]
  let segments = @src.bf_coverage_bedgraph(intervals)
  let track = @src.bf_coverage_signal(intervals, chrom="chr1", region_end=10)
  let depth = Array::make(10, 0)
  for seg in segments {
    for pos = seg.start; pos < seg.end_; pos = pos + 1 {
      depth[pos] = depth[pos] + seg.depth
    }
  }
  assert_eq(depth.length(), track.signal.length())
  for i = 0; i < depth.length(); i = i + 1 {
    assert_eq(depth[i], track.signal[i])
  }
}
