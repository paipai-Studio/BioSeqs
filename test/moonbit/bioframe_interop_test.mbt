///|
/// Tests for BedInterval ↔ GRanges/TidifiedGRanges/BEDPE/BedGraph conversions.

///|
test "bf_intervals_to_granges: round-trip coordinates and strands" {
  let ivs = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr2", 20, 30),
  ]
  let gr = @src.bf_intervals_to_granges(ivs, strands=["+", "-"])
  let strands = @src.bf_granges_strands(gr)
  assert_eq(strands.length(), 2)
  assert_eq(strands[0], "+")
  assert_eq(strands[1], "-")
  let back = @src.bf_granges_to_intervals(gr)
  assert_eq(back.length(), 2)
  assert_eq(back[0].chrom, "chr1")
  assert_eq(back[0].start, 0)
  assert_eq(back[0].end, 10)
  assert_eq(back[1].chrom, "chr2")
  assert_eq(back[1].start, 20)
}

///|
test "bf_intervals_to_tidified: round-trip" {
  let ivs = [@src.BedInterval::new("chr1", 5, 15)]
  let tgr = @src.bf_intervals_to_tidified(ivs, strands=["-"])
  assert_eq(tgr.strands[0], "-")
  let back = @src.bf_tidified_to_intervals(tgr)
  assert_eq(back.length(), 1)
  assert_eq(back[0].start, 5)
  assert_eq(back[0].end, 15)
}

///|
test "bf_bedpe_to_intervals: two anchors per pair" {
  let pairs = [@src.BedpePair::new("chr1", 0, 10, "chr1", 100, 110)]
  let ivs = @src.bf_bedpe_to_intervals(pairs)
  assert_eq(ivs.length(), 2)
  assert_eq(ivs[0].start, 0)
  assert_eq(ivs[1].start, 100)
}

///|
test "bf_bedgraph round-trip keeps values" {
  let ivs = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 10, 20),
  ]
  let records = @src.bf_intervals_to_bedgraph(ivs, values=[1.5, 2.5])
  assert_eq(records.length(), 2)
  let back = @src.bf_bedgraph_to_intervals(records)
  assert_eq(back.length(), 2)
  assert_eq(back[0].0.start, 0)
  assert_true((back[0].1 - 1.5).abs() < 0.000001)
  assert_true((back[1].1 - 2.5).abs() < 0.000001)
}
