///|
/// Tests for BEDPE expand / coverage / merge.

///|
test "bf_pairs_expand: both anchors pad and clamp" {
  let pairs = [@src.BedpePair::new("chr1", 10, 20, "chr1", 100, 110)]
  let out = @src.bf_pairs_expand(pairs, 5)
  assert_eq(out.length(), 1)
  assert_eq(out[0].start1, 5)
  assert_eq(out[0].end1, 25)
  assert_eq(out[0].start2, 95)
  assert_eq(out[0].end2, 115)
  let clamped = @src.bf_pairs_expand(pairs, 5, chromsizes=[("chr1", 105)])
  assert_eq(clamped[0].end1, 25)
  assert_eq(clamped[0].end2, 105)
}

///|
test "bf_pairs_coverage: per-anchor coverage" {
  let pairs = [@src.BedpePair::new("chr1", 10, 20, "chr1", 100, 110)]
  let intervals = [
    @src.BedInterval::new("chr1", 0, 15),
    @src.BedInterval::new("chr1", 100, 105),
  ]
  let cov = @src.bf_pairs_coverage(pairs, intervals)
  assert_eq(cov.length(), 1)
  assert_eq(cov[0].0, 5)
  assert_eq(cov[0].1, 5)
}

///|
test "bf_pairs_merge: merges pairs when both anchors are near" {
  let p1 = @src.BedpePair::new("chr1", 0, 10, "chr1", 100, 110)
  let p2 = @src.BedpePair::new("chr1", 5, 15, "chr1", 105, 115)
  let p3 = @src.BedpePair::new("chr1", 50, 60, "chr1", 200, 210)
  let out = @src.bf_pairs_merge([p1, p2, p3])
  assert_eq(out.length(), 2)
  assert_eq(out[0].start1, 0)
  assert_eq(out[0].end1, 15)
  assert_eq(out[0].start2, 100)
  assert_eq(out[0].end2, 115)
  assert_eq(out[1].start1, 50)
}

///|
test "bf_pairs_merge: different chromosomes stay separate" {
  let p1 = @src.BedpePair::new("chr1", 0, 10, "chr1", 100, 110)
  let p2 = @src.BedpePair::new("chr2", 5, 15, "chr1", 105, 115)
  let out = @src.bf_pairs_merge([p1, p2])
  assert_eq(out.length(), 2)
}
