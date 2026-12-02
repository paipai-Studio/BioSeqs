///|
/// Regression tests for bf3_strand.mbt.

///|
test "bf3_strand_aware_overlap: same-strand pairs only, dot excluded" {
  let a = [("chr1", 0, 10, "+"), ("chr1", 0, 10, "-"), ("chr1", 0, 10, ".")]
  let b = [("chr1", 5, 15, "+"), ("chr1", 5, 15, "-")]
  let pairs = @src.bf3_strand_aware_overlap(a, b)
  assert_eq(pairs.length(), 2)
  assert_eq(pairs[0].0, 0)
  assert_eq(pairs[0].1, 0)
  assert_eq(pairs[0].2, 5)
  assert_eq(pairs[1].0, 1)
  assert_eq(pairs[1].1, 1)
  assert_eq(pairs[1].2, 5)
}

///|
test "bf3_strand_aware_overlap_count: per-A counts" {
  let a = [("chr1", 0, 10, "+"), ("chr1", 0, 10, "-"), ("chr1", 0, 10, ".")]
  let b = [("chr1", 5, 15, "+"), ("chr1", 5, 15, "-"), ("chr1", 5, 15, "+")]
  let counts = @src.bf3_strand_aware_overlap_count(a, b)
  assert_eq(counts.length(), 3)
  assert_eq(counts[0].0, 0)
  assert_eq(counts[0].1, 2)
  assert_eq(counts[1].1, 1)
  assert_eq(counts[2].1, 0)
}

///|
test "bf3_score_weighted_coverage: step function" {
  let signal = @src.bf3_score_weighted_coverage([("chr1", 0, 10, 2.0)], 100)
  assert_eq(signal.length(), 2)
  assert_eq(signal[0].0, 0)
  assert_true((signal[0].1 - 2.0).abs() < 0.000001)
  assert_eq(signal[1].0, 10)
  assert_true(signal[1].1.abs() < 0.000001)
}

///|
test "bf3_score_weighted_coverage_regions: bedGraph-like output" {
  let regions = @src.bf3_score_weighted_coverage_regions(
    [("chr1", 0, 10, 2.0)],
    "chr1",
    100,
  )
  assert_eq(regions.length(), 1)
  assert_eq(regions[0].0, "chr1")
  assert_eq(regions[0].1, 0)
  assert_eq(regions[0].2, 10)
  assert_true((regions[0].3 - 2.0).abs() < 0.000001)
}
