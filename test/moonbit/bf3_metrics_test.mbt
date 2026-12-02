///|
/// Regression tests for bf3_metrics.mbt.

///|
test "bf3_frac_genome_covered: merged coverage over genome size" {
  let intervals = [("chr1", 0, 10), ("chr1", 5, 15)]
  let frac = @src.bf3_frac_genome_covered(intervals, [("chr1", 100)])
  assert_true((frac - 0.15).abs() < 0.000001)
  let empty = @src.bf3_frac_genome_covered([], [("chr1", 100)])
  assert_true(empty.abs() < 0.000001)
}

///|
test "bf3_interval_density: clipped covered fraction" {
  let intervals = [(0, 10), (5, 15)]
  let d = @src.bf3_interval_density(intervals, 0, 100)
  assert_true((d - 0.2).abs() < 0.000001)
  let clipped = @src.bf3_interval_density([(-10, 20)], 0, 100)
  assert_true((clipped - 0.2).abs() < 0.000001)
  let empty = @src.bf3_interval_density([], 0, 100)
  assert_true(empty.abs() < 0.000001)
}

///|
test "bf3_bounds: overall min start and max end" {
  let bounds = @src.bf3_bounds([("chr2", 5, 20), ("chr1", 0, 10)])
  match bounds {
    Some(b) => {
      assert_eq(b.0, "chr1")
      assert_eq(b.1, 0)
      assert_eq(b.2, 20)
    }
    None => assert_true(false)
  }
  assert_true(@src.bf3_bounds([]) is None)
}

///|
test "bf3_gap_lengths: gaps between sorted adjacent intervals" {
  let gaps = @src.bf3_gap_lengths([
    ("chr1", 0, 10),
    ("chr1", 15, 20),
    ("chr1", 20, 30),
    ("chr2", 0, 5),
  ])
  assert_eq(gaps.length(), 1)
  assert_eq(gaps[0].0, "chr1")
  assert_eq(gaps[0].1, 5)
}

///|
test "bf3_length_distribution: summary statistics" {
  let stats = @src.bf3_length_distribution([
    ("chr1", 0, 10),
    ("chr1", 20, 40),
    ("chr1", 50, 80),
  ])
  assert_eq(stats.count, 3)
  assert_eq(stats.total_length, 60)
  assert_true((stats.mean_length - 20.0).abs() < 0.000001)
  assert_eq(stats.min_length, 10)
  assert_eq(stats.max_length, 30)
  assert_true((stats.median_length - 20.0).abs() < 0.000001)
  assert_true((stats.q25 - 10.0).abs() < 0.000001)
  assert_true((stats.q75 - 30.0).abs() < 0.000001)
}

///|
test "bf3_length_distribution: empty input" {
  let stats = @src.bf3_length_distribution([])
  assert_eq(stats.count, 0)
  assert_eq(stats.total_length, 0)
  assert_true(stats.mean_length.abs() < 0.000001)
}
