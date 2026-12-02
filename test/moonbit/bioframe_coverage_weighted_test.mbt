///|
/// Tests for coverage return_input/weights and count_overlaps return_index/weights.

///|
test "bf_coverage_with_input: pairs each A interval with coverage" {
  let a = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 20, 30),
  ]
  let b = [
    @src.BedInterval::new("chr1", 0, 3),
    @src.BedInterval::new("chr1", 2, 5),
  ]
  let out = @src.bf_coverage_with_input(a, b)
  assert_eq(out.length(), 2)
  assert_eq(out[0].0.start, 0)
  assert_eq(out[0].1, 5)
  assert_eq(out[1].0.start, 20)
  assert_eq(out[1].1, 0)
}

///|
test "bf_coverage_weighted: overlap length times weight" {
  let a = [@src.BedInterval::new("chr1", 0, 10)]
  let b = [
    @src.BedInterval::new("chr1", 0, 3),
    @src.BedInterval::new("chr1", 2, 5),
  ]
  let weighted = @src.bf_coverage_weighted(a, b, weights=[2.0, 3.0])
  assert_eq(weighted.length(), 1)
  assert_true((weighted[0] - 15.0).abs() < 0.000001)
  let same_weight = @src.bf_coverage_weighted(a, b, weights=[2.0, 2.0])
  assert_true((same_weight[0] - 10.0).abs() < 0.000001)
  let plain = @src.bf_coverage_weighted(a, b)
  assert_true((plain[0] - 5.0).abs() < 0.000001)
  let mismatch = @src.bf_coverage_weighted(a, b, weights=[2.0])
  assert_true((mismatch[0] - 5.0).abs() < 0.000001)
}

///|
test "bf_overlap_indices: returns B indices per A" {
  let a = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 20, 30),
  ]
  let b = [
    @src.BedInterval::new("chr1", 0, 2),
    @src.BedInterval::new("chr1", 5, 15),
  ]
  let idx = @src.bf_overlap_indices(a, b)
  assert_eq(idx.length(), 2)
  assert_eq(idx[0].length(), 2)
  assert_eq(idx[0][0], 0)
  assert_eq(idx[0][1], 1)
  assert_eq(idx[1].length(), 0)
  let within = @src.bf_overlap_indices(a, b, mode="within")
  assert_eq(within[0].length(), 1)
  assert_eq(within[0][0], 0)
}

///|
test "bf_count_overlaps_weighted: sums matching weights" {
  let a = [@src.BedInterval::new("chr1", 0, 10)]
  let b = [
    @src.BedInterval::new("chr1", 0, 2),
    @src.BedInterval::new("chr1", 5, 15),
  ]
  let weighted = @src.bf_count_overlaps_weighted(a, b, weights=[1.5, 2.5])
  assert_true((weighted[0] - 4.0).abs() < 0.000001)
  let plain = @src.bf_count_overlaps_weighted(a, b)
  assert_true((plain[0] - 2.0).abs() < 0.000001)
}

///|
test "bf_coverage_weighted: max/min/mean across overlapping weights" {
  let a = [@src.BedInterval::new("chr1", 0, 10)]
  let b = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 0, 10),
  ]
  let sum = @src.bf_coverage_weighted(a, b, weights=[1.0, 3.0])
  assert_true((sum[0] - 40.0).abs() < 0.000001)
  let max = @src.bf_coverage_weighted(
    a,
    b,
    weights=[1.0, 3.0],
    weight_mode="max",
  )
  assert_true((max[0] - 30.0).abs() < 0.000001)
  let min = @src.bf_coverage_weighted(
    a,
    b,
    weights=[1.0, 3.0],
    weight_mode="min",
  )
  assert_true((min[0] - 10.0).abs() < 0.000001)
  let mean = @src.bf_coverage_weighted(
    a,
    b,
    weights=[1.0, 3.0],
    weight_mode="mean",
  )
  assert_true((mean[0] - 20.0).abs() < 0.000001)
}

///|
test "bf_coverage_weighted: partial overlap max/min/mean" {
  let a = [@src.BedInterval::new("chr1", 0, 20)]
  let b = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 5, 15),
  ]
  let max = @src.bf_coverage_weighted(
    a,
    b,
    weights=[1.0, 3.0],
    weight_mode="max",
  )
  assert_true((max[0] - 35.0).abs() < 0.000001)
  let min = @src.bf_coverage_weighted(
    a,
    b,
    weights=[1.0, 3.0],
    weight_mode="min",
  )
  assert_true((min[0] - 25.0).abs() < 0.000001)
  let mean = @src.bf_coverage_weighted(
    a,
    b,
    weights=[1.0, 3.0],
    weight_mode="mean",
  )
  assert_true((mean[0] - 30.0).abs() < 0.000001)
}
