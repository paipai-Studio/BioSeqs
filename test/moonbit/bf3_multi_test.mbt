///|
/// Regression tests for bf3_multi.mbt.

///|
test "bf3_multi_intersect: min_count filters regions" {
  let sets = [[("chr1", 0, 10)], [("chr1", 5, 15)]]
  let two = @src.bf3_multi_intersect(sets, 2)
  assert_eq(two.length(), 1)
  assert_eq(two[0].start, 5)
  assert_eq(two[0].end_, 10)
  assert_eq(two[0].count, 2)
  assert_eq(two[0].set_ids.length(), 2)
  let one = @src.bf3_multi_intersect(sets, 1)
  assert_eq(one.length(), 3)
}

///|
test "bf3_multi_union: tracks contributing sets" {
  let sets = [[("chr1", 0, 10)], [("chr1", 5, 15)]]
  let out = @src.bf3_multi_union(sets)
  assert_eq(out.length(), 3)
  assert_eq(out[0].start, 0)
  assert_eq(out[0].end_, 5)
  assert_eq(out[0].source_sets.length(), 1)
  assert_eq(out[1].start, 5)
  assert_eq(out[1].end_, 10)
  assert_eq(out[1].source_sets.length(), 2)
  assert_eq(out[2].start, 10)
  assert_eq(out[2].end_, 15)
  assert_eq(out[2].source_sets.length(), 1)
}

///|
test "bf3_multi_coverage: per-set depth vector" {
  let sets = [[("chr1", 0, 10)], [("chr1", 5, 15)]]
  let out = @src.bf3_multi_coverage(sets)
  assert_eq(out.length(), 3)
  assert_eq(out[0].start, 0)
  assert_eq(out[0].end_, 5)
  assert_eq(out[0].coverage[0], 1)
  assert_eq(out[0].coverage[1], 0)
  assert_eq(out[1].coverage[0], 1)
  assert_eq(out[1].coverage[1], 1)
  assert_eq(out[2].coverage[0], 0)
  assert_eq(out[2].coverage[1], 1)
}
