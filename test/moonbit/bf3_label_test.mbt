///|
/// Regression tests for bf3_label.mbt.

///|
test "bf3_label_overlap: flags intervals hitting others" {
  let labels = @src.bf3_label_overlap(
    [("chr1", 0, 10, "a", 1.0), ("chr1", 20, 30, "b", 2.0)],
    [("chr1", 5, 15)],
  )
  assert_eq(labels.length(), 2)
  assert_true(labels[0].is_overlapping)
  assert_true(!labels[1].is_overlapping)
  assert_eq(labels[0].name, "a")
}

///|
test "bf3_select_by_overlap_count: inclusive count bounds" {
  let intervals = [("chr1", 0, 10), ("chr1", 20, 30)]
  let others = [("chr1", 5, 15), ("chr1", 0, 2), ("chr1", 100, 110)]
  let only_two = @src.bf3_select_by_overlap_count(intervals, others, 2, 2)
  assert_eq(only_two.length(), 1)
  assert_eq(only_two[0].0, "chr1")
  assert_eq(only_two[0].3, 2)
  let one_to_three = @src.bf3_select_by_overlap_count(intervals, others, 1, 3)
  assert_eq(one_to_three.length(), 1)
  assert_eq(one_to_three[0].1, 0)
}

///|
test "bf3_mask / bf3_unmask: reason and filtering" {
  let masked = @src.bf3_mask(
    [("chr1", 0, 10), ("chr1", 20, 30)],
    [("chr1", 5, 15)],
    "blacklist",
  )
  assert_eq(masked.length(), 2)
  assert_true(masked[0].is_masked)
  assert_eq(masked[0].mask_reason, "blacklist")
  assert_true(!masked[1].is_masked)
  assert_eq(masked[1].mask_reason, "")
  let kept = @src.bf3_unmask(masked)
  assert_eq(kept.length(), 1)
  assert_eq(kept[0].1, 20)
  let filtered = @src.bf3_filter_masked(masked)
  assert_eq(filtered.length(), 1)
}

///|
test "bf3_rank_by_score: descending and ascending ranks" {
  let intervals = [
    ("chr1", 0, 10, 1.0),
    ("chr1", 20, 30, 3.0),
    ("chr1", 40, 50, 2.0),
  ]
  let desc = @src.bf3_rank_by_score(intervals, false)
  assert_eq(desc.length(), 3)
  assert_eq(desc[0].rank, 1)
  assert_true((desc[0].score - 3.0).abs() < 0.000001)
  assert_eq(desc[1].rank, 2)
  assert_eq(desc[2].rank, 3)
  assert_true((desc[0].percentile - 66.666666).abs() < 0.001)
  let asc = @src.bf3_rank_by_score(intervals, true)
  assert_true((asc[0].score - 1.0).abs() < 0.000001)
  assert_eq(asc[0].rank, 1)
}
