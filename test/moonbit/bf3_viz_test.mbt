///|
/// Regression tests for bf3_viz.mbt.

///|
test "bf3_pile: greedy row assignment" {
  let rows = @src.bf3_pile([
    ("chr1", 0, 10, "a"),
    ("chr1", 5, 15, "b"),
    ("chr1", 20, 30, "c"),
  ])
  assert_eq(rows.length(), 3)
  assert_eq(rows[0].name, "a")
  assert_eq(rows[0].row, 0)
  assert_eq(rows[1].name, "b")
  assert_eq(rows[1].row, 1)
  assert_eq(rows[2].name, "c")
  assert_eq(rows[2].row, 0)
}

///|
test "bf3_staircase: cumulative coverage steps and genome end" {
  let steps = @src.bf3_staircase([(2, 5), (4, 8)], 10)
  assert_eq(steps.length(), 5)
  assert_eq(steps[0].pos, 2)
  assert_true((steps[0].value - 1.0).abs() < 0.000001)
  assert_eq(steps[0].step_type, "up")
  assert_true((steps[1].value - 2.0).abs() < 0.000001)
  assert_true((steps[2].value - 1.0).abs() < 0.000001)
  assert_true(steps[3].value.abs() < 0.000001)
  assert_eq(steps[4].pos, 10)
  assert_true(steps[4].value.abs() < 0.000001)
}

///|
test "bf3_snap_to_grid: floor start and ceil end" {
  let out = @src.bf3_snap_to_grid([("chr1", 3, 12)], 5)
  assert_eq(out[0].1, 0)
  assert_eq(out[0].2, 15)
}

///|
test "bf3_midpoints: integer midpoint" {
  let mids = @src.bf3_midpoints([("chr1", 0, 10), ("chr1", 10, 15)])
  assert_eq(mids.length(), 2)
  assert_eq(mids[0].1, 5)
  assert_eq(mids[1].1, 12)
}

///|
test "bf3_midpoints_with_offset: fractional position floors" {
  let start = @src.bf3_midpoints_with_offset([("chr1", 0, 10)], 0.0)
  assert_eq(start[0].1, 0)
  let mid = @src.bf3_midpoints_with_offset([("chr1", 0, 10)], 0.5)
  assert_eq(mid[0].1, 5)
  let end = @src.bf3_midpoints_with_offset([("chr1", 0, 10)], 1.0)
  assert_eq(end[0].1, 10)
  let quarter = @src.bf3_midpoints_with_offset([("chr1", 0, 10)], 0.25)
  assert_eq(quarter[0].1, 2)
}
