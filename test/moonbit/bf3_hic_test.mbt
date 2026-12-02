///|
/// Regression tests for bf3_hic_intervals.mbt.

///|
test "bf3_interval: constructor defaults" {
  let iv = @src.bf3_interval("chr1", 10, 20)
  assert_eq(iv.chrom, "chr1")
  assert_eq(iv.start, 10)
  assert_eq(iv.end_, 20)
  assert_eq(iv.strand, ".")
}

///|
test "bf3_arrows: upper and lower triangle directions" {
  let pixels = [("chr1", 100, 200, 5.0), ("chr1", 300, 200, 2.0)]
  let arrows = @src.bf3_arrows(pixels, 50)
  assert_eq(arrows.length(), 2)
  assert_eq(arrows[0].start, 100)
  assert_eq(arrows[0].end_, 250)
  assert_eq(arrows[0].direction, "up")
  assert_true((arrows[0].score - 5.0).abs() < 0.000001)
  assert_eq(arrows[1].start, 200)
  assert_eq(arrows[1].end_, 350)
  assert_eq(arrows[1].direction, "down")
}

///|
test "bf3_stripes: row and column anchoring" {
  let pixels = [("chr1", 100, 200, 5.0)]
  let row = @src.bf3_stripes(pixels, 50, "row")
  assert_eq(row[0].start, 200)
  assert_eq(row[0].end_, 250)
  assert_eq(row[0].stripe_type, "row")
  assert_eq(row[0].anchor, 100)
  let col = @src.bf3_stripes(pixels, 50, "column")
  assert_eq(col[0].start, 100)
  assert_eq(col[0].end_, 150)
  assert_eq(col[0].stripe_type, "column")
  assert_eq(col[0].anchor, 200)
}

///|
test "bf3_dots: threshold filters pixels" {
  let pixels = [("chr1", 100, 200, 5.0), ("chr1", 300, 400, 1.0)]
  let dots = @src.bf3_dots(pixels, 2.0)
  assert_eq(dots.length(), 1)
  assert_eq(dots[0].pos, 150)
  assert_true((dots[0].score - 5.0).abs() < 0.000001)
  assert_true(dots[0].is_significant)
}

///|
test "bf3_insulation_score: contact crossing a bin boundary" {
  let scores = @src.bf3_insulation_score([(0, 1, 2.0)], 40, 10, 1)
  assert_eq(scores.length(), 4)
  assert_true(scores[0].1.abs() < 0.000001)
  assert_true((scores[1].1 - 2.0).abs() < 0.000001)
  assert_true(scores[2].1.abs() < 0.000001)
}

///|
test "bf3_boundary_calling: detects a deep local minimum" {
  let insulation = [(0, 5.0), (10, 1.0), (20, 5.0)]
  let boundaries = @src.bf3_boundary_calling(insulation, 2.0, 1)
  assert_eq(boundaries.length(), 1)
  assert_eq(boundaries[0].pos, 10)
  assert_true((boundaries[0].strength - 4.0).abs() < 0.000001)
  let intervals = @src.bf3_boundaries_to_intervals(boundaries, "chr1", 5)
  assert_eq(intervals.length(), 1)
  assert_eq(intervals[0].start, 10)
  assert_eq(intervals[0].end_, 15)
  assert_eq(intervals[0].name, "boundary")
}
