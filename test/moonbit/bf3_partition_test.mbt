///|
/// Regression tests for bf3_partition.mbt.

///|
test "bf3_genomic_partition: remainder distributed to early parts" {
  let parts = @src.bf3_genomic_partition("chr1", 100, 3)
  assert_eq(parts.length(), 3)
  assert_eq(parts[0].1, 0)
  assert_eq(parts[0].2, 34)
  assert_eq(parts[1].1, 34)
  assert_eq(parts[1].2, 67)
  assert_eq(parts[2].1, 67)
  assert_eq(parts[2].2, 100)
  assert_eq(parts[0].3, 0)
  assert_eq(parts[2].3, 2)
}

///|
test "bf3_genomic_partition_multi: partitions across chromosomes" {
  let parts = @src.bf3_genomic_partition_multi([("chr1", 50), ("chr2", 50)], 2)
  assert_eq(parts.length(), 2)
  assert_eq(parts[0].0, "chr1")
  assert_eq(parts[0].1, 0)
  assert_eq(parts[0].2, 50)
  assert_eq(parts[1].0, "chr2")
  assert_eq(parts[1].3, 1)
}

///|
test "bf3_slide_windows: full and trailing partial windows" {
  let windows = @src.bf3_slide_windows("chr1", 100, 30, 40)
  assert_eq(windows.length(), 3)
  assert_eq(windows[0].start, 0)
  assert_eq(windows[0].end_, 30)
  assert_eq(windows[1].start, 40)
  assert_eq(windows[1].end_, 70)
  assert_eq(windows[2].start, 80)
  assert_eq(windows[2].end_, 100)
  assert_eq(windows[2].window_index, 2)
}

///|
test "bf3_cut_at_positions: only cuts inside the interval" {
  let out = @src.bf3_cut_at_positions([("chr1", 0, 100)], [
    ("chr1", 50),
    ("chr2", 10),
  ])
  assert_eq(out.length(), 2)
  assert_eq(out[0].1, 0)
  assert_eq(out[0].2, 50)
  assert_eq(out[1].1, 50)
  assert_eq(out[1].2, 100)
}

///|
test "bf3_split_at_boundaries: uses both boundary ends" {
  let out = @src.bf3_split_at_boundaries([("chr1", 0, 100)], [("chr1", 20, 60)])
  assert_eq(out.length(), 3)
  assert_eq(out[0].2, 20)
  assert_eq(out[1].1, 20)
  assert_eq(out[1].2, 60)
  assert_eq(out[2].1, 60)
}
