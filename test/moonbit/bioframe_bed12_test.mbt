///|
/// Tests for BED12 blocks, tile full_shift, and bisect tolerance.

///|
test "bf_bed12_expand: block sizes and relative starts" {
  let blocks = @src.bf_bed12_expand("chr1", 100, [10, 20], [0, 50])
  assert_eq(blocks.length(), 2)
  assert_eq(blocks[0].start, 100)
  assert_eq(blocks[0].end, 110)
  assert_eq(blocks[1].start, 150)
  assert_eq(blocks[1].end, 170)
}

///|
test "bf_bed12_fold: round-trip and filtering" {
  let blocks = @src.bf_bed12_expand("chr1", 100, [10, 20], [0, 50])
  let (sizes, starts) = @src.bf_bed12_fold("chr1", 100, blocks)
  assert_eq(sizes.length(), 2)
  assert_eq(sizes[0], 10)
  assert_eq(sizes[1], 20)
  assert_eq(starts[0], 0)
  assert_eq(starts[1], 50)
  let mixed = [
    @src.BedInterval::new("chr1", 150, 170),
    @src.BedInterval::new("chr1", 100, 110),
    @src.BedInterval::new("chr2", 0, 5),
  ]
  let (s2, st2) = @src.bf_bed12_fold("chr1", 100, mixed)
  assert_eq(s2.length(), 2)
  assert_eq(st2[0], 0)
  assert_eq(st2[1], 50)
}

///|
test "bf_tile: full_shift backs up the final partial tile" {
  let cs = @src.bf_make_chromsizes([("chr1", 100)])
  let out = @src.bf_tile(cs, tile_size=30, step=30, full_shift=true)
  assert_eq(out.length(), 4)
  assert_eq(out[0].start, 0)
  assert_eq(out[1].start, 30)
  assert_eq(out[2].start, 60)
  assert_eq(out[3].start, 70)
  assert_eq(out[3].end, 100)
}

///|
test "bf_tile: full_shift on a short chromosome keeps one tile" {
  let cs = @src.bf_make_chromsizes([("chr1", 20)])
  let out = @src.bf_tile(cs, tile_size=30, full_shift=true)
  assert_eq(out.length(), 1)
  assert_eq(out[0].start, 0)
  assert_eq(out[0].end, 20)
}

///|
test "bf_bisect_tolerance: ignores breakpoints near endpoints" {
  let ivs = [@src.BedInterval::new("chr1", 0, 100)]
  let near = @src.bf_bisect_tolerance(ivs, [("chr1", 5)], 5)
  assert_eq(near.length(), 1)
  assert_eq(near[0].start, 0)
  assert_eq(near[0].end, 100)
  let middle = @src.bf_bisect_tolerance(ivs, [("chr1", 50)], 5)
  assert_eq(middle.length(), 2)
  assert_eq(middle[0].end, 50)
  assert_eq(middle[1].start, 50)
}
