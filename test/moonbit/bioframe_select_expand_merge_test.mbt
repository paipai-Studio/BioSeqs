///|
/// Tests for select_region/select_range, expand side, and merge min_dist.

///|
test "bf_select_region: samtools-style region (1-based input)" {
  let intervals = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 50, 60),
    @src.BedInterval::new("chr2", 0, 10),
  ]
  let first = @src.bf_select_region(intervals, "chr1:1-5")
  assert_eq(first.length(), 1)
  assert_eq(first[0].start, 0)
  let second = @src.bf_select_region(intervals, "chr1:50-55")
  assert_eq(second.length(), 1)
  assert_eq(second[0].start, 50)
  let whole = @src.bf_select_region(intervals, "chr2")
  assert_eq(whole.length(), 1)
  assert_eq(whole[0].chrom, "chr2")
}

///|
test "bf_select_range: half-open overlap window" {
  let intervals = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 50, 60),
  ]
  let out = @src.bf_select_range(intervals, "chr1", 5, 55)
  assert_eq(out.length(), 2)
  let empty = @src.bf_select_range(intervals, "chr1", 60, 100)
  assert_eq(empty.length(), 0)
}

///|
test "bf_expand: side controls left/right padding" {
  let intervals = [@src.BedInterval::new("chr1", 10, 20)]
  let both = @src.bf_expand(intervals, 5)
  assert_eq(both[0].start, 5)
  assert_eq(both[0].end, 25)
  let left = @src.bf_expand(intervals, 5, side="left")
  assert_eq(left[0].start, 5)
  assert_eq(left[0].end, 20)
  let right = @src.bf_expand(intervals, 5, side="right")
  assert_eq(right[0].start, 10)
  assert_eq(right[0].end, 25)
  let clamped = @src.bf_expand(intervals, 5, chromsizes=[("chr1", 22)])
  assert_eq(clamped[0].start, 5)
  assert_eq(clamped[0].end, 22)
}

///|
test "bf_merge: min_dist overrides gap and supports how" {
  let intervals = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 12, 20),
    @src.BedInterval::new("chr1", 30, 40),
  ]
  let plain = @src.bf_merge(intervals)
  assert_eq(plain.length(), 3)
  let near = @src.bf_merge(intervals, min_dist=2)
  assert_eq(near.length(), 2)
  assert_eq(near[0].start, 0)
  assert_eq(near[0].end, 20)
  assert_eq(near[0].n_merged, 2)
  let gap_style = @src.bf_merge(intervals, gap=2)
  assert_eq(gap_style.length(), 2)
  let overridden = @src.bf_merge(intervals, gap=5, min_dist=0)
  assert_eq(overridden.length(), 3)
  let outer = @src.bf_merge(intervals, min_dist=2, how="outer")
  assert_eq(outer.length(), 2)
  assert_eq(outer[0].sources.length(), 2)
  assert_eq(outer[0].sources[0], 0)
  assert_eq(outer[0].sources[1], 1)
  assert_eq(outer[1].sources[0], 2)
  let inner_sources = @src.bf_merge(intervals, min_dist=2)
  assert_eq(inner_sources[0].sources.length(), 0)
}
