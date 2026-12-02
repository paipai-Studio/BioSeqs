///|
/// Tests for bioframe_union.mbt (bf_union + bf_overlap_nonreciprocal).

///|
test "bf_union: outer marks sources and splits at boundaries" {
  let a = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 20, 30),
  ]
  let b = [
    @src.BedInterval::new("chr1", 5, 15),
    @src.BedInterval::new("chr1", 40, 50),
  ]
  let out = @src.bf_union(a, b)
  assert_eq(out.length(), 5)
  assert_eq(out[0].start, 0)
  assert_eq(out[0].end, 5)
  assert_eq(out[0].source, "a")
  assert_eq(out[1].start, 5)
  assert_eq(out[1].end, 10)
  assert_eq(out[1].source, "ab")
  assert_eq(out[2].start, 10)
  assert_eq(out[2].end, 15)
  assert_eq(out[2].source, "b")
  assert_eq(out[3].start, 20)
  assert_eq(out[3].end, 30)
  assert_eq(out[3].source, "a")
  assert_eq(out[4].start, 40)
  assert_eq(out[4].end, 50)
  assert_eq(out[4].source, "b")
}

///|
test "bf_union: inner only intersection" {
  let a = [@src.BedInterval::new("chr1", 0, 10)]
  let b = [@src.BedInterval::new("chr1", 5, 15)]
  let out = @src.bf_union(a, b, how="inner")
  assert_eq(out.length(), 1)
  assert_eq(out[0].start, 5)
  assert_eq(out[0].end, 10)
  assert_eq(out[0].source, "ab")
}

///|
test "bf_union: left and right keep one side" {
  let a = [@src.BedInterval::new("chr1", 0, 10)]
  let b = [@src.BedInterval::new("chr1", 5, 15)]
  let left = @src.bf_union(a, b, how="left")
  assert_eq(left.length(), 2)
  assert_eq(left[0].source, "a")
  assert_eq(left[1].source, "ab")
  let right = @src.bf_union(a, b, how="right")
  assert_eq(right.length(), 2)
  assert_eq(right[0].source, "ab")
  assert_eq(right[1].source, "b")
}

///|
test "bf_union: adjacent same-source segments coalesce" {
  let a = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 10, 20),
  ]
  let out = @src.bf_union(a, [])
  assert_eq(out.length(), 1)
  assert_eq(out[0].start, 0)
  assert_eq(out[0].end, 20)
  assert_eq(out[0].source, "a")
}

///|
test "bf_union: chromosomes are isolated" {
  let a = [@src.BedInterval::new("chr2", 0, 10)]
  let b = [@src.BedInterval::new("chr1", 0, 10)]
  let out = @src.bf_union(a, b)
  assert_eq(out.length(), 2)
  assert_eq(out[0].chrom, "chr1")
  assert_eq(out[0].source, "b")
  assert_eq(out[1].chrom, "chr2")
  assert_eq(out[1].source, "a")
}

///|
test "bf_overlap_nonreciprocal: query keeps one B per A" {
  let a = [@src.BedInterval::new("chr1", 0, 100)]
  let b = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 20, 30),
  ]
  let out = @src.bf_overlap_nonreciprocal(a, b)
  assert_eq(out.length(), 1)
  assert_eq(out[0].0, 0)
  assert_eq(out[0].1, 0)
}

///|
test "bf_overlap_nonreciprocal: subject keeps one A per B" {
  let a = [@src.BedInterval::new("chr1", 0, 100)]
  let b = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 20, 30),
  ]
  let out = @src.bf_overlap_nonreciprocal(a, b, keep="subject")
  assert_eq(out.length(), 2)
  assert_eq(out[0].0, 0)
  assert_eq(out[0].1, 0)
  assert_eq(out[1].0, 0)
  assert_eq(out[1].1, 1)
}

///|
test "bf_overlap_nonreciprocal: mutual keeps only first-match pairs" {
  let a = [
    @src.BedInterval::new("chr1", 0, 100),
    @src.BedInterval::new("chr1", 20, 30),
  ]
  let b = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 20, 30),
  ]
  let out = @src.bf_overlap_nonreciprocal(a, b, keep="mutual")
  assert_eq(out.length(), 1)
  assert_eq(out[0].0, 0)
  assert_eq(out[0].1, 0)
}
