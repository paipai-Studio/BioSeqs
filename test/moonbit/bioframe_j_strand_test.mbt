///|
/// Tests for strand-aware closest, 0-based region selection, and strand-aware
/// expansion.

///|
test "bf_closest_k: strand-aware upstream flips for minus query" {
  let query = [@src.BedInterval::new("chr1", 10, 20)]
  let subject = [
    @src.BedInterval::new("chr1", 0, 5),
    @src.BedInterval::new("chr1", 25, 30),
  ]
  let neg = @src.bf_closest_k(
    query,
    subject,
    k=1,
    direction="upstream",
    use_strand=true,
    strands=["-"],
  )
  assert_eq(neg[0].hits[0].0.start, 25)
  assert_eq(neg[0].hits[0].1, 5)
  let pos = @src.bf_closest_k(
    query,
    subject,
    k=1,
    direction="upstream",
    use_strand=false,
  )
  assert_eq(pos[0].hits[0].0.start, 0)
}

///|
test "bf_closest_k_distances: strand-aware distance" {
  let query = [@src.BedInterval::new("chr1", 10, 20)]
  let subject = [
    @src.BedInterval::new("chr1", 0, 5),
    @src.BedInterval::new("chr1", 25, 30),
  ]
  let neg = @src.bf_closest_k_distances(
    query,
    subject,
    k=1,
    direction="upstream",
    use_strand=true,
    strands=["-"],
  )
  assert_eq(neg[0][0], 5)
}

///|
test "bf_select_region: 0-based coordinates" {
  let intervals = [
    @src.BedInterval::new("chr1", 99, 100),
    @src.BedInterval::new("chr1", 100, 110),
  ]
  let one_based = @src.bf_select_region(intervals, "chr1:100-200")
  assert_eq(one_based.length(), 2)
  let zero_based = @src.bf_select_region(
    intervals,
    "chr1:100-200",
    coords="0-based",
  )
  assert_eq(zero_based.length(), 1)
  assert_eq(zero_based[0].start, 100)
}

///|
test "bf_expand: strand-aware left side flips for minus" {
  let intervals = [@src.BedInterval::new("chr1", 10, 20)]
  let neg = @src.bf_expand(intervals, 5, side="left", use_strand=true, strands=[
    "-",
  ])
  assert_eq(neg[0].start, 10)
  assert_eq(neg[0].end, 25)
  let pos = @src.bf_expand(intervals, 5, side="left", use_strand=false)
  assert_eq(pos[0].start, 5)
  assert_eq(pos[0].end, 20)
}
