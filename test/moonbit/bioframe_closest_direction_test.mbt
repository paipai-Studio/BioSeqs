///|
/// Tests for closest direction / ignore options.

///|
test "bf_closest_k: direction and ignore filters" {
  let query = [@src.BedInterval::new("chr1", 10, 20)]
  let subject = [
    @src.BedInterval::new("chr1", 0, 5),
    @src.BedInterval::new("chr1", 12, 15),
    @src.BedInterval::new("chr1", 25, 30),
    @src.BedInterval::new("chr1", 6, 9),
    @src.BedInterval::new("chr1", 20, 23),
  ]
  let both = @src.bf_closest_k(query, subject, k=1)
  assert_eq(both[0].hits[0].0.start, 12)
  assert_eq(both[0].hits[0].1, 0)

  let up = @src.bf_closest_k(query, subject, k=1, direction="upstream")
  assert_eq(up[0].hits[0].0.start, 6)
  assert_eq(up[0].hits[0].1, 1)

  let down = @src.bf_closest_k(query, subject, k=1, direction="downstream")
  assert_eq(down[0].hits[0].0.start, 20)
  assert_eq(down[0].hits[0].1, 0)

  let no_up = @src.bf_closest_k(query, subject, k=2, ignore_upstream=true)
  assert_eq(no_up[0].hits.length(), 2)
  assert_eq(no_up[0].hits[0].0.start, 12)
  assert_eq(no_up[0].hits[1].0.start, 20)

  let no_down = @src.bf_closest_k(query, subject, k=2, ignore_downstream=true)
  assert_eq(no_down[0].hits.length(), 2)
  assert_eq(no_down[0].hits[0].0.start, 12)
  assert_eq(no_down[0].hits[1].0.start, 6)

  let up2 = @src.bf_closest_k(query, subject, k=2, direction="up")
  assert_eq(up2[0].hits.length(), 2)
  assert_eq(up2[0].hits[0].0.start, 6)
  assert_eq(up2[0].hits[1].0.start, 0)
}

///|
test "bf_closest_k: both directions ignored yields no hits" {
  let query = [@src.BedInterval::new("chr1", 10, 20)]
  let subject = [@src.BedInterval::new("chr1", 0, 5)]
  let none = @src.bf_closest_k(
    query,
    subject,
    ignore_upstream=true,
    ignore_downstream=true,
  )
  assert_eq(none[0].hits.length(), 0)
}

///|
test "bf_closest_k_distances: direction is forwarded" {
  let query = [@src.BedInterval::new("chr1", 10, 20)]
  let subject = [
    @src.BedInterval::new("chr1", 0, 5),
    @src.BedInterval::new("chr1", 25, 30),
  ]
  let down = @src.bf_closest_k_distances(
    query,
    subject,
    k=1,
    direction="downstream",
  )
  assert_eq(down.length(), 1)
  assert_eq(down[0].length(), 1)
  assert_eq(down[0][0], 5)
  let up = @src.bf_closest_k_distances(
    query,
    subject,
    k=1,
    direction="upstream",
  )
  assert_eq(up[0][0], 5)
}
