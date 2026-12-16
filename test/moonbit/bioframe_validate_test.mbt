///|
/// Tests for the coordinate validation layer and index filtering.

///|
test "bf_check_intervals: empty input has no errors" {
  let errors = @src.bf_check_intervals([])
  assert_eq(errors.length(), 0)
}

///|
test "bf_check_intervals: reports structural coordinate errors" {
  let intervals = [
    @src.BedInterval::new("", 0, 10),
    @src.BedInterval::new("chr1", -1, 5),
    @src.BedInterval::new("chr1", 10, 5),
    @src.BedInterval::new("chr1", 20, -2),
    @src.BedInterval::new("chr1", 0, 5),
  ]
  let errors = @src.bf_check_intervals(intervals)
  assert_eq(errors.length(), 5)
  assert_true(errors[0].contains("empty chromosome"))
  assert_true(errors[1].contains("start < 0"))
  assert_true(errors[2].contains("end < start"))
  assert_true(errors[3].contains("end < 0"))
  assert_true(errors[4].contains("end < start"))
}

///|
test "bf_check_intervals: bounds catches unknown chrom and overflow" {
  let intervals = [
    @src.BedInterval::new("chr1", 0, 120),
    @src.BedInterval::new("chrX", 0, 5),
  ]
  let errors = @src.bf_check_intervals(intervals, bounds=[("chr1", 100)])
  assert_eq(errors.length(), 2)
  assert_true(errors[0].contains("exceeds chromosome length"))
  assert_true(errors[1].contains("unknown chromosome"))
}

///|
test "bf_validate: is_valid and errors are consistent" {
  let ok = @src.bf_validate([
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 20, 30),
  ])
  assert_true(ok.is_valid())
  assert_eq(ok.errors().length(), 0)
  let bad = @src.bf_validate([@src.BedInterval::new("chr1", 10, 5)])
  assert_true(!bad.is_valid())
  assert_eq(bad.errors().length(), 1)
}

///|
test "bf_interval_is_valid: zero length allowed, malformed rejected" {
  assert_true(@src.bf_interval_is_valid(@src.BedInterval::new("chr1", 5, 5)))
  assert_true(!@src.bf_interval_is_valid(@src.BedInterval::new("", 0, 5)))
  assert_true(!@src.bf_interval_is_valid(@src.BedInterval::new("chr1", -1, 5)))
  assert_true(!@src.bf_interval_is_valid(@src.BedInterval::new("chr1", 10, 5)))
}

///|
test "bf_interval_index: skips malformed intervals" {
  let intervals = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 20, 10),
    @src.BedInterval::new("", 0, 5),
    @src.BedInterval::new("chr1", -5, 5),
  ]
  let index = @src.bf_interval_index(intervals)
  let hits = index.query("chr1", 0, 10)
  assert_eq(hits.length(), 1)
  assert_eq(hits[0], 0)
  assert_eq(index.query_closed("", 0, 5).length(), 0)
}

///|
test "indexed ops ignore malformed A rows" {
  let a = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 20, 10),
    @src.BedInterval::new("chr1", -1, 5),
  ]
  let b = [@src.BedInterval::new("chr1", 0, 10)]
  let pairs = @src.bf_overlap_pairs(a, b)
  assert_eq(pairs.length(), 1)
  assert_eq(pairs[0].0, 0)
  assert_eq(pairs[0].1, 0)
  let counts = @src.bf_count_overlaps(a, b)
  assert_eq(counts.length(), 3)
  assert_eq(counts[0], 1)
  assert_eq(counts[1], 0)
  assert_eq(counts[2], 0)
  let coverage = @src.bf_coverage_per_interval(a, b)
  assert_eq(coverage.length(), 3)
  assert_eq(coverage[0], 10)
  assert_eq(coverage[1], 0)
  assert_eq(coverage[2], 0)
}

///|
/// Tests for bf_is_cataloged / bf_is_cataloged_or_raise (bioframe is_cataloged).

///|
test "bf_is_cataloged: empty view_region_names is vacuously true" {
  let view = @src.bf_make_viewframe_regions([("chr1", "chr1", 0, 100)])
  assert_true(@src.bf_is_cataloged([], view))
}

///|
test "bf_is_cataloged: all names present returns true" {
  let view = @src.bf_make_viewframe_regions([
    ("chr1", "chr1", 0, 100),
    ("chr2", "chr2", 0, 200),
  ])
  assert_true(@src.bf_is_cataloged(["chr1", "chr2"], view))
}

///|
test "bf_is_cataloged: a name absent from view returns false" {
  let view = @src.bf_make_viewframe_regions([
    ("chr1", "chr1", 0, 100),
    ("chr2", "chr2", 0, 200),
  ])
  assert_true(!@src.bf_is_cataloged(["chr1", "chr3"], view))
}

///|
test "bf_is_cataloged: empty view with non-empty names returns false" {
  let view = @src.bf_make_viewframe_regions([])
  assert_true(!@src.bf_is_cataloged(["chr1"], view))
}

///|
test "bf_is_cataloged: duplicate view names do not affect result (uniqueness not checked)" {
  let view = @src.bf_make_viewframe_regions([
    ("chr1", "chr1", 0, 50),
    ("chr1", "chr1", 60, 100),
  ])
  assert_true(@src.bf_is_cataloged(["chr1"], view))
}

///|
test "bf_is_cataloged_or_raise: raises on first uncataloged region" {
  let view = @src.bf_make_viewframe_regions([("chr1", "chr1", 0, 100)])
  let raised = try {
    @src.bf_is_cataloged_or_raise(["chr3"], view)
    false
  } catch {
    BfValidationError(_) => true
  }
  assert_true(raised)
}

///|
test "bf_is_cataloged_or_raise: does not raise when all cataloged" {
  let view = @src.bf_make_viewframe_regions([("chr1", "chr1", 0, 100)])
  let ok : Bool = try {
    @src.bf_is_cataloged_or_raise(["chr1"], view)
    true
  } catch {
    BfValidationError(_) => false
  }
  assert_true(ok)
}

///|
/// Tests for bf_is_viewframe / bf_is_viewframe_or_raise (bioframe is_viewframe).

///|
test "bf_is_viewframe: valid two-region viewframe" {
  let view = @src.bf_make_viewframe_regions([
    ("chr1", "chr1", 0, 100),
    ("chr2", "chr2", 0, 200),
  ])
  assert_true(@src.bf_is_viewframe(view))
}

///|
test "bf_is_viewframe: empty viewframe is vacuously true" {
  let view = @src.bf_make_viewframe_regions([])
  assert_true(@src.bf_is_viewframe(view))
}

///|
test "bf_is_viewframe: adjacent same-chrom regions do not overlap" {
  let view = @src.bf_make_viewframe_regions([
    ("left", "chr1", 0, 50),
    ("right", "chr1", 50, 100),
  ])
  assert_true(@src.bf_is_viewframe(view))
}

///|
test "bf_is_viewframe: duplicate names rejected" {
  let view = @src.bf_make_viewframe_regions([
    ("chr1", "chr1", 0, 50),
    ("chr1", "chr1", 60, 100),
  ])
  assert_true(!@src.bf_is_viewframe(view))
}

///|
test "bf_is_viewframe: overlapping same-chrom regions rejected" {
  let view = @src.bf_make_viewframe_regions([
    ("a", "chr1", 0, 100),
    ("b", "chr1", 50, 150),
  ])
  assert_true(!@src.bf_is_viewframe(view))
}

///|
test "bf_is_viewframe: invalid coordinates rejected" {
  let view = @src.bf_make_viewframe_regions([("chr1", "chr1", 100, 50)])
  assert_true(!@src.bf_is_viewframe(view))
  let neg = @src.bf_make_viewframe_regions([("chr1", "chr1", -5, 50)])
  assert_true(!@src.bf_is_viewframe(neg))
}

///|
test "bf_is_viewframe: empty chrom or name rejected" {
  let view = @src.bf_make_viewframe_regions([("chr1", "", 0, 100)])
  assert_true(!@src.bf_is_viewframe(view))
  let no_name = @src.bf_make_viewframe_regions([("", "chr1", 0, 100)])
  assert_true(!@src.bf_is_viewframe(no_name))
}

///|
test "bf_is_viewframe_or_raise: raises on duplicate name" {
  let view = @src.bf_make_viewframe_regions([
    ("chr1", "chr1", 0, 50),
    ("chr1", "chr1", 60, 100),
  ])
  let raised = try {
    @src.bf_is_viewframe_or_raise(view)
    false
  } catch {
    BfValidationError(_) => true
  }
  assert_true(raised)
}

///|
test "bf_is_viewframe_or_raise: raises on overlapping regions" {
  let view = @src.bf_make_viewframe_regions([
    ("a", "chr1", 0, 100),
    ("b", "chr1", 50, 150),
  ])
  let raised = try {
    @src.bf_is_viewframe_or_raise(view)
    false
  } catch {
    BfValidationError(_) => true
  }
  assert_true(raised)
}

///|
test "bf_is_viewframe_or_raise: does not raise on valid viewframe" {
  let view = @src.bf_make_viewframe_regions([
    ("chr1", "chr1", 0, 100),
    ("chr2", "chr2", 0, 200),
  ])
  let ok : Bool = try {
    @src.bf_is_viewframe_or_raise(view)
    true
  } catch {
    BfValidationError(_) => false
  }
  assert_true(ok)
}
