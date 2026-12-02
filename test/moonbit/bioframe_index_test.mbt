///|
/// Tests for bioframe_index.mbt and the index-backed ops rewrites.

// ================================================================
// BfIntervalIndex
// ================================================================

test "bf_interval_index: empty input" {
  let index = @src.bf_interval_index([])
  assert_eq(index.chroms().length(), 0)
  assert_eq(index.query("chr1", 0, 10).length(), 0)
  assert_eq(index.query_closed("chr1", 0, 10).length(), 0)
}

///|
test "bf_interval_index: multi-chrom queries keep original order" {
  let intervals = [
    @src.BedInterval::new("chr2", 10, 20),
    @src.BedInterval::new("chr1", 30, 40),
    @src.BedInterval::new("chr1", 0, 5),
    @src.BedInterval::new("chr1", 15, 25),
  ]
  let index = @src.bf_interval_index(intervals)
  assert_eq(index.chroms().length(), 2)
  assert_eq(index.chroms()[0], "chr2")
  assert_eq(index.chroms()[1], "chr1")
  assert_true(index.has_chrom("chr2"))
  assert_true(!index.has_chrom("chr3"))
  let hits = index.query("chr1", 0, 20)
  assert_eq(hits.length(), 2)
  assert_eq(hits[0], 2)
  assert_eq(hits[1], 3)
}

///|
test "bf_interval_index: half-open excludes book-ended, closed includes" {
  let intervals = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 10, 20),
  ]
  let index = @src.bf_interval_index(intervals)
  let half = index.query("chr1", 10, 15)
  assert_eq(half.length(), 1)
  assert_eq(half[0], 1)
  let closed = index.query_closed("chr1", 10, 15)
  assert_eq(closed.length(), 2)
  assert_eq(closed[0], 0)
  assert_eq(closed[1], 1)
}

///|
test "bf_interval_index: closed query finds zero-length interval" {
  let intervals = [@src.BedInterval::new("chr1", 0, 10)]
  let index = @src.bf_interval_index(intervals)
  let hits = index.query_closed("chr1", 5, 5)
  assert_eq(hits.length(), 1)
  assert_eq(hits[0], 0)
  assert_eq(index.query("chr1", 5, 5).length(), 0)
}

///|
test "bf_index_sorted_intervals: chromosome-local sort" {
  let intervals = [
    @src.BedInterval::new("chr1", 30, 40),
    @src.BedInterval::new("chr2", 0, 5),
    @src.BedInterval::new("chr1", 0, 5),
  ]
  let index = @src.bf_interval_index(intervals)
  let sorted = @src.bf_index_sorted_intervals(index, intervals, "chr1")
  assert_eq(sorted.length(), 2)
  assert_eq(sorted[0].start, 0)
  assert_eq(sorted[1].start, 30)
}

// ================================================================
// Rewritten ops: overlap / count / coverage / closest
// ================================================================

///|
test "bf_overlap_pairs: multi-chrom, unsorted B, stable order" {
  let a = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 20, 30),
    @src.BedInterval::new("chr2", 0, 10),
  ]
  let b = [
    @src.BedInterval::new("chr2", 5, 15),
    @src.BedInterval::new("chr1", 5, 25),
    @src.BedInterval::new("chr1", 0, 2),
  ]
  let pairs = @src.bf_overlap_pairs(a, b)
  assert_eq(pairs.length(), 4)
  assert_eq(pairs[0].0, 0)
  assert_eq(pairs[0].1, 1)
  assert_eq(pairs[1].0, 0)
  assert_eq(pairs[1].1, 2)
  assert_eq(pairs[2].0, 1)
  assert_eq(pairs[2].1, 1)
  assert_eq(pairs[3].0, 2)
  assert_eq(pairs[3].1, 0)
}

///|
test "bf_overlap_pairs: contained/within/strict modes" {
  let a = [@src.BedInterval::new("chr1", 0, 10)]
  let b = [
    @src.BedInterval::new("chr1", 0, 2),
    @src.BedInterval::new("chr1", 5, 25),
  ]
  let within = @src.bf_overlap_pairs(a, b, mode="within")
  assert_eq(within.length(), 1)
  assert_eq(within[0].1, 0)
  let contained = @src.bf_overlap_pairs(a, b, mode="contained")
  assert_eq(contained.length(), 0)
  let strict = @src.bf_overlap_pairs(a, b, mode="strict")
  assert_eq(strict.length(), 1)
  assert_eq(strict[0].1, 1)
}

///|
test "bf_count_overlaps: unsorted B and multiple chromosomes" {
  let a = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 20, 30),
    @src.BedInterval::new("chr2", 0, 10),
  ]
  let b = [
    @src.BedInterval::new("chr2", 5, 15),
    @src.BedInterval::new("chr1", 5, 25),
    @src.BedInterval::new("chr1", 0, 2),
  ]
  let counts = @src.bf_count_overlaps(a, b)
  assert_eq(counts.length(), 3)
  assert_eq(counts[0], 2)
  assert_eq(counts[1], 1)
  assert_eq(counts[2], 1)
}

///|
test "bf_overlap_filter: keeps only overlapping A rows" {
  let a = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 100, 110),
  ]
  let b = [@src.BedInterval::new("chr1", 5, 15)]
  let kept = @src.bf_overlap_filter(a, b)
  assert_eq(kept.length(), 1)
  assert_eq(kept[0].start, 0)
}

///|
test "bf_coverage_per_interval: merged B avoids double counting" {
  let a = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 20, 30),
  ]
  let b = [
    @src.BedInterval::new("chr1", 0, 3),
    @src.BedInterval::new("chr1", 2, 5),
    @src.BedInterval::new("chr1", 25, 30),
  ]
  let cov = @src.bf_coverage_per_interval(a, b)
  assert_eq(cov.length(), 2)
  assert_eq(cov[0], 5)
  assert_eq(cov[1], 5)
}

///|
test "bf_closest_k: chromosome isolation, k=2 and ties" {
  let query = [@src.BedInterval::new("chr1", 12, 15)]
  let subject = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 20, 30),
    @src.BedInterval::new("chr2", 12, 13),
  ]
  let result = @src.bf_closest_k(query, subject, k=2)
  assert_eq(result.length(), 1)
  assert_eq(result[0].hits.length(), 2)
  assert_eq(result[0].hits[0].1, 2)
  assert_eq(result[0].hits[1].1, 5)
  let tie = @src.bf_closest_k(
    [@src.BedInterval::new("chr1", 15, 15)],
    subject,
    k=1,
  )
  assert_eq(tie[0].hits[0].0.start, 0)
  assert_eq(tie[0].hits[0].1, 5)
}

// ================================================================
// Rewritten ops: complement / subtract
// ================================================================

///|
test "bf_complement: unsorted, nested, and out-of-bounds intervals" {
  let sizes = @src.bf_make_chromsizes([("chr1", 50), ("chr2", 10)])
  let intervals = [
    @src.BedInterval::new("chr1", 30, 40),
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 5, 20),
    @src.BedInterval::new("chr1", 60, 70),
  ]
  let out = @src.bf_complement(intervals, sizes)
  assert_eq(out.length(), 3)
  assert_eq(out[0].chrom, "chr1")
  assert_eq(out[0].start, 20)
  assert_eq(out[0].end, 30)
  assert_eq(out[1].start, 40)
  assert_eq(out[1].end, 50)
  assert_eq(out[2].chrom, "chr2")
  assert_eq(out[2].start, 0)
  assert_eq(out[2].end, 10)
}

///|
test "bf_subtract: unsorted and overlapping B intervals" {
  let a = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 20, 30),
  ]
  let b = [
    @src.BedInterval::new("chr1", 5, 25),
    @src.BedInterval::new("chr1", 2, 3),
    @src.BedInterval::new("chr1", 4, 6),
  ]
  let out = @src.bf_subtract(a, b)
  assert_eq(out.length(), 3)
  assert_eq(out[0].start, 0)
  assert_eq(out[0].end, 2)
  assert_eq(out[1].start, 3)
  assert_eq(out[1].end, 4)
  assert_eq(out[2].start, 25)
  assert_eq(out[2].end, 30)
}
