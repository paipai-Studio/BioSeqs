///|
/// Tests for strict validation, read_table hints, and transitive pair merging.

///|
test "bf_validate_or_raise: valid input passes" {
  @src.bf_validate_or_raise([@src.BedInterval::new("chr1", 0, 10)])
}

///|
test "bf_validate_or_raise: malformed input raises" {
  let mut raised = false
  @src.bf_validate_or_raise([@src.BedInterval::new("chr1", 10, 5)]) catch {
    @src.BfValidationError(_) => raised = true
  }
  assert_true(raised)
}

///|
test "bf_read_table: schema_hint picks pairs for 4 columns" {
  let (header, rows) = @src.bf_read_table(
    "chr1\t0\tchr2\t100\n",
    schema_hint="pairs",
  )
  assert_eq(header.length(), 4)
  assert_eq(header[0], "chrom1")
  assert_eq(header[1], "pos1")
  assert_eq(header[2], "chrom2")
  assert_eq(header[3], "pos2")
  assert_eq(rows.length(), 1)
}

///|
test "bf_read_table: schema_hint picks narrowPeak for 10 columns" {
  let line = "chr1\t0\t10\tp\t0\t+\t1\t2\t3\t5\n"
  let (header, rows) = @src.bf_read_table(line, schema_hint="narrowPeak")
  assert_eq(header.length(), 10)
  assert_eq(header[3], "name")
  assert_eq(header[9], "relSummit")
  assert_eq(rows.length(), 1)
}

///|
test "bf_pairs_merge: transitive chain becomes one component" {
  let p1 = @src.BedpePair::new("chr1", 0, 10, "chr1", 100, 110)
  let p2 = @src.BedpePair::new("chr1", 5, 15, "chr1", 105, 115)
  let p3 = @src.BedpePair::new("chr1", 12, 22, "chr1", 112, 122)
  let out = @src.bf_pairs_merge([p1, p2, p3])
  assert_eq(out.length(), 1)
  assert_eq(out[0].start1, 0)
  assert_eq(out[0].end1, 22)
  assert_eq(out[0].start2, 100)
  assert_eq(out[0].end2, 122)
}

///|
test "bf_schema_candidates_for_width: 4 columns are ambiguous" {
  let names = @src.bf_schema_candidates_for_width(4)
  assert_eq(names.length(), 3)
  assert_true(names.contains("bed4"))
  assert_true(names.contains("pairs"))
  assert_true(names.contains("tad"))
  assert_true(@src.bf_schema_width_ambiguous(4))
}

///|
test "bf_schema_candidates_for_width: 10 columns pick narrowPeak only" {
  let names = @src.bf_schema_candidates_for_width(10)
  assert_eq(names.length(), 1)
  assert_eq(names[0], "narrowPeak")
  assert_false(@src.bf_schema_width_ambiguous(10))
}

///|
test "bf_schema_candidates_for_width: 9 columns are bed9 or broadPeak" {
  let names = @src.bf_schema_candidates_for_width(9)
  assert_eq(names.length(), 2)
  assert_true(names.contains("bed9"))
  assert_true(names.contains("broadPeak"))
}

///|
test "bf_schema_cols: canonical BED7/8/9 widths" {
  assert_eq(@src.bf_schema_cols("bed7").unwrap().length(), 7)
  assert_eq(@src.bf_schema_cols("bed8").unwrap().length(), 8)
  assert_eq(@src.bf_schema_cols("bed9").unwrap().length(), 9)
}
