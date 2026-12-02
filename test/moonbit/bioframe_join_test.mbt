///|
/// Tests for bioframe_join.mbt.

///|
test "bf_overlap_join: inner basic" {
  let a = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 20, 30),
  ]
  let b = [
    @src.BedInterval::new("chr1", 5, 15),
    @src.BedInterval::new("chr2", 0, 5),
  ]
  let hits = @src.bf_overlap_join(a, b)
  assert_eq(hits.length(), 1)
  assert_eq(hits[0].a_index, 0)
  assert_eq(hits[0].b_index, 0)
  assert_eq(hits[0].chrom, "chr1")
  assert_eq(hits[0].start, 0)
  assert_eq(hits[0].end, 10)
}

///|
test "bf_overlap_join: left keeps unmatched A rows" {
  let a = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 20, 30),
  ]
  let b = [@src.BedInterval::new("chr1", 5, 15)]
  let hits = @src.bf_overlap_join(a, b, how="left")
  assert_eq(hits.length(), 2)
  assert_eq(hits[0].a_index, 0)
  assert_eq(hits[0].b_index, 0)
  assert_eq(hits[1].a_index, 1)
  assert_eq(hits[1].b_index, -1)
  assert_true(hits[1].b is None)
  assert_eq(hits[1].start, 20)
}

///|
test "bf_overlap_join: right keeps unmatched B rows" {
  let a = [@src.BedInterval::new("chr1", 0, 10)]
  let b = [
    @src.BedInterval::new("chr1", 5, 15),
    @src.BedInterval::new("chr2", 0, 5),
  ]
  let hits = @src.bf_overlap_join(a, b, how="right")
  assert_eq(hits.length(), 2)
  assert_eq(hits[0].a_index, 0)
  assert_eq(hits[0].b_index, 0)
  assert_eq(hits[1].a_index, -1)
  assert_eq(hits[1].b_index, 1)
  assert_eq(hits[1].chrom, "chr2")
}

///|
test "bf_overlap_join: outer includes both unmatched sides" {
  let a = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 20, 30),
  ]
  let b = [
    @src.BedInterval::new("chr1", 5, 15),
    @src.BedInterval::new("chr1", 40, 50),
  ]
  let hits = @src.bf_overlap_join(a, b, how="outer")
  assert_eq(hits.length(), 3)
  assert_eq(hits[0].a_index, 0)
  assert_eq(hits[0].b_index, 0)
  assert_eq(hits[1].a_index, 1)
  assert_eq(hits[1].b_index, -1)
  assert_eq(hits[2].a_index, -1)
  assert_eq(hits[2].b_index, 1)
}

///|
test "bf_overlap_join: return_overlap and return_index" {
  let a = [@src.BedInterval::new("chr1", 0, 10)]
  let b = [@src.BedInterval::new("chr1", 5, 15)]
  let overlap = @src.bf_overlap_join(a, b, return_overlap=true)
  assert_eq(overlap[0].start, 5)
  assert_eq(overlap[0].end, 10)
  let no_index = @src.bf_overlap_join(a, b, return_index=false)
  assert_eq(no_index[0].a_index, -1)
  assert_eq(no_index[0].b_index, -1)
}

///|
test "bf_overlap_join: keep_order=false sorts by index" {
  let a = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 0, 10),
  ]
  let b = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 0, 10),
  ]
  let hits = @src.bf_overlap_join(a, b, keep_order=false)
  assert_eq(hits.length(), 4)
  assert_eq(hits[0].a_index, 0)
  assert_eq(hits[0].b_index, 0)
  assert_eq(hits[1].a_index, 0)
  assert_eq(hits[1].b_index, 1)
  assert_eq(hits[2].a_index, 1)
  assert_eq(hits[2].b_index, 0)
  assert_eq(hits[3].a_index, 1)
  assert_eq(hits[3].b_index, 1)
}

///|
test "bf_overlap_join_rows: suffixes and empty padding" {
  let a_header = ["chrom", "start", "end", "name"]
  let a_rows = [["chr1", "0", "10", "a1"]]
  let b_header = ["chrom", "start", "end", "name"]
  let b_rows = [["chr1", "5", "15", "b1"]]
  let (header, rows) = @src.bf_overlap_join_rows(
    a_header,
    a_rows,
    b_header,
    b_rows,
    how="left",
  )
  assert_eq(header.length(), 8)
  assert_eq(header[0], "chrom_a")
  assert_eq(header[3], "name_a")
  assert_eq(header[4], "chrom_b")
  assert_eq(rows.length(), 1)
  assert_eq(rows[0][0], "chr1")
  assert_eq(rows[0][3], "a1")
  assert_eq(rows[0][7], "b1")
}

///|
test "bf_overlap_join_rows: unmatched left row gets empty B fields" {
  let a_header = ["chrom", "start", "end"]
  let a_rows = [["chr1", "100", "110"]]
  let b_header = ["chrom", "start", "end"]
  let b_rows = [["chr1", "5", "15"]]
  let (_, rows) = @src.bf_overlap_join_rows(
    a_header,
    a_rows,
    b_header,
    b_rows,
    how="left",
  )
  assert_eq(rows.length(), 1)
  assert_eq(rows[0][0], "chr1")
  assert_eq(rows[0][1], "100")
  assert_eq(rows[0][3], "")
  assert_eq(rows[0][5], "")
}

///|
test "bf_overlap_join_rows: short input rows are padded" {
  let a_header = ["chrom", "start", "end", "name"]
  let a_rows = [["chr1", "0", "10"]]
  let b_header = ["chrom", "start", "end"]
  let b_rows = [["chr1", "5", "15"]]
  let (header, rows) = @src.bf_overlap_join_rows(
    a_header, a_rows, b_header, b_rows,
  )
  assert_eq(header.length(), 7)
  assert_eq(rows.length(), 1)
  assert_eq(rows[0].length(), 7)
  assert_eq(rows[0][3], "")
  assert_eq(rows[0][4], "chr1")
}
