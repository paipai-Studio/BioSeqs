///|
/// Tests for automatic schema detection in bf_read_table.

///|
test "bf_read_table: headerless BED3 data uses bed3 header" {
  let (header, rows) = @src.bf_read_table("chr1\t0\t10\nchr1\t20\t30\n")
  assert_eq(header.length(), 3)
  assert_eq(header[0], "chrom")
  assert_eq(header[1], "start")
  assert_eq(header[2], "end")
  assert_eq(rows.length(), 2)
}

///|
test "bf_read_table: headerless BED6 data uses bed6 header" {
  let (header, rows) = @src.bf_read_table("chr1\t0\t10\tpeak1\t0\t+\n")
  assert_eq(header.length(), 6)
  assert_eq(header[3], "name")
  assert_eq(header[5], "strand")
  assert_eq(rows.length(), 1)
}

///|
test "bf_read_table: headerless BED12 uses bed12 header" {
  let line = "chr1\t0\t100\tx\t0\t+\t0\t100\t0\t2\t10,20\t0,50\n"
  let (header, rows) = @src.bf_read_table(line)
  assert_eq(header.length(), 12)
  assert_eq(header[0], "chrom")
  assert_eq(header[9], "blockCount")
  assert_eq(rows.length(), 1)
}

///|
test "bf_read_table: explicit header is preserved" {
  let (header, rows) = @src.bf_read_table("chrom\tstart\tend\nchr1\t0\t10\n")
  assert_eq(header.length(), 3)
  assert_eq(header[0], "chrom")
  assert_eq(rows.length(), 1)
}

///|
test "bf_read_table: explicit schema overrides detection" {
  let (header, rows) = @src.bf_read_table("chr1\t0\t10\n", schema=Some("bed3"))
  assert_eq(header.length(), 3)
  assert_eq(header[0], "chrom")
  assert_eq(rows.length(), 1)
}
