///|
/// Tests for N3c: bf_read_pairix 2D region query.

///|
let pairix_text = "## pairs format v1.0\n#chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tstrand1\tstrand2\nchr1\t100\t200\tchr1\t300\t400\t+\t-\nchr1\t500\t600\tchr2\t100\t200\t+\t+\nchr2\t50\t150\tchr2\t500\t600\t-\t-\n"

///|
test "N3c: pairix one-side region" {
  let rows = @src.bf_read_pairix("", pairix_text, "chr1", start1=0, end1=300)
  assert_eq(rows.length(), 1)
  assert_eq(rows[0].0, "chr1")
  assert_eq(rows[0].1, 100)
  assert_eq(rows[0].2, 200)
  assert_eq(rows[0].3, "chr1")
}

///|
test "N3c: pairix two-side region filters both ends" {
  let rows = @src.bf_read_pairix(
    "",
    pairix_text,
    "chr1",
    start1=0,
    end1=700,
    chrom2=Some("chr2"),
    start2=0,
    end2=300,
  )
  assert_eq(rows.length(), 1)
  assert_eq(rows[0].1, 500)
  assert_eq(rows[0].3, "chr2")
  assert_eq(rows[0].4, 100)
}

///|
test "N3c: pairix first contig mismatch returns empty" {
  let rows = @src.bf_read_pairix("", pairix_text, "chr3")
  assert_eq(rows.length(), 0)
  let chr2 = @src.bf_read_pairix("", pairix_text, "chr2", start1=0, end1=1000)
  assert_eq(chr2.length(), 1)
  assert_eq(chr2[0].1, 50)
}

///|
test "N3c: pairix index gates contigs by parsed names" {
  let lines : Array[String] = []
  for l in pairix_text.split("\n") {
    lines.push(l.to_owned())
  }
  let idx = @src.build_tabix_index(lines, 1, 2, col_end=3)
  let idx_bytes = @src.serialize_tabix(idx)
  let hit = @src.bf_read_pairix(
    idx_bytes,
    pairix_text,
    "chr1",
    start1=0,
    end1=300,
  )
  assert_eq(hit.length(), 1)
  assert_eq(hit[0].1, 100)
  let miss = @src.bf_read_pairix(idx_bytes, pairix_text, "chrX")
  assert_eq(miss.length(), 0)
}

///|
test "N3c: invalid index falls back to linear scan" {
  let rows = @src.bf_read_pairix(
    "not-a-valid-index",
    pairix_text,
    "chr1",
    start1=0,
    end1=300,
  )
  assert_eq(rows.length(), 1)
}
