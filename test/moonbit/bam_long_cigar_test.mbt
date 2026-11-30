///|
/// Tests for long-CIGAR (`CG:B:I`) parsing and writing. htslib switches to a
/// `kS mN` placeholder plus a `CG` tag when n_cigar_op exceeds 65535.

///|
fn long_cigar_bam(n_ops : Int32) -> @src.BamFile {
  let cigar_sb = StringBuilder()
  let seq_sb = StringBuilder()
  let qual_sb = StringBuilder()
  for _i = 0; _i < n_ops; _i = _i + 1 {
    cigar_sb.write_string("1M")
    seq_sb.write_char('A')
    qual_sb.write_char('!')
  }
  let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:" +
    n_ops.to_string() +
    "\n" +
    "r1\t0\tchr1\t1\t60\t" +
    cigar_sb.to_string() +
    "\t*\t0\t0\t" +
    seq_sb.to_string() +
    "\t" +
    qual_sb.to_string() +
    "\n"
  @src.sam_to_bam(sam)
}

///|
test "bam_long_cigar_roundtrip_uncompressed" {
  let n_ops = 70000
  let bam = long_cigar_bam(n_ops)
  let parsed = @src.parse_bam(bam.to_bam_bytes())
  assert_eq(parsed.records.length(), 1)
  let rec = parsed.records[0]
  assert_eq(rec.cigar.length(), n_ops)
  assert_eq(rec.cigar_len, n_ops)
  assert_true(rec.cigar[0].op is Match)
  assert_true(rec.cigar[n_ops - 1].op is Match)
  // CG is consumed during parsing, matching htslib/pysam behavior.
  assert_true(!rec.has_tag("CG"))
}

///|
test "bam_long_cigar_roundtrip_bgzf" {
  let n_ops = 66000
  let bam = long_cigar_bam(n_ops)
  let parsed = @src.parse_bam_from_bgzf(bam.to_bgzf_bytes())
  assert_eq(parsed.records.length(), 1)
  assert_eq(parsed.records[0].cigar.length(), n_ops)
  assert_true(parsed.records[0].cigar[0].op is Match)
}

///|
test "bam_short_cigar_has_no_cg_tag" {
  let bam = long_cigar_bam(4)
  let parsed = @src.parse_bam(bam.to_bam_bytes())
  assert_eq(parsed.records[0].cigar.length(), 4)
  assert_true(!parsed.records[0].has_tag("CG"))
}
