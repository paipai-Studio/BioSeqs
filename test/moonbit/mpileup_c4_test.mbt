///|
/// C4: `samtools mpileup` parity tests — standard 6-column output (with the
/// depth column and depth-0 `* *` rows), the base spectrum (A/C/G/T/N), the
/// quality spectrum (Phred scores) and the `-q`/`-Q` thresholds. Golden
/// outputs were produced with samtools 1.21 in `-B` mode (no BAQ, which this
/// implementation does not perform; the CLI ignores `-B` for the same effect).

///|
let c4_ref : String = ">chr1\nACGTACGTACGTACGTACGT\n"

///|
/// Mixed sample: read a is a plain 4M match run, read b carries a 2M2D2M
/// deletion, read c is reverse with low-quality bases (`!`/`#` below the
/// default -Q 13).
let c4_sam_mixed : String = "@HD\tVN:1.6\tSO:coordinate\n" +
  "@SQ\tSN:chr1\tLN:20\n" +
  "a\t0\tchr1\t3\t60\t4M\t*\t0\t0\tACGT\t!!!!\n" +
  "b\t0\tchr1\t3\t60\t2M2D2M\t*\t0\t0\tACGT\tI#I#\n" +
  "c\t16\tchr1\t3\t60\t4M\t*\t0\t0\tACGT\t!#I#\n"

///|
let c4_sam_lowmq : String = "@HD\tVN:1.6\tSO:coordinate\n" +
  "@SQ\tSN:chr1\tLN:20\n" +
  "a\t0\tchr1\t3\t5\t2M\t*\t0\t0\tAC\tII\n" +
  "b\t0\tchr1\t9\t60\t2M\t*\t0\t0\tGT\tII\n"

///|
/// Borderline base qualities: the third base has Phred 15 (`0`), which the
/// default -Q 13 keeps but -Q 20 drops (collapsing that row to `* *`).
let c4_sam_borderqual : String = "@HD\tVN:1.6\tSO:coordinate\n" +
  "@SQ\tSN:chr1\tLN:20\n" +
  "a\t0\tchr1\t3\t60\t4M\t*\t0\t0\tACGT\tII0I\n"

///|
let c4_sam_gap : String = "@HD\tVN:1.6\tSO:coordinate\n" +
  "@SQ\tSN:chr1\tLN:20\n" +
  "a\t0\tchr1\t3\t60\t2M\t*\t0\t0\tAC\tII\n" +
  "b\t0\tchr1\t9\t60\t2M\t*\t0\t0\tGT\tII\n"

///|
/// Ref-skip (2N) next to a trailing deletion (4M2D): the trailing D has no
/// query base to point at and is not rendered, while the ref-skip renders
/// with the quality of its next unconsumed base.
let c4_sam_nskip : String = "@HD\tVN:1.6\tSO:coordinate\n" +
  "@SQ\tSN:chr1\tLN:20\n" +
  "a\t0\tchr1\t3\t60\t2M2N2M\t*\t0\t0\tACGT\tIIII\n" +
  "b\t0\tchr1\t3\t60\t4M2D\t*\t0\t0\tACGT\tIIII\n"

///|
/// Trailing deletions followed by soft-clips (rendered with the quality of
/// the next query base) and by insertions (indel marker on the last ref
/// position of the deletion: `*+2AA$`).
let c4_sam_taild : String = "@HD\tVN:1.6\tSO:coordinate\n" +
  "@SQ\tSN:chr1\tLN:20\n" +
  "a\t0\tchr1\t3\t60\t4M2D2S\t*\t0\t0\tACGTII\tIIIIII\n" +
  "b\t0\tchr1\t13\t60\t4M2D2I\t*\t0\t0\tACGTAA\tIIIIII\n"

///|
/// Trailing ref-skip (depth-0 rows inside the active span) and adjacent
/// deletions (both rendered, no second anchor marker).
let c4_sam_tailn : String = "@HD\tVN:1.6\tSO:coordinate\n" +
  "@SQ\tSN:chr1\tLN:20\n" +
  "a\t0\tchr1\t3\t60\t2M2N\t*\t0\t0\tAC\tII\n" +
  "b\t0\tchr1\t9\t60\t1M1D1D2M\t*\t0\t0\tAGT\tIII\n"

///|
test "c4_mpileup_six_columns_and_zero_depth_rows" {
  let out = @src.samtools_run(["mpileup", "-B"], c4_sam_mixed, reference=c4_ref) catch {
    _ => abort("mpileup")
  }
  assert_eq(
    out,
    "chr1\t3\tG\t1\t^]A\tI\n" +
    "chr1\t4\tT\t0\t*\t*\n" +
    "chr1\t5\tA\t2\t*g\tII\n" +
    "chr1\t6\tC\t1\t*\tI\n" +
    "chr1\t7\tG\t1\t.\tI\n" +
    "chr1\t8\tT\t0\t*\t*\n",
  )
}

///|
test "c4_mpileup_min_mq_drops_alignments" {
  // read a (mapq 5) is dropped entirely by -q 30: the output starts at the
  // remaining read b instead of emitting depth-0 rows for its span.
  let out = @src.samtools_run(
    ["mpileup", "-B", "-q", "30"],
    c4_sam_lowmq,
    reference=c4_ref,
  ) catch {
    _ => abort("mpileup -q")
  }
  assert_eq(out, "chr1\t9\tA\t1\t^]G\tI\n" + "chr1\t10\tC\t1\tT$\tI\n")
}

///|
test "c4_mpileup_min_base_quality_threshold" {
  let out20 = @src.samtools_run(
    ["mpileup", "-B", "-Q", "20"],
    c4_sam_borderqual,
    reference=c4_ref,
  ) catch {
    _ => abort("mpileup -Q 20")
  }
  assert_eq(
    out20,
    "chr1\t3\tG\t1\t^]A\tI\n" +
    "chr1\t4\tT\t1\tC\tI\n" +
    "chr1\t5\tA\t0\t*\t*\n" +
    "chr1\t6\tC\t1\tT$\tI\n",
  )
  let out10 = @src.samtools_run(
    ["mpileup", "-B", "-Q", "10"],
    c4_sam_borderqual,
    reference=c4_ref,
  ) catch {
    _ => abort("mpileup -Q 10")
  }
  assert_eq(
    out10,
    "chr1\t3\tG\t1\t^]A\tI\n" +
    "chr1\t4\tT\t1\tC\tI\n" +
    "chr1\t5\tA\t1\tG\t0\n" +
    "chr1\t6\tC\t1\tT$\tI\n",
  )
}

///|
test "c4_mpileup_region_endpoints" {
  // -r intersects the covered spans; the gap between the two reads is not
  // filled with depth-0 rows.
  let out = @src.samtools_run(
    ["mpileup", "-B", "-r", "chr1:4-9"],
    c4_sam_gap,
    reference=c4_ref,
  ) catch {
    _ => abort("mpileup -r")
  }
  assert_eq(out, "chr1\t4\tT\t1\tC$\tI\n" + "chr1\t9\tA\t1\t^]G\tI\n")
}

///|
test "c4_mpileup_refskip_and_trailing_deletion" {
  let out = @src.samtools_run(["mpileup", "-B"], c4_sam_nskip, reference=c4_ref) catch {
    _ => abort("mpileup nskip")
  }
  assert_eq(
    out,
    "chr1\t3\tG\t2\t^]A^]A\tII\n" +
    "chr1\t4\tT\t2\tCC\tII\n" +
    "chr1\t5\tA\t2\t>G\tII\n" +
    "chr1\t6\tC\t2\t>T-2GT\tII\n" +
    "chr1\t7\tG\t1\t.\tI\n" +
    "chr1\t8\tT\t1\t.$\tI\n",
  )
}

///|
test "c4_mpileup_trailing_deletion_with_clip_and_insertion" {
  let out = @src.samtools_run(["mpileup", "-B"], c4_sam_taild, reference=c4_ref) catch {
    _ => abort("mpileup taild")
  }
  assert_eq(
    out,
    "chr1\t3\tG\t1\t^]A\tI\n" +
    "chr1\t4\tT\t1\tC\tI\n" +
    "chr1\t5\tA\t1\tG\tI\n" +
    "chr1\t6\tC\t1\tT-2GT\tI\n" +
    "chr1\t7\tG\t1\t*\tI\n" +
    "chr1\t8\tT\t1\t*$\tI\n" +
    "chr1\t13\tA\t1\t^].\tI\n" +
    "chr1\t14\tC\t1\t.\tI\n" +
    "chr1\t15\tG\t1\t.\tI\n" +
    "chr1\t16\tT\t1\t.-2AC\tI\n" +
    "chr1\t17\tA\t1\t*\tI\n" +
    "chr1\t18\tC\t1\t*+2AA$\tI\n",
  )
}

///|
test "c4_mpileup_trailing_refskip_and_adjacent_deletions" {
  let out = @src.samtools_run(["mpileup", "-B"], c4_sam_tailn, reference=c4_ref) catch {
    _ => abort("mpileup tailn")
  }
  assert_eq(
    out,
    "chr1\t3\tG\t1\t^]A\tI\n" +
    "chr1\t4\tT\t1\tC\tI\n" +
    "chr1\t5\tA\t0\t*\t*\n" +
    "chr1\t6\tC\t0\t*\t*\n" +
    "chr1\t9\tA\t1\t^].-2CG\tI\n" +
    "chr1\t10\tC\t1\t*\tI\n" +
    "chr1\t11\tG\t1\t*\tI\n" +
    "chr1\t12\tT\t1\tG\tI\n" +
    "chr1\t13\tA\t1\tT$\tI\n",
  )
}

///|
test "c4_mpileup_base_and_qual_spectrum" {
  let bam = @src.parse_bam_base64(mp_bam_base64)
  let lines = bam.mpileup("chr1", 0, 306, mp_ref())
  // `^].` ref A: the mapping-quality byte after `^` is skipped, `.` counts
  // toward the reference base.
  let (a1, c1, g1, t1, n1) = lines[0].base_counts()
  assert_eq(a1, 1)
  assert_eq(c1, 0)
  assert_eq(g1, 0)
  assert_eq(t1, 0)
  assert_eq(n1, 0)
  assert_eq(lines[0].qual_phreds(), [0])
  // `.+1A$` ref T: the insertion sequence is skipped, `$` is ignored.
  let (a2, c2, g2, t2, n2) = lines[11].base_counts()
  assert_eq(a2, 0)
  assert_eq(c2, 0)
  assert_eq(g2, 0)
  assert_eq(t2, 1)
  assert_eq(n2, 0)
  // `^In` ref A: the mismatching `n` counts as N.
  let (a3, c3, g3, t3, n3) = lines[12].base_counts()
  assert_eq(a3, 0)
  assert_eq(c3, 0)
  assert_eq(g3, 0)
  assert_eq(t3, 0)
  assert_eq(n3, 1)
  // Deletion markers do not count toward any base.
  let del = bam.mpileup("chr1", 200, 204, mp_ref())
  let (a4, c4, g4, t4, n4) = del[3].base_counts()
  assert_eq(a4 + c4 + g4 + t4 + n4, 1)
}
