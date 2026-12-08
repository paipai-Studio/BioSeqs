///|
/// E1: `samtools mpileup` BAQ (default on in samtools; `-B` turns it off).
/// Golden from `samtools mpileup -f ref.fa read.bam` (samtools 1.21) for a
/// single perfect-match 34M read with flat Phred 40: BAQ keeps the interior
/// at II (40), lowers the read start to E (36) and the tail homopolymer to
/// `;`/`:`. The library path is `samtools_mpileup_text(baq=true)`; the CLI
/// keeps BAQ off by default while the probaln_glocal port still diverges on
/// mismatching reads.
let e1_baq_sam : String = "@HD\tVN:1.6\tSO:coordinate\n" +
  "@SQ\tSN:chr1\tLN:34\n" +
  "rd1\t0\tchr1\t1\t60\t34M\t*\t0\t0\tACGTACCCCCCCCCCCCCCCGTTTTTTTTTTTTT\tIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n"

///|
let e1_baq_ref : String = "ACGTACCCCCCCCCCCCCCCGTTTTTTTTTTTTT"

///|
test "e1_mpileup_baq_single_read_parity" {
  let bam = @src.sam_to_bam(e1_baq_sam)
  let out = @src.samtools_mpileup_text(bam, "chr1", 1, 0, e1_baq_ref, baq=true)
  assert_eq(
    out, "chr1\t1\tA\t1\t^].\tE\nchr1\t2\tC\t1\t.\tI\nchr1\t3\tG\t1\t.\tI\nchr1\t4\tT\t1\t.\tI\nchr1\t5\tA\t1\t.\tI\nchr1\t6\tC\t1\t.\tI\nchr1\t7\tC\t1\t.\tI\nchr1\t8\tC\t1\t.\tI\nchr1\t9\tC\t1\t.\tI\nchr1\t10\tC\t1\t.\tI\nchr1\t11\tC\t1\t.\tI\nchr1\t12\tC\t1\t.\tI\nchr1\t13\tC\t1\t.\tI\nchr1\t14\tC\t1\t.\tI\nchr1\t15\tC\t1\t.\tI\nchr1\t16\tC\t1\t.\tI\nchr1\t17\tC\t1\t.\tI\nchr1\t18\tC\t1\t.\tI\nchr1\t19\tC\t1\t.\tI\nchr1\t20\tC\t1\t.\tI\nchr1\t21\tG\t1\t.\tI\nchr1\t22\tT\t1\t.\tE\nchr1\t23\tT\t1\t.\tB\nchr1\t24\tT\t1\t.\tA\nchr1\t25\tT\t1\t.\t?\nchr1\t26\tT\t1\t.\t>\nchr1\t27\tT\t1\t.\t>\nchr1\t28\tT\t1\t.\t=\nchr1\t29\tT\t1\t.\t<\nchr1\t30\tT\t1\t.\t<\nchr1\t31\tT\t1\t.\t;\nchr1\t32\tT\t1\t.\t;\nchr1\t33\tT\t1\t.\t;\nchr1\t34\tT\t1\t.$\t:\n",
  )
}

///|
test "e1_mpileup_baq_off_matches_nobaq" {
  // With BAQ off the qualities stay at the original Phred 40 and the pileup
  // covers the full read span (a pos-1 read used to collapse to one column
  // because BamRecord::get_end short-circuited on 0-based pos 0).
  let bam = @src.sam_to_bam(e1_baq_sam)
  let out = @src.samtools_mpileup_text(bam, "chr1", 1, 0, e1_baq_ref, baq=false)
  assert_true(out.contains("chr1\t34\tT\t1\t.$\tI\n"))
  assert_true(out.contains("chr1\t1\tA\t1\t^].\tI\n"))
  assert_true(!out.contains("\tE\n"))
}

///|
/// BAQ on a read with a single mismatch (pos10 C->G): the extend smoothing
/// (prefix/suffix maxima inside the merged 34M run) keeps the interior at
/// II, the mismatch region recovers to the reference-consistent profile and
/// the tail homopolymer is lowered, matching samtools 1.21 byte for byte.
let e1_baq_mismatch_sam : String = "@HD\tVN:1.6\tSO:coordinate\n" +
  "@SQ\tSN:chr1\tLN:34\n" +
  "rd2\t0\tchr1\t1\t60\t34M\t*\t0\t0\tACGTACCCCGCCCCCCCCCCGTTTTTTTTTTTTT\tIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n"

///|
test "e1_mpileup_baq_mismatch_read_parity" {
  let bam = @src.sam_to_bam(e1_baq_mismatch_sam)
  let out = @src.samtools_mpileup_text(bam, "chr1", 1, 0, e1_baq_ref, baq=true)
  assert_eq(
    out, "chr1\t1\tA\t1\t^].\tE\nchr1\t2\tC\t1\t.\tI\nchr1\t3\tG\t1\t.\tI\nchr1\t4\tT\t1\t.\tI\nchr1\t5\tA\t1\t.\tI\nchr1\t6\tC\t1\t.\tI\nchr1\t7\tC\t1\t.\tI\nchr1\t8\tC\t1\t.\tI\nchr1\t9\tC\t1\t.\tI\nchr1\t10\tC\t1\tG\tI\nchr1\t11\tC\t1\t.\tI\nchr1\t12\tC\t1\t.\tI\nchr1\t13\tC\t1\t.\tI\nchr1\t14\tC\t1\t.\tI\nchr1\t15\tC\t1\t.\tI\nchr1\t16\tC\t1\t.\tI\nchr1\t17\tC\t1\t.\tI\nchr1\t18\tC\t1\t.\tI\nchr1\t19\tC\t1\t.\tI\nchr1\t20\tC\t1\t.\tI\nchr1\t21\tG\t1\t.\tI\nchr1\t22\tT\t1\t.\tE\nchr1\t23\tT\t1\t.\tB\nchr1\t24\tT\t1\t.\tA\nchr1\t25\tT\t1\t.\t?\nchr1\t26\tT\t1\t.\t>\nchr1\t27\tT\t1\t.\t>\nchr1\t28\tT\t1\t.\t=\nchr1\t29\tT\t1\t.\t<\nchr1\t30\tT\t1\t.\t<\nchr1\t31\tT\t1\t.\t;\nchr1\t32\tT\t1\t.\t;\nchr1\t33\tT\t1\t.\t;\nchr1\t34\tT\t1\t.$\t:\n",
  )
}
