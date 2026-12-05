///|
/// Stage-1 standard CRAM 3.0 writer. The generated stream was validated
/// out-of-tree with `samtools view -T ref.fa` (samtools 1.21), which read the
/// records back byte-for-byte. Here we assert the structural invariants and a
/// round-trip through the CRAM 3.0 parser (SEQ recovered from the reference,
/// QUAL from the QS stream, CIGAR rebuilt as M from the absence of features).
test "CRAM 3.0 write: bam_to_cram_v3 round-trips" {
  let refseq = "CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAACTGGCAGGGCTTTTAGTCGTG"
  let read = refseq[0:10].to_owned()
  let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n" +
    "r1\t0\tchr1\t1\t60\t10M\t*\t0\t0\t" +
    read +
    "\tIIIIIIIIII\n" +
    "r2\t0\tchr1\t1\t60\t10M\t*\t0\t0\t" +
    read +
    "\tIIIIIIIIII\n"
  let ref_fa = ">chr1\n" + refseq + "\n"
  let bam = @src.sam_to_bam(sam)
  let cram = @src.bam_to_cram_v3(bam, reference=ref_fa)
  // structural invariants of a CRAM 3.0 stream
  assert_eq(cram[0:4].to_owned(), "CRAM")
  assert_eq(cram[4].to_int() & 0xFF, 3)
  assert_eq(cram[5].to_int() & 0xFF, 0)
  // round-trip through the CRAM 3.0 parser
  let recs = @src.parse_cram_v3_records(cram, refseq)
  assert_eq(recs.length(), 2)
  assert_eq(recs[0].name, "r1")
  assert_eq(recs[0].pos, 1)
  assert_eq(recs[0].mapq, 60)
  assert_eq(recs[0].cigar, "10M")
  assert_eq(recs[0].seq, read)
  assert_eq(recs[0].qual, "IIIIIIIIII")
  assert_eq(recs[1].name, "r2")
  assert_eq(recs[1].pos, 1)
  assert_eq(recs[1].cigar, "10M")
  assert_eq(recs[1].seq, read)
  assert_eq(recs[1].qual, "IIIIIIIIII")
}

///|
/// Reads that need read features (substitutions/indels) are rejected in
/// stage 1 rather than being silently mis-encoded.
test "CRAM 3.0 write: rejects non-match reads (stage 1)" {
  let refseq = "CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAACTGGCAGGGCTTTTAGTCGTG"
  // read with a mismatch against the reference (2nd base changed)
  let read = "CT" + refseq[2:10].to_owned()
  let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n" +
    "rm\t0\tchr1\t1\t60\t10M\t*\t0\t0\t" +
    read +
    "\tIIIIIIIIII\n"
  let ref_fa = ">chr1\n" + refseq + "\n"
  let bam = @src.sam_to_bam(sam)
  let raised = try {
    ignore(@src.bam_to_cram_v3(bam, reference=ref_fa))
    false
  } catch {
    @src.CramError(_) => true
  }
  assert_true(raised)
}

///|
/// Stage 1 encodes AP as a constant, so reads at different start positions
/// must be rejected (otherwise they would all collapse to the slice start).
test "CRAM 3.0 write: rejects reads at different positions (stage 1)" {
  let refseq = "CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAACTGGCAGGGCTTTTAGTCGTG"
  let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n" +
    "p1\t0\tchr1\t1\t60\t10M\t*\t0\t0\t" +
    refseq[0:10].to_owned() +
    "\tIIIIIIIIII\n" +
    "p2\t0\tchr1\t11\t60\t10M\t*\t0\t0\t" +
    refseq[10:20].to_owned() +
    "\tIIIIIIIIII\n"
  let ref_fa = ">chr1\n" + refseq + "\n"
  let bam = @src.sam_to_bam(sam)
  let raised = try {
    ignore(@src.bam_to_cram_v3(bam, reference=ref_fa))
    false
  } catch {
    @src.CramError(_) => true
  }
  assert_true(raised)
}
