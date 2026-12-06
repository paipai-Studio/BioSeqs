///|
/// Stage-2 standard CRAM 3.0 writer: reference-matching reads with X
/// (substitution), I (insertion) and D (deletion) read features. The generated
/// streams were validated out-of-tree with `samtools view -T ref.fa`
/// (samtools 1.21), which reconstructed SEQ and CIGAR byte-for-byte. Here we
/// assert the structural invariants and a round-trip through the CRAM 3.0
/// parser (SEQ from reference+features, QUAL from the QS stream, CIGAR rebuilt
/// from FN/FC/FP/BS/IN/DL).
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
/// A single substitution (X feature) is encoded as an EXTERNAL BS byte with a
/// CRAM substitution-matrix code; the read round-trips with its original SEQ.
test "CRAM 3.0 write: supports substitution (X) feature" {
  let refseq = "CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAACTGGCAGGGCTTTTAGTCGTG"
  // read differs from reference at position 3 (ref 'G' -> read 'A')
  let read = "CC" + "A" + refseq[3:10].to_owned()
  let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n" +
    "rx\t0\tchr1\t1\t60\t10M\t*\t0\t0\t" +
    read +
    "\tIIIIIIIIII\n"
  let ref_fa = ">chr1\n" + refseq + "\n"
  let bam = @src.sam_to_bam(sam)
  let cram = @src.bam_to_cram_v3(bam, reference=ref_fa)
  let recs = @src.parse_cram_v3_records(cram, refseq)
  assert_eq(recs.length(), 1)
  assert_eq(recs[0].cigar, "10M")
  assert_eq(recs[0].seq, read)
  assert_eq(recs[0].qual, "IIIIIIIIII")
}

///|
/// An insertion (I feature) is carried by the BYTE_ARRAY_STOP IN series; the
/// CIGAR is rebuilt as 6M2I6M and SEQ keeps the inserted bases.
test "CRAM 3.0 write: supports insertion (I) feature" {
  let refseq = "CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAACTGGCAGGGCTTTTAGTCGTG"
  // 6M2I6M at pos 5: ref[4:10] + "GG" + ref[10:16]
  let read = refseq[4:10].to_owned() + "GG" + refseq[10:16].to_owned()
  let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n" +
    "ri\t0\tchr1\t5\t60\t6M2I6M\t*\t0\t0\t" +
    read +
    "\tIIIIIIIIIIIIII\n"
  let ref_fa = ">chr1\n" + refseq + "\n"
  let bam = @src.sam_to_bam(sam)
  let cram = @src.bam_to_cram_v3(bam, reference=ref_fa)
  let recs = @src.parse_cram_v3_records(cram, refseq)
  assert_eq(recs.length(), 1)
  assert_eq(recs[0].pos, 5)
  assert_eq(recs[0].cigar, "6M2I6M")
  assert_eq(recs[0].seq, read)
}

///|
/// A deletion (D feature) is carried by the EXTERNAL DL int series; the CIGAR is
/// rebuilt as 4M2D8M and SEQ omits the deleted reference bases.
test "CRAM 3.0 write: supports deletion (D) feature" {
  let refseq = "CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAACTGGCAGGGCTTTTAGTCGTG"
  // 4M2D8M at pos 1: ref[0:4] then skip ref[4:6], then ref[6:14]
  let read = refseq[0:4].to_owned() + refseq[6:14].to_owned()
  let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n" +
    "rd\t0\tchr1\t1\t60\t4M2D8M\t*\t0\t0\t" +
    read +
    "\tIIIIIIIIIIII\n"
  let ref_fa = ">chr1\n" + refseq + "\n"
  let bam = @src.sam_to_bam(sam)
  let cram = @src.bam_to_cram_v3(bam, reference=ref_fa)
  let recs = @src.parse_cram_v3_records(cram, refseq)
  assert_eq(recs.length(), 1)
  assert_eq(recs[0].cigar, "4M2D8M")
  assert_eq(recs[0].seq, read)
}

///|
/// A reverse-strand read carrying an insertion: the full SAM flag travels in the
/// EXTERNAL BF series and the I feature still reconstructs correctly.
test "CRAM 3.0 write: supports reverse-strand read with insertion" {
  let refseq = "CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAACTGGCAGGGCTTTTAGTCGTG"
  // 3M1I6M at pos 1
  let read = refseq[0:3].to_owned() + "A" + refseq[3:9].to_owned()
  let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n" +
    "rv\t16\tchr1\t1\t60\t3M1I6M\t*\t0\t0\t" +
    read +
    "\tIIIIIIIIII\n"
  let ref_fa = ">chr1\n" + refseq + "\n"
  let bam = @src.sam_to_bam(sam)
  let cram = @src.bam_to_cram_v3(bam, reference=ref_fa)
  let recs = @src.parse_cram_v3_records(cram, refseq)
  assert_eq(recs.length(), 1)
  assert_eq(recs[0].flag, 16)
  assert_eq(recs[0].cigar, "3M1I6M")
  assert_eq(recs[0].seq, read)
}

///|
/// Soft-clipped reads are outside the stage-2 subset (only M/=/X/I/D are
/// supported); they must raise `CramError` rather than be silently mis-encoded.
test "CRAM 3.0 write: rejects soft-clipped reads" {
  let refseq = "CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAACTGGCAGGGCTTTTAGTCGTG"
  // 3S7M : three soft-clipped bases then 7 matches
  let read = "AAA" + refseq[0:7].to_owned()
  let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n" +
    "rs\t0\tchr1\t1\t60\t3S7M\t*\t0\t0\t" +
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
/// Different start positions, read lengths and mapping qualities are supported
/// via EXTERNAL-encoded AP/RL/MQ series (verified out-of-tree with samtools).
test "CRAM 3.0 write: supports different positions/lengths/mapq" {
  let refseq = "CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAACTGGCAGGGCTTTTAGTCGTG"
  let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n" +
    "p1\t0\tchr1\t1\t60\t10M\t*\t0\t0\t" +
    refseq[0:10].to_owned() +
    "\tIIIIIIIIII\n" +
    "p2\t0\tchr1\t5\t50\t12M\t*\t0\t0\t" +
    refseq[4:16].to_owned() +
    "\tIIIIIIIIIIII\n" +
    "p3\t0\tchr1\t21\t60\t10M\t*\t0\t0\t" +
    refseq[20:30].to_owned() +
    "\tIIIIIIIIII\n"
  let ref_fa = ">chr1\n" + refseq + "\n"
  let bam = @src.sam_to_bam(sam)
  let cram = @src.bam_to_cram_v3(bam, reference=ref_fa)
  let recs = @src.parse_cram_v3_records(cram, refseq)
  assert_eq(recs.length(), 3)
  assert_eq(recs[0].pos, 1)
  assert_eq(recs[1].pos, 5)
  assert_eq(recs[1].mapq, 50)
  assert_eq(recs[1].cigar, "12M")
  assert_eq(recs[1].seq, refseq[4:16].to_owned())
  assert_eq(recs[2].pos, 21)
  assert_eq(recs[2].cigar, "10M")
}

///|
/// Reverse-strand reads are supported via EXTERNAL-encoded BF (the full SAM
/// flag is stored per read); verified out-of-tree with samtools.
test "CRAM 3.0 write: supports reverse-strand reads" {
  let refseq = "CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAACTGGCAGGGCTTTTAGTCGTG"
  let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n" +
    "rf\t16\tchr1\t1\t60\t10M\t*\t0\t0\t" +
    refseq[0:10].to_owned() +
    "\tIIIIIIIIII\n"
  let ref_fa = ">chr1\n" + refseq + "\n"
  let bam = @src.sam_to_bam(sam)
  let cram = @src.bam_to_cram_v3(bam, reference=ref_fa)
  let recs = @src.parse_cram_v3_records(cram, refseq)
  assert_eq(recs.length(), 1)
  assert_eq(recs[0].flag, 16)
  assert_eq(recs[0].seq, refseq[0:10].to_owned())
}

///|
/// Byte-pattern containment check over the (single-byte-char) CRAM stream.
fn v3_contains(data : String, pattern : Array[Int32]) -> Bool {
  let n = data.length()
  let m = pattern.length()
  if m == 0 || m > n {
    return false
  }
  let mut i = 0
  while i <= n - m {
    let mut j = 0
    let mut ok = true
    while j < m {
      if (data.unsafe_get(i + j).to_int() & 0xFF) != (pattern[j] & 0xFF) {
        ok = false
        j = m
      } else {
        j = j + 1
      }
    }
    if ok {
      return true
    }
    i = i + 1
  }
  false
}

///|
/// Auxiliary tags: a TD tag dictionary in the preservation map, per-record TL
/// combination indexes and a tag encoding map (Z/H strings via BYTE_ARRAY_STOP,
/// integers via BYTE_ARRAY_LEN). The streams were validated out-of-tree with
/// `samtools view -T` (samtools 1.21), which reconstructed every tag
/// byte-for-byte — including `AS:i:9`, whose value byte 0x09 would collide
/// with the STOP byte of the string codec, and negative/wide integers
/// (i8/i16/i32 encodings).
test "CRAM 3.0 write: supports auxiliary tags" {
  let refseq = "CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAACTGGCAGGGCTTTTAGTCGTG"
  let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n" +
    "t1\t0\tchr1\t1\t60\t10M\t*\t0\t0\t" +
    "CCGTAATGCC" +
    "\tIIIIIIIIII\tNM:i:0\tAS:i:20\tRG:Z:grp1\n" +
    "t2\t0\tchr1\t5\t60\t10M\t*\t0\t0\t" +
    refseq[4:14].to_owned() +
    "\tIIIIIIIIII\tNM:i:1\tAS:i:18\tRG:Z:grp1\n"
  let ref_fa = ">chr1\n" + refseq + "\n"
  let bam = @src.sam_to_bam(sam)
  let cram = @src.bam_to_cram_v3(bam, reference=ref_fa)
  assert_eq(cram[0:4].to_owned(), "CRAM")
  // The TD dictionary ("NMC"+"ASC"+"RGZ"+"cFC") is stored verbatim inside the
  // (uncompressed) compression header block.
  assert_true(
    v3_contains(cram, [
      0x4E, 0x4D, 0x43, 0x41, 0x53, 0x43, 0x52, 0x47, 0x5A, 0x63, 0x46, 0x43, 0x00,
    ]),
  )
  // The TL block (EXTERNAL content id 30) carries one itf8 index per record.
  assert_true(v3_contains(cram, [0x00, 0x04, 0x1E, 0x02, 0x02]))
  let recs = @src.parse_cram_v3_records(cram, refseq)
  assert_eq(recs.length(), 2)
  assert_eq(recs[0].name, "t1")
  assert_eq(recs[0].pos, 1)
  assert_eq(recs[0].seq, "CCGTAATGCC")
  assert_eq(recs[1].name, "t2")
  assert_eq(recs[1].pos, 5)
}

///|
/// Integer tag values cross the 8/16/32-bit boundaries (and negatives), each
/// stored with the narrowest BAM aux type; the writer refuses B-array tags.
test "CRAM 3.0 write: integer tag widths and unsupported tag kinds" {
  let refseq = "CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAACTGGCAGGGCTTTTAGTCGTG"
  let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n" +
    "i1\t0\tchr1\t1\t60\t10M\t*\t0\t0\t" +
    refseq[0:10].to_owned() +
    "\tIIIIIIIIII\tNM:i:100000\tZZ:i:-400\n" +
    "i2\t0\tchr1\t5\t60\t10M\t*\t0\t0\t" +
    refseq[4:14].to_owned() +
    "\tIIIIIIIIII\tNM:i:9\tQQ:Z:\n"
  let ref_fa = ">chr1\n" + refseq + "\n"
  let bam = @src.sam_to_bam(sam)
  let cram = @src.bam_to_cram_v3(bam, reference=ref_fa)
  // TD dictionary: i1 = "NM"+"i"(i32), "ZZ"+"s"(i16), cF; i2 = "NM"+"C"(u8),
  // "QQ"+"Z", cF.
  assert_true(
    v3_contains(cram, [
      0x4E, 0x4D, 0x69, 0x5A, 0x5A, 0x73, 0x63, 0x46, 0x43, 0x00, 0x4E, 0x4D, 0x43,
      0x51, 0x51, 0x5A, 0x63, 0x46, 0x43, 0x00,
    ]),
  )
  let recs = @src.parse_cram_v3_records(cram, refseq)
  assert_eq(recs.length(), 2)
  // B-array tags must be rejected with a clear error.
  let sam_bad = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n" +
    "b1\t0\tchr1\t1\t60\t10M\t*\t0\t0\t" +
    refseq[0:10].to_owned() +
    "\tIIIIIIIIII\tBC:B:i,1,2,3\n"
  let bam_bad = @src.sam_to_bam(sam_bad)
  let raised = try {
    ignore(@src.bam_to_cram_v3(bam_bad, reference=ref_fa))
    false
  } catch {
    @src.CramError(_) => true
  }
  assert_true(raised)
}
