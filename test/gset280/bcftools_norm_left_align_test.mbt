///|
/// Tests for bcftools norm -f left-alignment / indel normalisation.

///|
fn norm_left_align_vcf() -> String {
  "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
  "chr1\t4\t.\tAA\tA\t60\tPASS\t.\n" +
  "chr1\t2\t.\tA\tAA\t60\tPASS\t.\n" +
  "chr1\t2\t.\tAA\tAT\t60\tPASS\t.\n" +
  "chr1\t3\t.\tC\tT\t60\tPASS\t.\n" +
  "chr2\t1\t.\tA\tT\t60\tPASS\t.\n"
}

///|
let norm_left_align_fasta = ">chr1\nGAAAAT\n"

///|
test "P2: left-align deletion in homopolymer" {
  let out = @src.vcf_norm_check_ref(
    @src.parse_vcf(norm_left_align_vcf()),
    norm_left_align_fasta,
  )
  // mismatch (chr1:3 C vs A) and unknown chrom (chr2) are dropped
  assert_eq(out.records.length(), 3)
  assert_eq(out.records[0].pos, 1)
  assert_eq(out.records[0].ref_seq, "GA")
  assert_eq(out.records[0].alt[0], "G")
}

///|
test "P2: left-align insertion in homopolymer" {
  let out = @src.vcf_norm_check_ref(
    @src.parse_vcf(norm_left_align_vcf()),
    norm_left_align_fasta,
  )
  assert_eq(out.records[1].pos, 1)
  assert_eq(out.records[1].ref_seq, "G")
  assert_eq(out.records[1].alt[0], "GA")
}

///|
test "P2: trim shared prefix to SNP" {
  let out = @src.vcf_norm_check_ref(
    @src.parse_vcf(norm_left_align_vcf()),
    norm_left_align_fasta,
  )
  assert_eq(out.records[2].pos, 3)
  assert_eq(out.records[2].ref_seq, "A")
  assert_eq(out.records[2].alt[0], "T")
}

///|
test "E: left-align STR tandem repeat" {
  let vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
    "chr1\t2\t.\tATAT\tAT\t60\tPASS\t.\n"
  let out = @src.vcf_norm_check_ref(@src.parse_vcf(vcf), ">chr1\nCATATATG\n")
  assert_eq(out.records.length(), 1)
  assert_eq(out.records[0].pos, 1)
  assert_eq(out.records[0].ref_seq, "CAT")
  assert_eq(out.records[0].alt[0], "C")
}

///|
test "E: multi-ALT insertions left-align together" {
  let vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
    "chr1\t2\t.\tA\tAA,AAA\t60\tPASS\t.\n"
  let out = @src.vcf_norm_check_ref(@src.parse_vcf(vcf), ">chr1\nGAAAAT\n")
  assert_eq(out.records.length(), 1)
  assert_eq(out.records[0].pos, 1)
  assert_eq(out.records[0].ref_seq, "G")
  assert_eq(out.records[0].alt.length(), 2)
  assert_eq(out.records[0].alt[0], "GA")
  assert_eq(out.records[0].alt[1], "GAA")
}

///|
test "E: inconsistent multi-ALT normalises jointly (bcftools-like)" {
  let vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
    "chr1\t2\t.\tAA\tA,AAA\t60\tPASS\t.\n"
  let out = @src.vcf_norm_check_ref(@src.parse_vcf(vcf), ">chr1\nGAAAAT\n")
  assert_eq(out.records.length(), 1)
  assert_eq(out.records[0].pos, 1)
  assert_eq(out.records[0].ref_seq, "GA")
  assert_eq(out.records[0].alt.length(), 2)
  assert_eq(out.records[0].alt[0], "G")
  assert_eq(out.records[0].alt[1], "GAA")
}

///|
test "J: norm parity with bcftools 1.21 golden (STR/multi-ALT/homopolymer)" {
  let vcf = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=13>\n" +
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
    "chr1\t2\t.\tATAT\tAT\t60\tPASS\t.\n" +
    "chr1\t9\t.\tA\tAA,AAA\t60\tPASS\t.\n" +
    "chr1\t10\t.\tAA\tA\t60\tPASS\t.\n"
  let out = @src.vcf_norm_check_ref(
    @src.parse_vcf(vcf),
    ">chr1\nCATATATGAAAAT\n",
  )
  // Golden from `bcftools norm -f ref.fa input.vcf` (bcftools 1.21 + htslib 1.21):
  //   chr1 1 . CAT C
  //   chr1 8 . G   GA,GAA
  //   chr1 8 . GA  G
  assert_eq(out.records.length(), 3)
  assert_eq(out.records[0].pos, 1)
  assert_eq(out.records[0].ref_seq, "CAT")
  assert_eq(out.records[0].alt[0], "C")
  assert_eq(out.records[1].pos, 8)
  assert_eq(out.records[1].ref_seq, "G")
  assert_eq(out.records[1].alt.length(), 2)
  assert_eq(out.records[1].alt[0], "GA")
  assert_eq(out.records[1].alt[1], "GAA")
  assert_eq(out.records[2].pos, 8)
  assert_eq(out.records[2].ref_seq, "GA")
  assert_eq(out.records[2].alt[0], "G")
}

///|
test "S: norm parity with bcftools golden (indel/MNV/complex multi-ALT)" {
  let vcf = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=16>\n" +
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
    "chr1\t2\t.\tCG\tC,CGT\t60\tPASS\t.\n" +
    "chr1\t5\t.\tA\tAT\t60\tPASS\t.\n" +
    "chr1\t9\t.\tAC\tA\t60\tPASS\t.\n" +
    "chr1\t13\t.\tAC\tGT\t60\tPASS\t.\n"
  let out = @src.vcf_norm_check_ref(
    @src.parse_vcf(vcf),
    ">chr1\nACGTACGTACGTACGT\n",
  )
  // Golden from `bcftools norm -f ref3.fa input3.vcf` (bcftools 1.21):
  //   chr1 2  . CG C,CGT
  //   chr1 5  . A  AT
  //   chr1 9  . AC A
  //   chr1 13 . AC GT
  assert_eq(out.records.length(), 4)
  assert_eq(out.records[0].pos, 2)
  assert_eq(out.records[0].ref_seq, "CG")
  assert_eq(out.records[0].alt.length(), 2)
  assert_eq(out.records[0].alt[0], "C")
  assert_eq(out.records[0].alt[1], "CGT")
  assert_eq(out.records[1].pos, 5)
  assert_eq(out.records[1].ref_seq, "A")
  assert_eq(out.records[1].alt[0], "AT")
  assert_eq(out.records[2].pos, 9)
  assert_eq(out.records[2].ref_seq, "AC")
  assert_eq(out.records[2].alt[0], "A")
  assert_eq(out.records[3].pos, 13)
  assert_eq(out.records[3].ref_seq, "AC")
  assert_eq(out.records[3].alt[0], "GT")
}
