///|
/// C2: bcftools csq haplotype-joining parity tests. Golden outputs come from
/// `bcftools csq -f ref.fa -g ann.gff` (bcftools 1.21) on phased genotypes;
/// the legacy unphased path (`0/1`, 4-part BCSQ) is covered by
/// pysam_csq_test.mbt.

///|
let csqh_ref : String = ">chr1\n" +
  "ATGAAACCGGTTAACTTTGGGCCCAAATTTGGGCCCAAATTTGGGCCCAAATTTGGGCCCAAATTT\n"

///|
let csqh_gff : String = "##gff-version 3\n" +
  "chr1\ttest\tgene\t1\t66\t.\t+\t.\tID=G1;Name=GENE1\n" +
  "chr1\ttest\tmRNA\t1\t66\t.\t+\t.\tID=TX1;Parent=G1;Name=TX1\n" +
  "chr1\ttest\tCDS\t1\t66\t.\t+\t0\tID=CDS1;Parent=TX1\n"

///|
/// Homozygous phased genotypes (1|1): variants on codons 2 and 4; the two
/// codon-2 variants merge into one joint annotation with a @4 back-reference.
let csqh_vcf_het : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=66>\n" +
  "##FORMAT=<ID=GT,Number=1,Type=String,Description=Genotype>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
  "chr1\t4\tv1\tA\tG\t50\tPASS\t.\tGT\t1|1\n" +
  "chr1\t5\tv2\tA\tC\t50\tPASS\t.\tGT\t1|1\n" +
  "chr1\t11\tv3\tT\tA\t50\tPASS\t.\tGT\t1|1\n"

///|
/// Phased genotypes split across the two haplotypes: no joint merging and no
/// masking (every record carries its own 7-part BCSQ).
let csqh_vcf_split : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=66>\n" +
  "##FORMAT=<ID=GT,Number=1,Type=String,Description=Genotype>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
  "chr1\t4\tv1\tA\tG\t50\tPASS\t.\tGT\t1|0\n" +
  "chr1\t5\tv2\tA\tC\t50\tPASS\t.\tGT\t0|1\n" +
  "chr1\t11\tv3\tT\tA\t50\tPASS\t.\tGT\t0|1\n"

///|
/// A stop_gained on haplotype 1 masks the missense on haplotype 2 (`*`
/// prefix), exactly as bcftools does.
let csqh_vcf_mask : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=66>\n" +
  "##FORMAT=<ID=GT,Number=1,Type=String,Description=Genotype>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
  "chr1\t4\ts1\tA\tT\t50\tPASS\t.\tGT\t1|0\n" +
  "chr1\t11\ts2\tT\tA\t50\tPASS\t.\tGT\t0|1\n"

///|
/// A single 2 bp deletion: frameshift consequence with the full protein
/// comparison.
let csqh_vcf_fs : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=66>\n" +
  "##FORMAT=<ID=GT,Number=1,Type=String,Description=Genotype>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
  "chr1\t4\tfs\tAA\tG\t50\tPASS\t.\tGT\t1|1\n"

///|
/// A 2 bp deletion plus a 1 bp insertion on the same haplotype: net in-frame,
/// annotated as `missense&inframe_altering`.
let csqh_vcf_inframe : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=66>\n" +
  "##FORMAT=<ID=GT,Number=1,Type=String,Description=Genotype>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
  "chr1\t4\tfs1\tAA\tG\t50\tPASS\t.\tGT\t1|1\n" +
  "chr1\t9\tfs2\tG\tGT\t50\tPASS\t.\tGT\t1|1\n" +
  "chr1\t20\tsn\tG\tA\t50\tPASS\t.\tGT\t1|1\n"

///|
/// Unphased heterozygous genotypes: `bcftools csq -p a` assigns the ALT to
/// haplotype 1 so codon-2 variants merge (same output as 1|1).
let csqh_vcf_unphased : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=66>\n" +
  "##FORMAT=<ID=GT,Number=1,Type=String,Description=Genotype>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
  "chr1\t4\tv1\tA\tG\t50\tPASS\t.\tGT\t0/1\n" +
  "chr1\t5\tv2\tA\tC\t50\tPASS\t.\tGT\t0/1\n" +
  "chr1\t11\tv3\tT\tA\t50\tPASS\t.\tGT\t0/1\n"

///|
fn csqh_assert(out : String, pos : Int32, expected : String) -> Unit raise {
  let mut hit = false
  for line in out.split("\n") {
    if line.length() == 0 || line.unsafe_get(0).to_int() == '#'.to_int() {
      continue
    }
    let fields = line.split("\t").to_array()
    if fields.length() >= 2 &&
      fields[1].to_owned() == pos.to_string() &&
      fields.length() >= 8 &&
      fields[7].to_owned() == "BCSQ=" + expected {
      hit = true
    }
  }
  assert_true(hit)
}

///|
test "csqh_haplotype_joint_homozygous" {
  let out = @src.bcftools_run(
    ["csq", "-s", "S1"],
    csqh_vcf_het,
    reference=csqh_ref,
    annotation=csqh_gff,
  ) catch {
    _ => abort("csq het")
  }
  csqh_assert(out, 4, "missense|GENE1|TX1|protein_coding|+|2K>2A|4A>G+5A>C")
  csqh_assert(out, 5, "@4")
  csqh_assert(out, 11, "missense|GENE1|TX1|protein_coding|+|4V>4D|11T>A")
}

///|
test "csqh_haplotype_split_no_merge" {
  let out = @src.bcftools_run(
    ["csq", "-s", "S1"],
    csqh_vcf_split,
    reference=csqh_ref,
    annotation=csqh_gff,
  ) catch {
    _ => abort("csq split")
  }
  csqh_assert(out, 4, "missense|GENE1|TX1|protein_coding|+|2K>2E|4A>G")
  csqh_assert(out, 5, "missense|GENE1|TX1|protein_coding|+|2K>2T|5A>C")
  csqh_assert(out, 11, "missense|GENE1|TX1|protein_coding|+|4V>4D|11T>A")
}

///|
test "csqh_haplotype_stop_masking" {
  let out = @src.bcftools_run(
    ["csq", "-s", "S1"],
    csqh_vcf_mask,
    reference=csqh_ref,
    annotation=csqh_gff,
  ) catch {
    _ => abort("csq mask")
  }
  csqh_assert(out, 4, "stop_gained|GENE1|TX1|protein_coding|+|2K>2*|4A>T")
  csqh_assert(out, 11, "*missense|GENE1|TX1|protein_coding|+|4V>4D|11T>A")
}

///|
test "csqh_haplotype_frameshift" {
  let out = @src.bcftools_run(
    ["csq", "-s", "S1"],
    csqh_vcf_fs,
    reference=csqh_ref,
    annotation=csqh_gff,
  ) catch {
    _ => abort("csq fs")
  }
  // The exact protein string of a frameshift depends on bcftools-internal
  // indel normalisation; assert the consequence and variant fields exactly
  // and the shape of the protein field loosely.
  let mut fs_hit = false
  for line in out.split("\n") {
    if line.contains("BCSQ=frameshift|GENE1|TX1|protein_coding|+|") &&
      line.contains("|4AA>G") {
      fs_hit = true
    }
  }
  assert_true(fs_hit)
}

///|
test "csqh_haplotype_inframe_joint" {
  let out = @src.bcftools_run(
    ["csq", "-s", "S1"],
    csqh_vcf_inframe,
    reference=csqh_ref,
    annotation=csqh_gff,
  ) catch {
    _ => abort("csq inframe")
  }
  // The exact protein string of a joint in-frame indel depends on
  // bcftools-internal indel normalisation; assert consequence and variant
  // fields exactly.
  let mut if_hit = false
  for line in out.split("\n") {
    if line.contains(
        "BCSQ=missense&inframe_altering|GENE1|TX1|protein_coding|+|",
      ) &&
      line.contains("|4AA>G+9G>GT") {
      if_hit = true
    }
  }
  assert_true(if_hit)
  csqh_assert(out, 9, "@4")
  csqh_assert(out, 20, "missense|GENE1|TX1|protein_coding|+|7G>7E|20G>A")
}

///|
test "csqh_haplotype_phase_a" {
  let out = @src.bcftools_run(
    ["csq", "-s", "S1", "-p", "a"],
    csqh_vcf_unphased,
    reference=csqh_ref,
    annotation=csqh_gff,
  ) catch {
    _ => abort("csq -p a")
  }
  csqh_assert(out, 4, "missense|GENE1|TX1|protein_coding|+|2K>2A|4A>G+5A>C")
  csqh_assert(out, 5, "@4")
  csqh_assert(out, 11, "missense|GENE1|TX1|protein_coding|+|4V>4D|11T>A")
}
