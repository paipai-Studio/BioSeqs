///|
/// Tests for the in-memory `bcftools csq` consequence annotation.

///|
let csq_ref : String = ">chr1\nATGAAACCCGGGTTTAAATAA\n"

///|
let csq_gff : String = "##gff-version 3\n" +
  "chr1\t.\tCDS\t1\t21\t.\t+\t0\tID=cds1;Parent=tx1;gene=GENE1\n"

///|
let csq_vcf : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=21>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
  "chr1\t4\t.\tA\tT\t30\tPASS\t.\tGT\t1/1\n" +
  "chr1\t12\t.\tG\tA\t30\tPASS\t.\tGT\t1/1\n" +
  "chr1\t7\t.\tC\tG\t30\tPASS\t.\tGT\t1/1\n"

///|
let csq_ref_neg : String = ">chr2\nTTATTTAAACCCGGGTTTCAT\n"

///|
let csq_gff_neg : String = "##gff-version 3\n" +
  "chr2\t.\tCDS\t1\t21\t.\t-\t0\tID=cds2;Parent=tx2;gene=GENE2\n"

///|
let csq_vcf_neg : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr2,length=21>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
  "chr2\t18\t.\tT\tA\t30\tPASS\t.\tGT\t1/1\n"

///|
test "bcftools_csq_consequences" {
  let out = @src.bcftools_run(
    ["csq", "-s", "S1"],
    csq_vcf,
    reference=csq_ref,
    annotation=csq_gff,
  ) catch {
    _ => abort("csq")
  }
  assert_true(out.contains("##INFO=<ID=BCSQ"))
  assert_true(out.contains("BCSQ=stop_gained|GENE1|tx1|p.K2*"))
  assert_true(out.contains("BCSQ=synonymous_variant|GENE1|tx1|"))
  assert_true(out.contains("BCSQ=missense_variant|GENE1|tx1|p.P3A"))
}

///|
test "bcftools_csq_minus_strand" {
  let out = @src.bcftools_run(
    ["csq"],
    csq_vcf_neg,
    reference=csq_ref_neg,
    annotation=csq_gff_neg,
  ) catch {
    _ => abort("csq")
  }
  assert_true(out.contains("BCSQ=stop_gained|GENE2|tx2|p.K2*"))
}

///|
test "bcftools_csq_requires_annotation" {
  let raised = try {
    ignore(@src.bcftools_run(["csq"], csq_vcf, reference=csq_ref))
    false
  } catch {
    @src.PysamCliError(_) => true
  }
  assert_true(raised)
}

///|
test "bcftools_csq_requires_reference" {
  let raised = try {
    ignore(@src.bcftools_run(["csq"], csq_vcf, annotation=csq_gff))
    false
  } catch {
    @src.PysamCliError(_) => true
  }
  assert_true(raised)
}
