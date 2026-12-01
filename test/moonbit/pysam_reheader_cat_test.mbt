///|
/// Tests for `bcftools reheader` and `samtools cat` CLI wiring.

///|
let rh_header : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=1000>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS3\n"

///|
test "bcftools_cli_reheader" {
  let out = @src.bcftools_run(["reheader"], view_vcf, header=rh_header) catch {
    _ => abort("reheader")
  }
  assert_true(out.contains("\tFORMAT\tS3"))
  assert_true(out.contains("chr1\t100"))
  assert_true(out.contains("chr2\t300"))
  assert_true(!out.contains("\tS1"))
}

///|
test "bcftools_cli_reheader_requires_header" {
  let raised = try {
    ignore(@src.bcftools_run(["reheader"], view_vcf))
    false
  } catch {
    @src.PysamCliError(_) => true
  }
  assert_true(raised)
}

///|
test "samtools_cli_cat" {
  let out = @src.samtools_run(["cat"], "", inputs=[cli_sam, cli_sam]) catch {
    _ => abort("cat")
  }
  assert_eq(mc_count(out, "r1\t0\tchr1\t101"), 2)
}

///|
test "samtools_cli_cat_requires_inputs" {
  let raised = try {
    ignore(@src.samtools_run(["cat"], ""))
    false
  } catch {
    @src.PysamCliError(_) => true
  }
  assert_true(raised)
}
