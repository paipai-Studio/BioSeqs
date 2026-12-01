///|
/// Tests for `bcftools concat` and `samtools subsample` CLI wiring.

///|
let cs_vcf_a : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=1000>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
  "chr1\t100\t.\tA\tC\t30\tPASS\t.\tGT\t0/1\n"

///|
let cs_vcf_b : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=1000>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
  "chr1\t200\t.\tG\tT\t30\tPASS\t.\tGT\t1/1\n"

///|
test "bcftools_cli_concat" {
  let out = @src.bcftools_run(["concat"], "", inputs=[cs_vcf_a, cs_vcf_b]) catch {
    _ => abort("concat")
  }
  assert_true(out.contains("chr1\t100"))
  assert_true(out.contains("chr1\t200"))
  assert_true(out.contains("\tFORMAT\tS1"))
}

///|
test "bcftools_cli_concat_requires_inputs" {
  let raised = try {
    ignore(@src.bcftools_run(["concat"], ""))
    false
  } catch {
    @src.PysamCliError(_) => true
  }
  assert_true(raised)
}

///|
test "samtools_cli_subsample" {
  let all = @src.samtools_run(["subsample", "-s", "1.0"], cli_sam) catch {
    _ => abort("subsample 1.0")
  }
  assert_true(all.contains("r1\t0\tchr1\t101"))
  assert_true(all.contains("r2\t4\tchr1\t0"))
  let none = @src.samtools_run(["subsample", "-s", "0.0"], cli_sam) catch {
    _ => abort("subsample 0.0")
  }
  assert_true(none.contains("@HD"))
  assert_true(!none.contains("r1\t0\tchr1\t101"))
  let default = @src.samtools_run(["subsample"], cli_sam) catch {
    _ => abort("subsample default")
  }
  assert_true(default.contains("@HD"))
  let first = @src.samtools_run(["subsample", "-s", "0.5"], cli_sam) catch {
    _ => abort("subsample 0.5 a")
  }
  let second = @src.samtools_run(["subsample", "-s", "0.5"], cli_sam) catch {
    _ => abort("subsample 0.5 b")
  }
  assert_eq(first, second)
}

///|
test "samtools_cli_subsample_rejects_bad_fraction" {
  let raised = try {
    ignore(@src.samtools_run(["subsample", "-s", "1.5"], cli_sam))
    false
  } catch {
    @src.PysamCliError(_) => true
  }
  assert_true(raised)
}
