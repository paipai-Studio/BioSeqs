///|
/// Tests for `bcftools query -f` format strings and the samtools
/// fixmate/markdup/reheader CLI wiring.

///|
let qf_vcf : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=1000>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n" +
  "chr1\t100\t.\tA\tC\t30\tPASS\tDP=5\tGT\t0/1\t0/0\n" +
  "chr1\t200\t.\tG\tT\t40\tq10\tDP=9\tGT\t1/1\t0/1\n"

///|
test "bcftools_query_format_strings" {
  let tabular = @src.bcftools_run(["query", "-f", "%CHROM\\t%POS\\n"], qf_vcf) catch {
    _ => abort("query -f")
  }
  assert_eq(tabular, "chr1\t100\nchr1\t200\n")
  let colon = @src.bcftools_run(["query", "-f", "%CHROM:%POS\\n"], qf_vcf) catch {
    _ => abort("query colon")
  }
  assert_eq(colon, "chr1:100\nchr1:200\n")
  let samples = @src.bcftools_run(
    ["query", "-f", "%CHROM\\t%POS\\t[%GT]\\n"],
    qf_vcf,
  ) catch {
    _ => abort("query samples")
  }
  assert_eq(samples, "chr1\t100\t0/1\t0/0\nchr1\t200\t1/1\t0/1\n")
  let info = @src.bcftools_run(["query", "-f", "%CHROM\\t%INFO/DP\\n"], qf_vcf) catch {
    _ => abort("query info")
  }
  assert_eq(info, "chr1\t5\nchr1\t9\n")
}

///|
test "bcftools_query_default_unchanged" {
  let out = @src.bcftools_run(["query"], qf_vcf) catch {
    _ => abort("query default")
  }
  assert_eq(out, "chr1\t100\tA\tC\nchr1\t200\tG\tT\n")
}

///|
test "samtools_cli_fixmate_markdup_reheader" {
  let fixed = @src.samtools_run(["fixmate"], cli_sam) catch {
    _ => abort("fixmate")
  }
  assert_true(fixed.contains("r1"))
  let marked = @src.samtools_run(["markdup"], cli_sam) catch {
    _ => abort("markdup")
  }
  assert_true(marked.contains("r1"))
  let header = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:2000\n"
  let reheadered = @src.samtools_run(["reheader"], cli_sam, header~) catch {
    _ => abort("reheader")
  }
  assert_true(reheadered.contains("LN:2000"))
  assert_true(!reheadered.contains("LN:1000"))
  assert_true(reheadered.contains("r1"))
}

///|
test "samtools_cli_reheader_requires_header" {
  let raised = try {
    ignore(@src.samtools_run(["reheader"], cli_sam))
    false
  } catch {
    @src.PysamCliError(_) => true
  }
  assert_true(raised)
}
