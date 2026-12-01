///|
/// Tests for CLI merge/isec wiring and samtools coverage/bedcov.

///|
let mc_vcf_a : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=1000>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
  "chr1\t100\t.\tA\tC\t30\tPASS\t.\tGT\t0/1\n" +
  "chr1\t200\t.\tG\tT\t30\tPASS\t.\tGT\t1/1\n"

///|
let mc_vcf_b : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=1000>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\n" +
  "chr1\t100\t.\tA\tC\t30\tPASS\t.\tGT\t1/1\n" +
  "chr1\t300\t.\tC\tA\t30\tPASS\t.\tGT\t0/1\n"

///|
fn mc_count(s : String, pat : String) -> Int32 {
  let mut count = 0
  let mut i = 0
  while i + pat.length() <= s.length() {
    if s[i:i + pat.length()] == pat {
      count = count + 1
      i = i + pat.length()
    } else {
      i = i + 1
    }
  }
  count
}

///|
test "samtools_cli_merge_requires_inputs" {
  let out = @src.samtools_run(["merge"], "", inputs=[cli_sam, cli_sam]) catch {
    _ => abort("merge")
  }
  assert_true(out.contains("@HD"))
  assert_eq(mc_count(out, "r1\t0\tchr1\t101"), 2)
}

///|
test "bcftools_cli_merge_inputs" {
  let out = @src.bcftools_run(["merge"], "", inputs=[mc_vcf_a, mc_vcf_b]) catch {
    _ => abort("merge")
  }
  assert_true(out.contains("\tFORMAT\tS1"))
  assert_eq(mc_count(out, "chr1\t100"), 2)
  assert_true(out.contains("chr1\t200"))
  assert_true(out.contains("chr1\t300"))
}

///|
test "bcftools_cli_isec_modes" {
  let both = @src.bcftools_run(["isec"], mc_vcf_a, second=mc_vcf_b) catch {
    _ => abort("isec both")
  }
  assert_true(both.contains("chr1\t100"))
  assert_true(!both.contains("chr1\t200"))
  assert_true(!both.contains("chr1\t300"))
  let a_only = @src.bcftools_run(["isec", "-C"], mc_vcf_a, second=mc_vcf_b) catch {
    _ => abort("isec -C")
  }
  assert_true(a_only.contains("chr1\t200"))
  assert_true(!a_only.contains("chr1\t100"))
  let b_only = @src.bcftools_run(["isec", "-c"], mc_vcf_a, second=mc_vcf_b) catch {
    _ => abort("isec -c")
  }
  assert_true(b_only.contains("chr1\t300"))
  assert_true(!b_only.contains("chr1\t100"))
}

///|
test "samtools_cli_coverage" {
  let out = @src.samtools_run(["coverage"], cli_sam) catch {
    _ => abort("coverage")
  }
  assert_true(out.contains("#rname\tstartpos\tendpos"))
  assert_true(out.contains("chr1\t1\t1000\t1\t4\t"))
  let ranged = @src.samtools_run(["coverage", "-r", "chr1:100-110"], cli_sam) catch {
    _ => abort("coverage -r")
  }
  assert_true(ranged.contains("chr1\t100\t110\t1\t4\t"))
}

///|
test "samtools_cli_bedcov" {
  let bed = "chr1\t100\t104\tamp1\nchr1\t98\t102\tamp2\n"
  let out = @src.samtools_run(["bedcov"], cli_sam, bed~) catch {
    _ => abort("bedcov")
  }
  assert_true(out.contains("chr1\t100\t104\t4"))
  assert_true(out.contains("chr1\t98\t102\t2"))
}

///|
test "samtools_cli_bedcov_requires_bed" {
  let raised = try {
    ignore(@src.samtools_run(["bedcov"], cli_sam))
    false
  } catch {
    @src.PysamCliError(_) => true
  }
  assert_true(raised)
}
