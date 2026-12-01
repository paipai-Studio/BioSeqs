///|
/// Tests for P1-18 annotate, P2-16 view -c/-L, P2-17 norm -f and P2-7 sort.

///|
let avn_vcf_target : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=1000>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
  "chr1\t100\t.\tA\tC\t30\tPASS\tDP=3\tGT\t0/1\n"

///|
let avn_vcf_source : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=1000>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
  "chr1\t100\t.\tA\tC\t30\tPASS\tDP=7\tGT\t0/1\n"

///|
test "bcftools_cli_annotate_from_vcf" {
  let out = @src.bcftools_run(
    ["annotate", "-c", "INFO/DP"],
    avn_vcf_target,
    second=avn_vcf_source,
  ) catch {
    _ => abort("annotate vcf")
  }
  assert_true(out.contains("DP=7"))
  assert_true(!out.contains("DP=3"))
}

///|
test "bcftools_cli_annotate_from_bed" {
  let bed = "chr1\t99\t100\toverlap1\n"
  let out = @src.bcftools_run(
    ["annotate", "-c", "INFO/REGION"],
    avn_vcf_target,
    bed~,
  ) catch {
    _ => abort("annotate bed")
  }
  assert_true(out.contains("REGION=overlap1"))
}

///|
test "bcftools_cli_annotate_requires_payload" {
  let raised = try {
    ignore(@src.bcftools_run(["annotate"], avn_vcf_target))
    false
  } catch {
    @src.PysamCliError(_) => true
  }
  assert_true(raised)
}

///|
test "samtools_cli_view_count_and_bed" {
  let count = @src.samtools_run(["view", "-c"], cli_sam) catch {
    _ => abort("view -c")
  }
  assert_eq(count, "2\n")
  let mapped = @src.samtools_run(["view", "-F", "0x4", "-c"], cli_sam) catch {
    _ => abort("view -F -c")
  }
  assert_eq(mapped, "1\n")
  let bed = "chr1\t100\t104\n"
  let ranged = @src.samtools_run(["view", "-L"], cli_sam, bed~) catch {
    _ => abort("view -L")
  }
  assert_true(ranged.contains("r1"))
  assert_true(!ranged.contains("r2"))
}

///|
test "samtools_cli_view_bed_requires_payload" {
  let raised = try {
    ignore(@src.samtools_run(["view", "-L"], cli_sam))
    false
  } catch {
    @src.PysamCliError(_) => true
  }
  assert_true(raised)
}

///|
let avn_norm_ref : String = ">chr1\nACGTACGT\n"

///|
let avn_norm_vcf : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=8>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
  "chr1\t2\t.\tC\tG\t30\tPASS\t.\tGT\t0/1\n" +
  "chr1\t3\t.\tA\tT\t30\tPASS\t.\tGT\t0/1\n"

///|
test "bcftools_cli_norm_ref_check" {
  let out = @src.bcftools_run(
    ["norm", "-f"],
    avn_norm_vcf,
    reference=avn_norm_ref,
  ) catch {
    _ => abort("norm -f")
  }
  assert_true(out.contains("chr1\t2"))
  assert_true(!out.contains("chr1\t3"))
}

///|
test "bcftools_cli_norm_ref_requires_payload" {
  let raised = try {
    ignore(@src.bcftools_run(["norm", "-f"], avn_norm_vcf))
    false
  } catch {
    @src.PysamCliError(_) => true
  }
  assert_true(raised)
}

///|
test "bam_sort_is_idempotent_and_ordered" {
  let raw = @src.base64_decode(test_bam_base64)
  let bam = @src.parse_bam(raw) catch { _ => abort("parse_bam") }
  let once = @src.bam_sort(bam)
  let twice = @src.bam_sort(once)
  assert_eq(once.records.length(), twice.records.length())
  for i = 0; i < once.records.length(); i = i + 1 {
    assert_eq(once.records[i].qname, twice.records[i].qname)
    if i > 0 {
      let prev = once.records[i - 1]
      let cur = once.records[i]
      assert_true(
        prev.ref_id < cur.ref_id ||
        (prev.ref_id == cur.ref_id && prev.pos <= cur.pos),
      )
    }
  }
}
