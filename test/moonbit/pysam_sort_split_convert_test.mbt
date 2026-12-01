///|
/// Tests for `samtools sort -n/-t`, `samtools split` and `bcftools convert`.

///|
test "samtools_cli_sort_by_name" {
  let out = @src.samtools_run(["sort", "-n"], cli_sam) catch {
    _ => abort("sort -n")
  }
  let pos_r1 = out.find("r1\t0\tchr1").unwrap()
  let pos_r2 = out.find("r2\t4\t").unwrap()
  assert_true(pos_r1 < pos_r2)
}

///|
test "samtools_cli_sort_by_tag_runs" {
  let out = @src.samtools_run(["sort", "-t", "RG"], cli_sam) catch {
    _ => abort("sort -t")
  }
  assert_true(out.contains("r1"))
  assert_true(out.contains("r2"))
}

///|
test "samtools_cli_split_by_rg" {
  let out = @src.samtools_run(["split"], cli_sam) catch { _ => abort("split") }
  assert_true(out.contains("=== RG:unknown ==="))
  assert_true(out.contains("r1"))
}

///|
test "bcftools_cli_convert_vcf_to_bcf" {
  let bytes = @src.bcftools_run(["convert"], avn_vcf_target) catch {
    _ => abort("convert")
  }
  assert_true(bytes.has_prefix("BCF"))
  let back = @src.parse_bcf(bytes) catch { _ => abort("parse_bcf") }
  assert_eq(back.records.length(), 1)
  let rec = back.records[0]
  assert_eq(rec.chrom, "chr1")
  assert_eq(rec.pos, 100)
  assert_eq(rec.ref_seq, "A")
  assert_eq(rec.alt[0], "C")
}
