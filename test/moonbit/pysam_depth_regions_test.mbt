///|
/// Tests for `samtools depth -a/-b` and `bcftools view -R`.

///|
test "samtools_cli_depth_all_sites_and_bed" {
  let plain = @src.samtools_run(["depth"], cli_sam) catch {
    _ => abort("depth")
  }
  assert_true(plain.contains("chr1\t101\t1\n"))
  assert_true(!plain.contains("chr1\t1\t"))
  let all = @src.samtools_run(["depth", "-a"], cli_sam) catch {
    _ => abort("depth -a")
  }
  assert_true(all.contains("chr1\t1\t0\n"))
  assert_true(all.contains("chr1\t101\t1\n"))
  let bed = "chr1\t100\t104\tamp\n"
  let ranged = @src.samtools_run(["depth", "-b"], cli_sam, bed~) catch {
    _ => abort("depth -b")
  }
  assert_true(ranged.contains("chr1\t101\t1\n"))
  assert_true(ranged.contains("chr1\t104\t1\n"))
  assert_true(!ranged.contains("chr1\t105\t"))
  let all_bed = @src.samtools_run(["depth", "-a", "-b"], cli_sam, bed~) catch {
    _ => abort("depth -a -b")
  }
  assert_true(all_bed.contains("chr1\t102\t1\n"))
  assert_true(!all_bed.contains("chr1\t1\t0\n"))
}

///|
test "bcftools_view_regions_payload" {
  let one = @src.bcftools_run(
    ["view", "-R"],
    view_vcf,
    regions="chr1:150-300\n",
  ) catch {
    _ => abort("view -R")
  }
  assert_true(one.contains("chr1\t200"))
  assert_true(!one.contains("chr1\t100"))
  assert_true(!one.contains("chr2\t300"))
  let multi = @src.bcftools_run(
    ["view", "-R"],
    view_vcf,
    regions="chr1:50-150\nchr2\n",
  ) catch {
    _ => abort("view -R multi")
  }
  assert_true(multi.contains("chr1\t100"))
  assert_true(multi.contains("chr2\t300"))
  assert_true(!multi.contains("chr1\t200"))
}

///|
test "bcftools_view_regions_requires_payload" {
  let raised = try {
    ignore(@src.bcftools_run(["view", "-R"], view_vcf))
    false
  } catch {
    @src.PysamCliError(_) => true
  }
  assert_true(raised)
}
