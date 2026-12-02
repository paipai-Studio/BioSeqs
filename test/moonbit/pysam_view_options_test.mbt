///|
/// Tests for `bcftools view` record selection and `samtools view` output modes.

///|
let view_vcf : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=1000>\n" +
  "##contig=<ID=chr2,length=500>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n" +
  "chr1\t100\t.\tA\tC\t30\tPASS\t.\tGT\t0/1\t0/0\n" +
  "chr1\t200\t.\tG\tT\t40\tq10\t.\tGT\t1/1\t0/1\n" +
  "chr2\t300\t.\tC\tA\t50\tPASS\t.\tGT\t0/0\t1/1\n"

///|
test "bcftools_view_sample_subset" {
  let out = @src.bcftools_run(["view", "-s", "S1"], view_vcf) catch {
    _ => abort("view -s")
  }
  assert_true(out.contains("\tFORMAT\tS1"))
  assert_true(!out.contains("S2"))
  let excluded = @src.bcftools_run(["view", "-s", "^S1"], view_vcf) catch {
    _ => abort("view -s ^")
  }
  assert_true(excluded.contains("\tFORMAT\tS2"))
  assert_true(!excluded.contains("\tS1"))
}

///|
test "bcftools_view_region_filter" {
  let ranged = @src.bcftools_run(["view", "-r", "chr1:150-300"], view_vcf) catch {
    _ => abort("view -r")
  }
  assert_true(ranged.contains("chr1\t200"))
  assert_true(!ranged.contains("chr1\t100"))
  assert_true(!ranged.contains("chr2\t300"))
  let chrom_only = @src.bcftools_run(["view", "-r", "chr2"], view_vcf) catch {
    _ => abort("view -r chrom")
  }
  assert_true(chrom_only.contains("chr2\t300"))
  assert_true(!chrom_only.contains("chr1\t"))
}

///|
test "bcftools_view_expression_filter" {
  let included = @src.bcftools_run(["view", "-i", "QUAL>35"], view_vcf) catch {
    _ => abort("view -i")
  }
  assert_true(included.contains("chr1\t200"))
  assert_true(included.contains("chr2\t300"))
  assert_true(!included.contains("chr1\t100"))
  let excluded = @src.bcftools_run(["view", "-e", "QUAL>35"], view_vcf) catch {
    _ => abort("view -e")
  }
  assert_true(excluded.contains("chr1\t100"))
  assert_true(!excluded.contains("chr1\t200"))
  let pass_only = @src.bcftools_run(["view", "-i", "FILTER=\"PASS\""], view_vcf) catch {
    _ => abort("view -i FILTER")
  }
  assert_true(pass_only.contains("chr1\t100"))
  assert_true(pass_only.contains("chr2\t300"))
  assert_true(!pass_only.contains("chr1\t200"))
  let non_pass = @src.bcftools_run(["view", "-i", "FILTER!=\"PASS\""], view_vcf) catch {
    _ => abort("view -i FILTER!=")
  }
  assert_true(non_pass.contains("chr1\t200"))
  assert_true(!non_pass.contains("chr1\t100"))
}

///|
test "samtools_view_header_modes" {
  let plain = @src.samtools_run(["view"], cli_sam) catch {
    _ => abort("view plain")
  }
  assert_true(plain.contains("r1"))
  assert_true(!plain.contains("@HD"))
  let with_header = @src.samtools_run(["view", "-h"], cli_sam) catch {
    _ => abort("view -h")
  }
  assert_true(with_header.contains("@HD"))
  assert_true(with_header.contains("r1"))
  let header_only = @src.samtools_run(["view", "-H"], cli_sam) catch {
    _ => abort("view -H")
  }
  assert_true(header_only.contains("@HD"))
  assert_true(!header_only.contains("r1\t0\t"))
}

///|
test "samtools_view_bam_output" {
  let bam_bytes = @src.samtools_run(["view", "-b"], cli_sam) catch {
    _ => abort("view -b")
  }
  assert_eq(bam_bytes.unsafe_get(0).to_int(), 0x1F)
  assert_eq(bam_bytes.unsafe_get(1).to_int(), 0x8B)
  let raw = @src.bgzf_decompress(bam_bytes) catch { _ => abort("decompress") }
  assert_true(raw.has_prefix("BAM"))
}

///|
test "samtools_view_cram_output_supported" {
  let cram = @src.samtools_run(["view", "-C"], cli_sam) catch {
    _ => abort("view -C")
  }
  assert_true(@src.is_cram_magic(cram))
  let parsed = @src.parse_cram(cram) catch { _ => abort("parse cram") }
  assert_true(parsed.records.length() >= 1)
}
