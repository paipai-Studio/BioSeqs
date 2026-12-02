///|
/// Tests for bcftools merge across files with distinct sample columns.

///|
fn merge_samples_vcf_a() -> String {
  "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\nchr1\t100\t.\tA\tT\t60\tPASS\t.\tGT\t0/1\n"
}

///|
fn merge_samples_vcf_b() -> String {
  "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\nchr1\t100\t.\tA\tT\t50\tPASS\t.\tGT\t1/1\nchr1\t200\t.\tC\tG\t40\tPASS\t.\tGT\t0/1\n"
}

///|
test "vcf_merge_samples: unions samples across files" {
  let a = @src.parse_vcf(merge_samples_vcf_a())
  let b = @src.parse_vcf(merge_samples_vcf_b())
  let merged = @src.vcf_merge_samples([a, b])
  let header = merged.fixed_header.unwrap()
  assert_eq(header.columns.length(), 11)
  assert_eq(header.columns[9], "S1")
  assert_eq(header.columns[10], "S2")
  assert_eq(merged.records.length(), 2)
  assert_eq(merged.records[0].pos, 100)
  assert_eq(merged.records[0].sample_format("S1", "GT"), Some("0/1"))
  assert_eq(merged.records[0].sample_format("S2", "GT"), Some("1/1"))
  assert_eq(merged.records[1].pos, 200)
  assert_eq(merged.records[1].sample_format("S1", "GT"), Some("./."))
  assert_eq(merged.records[1].sample_format("S2", "GT"), Some("0/1"))
}

///|
test "vcf_merge_samples: serialized output carries both samples" {
  let a = @src.parse_vcf(merge_samples_vcf_a())
  let b = @src.parse_vcf(merge_samples_vcf_b())
  let text = @src.vcf_merge_samples([a, b]).to_string()
  assert_true(text.contains("FORMAT\tS1\tS2"))
  assert_true(text.contains("chr1\t100\t.\tA\tT\t60\tPASS\t.\tGT\t0/1\t1/1"))
  assert_true(text.contains("chr1\t200\t.\tC\tG\t40\tPASS\t.\tGT\t./.\t0/1"))
}

///|
test "bcftools_merge_inputs: CLI path merges sample columns" {
  let text = @src.bcftools_merge_inputs([
    merge_samples_vcf_a(),
    merge_samples_vcf_b(),
  ])
  assert_true(text.contains("S1\tS2"))
  assert_true(text.contains("GT\t./.\t0/1"))
}
