///|
/// Y: parity with real samtools/bcftools 1.21 for `samtools view` and
/// `bcftools query -f`.

///|
let y_sam : String = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n" +
  "r1\t0\tchr1\t101\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:1\tRG:Z:grp\n" +
  "r2\t16\tchr1\t201\t30\t2S2M\t*\t0\t0\tAACC\t#!!!\tXS:i:-3\n"

///|
let y_vcf : String = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
  "chr1\t10\trs1\tA\tG\t50\tPASS\tDP=10\n" +
  "chr1\t20\t.\tAT\tA\t40\tq10\tDP=8\n" +
  "chr1\t30\t.\tC\tT,G\t.\t.\tDP=3\n"

///|
test "Y: samtools view records parity" {
  let out = @src.samtools_run(["view"], y_sam) catch {
    _ => abort("samtools view")
  }
  // Golden from `samtools view real.sam` (samtools 1.21), records only.
  assert_eq(
    out,
    "r1\t0\tchr1\t101\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:1\tRG:Z:grp\n" +
    "r2\t16\tchr1\t201\t30\t2S2M\t*\t0\t0\tAACC\t#!!!\tXS:i:-3\n",
  )
}

///|
test "Y: samtools view -c parity" {
  let out = @src.samtools_run(["view", "-c"], y_sam) catch {
    _ => abort("samtools view -c")
  }
  // Golden from `samtools view -c real.sam` (samtools 1.21).
  assert_eq(out, "2\n")
}

///|
test "Y: bcftools query -f parity" {
  let fmt = "%CHROM\t%POS\t%ID\t%REF\t%ALT\t%QUAL\t%FILTER\n"
  let out = @src.bcftools_run(["query", "-f", fmt], y_vcf) catch {
    _ => abort("bcftools query")
  }
  // Golden from `bcftools query -f ...` (bcftools 1.21).
  assert_eq(
    out,
    "chr1\t10\trs1\tA\tG\t50\tPASS\n" +
    "chr1\t20\t.\tAT\tA\t40\tq10\n" +
    "chr1\t30\t.\tC\tT,G\t.\t.\n",
  )
}
