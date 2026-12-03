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

///|
let view_filter_vcf : String = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
  "chr1\t10\t.\tA\tG\t50\tPASS\t.\n" +
  "chr1\t20\t.\tAT\tA\t40\tPASS\t.\n" +
  "chr1\t30\t.\tC\tT\t60\tPASS\t.\n"

///|
fn vcf_record_positions(out : String) -> Array[String] {
  let poss : Array[String] = []
  for line in out.split("\n") {
    let s = line.to_owned()
    if s.length() == 0 || s.unsafe_get(0).unsafe_to_char() == '#' {
      continue
    }
    let f = s.split("\t").to_array()
    if f.length() >= 2 {
      poss.push(f[1].to_owned())
    }
  }
  poss
}

///|
test "5: bcftools view -v snps parity" {
  let out = @src.bcftools_run(["view", "-v", "snps"], view_filter_vcf) catch {
    _ => abort("view snps")
  }
  // Golden from `bcftools view -H -v snps` (bcftools 1.21): POS 10,30
  let p = vcf_record_positions(out)
  assert_eq(p.length(), 2)
  assert_eq(p[0], "10")
  assert_eq(p[1], "30")
}

///|
test "5: bcftools view -v indels parity" {
  let out = @src.bcftools_run(["view", "-v", "indels"], view_filter_vcf) catch {
    _ => abort("view indels")
  }
  // Golden from `bcftools view -H -v indels` (bcftools 1.21): POS 20
  let p = vcf_record_positions(out)
  assert_eq(p.length(), 1)
  assert_eq(p[0], "20")
}

///|
test "5: bcftools view -i QUAL filter parity" {
  let out = @src.bcftools_run(["view", "-i", "QUAL>45"], view_filter_vcf) catch {
    _ => abort("view -i")
  }
  // Golden from `bcftools view -H -i 'QUAL>45'` (bcftools 1.21): POS 10,30
  let p = vcf_record_positions(out)
  assert_eq(p.length(), 2)
  assert_eq(p[0], "10")
  assert_eq(p[1], "30")
}
