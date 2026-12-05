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

///|
test "3: samtools view -H header parity" {
  let out = @src.samtools_run(["view", "-H"], y_sam) catch {
    _ => abort("view -H")
  }
  // Real samtools keeps @HD fields and a single @SQ; our header now matches.
  assert_true(out.contains("@HD\tVN:1.6\tSO:coordinate"))
  assert_true(out.contains("@SQ\tSN:chr1\tLN:1000"))
}

///|
test "2: samtools merge coord-sorted parity" {
  let a = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n" +
    "ra\t0\tchr1\t30\t60\t4M\t*\t0\t0\tACGT\tIIII\n"
  let b = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n" +
    "rb\t0\tchr1\t10\t60\t4M\t*\t0\t0\tTGCA\tIIII\n"
  let out = @src.samtools_run(["merge"], a, inputs=[a, b]) catch {
    _ => abort("merge")
  }
  // Golden from `samtools merge --no-PG -O SAM` (1.21): records are returned
  // in coordinate order (rb@10 then ra@30), not input order.
  let recs : Array[String] = []
  for line in out.split("\n") {
    let s = line.to_owned()
    if s.length() > 0 && s.unsafe_get(0).unsafe_to_char() != '@' {
      recs.push(s)
    }
  }
  assert_eq(recs.length(), 2)
  assert_eq(recs[0], "rb\t0\tchr1\t10\t60\t4M\t*\t0\t0\tTGCA\tIIII")
  assert_eq(recs[1], "ra\t0\tchr1\t30\t60\t4M\t*\t0\t0\tACGT\tIIII")
}

///|
test "2: bcftools consensus parity" {
  let vcf = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=20>\n" +
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n" +
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n" +
    "chr1\t5\t.\tA\tG\t50\tPASS\t.\tGT\t1/1\n"
  let fa = ">chr1\nACGTACGTACGTACGTACGT\n"
  let out = @src.bcftools_run(["consensus"], vcf, reference=fa) catch {
    _ => abort("consensus")
  }
  // Golden from `bcftools consensus -f ref.fa` (1.21): pos5 A>G (hom 1/1).
  assert_eq(out, ">chr1\nACGTGCGTACGTACGTACGT\n")
}

///|
test "2: bcftools stats SNP/indel/MNP parity" {
  let vcf = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n" +
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n" +
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n" +
    "chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t1/1\n" +
    "chr1\t20\t.\tAT\tA\t40\tPASS\t.\tGT\t0/1\t0/0\n" +
    "chr1\t30\t.\tC\tT,G\t30\tPASS\t.\tGT\t1/2\t0/1\n" +
    "chr1\t40\t.\tAC\tGT\t20\tPASS\t.\tGT\t0/1\t0/1\n"
  let out = @src.bcftools_run(["stats"], vcf) catch { _ => abort("stats") }
  // Golden `bcftools stats` (1.21) SN lines for this VCF: records 4, SNPs 2
  // (pos10 A>G and multiallelic pos30 C>T,G), MNPs 1, indels 1, samples 2.
  assert_true(out.contains("SN\t0\tnumber of records:\t4"))
  assert_true(out.contains("SN\t0\tnumber of SNPs:\t2"))
  assert_true(out.contains("SN\t0\tnumber of MNPs:\t1"))
  assert_true(out.contains("SN\t0\tnumber of indels:\t1"))
  assert_true(out.contains("SN\t0\tnumber of samples:\t2"))
}

///|
test "2: bcftools annotate INFO parity" {
  let target = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n" +
    "##INFO=<ID=ANN,Number=1,Type=String,Description=\"ann\">\n" +
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
    "chr1\t15\t.\tA\tG\t50\tPASS\t.\n" +
    "chr1\t25\t.\tC\tT\t40\tPASS\t.\n"
  let src = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n" +
    "##INFO=<ID=ANN,Number=1,Type=String,Description=\"ann\">\n" +
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
    "chr1\t15\t.\tA\tG\t50\tPASS\tANN=foo\n" +
    "chr1\t25\t.\tC\tT\t40\tPASS\tANN=bar\n"
  let out = @src.bcftools_run(["annotate"], target, second=src) catch {
    _ => abort("annotate")
  }
  // Golden from `bcftools annotate -a src.vcf.gz -c INFO/ANN` (1.21).
  assert_true(out.contains("chr1\t15\t.\tA\tG\t50\tPASS\tANN=foo"))
  assert_true(out.contains("chr1\t25\t.\tC\tT\t40\tPASS\tANN=bar"))
}

///|
test "2b: bcftools stats full SN fields parity" {
  let vcf = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n" +
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n" +
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n" +
    "chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t1/1\n" +
    "chr1\t20\t.\tAT\tA\t40\tPASS\t.\tGT\t0/1\t0/0\n" +
    "chr1\t30\t.\tC\tT,G\t30\tPASS\t.\tGT\t1/2\t0/1\n" +
    "chr1\t40\t.\tAC\tGT\t20\tPASS\t.\tGT\t0/1\t0/1\n"
  let out = @src.bcftools_run(["stats"], vcf) catch { _ => abort("stats") }
  // Golden `bcftools stats` (1.21) SN lines for this VCF.
  assert_true(out.contains("SN\t0\tnumber of no-ALTs:\t0"))
  assert_true(out.contains("SN\t0\tnumber of others:\t0"))
  assert_true(out.contains("SN\t0\tnumber of multiallelic sites:\t1"))
  assert_true(out.contains("SN\t0\tnumber of multiallelic SNP sites:\t1"))
}

///|
let cli2_sam : String = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n@SQ\tSN:chr2\tLN:80\n" +
  "r1\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\n" +
  "r2\t16\tchr1\t20\t30\t4M\t*\t0\t0\tTGCA\tIIII\n" +
  "r3\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n"

///|
test "2b: samtools idxstats parity" {
  let out = @src.samtools_run(["idxstats"], cli2_sam) catch {
    _ => abort("idxstats")
  }
  // Golden samtools 1.21 idxstats for this SAM.
  assert_eq(out, "chr1\t100\t2\t0\nchr2\t80\t0\t0\n*\t0\t0\t1\n")
}

///|
test "2b: samtools flagstat parity" {
  let out = @src.samtools_run(["flagstat"], cli2_sam) catch {
    _ => abort("flagstat")
  }
  // Golden samtools 1.21: percentages with 2 decimals, N/A when total is 0.
  assert_true(out.contains("2 + 0 mapped (66.67% : N/A)"))
  assert_true(out.contains("0 + 0 properly paired (N/A : N/A)"))
  assert_true(out.contains("0 + 0 singletons (N/A : N/A)"))
}

///|
test "2b: samtools coverage parity" {
  let out = @src.samtools_run(["coverage"], cli2_sam) catch {
    _ => abort("coverage")
  }
  // Golden samtools 1.21 coverage (9 columns incl. meanbaseq/meanmapq).
  assert_eq(
    out,
    "#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq\n" +
    "chr1\t1\t100\t2\t8\t8\t0.08\t40\t45\n" +
    "chr2\t1\t80\t0\t0\t0\t0\t0\t0\n",
  )
}

///|
test "2b: samtools depth -a parity" {
  let out = @src.samtools_run(["depth", "-a", "-r", "chr1"], cli2_sam) catch {
    _ => abort("depth")
  }
  // Golden samtools 1.21 depth -a -r chr1: depth 1 only over r1 (10-13) and
  // r2 (20-23), zero elsewhere.
  let sb = StringBuilder()
  for p = 1; p <= 100; p = p + 1 {
    let d = if (p >= 10 && p <= 13) || (p >= 20 && p <= 23) { 1 } else { 0 }
    sb.write_string("chr1\t" + p.to_string() + "\t" + d.to_string() + "\n")
  }
  assert_eq(out, sb.to_string())
}

///|
test "2b: samtools merge header mismatch raises" {
  let a = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n" +
    "ra\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\n"
  let b = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr2\tLN:80\n" +
    "rb\t0\tchr2\t10\t60\t4M\t*\t0\t0\tTGCA\tIIII\n"
  let raised = try {
    ignore(@src.samtools_run(["merge"], a, inputs=[a, b]))
    false
  } catch {
    @src.PysamCliError(_) => true
  }
  assert_true(raised)
}

///|
test "3: samtools consensus -m simple complex parity" {
  // Golden `samtools consensus -m simple` (1.21). Rules exercised: N read
  // bases never vote, the dominant base needs >= 75% of votes (pos5 is A/T/T
  // -> N), insertions are shown inline (r4's GG), deletions are not rendered
  // and positions deleted with no remaining base votes are skipped (r7's 1D),
  // reverse-strand reads contribute their SEQ bytes unchanged (r5), and
  // reference skips stay N (r6). Output spans the covered range only.
  let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:60\n" +
    "r1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n" +
    "r2\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTTCGTAC\tIIIIIIIIII\n" +
    "r3\t0\tchr1\t1\t60\t10M\t*\t0\t0\tNNGTNCGTNN\tIIIIIIIIII\n" +
    "r4\t0\tchr1\t11\t60\t4M2I6M\t*\t0\t0\tACGTGGAAAAAA\tIIIIIIIIIIII\n" +
    "r5\t16\tchr1\t20\t60\t10M\t*\t0\t0\tTTTTTTCCCC\tIIIIIIIIII\n" +
    "r6\t0\tchr1\t25\t60\t5M5N\t*\t0\t0\tACGTA\tIIIII\n" +
    "r7\t0\tchr1\t31\t60\t4M1D6M\t*\t0\t0\tACGTAAAAAA\tIIIIIIIIII\n"
  let out = @src.samtools_run(["consensus", "-m", "simple"], sam) catch {
    _ => abort("consensus")
  }
  assert_eq(out, ">chr1\nACGTNCGTACACGTGGAAAAANTTTTNCNNNNACGTAAAAAA\n")
}

///|
test "3: samtools consensus -m simple deletion dilution parity" {
  // Golden `samtools consensus -m simple` (1.21) with an overlapping
  // deletion: r9's 2D at pos9-10 dilutes r8's votes there to 1/3 (< 0.75),
  // so both positions call N even though r8 is the only base-bearing read;
  // the A/G mixes at pos5/6/8 also fall under the threshold while pos7
  // (G/G) calls G.
  let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:20\n" +
    "r8\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n" +
    "r9\t0\tchr1\t5\t60\t4M2D6M\t*\t0\t0\tGGGGGGGGGG\tIIIIIIIIII\n"
  let out = @src.samtools_run(["consensus", "-m", "simple"], sam) catch {
    _ => abort("consensus")
  }
  assert_eq(out, ">chr1\nACGTNNGNNNGGGGGG\n")
}
