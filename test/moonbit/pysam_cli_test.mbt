///|
/// Tests for argv-style samtools/bcftools dispatch over in-memory payloads.

///|
let cli_sam : String = "@HD\tVN:1.6\tSO:coordinate\n" +
  "@SQ\tSN:chr1\tLN:1000\n" +
  "r2\t4\tchr1\t0\t0\t*\t*\t0\t0\tN\tI\n" +
  "r1\t0\tchr1\t101\t60\t4M\t*\t0\t0\tACGT\tIIII\n"

///|
let cli_fasta : String = ">chr1\nACGTACGT\n>chr2\nTTTTAAAA\n"

///|
let cli_vcf : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=1000>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
  "chr1\t100\t.\tA\tC\t30\tPASS\t.\n" +
  "chr1\t200\t.\tG\tT\t40\tPASS\t.\n"

///|
let cli_roh_vcf : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=1000>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
  "chr1\t100\t.\tA\tC\t30\tPASS\t.\tGT\t0/0\n" +
  "chr1\t200\t.\tG\tT\t40\tPASS\t.\tGT\t1/1\n" +
  "chr1\t300\t.\tC\tA\t30\tPASS\t.\tGT\t1/1\n"

///|
test "samtools_cli_flagstat_and_sort" {
  let fs = @src.samtools_run(["flagstat"], cli_sam) catch {
    _ => abort("flagstat")
  }
  assert_true(fs.contains("in total"))
  let sorted = @src.samtools_run(["samtools", "sort"], cli_sam) catch {
    _ => abort("sort")
  }
  assert_true(sorted.contains("r1"))
  assert_true(sorted.contains("r2"))
  let idx = @src.samtools_run(["idxstats"], cli_sam) catch {
    _ => abort("idxstats")
  }
  assert_true(idx.contains("chr1"))
}

///|
test "samtools_cli_view_and_faidx" {
  let filtered = @src.samtools_run(["view", "-F", "0x4"], cli_sam) catch {
    _ => abort("view")
  }
  assert_true(filtered.contains("r1"))
  assert_true(!filtered.contains("r2"))
  let fai = @src.samtools_run(["faidx"], cli_fasta) catch {
    _ => abort("faidx")
  }
  assert_true(fai.contains("chr1"))
  let dict = @src.samtools_run(["dict"], cli_fasta) catch { _ => abort("dict") }
  assert_true(dict.contains("@SQ\tSN:chr1"))
  let astats = @src.samtools_run(["astats"], cli_sam) catch {
    _ => abort("astats")
  }
  assert_true(astats.contains("# astats"))
}

///|
test "samtools_cli_index_returns_bai" {
  let bam = @src.sam_to_bam(cli_sam)
  let bgzf = bam.to_bgzf_bytes() catch { _ => abort("to bgzf") }
  let bai = @src.samtools_run(["index"], bgzf) catch { _ => abort("index") }
  assert_eq(bai.unsafe_get(0).to_int(), 0x42)
  assert_eq(bai.unsafe_get(1).to_int(), 0x41)
  assert_eq(bai.unsafe_get(2).to_int(), 0x49)
  assert_eq(bai.unsafe_get(3).to_int(), 0x01)
}

///|
test "bcftools_cli_view_query_stats" {
  let snps = @src.bcftools_run(["view", "-v", "snps"], cli_vcf) catch {
    _ => abort("view")
  }
  assert_true(snps.contains("chr1\t100"))
  assert_true(snps.contains("chr1\t200"))
  let q = @src.bcftools_run(["query"], cli_vcf) catch { _ => abort("query") }
  assert_true(q.contains("100"))
  let stats = @src.bcftools_run(["stats"], cli_vcf) catch {
    _ => abort("stats")
  }
  assert_true(stats.contains("number of records:\t2"))
  let norm = @src.bcftools_run(["norm"], cli_vcf) catch { _ => abort("norm") }
  assert_true(norm.contains("chr1"))
  let sorted = @src.bcftools_run(["sort"], cli_vcf) catch { _ => abort("sort") }
  assert_true(sorted.contains("chr1"))
}

///|
test "bcftools_cli_roh" {
  let roh = @src.bcftools_run(["roh"], cli_roh_vcf) catch { _ => abort("roh") }
  assert_true(roh.contains("S1\tchr1"))
  assert_true(roh.contains("\t3\n"))
}

///|
test "bcftools_cli_index_returns_tbi" {
  let tbi = @src.bcftools_run(["index"], cli_vcf) catch { _ => abort("index") }
  assert_eq(tbi.unsafe_get(0).to_int(), 0x54)
  assert_eq(tbi.unsafe_get(1).to_int(), 0x42)
  assert_eq(tbi.unsafe_get(2).to_int(), 0x49)
  assert_eq(tbi.unsafe_get(3).to_int(), 0x01)
}

///|
let cli_consensus_ref : String = ">chr1\nACGTACGTACGT\n"

///|
let cli_consensus_vcf : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=12>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
  "chr1\t2\t.\tC\tG\t30\tPASS\t.\tGT\t0/1\n" +
  "chr1\t4\t.\tT\tTA\t30\tPASS\t.\tGT\t1/1\n" +
  "chr1\t10\t.\tC\tT\t30\tPASS\t.\tGT\t0/0\n"

///|
let cli_gtcheck_query : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=1000>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
  "chr1\t100\t.\tA\tC\t30\tPASS\t.\tGT\t0/1\n" +
  "chr1\t200\t.\tG\tT\t30\tPASS\t.\tGT\t1/1\n" +
  "chr1\t300\t.\tC\tA\t30\tPASS\t.\tGT\t0/0\n"

///|
let cli_gtcheck_target : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=1000>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
  "chr1\t100\t.\tA\tC\t30\tPASS\t.\tGT\t1/0\n" +
  "chr1\t200\t.\tG\tT\t30\tPASS\t.\tGT\t1/1\n" +
  "chr1\t300\t.\tC\tA\t30\tPASS\t.\tGT\t0/1\n"

///|
let cli_amplicon_bed : String = "chr1\t100\t104\tamp1\t0\t+\n" +
  "chr1\t98\t102\tamp2\t0\t-\n"

///|
test "bcftools_cli_consensus" {
  let out = @src.bcftools_run(
    ["consensus", "-s", "S1"],
    cli_consensus_vcf,
    reference=cli_consensus_ref,
  ) catch {
    _ => abort("consensus")
  }
  // Default (sample-driven) mode renders het SNVs as IUPAC: C/G -> S.
  assert_eq(out, ">chr1\nASGTAACGTACGT\n")
}

///|
test "bcftools_cli_consensus_requires_reference" {
  let raised = try {
    ignore(@src.bcftools_run(["consensus"], cli_consensus_vcf))
    false
  } catch {
    @src.PysamCliError(_) => true
  }
  assert_true(raised)
}

///|
test "bcftools_cli_gtcheck" {
  let out = @src.bcftools_run(
    ["gtcheck"],
    cli_gtcheck_query,
    second=cli_gtcheck_target,
  ) catch {
    _ => abort("gtcheck")
  }
  assert_true(out.contains("DC\t0\t0\t0\t1\tS1\tS1\t"))
  assert_true(out.contains("\t3\t2\t1\t0\n"))
}

///|
test "bcftools_cli_gtcheck_requires_second_vcf" {
  let raised = try {
    ignore(@src.bcftools_run(["gtcheck"], cli_gtcheck_query))
    false
  } catch {
    @src.PysamCliError(_) => true
  }
  assert_true(raised)
}

///|
test "samtools_cli_ampliconstats" {
  let out = @src.samtools_run(["ampliconstats"], cli_sam, bed=cli_amplicon_bed) catch {
    _ => abort("ampliconstats")
  }
  assert_true(out.contains("AMPLICON\tchr1\t100\t104\tamp1\t1\t1\t0\t0\t"))
  assert_true(out.contains("\t4\t4\t100%"))
  assert_true(out.contains("amp2"))
  assert_true(out.contains("50%"))
}

///|
test "samtools_cli_ampliconstats_requires_bed" {
  let raised = try {
    ignore(@src.samtools_run(["ampliconstats"], cli_sam))
    false
  } catch {
    @src.PysamCliError(_) => true
  }
  assert_true(raised)
}

///|
let cli_consensus_h_ref : String = ">chr1\nACCTGACTAGCTAGCTAGCTAGCTAGCGTA\n"

///|
/// Two-sample VCF covering het SNVs (forward and reversed), a hom ALT call,
/// a multi-allelic 1/2 het, a missing GT, phased hets, an insertion, a
/// deletion and an equal-length MNV.
let cli_consensus_h_vcf : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=30>\n" +
  "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n" +
  "chr1\t3\t.\tC\tT\t30\tPASS\t.\tGT\t0/1\t1/1\n" +
  "chr1\t5\t.\tG\tA\t30\tPASS\t.\tGT\t1/0\t0/1\n" +
  "chr1\t7\t.\tC\tG\t30\tPASS\t.\tGT\t1/1\t0/1\n" +
  "chr1\t9\t.\tA\tG,T\t30\tPASS\t.\tGT\t1/2\t0/1\n" +
  "chr1\t12\t.\tT\tA\t30\tPASS\t.\tGT\t./.\t0/1\n" +
  "chr1\t14\t.\tG\tT\t30\tPASS\t.\tGT\t0|1\t0/1\n" +
  "chr1\t16\t.\tT\tA\t30\tPASS\t.\tGT\t1|0\t0/1\n" +
  "chr1\t18\t.\tG\tGAA\t30\tPASS\t.\tGT\t0/1\t0/1\n" +
  "chr1\t21\t.\tAG\tA\t30\tPASS\t.\tGT\t0/1\t1/1\n" +
  "chr1\t24\t.\tTA\tGT\t30\tPASS\t.\tGT\t0/1\t0/1\n"

///|
fn cli_consensus_h(hap : Array[String]) -> String {
  let args : Array[String] = ["consensus", "-s", "S1"]
  for x in hap {
    args.push(x)
  }
  @src.bcftools_run(args, cli_consensus_h_vcf, reference=cli_consensus_h_ref) catch {
    _ => abort("consensus -H")
  }
}

///|
test "bcftools_cli_consensus_haplotypes" {
  // Default (no -H), -H I, -I and lowercase -H i all render IUPAC codes
  // from FORMAT/GT: Y=C/T R=G/A K=G/T K=REF/ALT2 G/T, W=T/A, K/W for the
  // per-position MNV; the hom ALT call is plain G; the indels fall back to
  // the first non-ref allele.
  let iupac = ">chr1\nACYTRAGTKGCTAKCWAGAACTACKWGCGTA\n"
  assert_eq(cli_consensus_h([]), iupac)
  assert_eq(cli_consensus_h(["-H", "I"]), iupac)
  assert_eq(cli_consensus_h(["-H", "i"]), iupac)
  assert_eq(cli_consensus_h(["-I"]), iupac)
  // -H N: allele at position N of the GT (phasing ignored).
  assert_eq(
    cli_consensus_h(["-H", "1"]),
    ">chr1\nACCTAAGTGGCTAGCAAGCTAGCTAGCGTA\n",
  )
  assert_eq(
    cli_consensus_h(["-H", "2"]),
    ">chr1\nACTTGAGTTGCTATCTAGAACTACGTGCGTA\n",
  )
  // -H R / A: REF / ALT allele in het genotypes; hom ALT still applies.
  assert_eq(
    cli_consensus_h(["-H", "R"]),
    ">chr1\nACCTGAGTTGCTAGCTAGCTAGCTAGCGTA\n",
  )
  assert_eq(
    cli_consensus_h(["-H", "A"]),
    ">chr1\nACTTAAGTTGCTATCAAGAACTACGTGCGTA\n",
  )
  // Longer / shorter allele with REF / ALT tie-break on equal length.
  assert_eq(
    cli_consensus_h(["-H", "LR"]),
    ">chr1\nACCTGAGTGGCTAGCTAGAACTAGCTAGCGTA\n",
  )
  assert_eq(
    cli_consensus_h(["-H", "LA"]),
    ">chr1\nACTTAAGTGGCTATCAAGAACTAGCGTGCGTA\n",
  )
  assert_eq(
    cli_consensus_h(["-H", "SR"]),
    ">chr1\nACCTGAGTGGCTAGCTAGCTACTAGCGTA\n",
  )
  assert_eq(
    cli_consensus_h(["-H", "SA"]),
    ">chr1\nACTTAAGTGGCTATCAAGCTACGTGCGTA\n",
  )
  // NpIu: allele N for phased GTs (0|1 and 1|0), IUPAC for unphased ones.
  assert_eq(
    cli_consensus_h(["-H", "1pIu"]),
    ">chr1\nACYTRAGTKGCTAGCAAGAACTACKWGCGTA\n",
  )
  assert_eq(
    cli_consensus_h(["-H", "2pIu"]),
    ">chr1\nACYTRAGTKGCTATCTAGAACTACKWGCGTA\n",
  )
}

///|
test "bcftools_cli_consensus_hap_errors_and_bounds" {
  let raised = try {
    ignore(
      @src.bcftools_run(
        ["consensus", "-s", "S1", "-H", "0"],
        cli_consensus_h_vcf,
        reference=cli_consensus_h_ref,
      ),
    )
    false
  } catch {
    @src.PysamCliError(_) => true
  }
  assert_true(raised)
  let raised2 = try {
    ignore(
      @src.bcftools_run(
        ["consensus", "-s", "S1", "-H", "X"],
        cli_consensus_h_vcf,
        reference=cli_consensus_h_ref,
      ),
    )
    false
  } catch {
    @src.PysamCliError(_) => true
  }
  assert_true(raised2)
  // -H N beyond the GT length skips every record (bcftools warns once).
  assert_eq(
    cli_consensus_h(["-H", "3"]),
    ">chr1\nACCTGACTAGCTAGCTAGCTAGCTAGCGTA\n",
  )
}

///|
let cli_consensus_nosample_vcf : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=30>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
  "chr1\t3\t.\tC\tT\t.\tPASS\t.\n" +
  "chr1\t9\t.\tA\tG,T\t.\tPASS\t.\n"

///|
test "bcftools_cli_consensus_apply_all" {
  // Without a sample column every record's first ALT applies regardless of
  // genotype; extra ALTs of a SNV site collapse onto ALT1.
  let out = @src.bcftools_run(
    ["consensus"],
    cli_consensus_nosample_vcf,
    reference=cli_consensus_h_ref,
  ) catch {
    _ => abort("consensus apply-all")
  }
  assert_eq(out, ">chr1\nACTTGACTGGCTAGCTAGCTAGCTAGCGTA\n")
}

///|
test "bcftools_cli_consensus_ref_mismatch" {
  let bad_vcf = "##fileformat=VCFv4.2\n" +
    "##contig=<ID=chr1,length=30>\n" +
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n" +
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
    "chr1\t3\t.\tA\tT\t.\tPASS\t.\tGT\t0/1\n"
  let raised = try {
    ignore(
      @src.bcftools_run(
        ["consensus", "-s", "S1"],
        bad_vcf,
        reference=cli_consensus_h_ref,
      ),
    )
    false
  } catch {
    @src.PysamCliError(msg) => msg.contains("does not match the REF allele")
  }
  assert_true(raised)
}
