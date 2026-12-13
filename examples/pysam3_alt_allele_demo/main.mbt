///|
/// pysam3_alt_allele demo — ALT 等位基因分类 (VCF 4.x 语义).
///
/// 场景: 一批典型 ALT 字符串的分类演示 (SNP/MNP/插入/缺失/symbolic/
/// breakend/无变异/complex) + VcfRecord 集成 + kind 统计.

///|
fn main {
  println("=== 1. ALT classification (VCF 4.x semantics) ===")
  let samples : Array[(String, String)] = [
    ("A", "G"),        // SNP
    ("AT", "GC"),      // MNP
    ("A", "ATG"),      // insertion
    ("ATG", "A"),      // deletion
    ("A", "<DEL>"),    // symbolic
    ("A", "<NON_REF>"),// symbolic (gVCF)
    ("A", "*"),        // spanning deletion
    ("A", "C[2:3["),   // breakend
    ("A", "."),        // no-variant
    ("AT", "GCT"),     // complex (length change)
  ]
  for (ref_seq, alt) in samples {
    let a = @src.pysam3_classify_alt(ref_seq, alt)
    println(
      "  REF=\{ref_seq} ALT=\{alt}: \{a.kind.to_name()} length_change=\{a.length_change} trimmed=\{a.trimmed_ref}→\{a.trimmed_alt}",
    )
  }

  println("\n=== 2. VcfRecord integration ===")
  // VCF 文本解析 → record → ALT 分类
  let vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t100\t.\tAT\tATG,G,<DEL>\t.\t.\t.\n"
  let rec = @src.parse_vcf(vcf).records[0]
  let alleles = @src.pysam3_classify_record_alts(rec)
  for a in alleles {
    println("  \{a.to_line()}")
  }

  println("\n=== 3. Kind summary ===")
  println(@src.pysam3_alt_summary(alleles))
}
