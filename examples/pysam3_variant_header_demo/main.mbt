///|
/// pysam3_variant_header demo — VariantHeader 管理 (第 16 项): record
/// 遍历/删除/规范回写/reheader/引用校验.

///|
/// Join strings with ", " for display.
fn vh_demo_join(items : Array[String]) -> String {
  let sb = StringBuilder()
  for i = 0; i < items.length(); i = i + 1 {
    if i > 0 {
      sb.write_string(", ")
    }
    sb.write_string(items[i])
  }
  sb.to_string()
}

///|
fn main {
  let vcf_text = "##fileformat=VCFv4.2\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total Depth\">\n##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency\">\n##FILTER=<ID=LowQual,Description=\"Low quality\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n##contig=<ID=chr1,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\nchr1\t100\t.\tA\tG\t.\tPASS\tDP=10\tGT\t0/1\nchr1\t200\t.\tG\tA\t.\tLowQual\tDP=3\tGT\t1/1\n"

  println("=== 1. Header record iteration (pysam header.records) ===")
  let vcf = @src.parse_vcf(vcf_text)
  let header = vcf.header()
  println("  total records: \{header.records().length()}")
  for m in header.records(key="INFO") {
    let id = match m.tags.get("ID") {
      Some(v) => v
      None => "."
    }
    let num = match m.tags.get("Number") {
      Some(v) => v
      None => "."
    }
    println("  [INFO] ID=\{id} Number=\{num}")
  }

  println("\n=== 2. Record removal (copy-on-write) ===")
  let (h2, n) = header.remove_info("AF")
  println("  remove_info(AF) removed \{n} record(s)")
  let info_ids : Array[String] = []
  for (k, _) in h2.info() {
    info_ids.push(k)
  }
  println("  INFO ids now: [\{vh_demo_join(info_ids)}]")
  let (h3, nc) = h2.remove_contig("chr1")
  println(
    "  remove_contig(chr1) removed \{nc} record(s); contigs now: [\{vh_demo_join(h3.contigs())}]",
  )

  println("\n=== 3. Normalized rewrite (add_* products → canonical lines) ===")
  let built = @src.VariantHeader::new().add_contig("chr2", 500).add_info(
    "DP",
    "1",
    "Integer",
    "Total Depth",
  ).add_filter("LowQual", "Low quality")
  for line in built.to_lines() {
    println("  \{line}")
  }

  println("\n=== 4. reheader (bcftools replace_header semantics) ===")
  let vcf2 = vcf.replace_header(built.add_sample("S1"))
  println("  records kept: \{vcf2.records.length()}")
  let text = vcf2.to_string()
  for line in text.split("\n") {
    if line.has_prefix("##") {
      println("  \{line}")
    }
  }

  println("\n=== 5. record↔header reference validation ===")
  let bad = "##fileformat=VCFv4.2\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\nchr1\t1\t.\tA\tG\t.\tLowQual\tDP=1;QA=2\tGT:AD\t0/1:3,4\n"
  let vcf_bad = @src.parse_vcf(bad)
  let refs = vcf_bad.validate_header_refs()
  let clean = vcf.validate_header_refs()
  println("  undeclared references: [\{vh_demo_join(refs)}]")
  println(
    "  clean fixture: [\{vh_demo_join(clean)}] (empty = consistent)",
  )
}
