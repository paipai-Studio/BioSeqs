///|
/// Tests for pysam3_alt_allele: VCF 4.x ALT classification (SNP/MNP/ins/del/
/// symbolic/breakend/no-variant/complex), trimming, length change, record
/// integration and kind summary.

// --- classification ---------------------------------------------------------

///|
test "pysam3_classify_alt_snp" {
  let a = @src.pysam3_classify_alt("A", "G")
  match a.kind {
    @src.AltAlleleKind::Snp => ()
    _ => abort("A→G should be SNP")
  }
  assert_eq(a.length_change, 0)
  assert_eq(a.trimmed_ref, "A")
  assert_eq(a.trimmed_alt, "G")
}

///|
test "pysam3_classify_alt_snp_with_anchor" {
  // VCF 锚定碱基: REF=A ALT=T (SNP) — 单碱基直接 SNP
  let a = @src.pysam3_classify_alt("A", "T")
  match a.kind {
    @src.AltAlleleKind::Snp => ()
    _ => abort("A→T should be SNP")
  }
  assert_eq(a.length_change, 0)
}

///|
test "pysam3_classify_alt_mnp" {
  let a = @src.pysam3_classify_alt("AT", "GC")
  match a.kind {
    @src.AltAlleleKind::Mnp => ()
    _ => abort("AT→GC should be MNP")
  }
  assert_eq(a.length_change, 0)
  // trim 后无公共前后缀
  assert_eq(a.trimmed_ref, "AT")
  assert_eq(a.trimmed_alt, "GC")
}

///|
test "pysam3_classify_alt_insertion" {
  // VCF 表示: REF=A ALT=ATG (锚定 A + 插入 TG)
  let a = @src.pysam3_classify_alt("A", "ATG")
  match a.kind {
    @src.AltAlleleKind::Insertion => ()
    _ => abort("A→ATG should be insertion")
  }
  assert_eq(a.length_change, 2)
  // trim 公共前缀 A → trimmed_ref="" trimmed_alt="TG"
  assert_eq(a.trimmed_ref, "")
  assert_eq(a.trimmed_alt, "TG")
}

///|
test "pysam3_classify_alt_deletion" {
  // VCF 表示: REF=ATG ALT=A (锚定 A + 缺失 TG)
  let a = @src.pysam3_classify_alt("ATG", "A")
  match a.kind {
    @src.AltAlleleKind::Deletion => ()
    _ => abort("ATG→A should be deletion")
  }
  assert_eq(a.length_change, -2)
  assert_eq(a.trimmed_ref, "TG")
  assert_eq(a.trimmed_alt, "")
}

///|
test "pysam3_classify_alt_symbolic_and_breakend" {
  // symbolic
  for alt in ["<DEL>", "<INS>", "<DUP>", "<INV>", "<CNV>", "<NON_REF>"] {
    match @src.pysam3_classify_alt("A", alt).kind {
      @src.AltAlleleKind::Symbolic => ()
      _ => abort("\{alt} should be symbolic")
    }
  }
  // breakend
  for alt in ["C[2:3[", "[4:5[C", "C]12:45]"] {
    match @src.pysam3_classify_alt("A", alt).kind {
      @src.AltAlleleKind::Breakend => ()
      _ => abort("\{alt} should be breakend")
    }
  }
  // no-variant
  match @src.pysam3_classify_alt("A", ".").kind {
    @src.AltAlleleKind::NoVariant => ()
    _ => abort(". should be no-variant")
  }
}

///|
test "pysam3_classify_alt_complex_and_same" {
  // 长度相同 >1 → MNP; 长度不同且两端都有差异 → Complex
  // REF=AT ALT=GCT: trim 前缀 A/G 差 → 前缀 0; 后缀 T/T 相同 → 后缀 1
  // trimmed_ref=AT? (保留 1) — 具体依赖 trim 实现: len 不同 → Complex
  let a = @src.pysam3_classify_alt("AT", "GCT")
  match a.kind {
    @src.AltAlleleKind::Complex => ()
    _ => abort("AT→GCT should be complex (length change)")
  }
  assert_eq(a.length_change, 1)
  // trim 后完全相同 (ref == alt) → no-variant
  match @src.pysam3_classify_alt("A", "A").kind {
    @src.AltAlleleKind::NoVariant => ()
    _ => abort("A→A should be no-variant")
  }
}

///|
test "pysam3_classify_alt_star_allele" {
  // "*" (覆盖缺失 spanning deletion) — VCF 规范特殊 allele → 归 Symbolic
  let a = @src.pysam3_classify_alt("A", "*")
  match a.kind {
    @src.AltAlleleKind::Symbolic => ()
    _ => abort("* should be symbolic")
  }
}

// --- record integration & summary -------------------------------------------

///|
/// 构造 VcfRecord (跨包 readonly — 借 vcf.mbt 解析器生成).
fn stp_make_record(ref_seq : String, alts : Array[String]) -> @src.VcfRecord {
  // 用 VCF 文本解析: 写最小 VCF (教学级)
  let lines = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t100\t.\t" +
    ref_seq +
    "\t" +
    ({
      let sb = StringBuilder()
      let mut first = true
      for a in alts {
        if first {
          first = false
        } else {
          sb.write_char(',')
        }
        sb.write_string(a)
      }
      sb.to_string()
    }) +
    "\t.\t.\t.\n"
  @src.parse_vcf(lines).records[0]
}

///|
test "pysam3_classify_record_alts" {
  let rec = stp_make_record("AT", ["ATG", ".", "<DEL>"])
  let alleles = @src.pysam3_classify_record_alts(rec)
  assert_eq(alleles.length(), 3)
  match alleles[0].kind {
    @src.AltAlleleKind::Insertion => ()
    _ => abort("ATG should be insertion")
  }
  match alleles[1].kind {
    @src.AltAlleleKind::NoVariant => ()
    _ => abort(". should be no-variant")
  }
  match alleles[2].kind {
    @src.AltAlleleKind::Symbolic => ()
    _ => abort("<DEL> should be symbolic")
  }
  // kind 计数
  let counts = @src.pysam3_alt_kind_counts(alleles)
  match counts.get("insertion") {
    Some(v) => assert_eq(v, 1)
    None => abort("insertion count missing")
  }
  match counts.get("no-variant") {
    Some(v) => assert_eq(v, 1)
    None => abort("no-variant count missing")
  }
  match counts.get("symbolic") {
    Some(v) => assert_eq(v, 1)
    None => abort("symbolic count missing")
  }
  // summary 文本
  let summary = @src.pysam3_alt_summary(alleles)
  assert_true(summary.contains("insertion: 1"))
  assert_true(summary.contains("symbolic: 1"))
}

///|
test "pysam3_alt_summary_empty" {
  let summary = @src.pysam3_alt_summary([])
  // 空 alleles — 所有 kind 均不出现
  assert_true(summary.contains("ALT allele summary"))
  assert_true(!summary.contains("SNP: 1"))
}

///|
test "pysam3_alt_kind_order" {
  // order 单调 (SNP=0 < MNP=1 < Ins=2 < Del=3)
  assert_true(@src.AltAlleleKind::Snp.order() < @src.AltAlleleKind::Mnp.order())
  assert_true(
    @src.AltAlleleKind::Mnp.order() < @src.AltAlleleKind::Insertion.order(),
  )
  assert_true(
    @src.AltAlleleKind::Insertion.order() < @src.AltAlleleKind::Deletion.order(),
  )
}
