/// pysam3_alt_allele.mbt — ALT 等位基因对象: 分类/长度变化/统计.
///
/// 对应 pysam.VariantRecord.alts 的语义层 (pysam 本身无 AltAllele 类,
/// 本模块为自持对象——按 **VCF 4.x 规范** 分类 ALT 等位基因):
///
/// 分类规则 (优先级从上到下):
///   1. alt == "."                          → NoVariant (无变异)
///   2. `<DEL>` / `<INS>` / `<DUP>` / `<INV>`
///      / `<CNV>` / `<NON_REF>` / `*`       → Symbolic
///   3. 含 `[` 或 `]`                       → Breakend
///   4. trim 公共前缀/后缀后:
///      - trimmed_ref == ""                 → Insertion
///      - trimmed_alt == ""                 → Deletion
///      - len(trimmed_ref) == 1 且
///        len(trimmed_alt) == 1             → Snp
///      - len(trimmed_ref) == len(trimmed_alt) > 1 → Mnp
///      - 其余                              → Complex
///
/// `length_change` = len(alt) - len(ref) (原始长度, 未 trim)。
/// 诚实声明: B/Z/X/* 模糊码与 symbolic 深度语义 ( 如 `<CN0>` 范围) 不解析;
/// 教学级定位.

// ---------------------------------------------------------------------------
// 类型
// ---------------------------------------------------------------------------

///|
/// ALT 等位基因类型.
pub(all) enum AltAlleleKind {
  Snp
  Mnp
  Insertion
  Deletion
  Symbolic
  Breakend
  NoVariant
  Complex
}

///|
/// ALT 等位基因对象.
pub(all) struct AltAllele {
  /// 原始 ALT 字符串.
  alt : String
  /// REF 碱基串 (对应该 ALT 的参考等位基因).
  ref_seq : String
  /// 分类.
  kind : AltAlleleKind
  /// 长度变化 = len(alt) - len(ref).
  length_change : Int32
  /// trim 公共前缀/后缀后的变异片段 (ref 侧).
  trimmed_ref : String
  /// trim 公共前缀/后缀后的变异片段 (alt 侧).
  trimmed_alt : String
}

///|
/// kind 名称 (统计键).
pub fn AltAlleleKind::to_name(self : AltAlleleKind) -> String {
  match self {
    Snp => "SNP"
    Mnp => "MNP"
    Insertion => "insertion"
    Deletion => "deletion"
    Symbolic => "symbolic"
    Breakend => "breakend"
    NoVariant => "no-variant"
    Complex => "complex"
  }
}

// ---------------------------------------------------------------------------
// trim (公共前缀/后缀)
// ---------------------------------------------------------------------------

///|
/// 计算 VCF 归一化惯例的公共前缀长度 (ref/alt 最长公共前缀, 但至少保留
/// 1 个碱基在各串 — VCF 锚定碱基惯例).
fn pysam3_common_prefix(ref_seq : String, alt : String) -> Int {
  let n = if ref_seq.length() < alt.length() {
    ref_seq.length()
  } else {
    alt.length()
  }
  let mut i = 0
  // 允许 trim 到空 (VCF 归一化: ref=A alt=ATG → trimmed_ref="") —
  // 重叠防护由 common_suffix 的界保证
  while i < n &&
    ref_seq.unsafe_get(i).to_string() == alt.unsafe_get(i).to_string() {
    i = i + 1
  }
  i
}

///|
/// 计算 (前缀裁剪后) 的公共后缀长度.
fn pysam3_common_suffix(
  ref_seq : String,
  alt : String,
  prefix : Int,
) -> Int {
  let rl = ref_seq.length()
  let al = alt.length()
  let mut j = 0
  // 后缀不与前缀重叠: j < rl-prefix && j < al-prefix
  while j < rl - prefix &&
    j < al - prefix &&
    ref_seq.unsafe_get(rl - 1 - j).to_string() ==
    alt.unsafe_get(al - 1 - j).to_string() {
    j = j + 1
  }
  j
}

// ---------------------------------------------------------------------------
// 分类
// ---------------------------------------------------------------------------

///|
/// ALT 分类 (VCF 4.x 规范语义): 给定 REF 碱基串与 ALT 字符串,
/// 返回分类对象 (含 trim 后的变异片段与长度变化).
pub fn pysam3_classify_alt(ref_seq : String, alt : String) -> AltAllele {
  let length_change = alt.length() - ref_seq.length()
  // 1. 无变异
  if alt == "." {
    return AltAllele::{
      alt,
      ref_seq: ref_seq,
      kind: NoVariant,
      length_change,
      trimmed_ref: "",
      trimmed_alt: "",
    }
  }
  // 2. symbolic: <...> 形式与 "*" (spanning deletion, VCF 规范特殊 allele)
  if (alt.has_prefix("<") && alt.has_suffix(">")) || alt == "*" {
    return AltAllele::{
      alt,
      ref_seq: ref_seq,
      kind: Symbolic,
      length_change,
      trimmed_ref: "",
      trimmed_alt: "",
    }
  }
  // 3. breakend (含 [ 或 ])
  if alt.contains("[") || alt.contains("]") {
    return AltAllele::{
      alt,
      ref_seq: ref_seq,
      kind: Breakend,
      length_change,
      trimmed_ref: "",
      trimmed_alt: "",
    }
  }
  // 4. trim 公共前缀/后缀
  let prefix = pysam3_common_prefix(ref_seq, alt)
  let suffix = pysam3_common_suffix(ref_seq, alt, prefix)
  let trimmed_ref = web_take_before(ref_seq, prefix, ref_seq.length() - suffix)
  let trimmed_alt = web_take_before(alt, prefix, alt.length() - suffix)
  let kind : AltAlleleKind = if trimmed_ref == "" && trimmed_alt == "" {
    // trim 后完全相同 (如 ref=A alt=A) — 无实际变异
    NoVariant
  } else if trimmed_ref == "" {
    Insertion
  } else if trimmed_alt == "" {
    Deletion
  } else if trimmed_ref.length() == 1 && trimmed_alt.length() == 1 {
    Snp
  } else if trimmed_ref.length() == trimmed_alt.length() {
    Mnp
  } else {
    Complex
  }
  AltAllele::{
    alt,
    ref_seq: ref_seq,
    kind,
    length_change,
    trimmed_ref,
    trimmed_alt,
  }
}

///|
/// kind → 数值 (排序/统计键): SNP=0 MNP=1 Ins=2 Del=3 Symbolic=4
/// Breakend=5 NoVariant=6 Complex=7.
pub fn AltAlleleKind::order(self : AltAlleleKind) -> Int32 {
  match self {
    Snp => 0
    Mnp => 1
    Insertion => 2
    Deletion => 3
    Symbolic => 4
    Breakend => 5
    NoVariant => 6
    Complex => 7
  }
}

///|
/// 分类对象的单行摘要.
pub fn AltAllele::to_line(self : AltAllele) -> String {
  "\{self.alt} (ref \{self.ref_seq}): \{self.kind.to_name()} length_change=\{self.length_change} trimmed_ref=\{self.trimmed_ref} trimmed_alt=\{self.trimmed_alt}"
}

// ---------------------------------------------------------------------------
// 与既有 variant 栈集成 (VcfRecord)
// ---------------------------------------------------------------------------

///|
/// VcfRecord → 全部 ALT 分类 (含 REF 作为首等位基因的对照分类).
pub fn pysam3_classify_record_alts(
  record : VcfRecord,
) -> Array[AltAllele] {
  let out : Array[AltAllele] = Array(capacity=record.alt.length().to_int())
  for a in record.alt {
    out.push(pysam3_classify_alt(record.ref_seq, a))
  }
  out
}

///|
/// ALT 类型计数 (kind 名称 → 数量).
pub fn pysam3_alt_kind_counts(
  alleles : Array[AltAllele],
) -> Map[String, Int32] {
  let counts : Map[String, Int32] = Map([])
  for a in alleles {
    let name = a.kind.to_name()
    match counts.get(name) {
      Some(v) => counts.set(name, v + 1)
      None => counts.set(name, 1)
    }
  }
  counts
}

///|
/// ALT 摘要统计文本 (每 kind 一行).
pub fn pysam3_alt_summary(alleles : Array[AltAllele]) -> String {
  let counts = pysam3_alt_kind_counts(alleles)
  let sb = StringBuilder()
  sb.write_string("ALT allele summary:\n")
  for name in ["SNP", "MNP", "insertion", "deletion", "symbolic", "breakend", "no-variant", "complex"] {
    match counts.get(name) {
      Some(v) =>
        sb.write_string("  \{name}: \{v}\n")
      None => ()
    }
  }
  sb.to_string()
}
