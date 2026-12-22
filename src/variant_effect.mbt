/// variant_effect.mbt — 变体效应注释（第 43 项，SnpEff / VEP 教学级对照）。
///
/// 数据栈现成：`codon_table(1)` 标准遗传密码表（codon_utils.mbt，
/// 密码子三联 → 单字母氨基酸）；核苷酸→氨基酸翻译复用权威表不重实现。
///
/// 功能：
///   - `vep_annotate_snv`：单核苷酸变异注解——密码子拆分 → 原氨基酸/
///     新氨基酸 → 效应判定（同义 Synonymous / 错义 Missense / 无义
///     Nonsense）+ HGVS c. / p. 命名（教学级）
///   - `vep_annotate_frameshift`：移码注解（del/dup/ins 教学级简化）
///   - `vep_region_classify`：基因组注释映射——exon / intron /
///     intergenic 区间判定（单基因链性 exon 排列，教学级）
///   - `vep_hgvs_genomic`：基因组坐标 HGVS g. 命名
///
/// 诚实声明：HGVS 命名为教学级子集（c./p./g. 三前缀 + del/dup/ins 简化
/// 事件；无 3' 规则偏移、无 UTR/剪接位点深度判定）；效应判定仅覆盖
/// CDS SNV + 移码（MNV/复合 indel 教学级省略）；三字母氨基酸映射为
/// 标准表硬编码。

///|
/// Variant consequence kind（对应 VEP Consequence 子集）.
pub enum VepConsequence {
  Synonymous
  Missense
  Nonsense
  Frameshift
  Other
}

///|
/// Single-variant annotation result.
pub(all) struct VepEffect {
  kind : VepConsequence
  /// HGVS coding: "c.4A>G"（1-based, CDS 起点 = c.1）
  hgvs_c : String
  /// HGVS protein: "p.Lys2Thr"（三字母氨基酸 + 1-based 位置）
  hgvs_p : String
  /// 参考密码子（含变异位，大写，如 "AAA"）
  codon_ref : String
  /// 替换后密码子（如 "ACA"）
  codon_alt : String
  /// 密码子内位置（0-based 0..2）
  codon_offset : Int32
  /// 氨基酸序号（1-based；无义/移码时为终止/移码点前 AA 序号）
  aa_pos : Int32
  /// 参考氨基酸单字母（如 "K"）；移码时为空串
  aa_ref : String
  /// 替换氨基酸单字母（如 "T"）；移码时为空串
  aa_alt : String
}

///|
/// 单字母 → 三字母氨基酸标准映射（20 标准氨基酸 + 终止 '*'）。
pub fn vep_aa_one_to_three(one : String) -> String {
  match one {
    "A" => "Ala"
    "R" => "Arg"
    "N" => "Asn"
    "D" => "Asp"
    "C" => "Cys"
    "Q" => "Gln"
    "E" => "Glu"
    "G" => "Gly"
    "H" => "His"
    "I" => "Ile"
    "L" => "Leu"
    "K" => "Lys"
    "M" => "Met"
    "F" => "Phe"
    "P" => "Pro"
    "S" => "Ser"
    "T" => "Thr"
    "W" => "Trp"
    "Y" => "Tyr"
    "V" => "Val"
    "*" => "Ter"
    _ => "Xaa"
  }
}

///|
/// 变异效应 kind 判定（第 43 项）：aa_ref == aa_alt → Synonymous；
/// aa_alt 为终止 "*" → Nonsense；否则 Missense。
pub fn vep_annotate_effect_kind(
  aa_ref : String,
  aa_alt : String,
) -> VepConsequence {
  if aa_alt == "*" {
    Nonsense
  } else if aa_ref == aa_alt {
    Synonymous
  } else {
    Missense
  }
}

///|
/// Single-nucleotide-variant CDS annotation（第 43 项核心，SnpEff/VEP
/// missense/synonymous/nonsense 判定对照）。
///   - `cds_seq`：CDS DNA 序列（大写，从起始密码子 ATG 开始）
///   - `pos`：变异在 `cds_seq` 中的 0-based 索引
///   - `alt`：替换碱基（单字符，大写）
/// 密码子拆分（pos / 3 → 密码子序号，pos % 3 → 密码子内位置）→ 原密码子
/// 查表得参考氨基酸 → 替换碱基后查表得新氨基酸 → kind 判定 + HGVS
/// c. / p. 命名。pos 越界、参考位置非 ACGT、或密码子含 N → None
/// （教学级哨兵）。
pub fn vep_annotate_snv(
  cds_seq : String,
  pos : Int32,
  alt : Char,
  cds_start~ : Int32 = 0,
) -> VepEffect? {
  let n = cds_seq.length()
  if pos < 0 || pos >= n {
    return None
  }
  // 参考碱基（数字码比较——UInt16 陷阱规避）
  let ref_code = cds_seq.unsafe_get(pos).to_int()
  let ref_base = match ref_code {
    65 | 97 => "A"
    67 | 99 => "C"
    71 | 103 => "G"
    84 | 116 => "T"
    _ => return None // 非 ACGT（N 等）→ None 哨兵
  }
  let alt_str = match alt.to_int() {
    65 | 97 => "A"
    67 | 99 => "C"
    71 | 103 => "G"
    84 | 116 => "T"
    _ => return None
  }
  if ref_base == alt_str {
    return None // ref == alt 非变异
  }
  // 密码子拆分（cds_start 偏移：CDS 起始密码子 ATG 从 cds_start+1 计数）
  let cds_pos = cds_start + pos
  let codon_idx = cds_pos / 3
  let codon_off = cds_pos % 3
  let codon_start = codon_idx * 3
  if codon_start + 3 > n {
    return None // 末尾不完整密码子
  }
  // 原密码子与替换后密码子
  let codon_ref = StringBuilder()
  let codon_alt = StringBuilder()
  for k = 0; k < 3; k = k + 1 {
    let code = cds_seq.unsafe_get(codon_start + k).to_int()
    let upper = if code >= 97 { code - 32 } else { code }
    codon_ref.write_char(upper.unsafe_to_char())
    if k == codon_off {
      codon_alt.write_char(alt)
    } else {
      codon_alt.write_char(upper.unsafe_to_char())
    }
  }
  let cref = codon_ref.to_string()
  let calt = codon_alt.to_string()
  // 查表（标准密码子表 1）
  let table = codon_table(1)
  let aa_ref = match table.get(cref) {
    Some(a) => a
    None => return None // 非 ACGT 密码子（含 N）
  }
  let aa_alt = match table.get(calt) {
    Some(a) => a
    None => return None
  }
  // kind 判定
  let kind = vep_annotate_effect_kind(aa_ref, aa_alt)
  // HGVS c. 命名（1-based：cds_start=0 → c.{cds_pos+1}{ref}>{alt}）
  let hgvs_c = "c.\{cds_pos + 1}\{ref_base}>\{alt_str}"
  // HGVS p. 命名（三字母 + 1-based AA 序号）
  let aa_one_ref = aa_ref
  let aa_one_alt = if aa_alt == "*" { "*" } else { aa_alt }
  let aa_pos = codon_idx + 1
  let hgvs_p = "p.\{vep_aa_one_to_three(aa_one_ref)}\{aa_pos}\{vep_aa_one_to_three(aa_one_alt)}"
  Some({
    kind,
    hgvs_c,
    hgvs_p,
    codon_ref: cref,
    codon_alt: calt,
    codon_offset: codon_off,
    aa_pos,
    aa_ref,
    aa_alt: if kind is Nonsense {
      ""
    } else {
      aa_one_alt
    },
  })
}

///|
/// Frameshift annotation（教学级 del/dup 简化——非 3 倍数长度 indel 在
/// CDS 内 → 移码）：返回 VepEffect（kind=Frameshift，HGVS c. 简化为
/// "c.{pos+1}del"/"c.{pos+1}dup"，hgvs_p 为空串——移码后续 AA 不可
/// 教学级预测）。非 3 倍数才判定移码；3 倍数 indel → kind=Other（教学级
/// 不展开氨基酸级注解）。
pub fn vep_annotate_frameshift(
  cds_seq : String,
  pos : Int32,
  ref_len~ : Int32 = 1,
  dup~ : Bool = false,
) -> VepEffect? {
  let n = cds_seq.length()
  if pos < 0 || pos >= n {
    return None
  }
  let net = if dup { ref_len } else { -ref_len }
  let kind = if net % 3 != 0 { Frameshift } else { Other }
  let event = if dup { "dup" } else { "del" }
  let hgvs_c = if ref_len == 1 {
    "c.\{pos + 1}\{event}"
  } else {
    "c.\{pos + 1}\{event}\{ref_len}"
  }
  Some({
    kind,
    hgvs_c,
    hgvs_p: "",
    codon_ref: "",
    codon_alt: "",
    codon_offset: pos % 3,
    aa_pos: pos / 3 + 1,
    aa_ref: "",
    aa_alt: "",
  })
}

///|
/// 基因组注释映射（第 43 项，VEP Region 对照教学级）：`exons~` 为链性
/// 排序的 exon 区间列表（1-based 闭区间对）；`pos` 落在某 exon →
/// "exon"；落在两 exon 之间 → "intron"；落在全部 exon 之前/之后 →
/// "upstream"/"downstream"（相对转录方向，教学级：exons 已按升序排列，
/// 首 exon 前为 upstream、末 exon 后为 downstream）。exons 空 → 空
/// 占位（教学级容错）。
pub fn vep_region_classify(
  pos : Int32,
  exons~ : Array[(Int32, Int32)],
) -> String {
  if exons.length() == 0 {
    return "intergenic"
  }
  for (lo, hi) in exons {
    if pos >= lo && pos <= hi {
      return "exon"
    }
  }
  // intron：相邻两 exon 之间
  for i = 0; i < exons.length() - 1; i = i + 1 {
    let gap_lo = exons[i].1 + 1
    let gap_hi = exons[i + 1].0 - 1
    if gap_hi >= gap_lo && pos >= gap_lo && pos <= gap_hi {
      return "intron"
    }
  }
  // upstream / downstream（相对外显子群）
  let first_start = exons[0].0
  let last_end = exons[exons.length() - 1].1
  if pos < first_start {
    "upstream"
  } else if pos > last_end {
    "downstream"
  } else {
    "intergenic"
  }
}

///|
/// HGVS genomic naming（教学级）：`g.{pos}{ref}>{alt}`。
pub fn vep_hgvs_genomic(
  pos : Int32,
  ref_base : String,
  alt_base : String,
) -> String {
  "g.\{pos}\{ref_base}>\{alt_base}"
}
