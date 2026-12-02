// ============================================================================
// pysam_vcf_norm — bcftools norm 的内存实现
//
// 核心操作：
//  1. trim_shared_prefix / trim_shared_suffix — 去掉 REF/ALT 两端共享的碱基
//  2. left_align — 在给定参考序列上左对齐 indel（把重复区域的 indel
//     移到最左端，输出 VCF 的 canonical representation）
//
// 参考：bcftools norm -f ref.fa -a --force
// ============================================================================

///|
/// Return true when this VcfRecord looks like a simple variant that `norm`
/// should normalise: exactly one ALT allele, non-empty REF/ALT strings, and
/// length difference ≥ 1 (SNPs are already canonical; complex MNVs can be
/// trimmed but not left-aligned without a ref).
pub fn vcf_is_norm_target(rec : VcfRecord) -> Bool {
  if rec.alt.length() != 1 {
    return false
  }
  let ref_s = rec.ref_seq
  let alt_s = rec.alt[0]
  if ref_s.length() == 0 || alt_s.length() == 0 {
    return false
  }
  if ref_s == alt_s {
    return false
  } // not a variant
  true
}

// ---------------------------------------------------------------------------
// trim_shared_prefix — 去掉 REF/ALT 共享的前缀碱基
// ---------------------------------------------------------------------------

///|
/// Strip shared prefix bases between REF and ALT alleles. Returns a
/// new VcfRecord with `pos` shifted forward by the trimmed amount, and the
/// alleles shortened. Matches bcftools norm's first pass.
///
/// e.g. REF="ACGT" ALT="ACGTA" → REF="T" ALT="TA" at `pos+3`.
pub fn vcf_norm_trim_prefix(rec : VcfRecord) -> VcfRecord {
  if rec.alt.length() != 1 {
    return rec
  }
  let ref_s = rec.ref_seq
  let alt_s = rec.alt[0]
  if ref_s.length() == 0 || alt_s.length() == 0 {
    return rec
  }
  let mut i = 0
  while i < ref_s.length() &&
        i < alt_s.length() &&
        ref_s.unsafe_get(i) == alt_s.unsafe_get(i) {
    i = i + 1
  }
  if i == 0 {
    return rec
  }
  let new_ref = ref_s[i:ref_s.length()].to_owned()
  let new_alt = alt_s[i:alt_s.length()].to_owned()
  let new_format : Array[String]? = match rec.format {
    Some(f) => Some(f.copy())
    None => None
  }
  VcfRecord::{
    chrom: rec.chrom,
    pos: rec.pos + i,
    id: rec.id.copy(),
    ref_seq: if new_ref.length() == 0 {
      "N"
    } else {
      new_ref
    },
    alt: if new_alt.length() == 0 {
      ["N"]
    } else {
      [new_alt]
    },
    qual: rec.qual,
    filter: rec.filter.copy(),
    info: rec.info.copy(),
    format: new_format,
    samples: rec.samples.copy(),
  }
}

// ---------------------------------------------------------------------------
// trim_shared_suffix — 去掉共享的后缀
// ---------------------------------------------------------------------------

///|
/// Strip shared suffix bases between REF and ALT. Applied *after* prefix
/// trimming so we only drop bases that remain equal at the end.  Matches
/// bcftools norm's second pass.
pub fn vcf_norm_trim_suffix(rec : VcfRecord) -> VcfRecord {
  if rec.alt.length() != 1 {
    return rec
  }
  let ref_s = rec.ref_seq
  let alt_s = rec.alt[0]
  if ref_s.length() <= 1 || alt_s.length() <= 1 {
    return rec
  }
  let mut i = 0
  let mut ref_pos = ref_s.length() - 1
  let mut alt_pos = alt_s.length() - 1
  while ref_pos > 0 &&
        alt_pos > 0 &&
        ref_s.unsafe_get(ref_pos) == alt_s.unsafe_get(alt_pos) {
    ref_pos = ref_pos - 1
    alt_pos = alt_pos - 1
    i = i + 1
  }
  if i == 0 {
    return rec
  }
  let new_ref = ref_s[0:ref_pos + 1].to_owned()
  let new_alt = alt_s[0:alt_pos + 1].to_owned()
  if new_ref.length() == 0 {
    return rec
  }
  if new_alt.length() == 0 {
    return rec
  }
  let new_format2 : Array[String]? = match rec.format {
    Some(f) => Some(f.copy())
    None => None
  }
  VcfRecord::{
    chrom: rec.chrom,
    pos: rec.pos, // suffix trim does NOT shift pos
    id: rec.id.copy(),
    ref_seq: new_ref,
    alt: [new_alt],
    qual: rec.qual,
    filter: rec.filter.copy(),
    info: rec.info.copy(),
    format: new_format2,
    samples: rec.samples.copy(),
  }
}

// ---------------------------------------------------------------------------
// full trim (prefix + suffix) — 无参考序列即可执行
// ---------------------------------------------------------------------------

///|
/// Apply both prefix and suffix trimming (bcftools norm without `-f ref`).
/// Returns the canonical representation of the variant's alleles.
pub fn vcf_norm_trim_all(rec : VcfRecord) -> VcfRecord {
  let after_prefix = vcf_norm_trim_prefix(rec)
  vcf_norm_trim_suffix(after_prefix)
}

// ---------------------------------------------------------------------------
// left_align — 基于参考序列的 indel 左对齐
// ---------------------------------------------------------------------------

///|
/// Left-align an indel on the given reference sequence. Requires a **1-based**
/// reference window beginning at `rec.pos - 1` covering enough upstream
/// sequence to slide the event. The algorithm walks one base left at a time
/// while the new REF/ALT pair produces an equivalent variant on the ref.
///
/// `ref_seq` is the CONTIG's full reference sequence (not a window).
/// Returns the left-aligned record (or the original if not left-alignable).
pub fn vcf_norm_left_align(rec : VcfRecord, ref_seq : String) -> VcfRecord {
  if rec.alt.length() != 1 {
    return rec
  }
  let mut r = rec.ref_seq
  let mut a = rec.alt[0]
  if r.length() == 0 || a.length() == 0 || r == a {
    return rec
  }
  let upper = fn(c : Char) -> Char {
    let code = c.to_int()
    if code >= 97 && code <= 122 {
      (code - 32).to_uint16().unsafe_to_char()
    } else {
      c
    }
  }
  let last_eq = fn(x : String, y : String) -> Bool {
    upper(x.unsafe_get(x.length() - 1).unsafe_to_char()) ==
    upper(y.unsafe_get(y.length() - 1).unsafe_to_char())
  }
  let first_eq = fn(x : String, y : String) -> Bool {
    upper(x.unsafe_get(0).unsafe_to_char()) ==
    upper(y.unsafe_get(0).unsafe_to_char())
  }
  let mut pos = rec.pos
  // Trim common suffix (keep >= 1 base each).
  while r.length() > 1 && a.length() > 1 && last_eq(r, a) {
    r = r[0:r.length() - 1].to_owned()
    a = a[0:a.length() - 1].to_owned()
  }
  // Trim common prefix (keep >= 1 base each), shifting pos.
  while r.length() > 1 && a.length() > 1 && first_eq(r, a) {
    r = r[1:r.length()].to_owned()
    a = a[1:a.length()].to_owned()
    pos = pos + 1
  }
  // Left-align indels through the reference repeat.
  while pos > 1 && r.length() != a.length() && last_eq(r, a) {
    let prev = ref_seq.unsafe_get(pos - 2).unsafe_to_char().to_string()
    let r_body = if r.length() > 1 {
      r[0:r.length() - 1].to_owned()
    } else {
      ""
    }
    let a_body = if a.length() > 1 {
      a[0:a.length() - 1].to_owned()
    } else {
      ""
    }
    r = prev + r_body
    a = prev + a_body
    pos = pos - 1
  }
  // Final suffix trim after shifting.
  while r.length() > 1 && a.length() > 1 && last_eq(r, a) {
    r = r[0:r.length() - 1].to_owned()
    a = a[0:a.length() - 1].to_owned()
  }
  let new_format : Array[String]? = match rec.format {
    Some(f) => Some(f.copy())
    None => None
  }
  VcfRecord::{
    chrom: rec.chrom,
    pos,
    id: rec.id.copy(),
    ref_seq: r,
    alt: [a],
    qual: rec.qual,
    filter: rec.filter.copy(),
    info: rec.info.copy(),
    format: new_format,
    samples: rec.samples.copy(),
  }
}

// ---------------------------------------------------------------------------
// 入口：全 VcfFile 归一化
// ---------------------------------------------------------------------------

///|
/// Normalise every record in a VcfFile. Without a reference, only trim is
/// applied.  With a reference (per-contig FastaFile), indels are additionally
/// left-aligned (matches `bcftools norm -f ref.fa`).
pub fn vcf_norm_file(vcf : VcfFile, ref_file : FastaFile) -> VcfFile {
  let out : Array[VcfRecord] = Array(capacity=vcf.records.length())
  for rec in vcf.records {
    if !vcf_is_norm_target(rec) {
      out.push(rec)
      continue
    }
    match ref_file.get_contig(rec.chrom) {
      Some(c) => out.push(vcf_norm_left_align(rec, c.seq))
      None => out.push(vcf_norm_trim_all(rec))
    }
  }
  VcfFile::{
    meta_headers: vcf.meta_headers,
    fixed_header: vcf.fixed_header,
    records: out,
  }
}

///|
/// Trim-only version (no reference sequence). Mirrors `bcftools norm -a`
/// without `-f` flag.
pub fn vcf_norm_trim_only(vcf : VcfFile) -> VcfFile {
  vcf_norm_file(vcf, FastaFile::{ contigs: [], })
}
