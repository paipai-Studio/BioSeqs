/// pysam3_variant_header.mbt — VariantHeader 管理: record 遍历/删除/
/// 规范回写/reheader/引用校验.
///
/// 第 16 项 (pysam 对照盘点收官): pysam.VariantHeader 的 record 管理.
/// 盘点核实 vcf.mbt 已有**增**侧 (VariantHeader::add_line/add_contig/
/// add_info/add_format/add_filter/add_sample, VcfFile::add_meta/add_contig)
/// 与子对象读取 (contigs/info/formats/filters/samples), 不重复实现.
/// 本模块补齐管理缺口:
///
///   1. records()    — pysam `header.records` 对照 (全部/按 key 过滤)
///   2. remove_*     — header record 删除 (按 key / 按 ID)
///   3. to_lines()   — 规范 `##` 行重建 (修复 add_* 构造产物 value=""
///                      无法经 VcfFile::to_string 正确序列化的桥)
///   4. VcfFile::replace_header — bcftools reheader 语义 (换 header 保 records)
///   5. VcfFile::validate_header_refs — record↔header 引用校验
///      (bcftools validate 教学: 未声明的 FILTER/INFO/FORMAT 引用报出)
///
/// 诚实声明: pysam.VariantHeader 本身**只增不删** (BCF header 无正式删
/// API), remove_* 为 VCF 文本管理域扩展 (add_* + remove_* = 替换, 对应
/// bcftools reheader); to_lines 的 Description 引号包裹为教学级 (解析端
/// 不剥引号, 含逗号的 Description 依赖原样字面量 round-trip).

// ---------------------------------------------------------------------------
// 1. record 遍历 (pysam header.records 对照)
// ---------------------------------------------------------------------------

///|
/// All header meta records. Matches Pysam `VariantHeader.records` iteration.
/// `key~` filters by record key (e.g. "INFO", "FILTER", "contig"); empty
/// string returns every record in file order.
pub fn VariantHeader::records(
  self : VariantHeader,
  key~ : String = "",
) -> Array[VcfMetaHeader] {
  let out : Array[VcfMetaHeader] = []
  for m in self.meta_headers {
    if key == "" || m.key == key {
      out.push(m)
    }
  }
  out
}

///|
/// Count of meta records with the given key.
pub fn VariantHeader::num_records(
  self : VariantHeader,
  key~ : String = "",
) -> Int32 {
  self.records(key=key).length()
}

// ---------------------------------------------------------------------------
// 2. record 删除 (copy-on-write, 不可变惯例)
// ---------------------------------------------------------------------------

///|
/// Shared delete core: drop records where `keep` is false, return the new
/// meta array (copy when anything was dropped, original reference otherwise).
fn pysam3_vh_delete(
  meta : Array[VcfMetaHeader],
  keep : (VcfMetaHeader) -> Bool,
) -> (Array[VcfMetaHeader], Int32) {
  let mut removed : Int32 = 0
  for m in meta {
    if !keep(m) {
      removed = removed + 1
    }
  }
  if removed == 0 {
    return (meta, 0)
  }
  let out : Array[VcfMetaHeader] = []
  for m in meta {
    if keep(m) {
      out.push(m)
    }
  }
  (out, removed)
}

///|
/// Rebuild a VariantHeader with a new meta array (fixed header preserved).
fn pysam3_vh_with_meta(
  self : VariantHeader,
  meta : Array[VcfMetaHeader],
) -> VariantHeader {
  VariantHeader::{ meta_headers: meta, fixed_header: self.fixed_header }
}

///|
/// Remove all simple meta records with the given key (e.g. "fileformat",
/// "reference"). Structured records of the same key (tags non-empty) are
/// removed too — use remove_info/remove_filter/remove_contig/remove_format
/// for ID-scoped deletion. Returns `(new_header, removed_count)` — the
/// modified header is a copy-on-write result (`0` = untouched original
/// count semantics, nothing matched).
pub fn VariantHeader::remove_meta(
  self : VariantHeader,
  key : String,
) -> (VariantHeader, Int32) {
  let (meta, n) = pysam3_vh_delete(self.meta_headers, fn(m) { m.key != key })
  (pysam3_vh_with_meta(self, meta), n)
}

///|
/// Delete-by-ID helper: keep records unless key matches and tags["ID"]
/// equals `id`.
fn pysam3_vh_keep_not_id(
  meta : Array[VcfMetaHeader],
  key : String,
  id : String,
) -> (Array[VcfMetaHeader], Int32) {
  pysam3_vh_delete(meta, fn(m) {
    if m.key != key {
      return true
    }
    match m.tags.get("ID") {
      Some(v) => v != id
      None => true
    }
  })
}

///|
/// Remove the INFO header record with the given ID. Returns
/// `(new_header, removed_count)` (0 when absent). Matches the copy-on-write
/// convention of `VcfRecord::info_pop`.
pub fn VariantHeader::remove_info(
  self : VariantHeader,
  id : String,
) -> (VariantHeader, Int32) {
  let (meta, n) = pysam3_vh_keep_not_id(self.meta_headers, "INFO", id)
  (pysam3_vh_with_meta(self, meta), n)
}

///|
/// Remove the FORMAT header record with the given ID.
pub fn VariantHeader::remove_format(
  self : VariantHeader,
  id : String,
) -> (VariantHeader, Int32) {
  let (meta, n) = pysam3_vh_keep_not_id(self.meta_headers, "FORMAT", id)
  (pysam3_vh_with_meta(self, meta), n)
}

///|
/// Remove the FILTER header record with the given ID.
pub fn VariantHeader::remove_filter(
  self : VariantHeader,
  id : String,
) -> (VariantHeader, Int32) {
  let (meta, n) = pysam3_vh_keep_not_id(self.meta_headers, "FILTER", id)
  (pysam3_vh_with_meta(self, meta), n)
}

///|
/// Remove the contig header record with the given name (tags["ID"]).
pub fn VariantHeader::remove_contig(
  self : VariantHeader,
  name : String,
) -> (VariantHeader, Int32) {
  let (meta, n) = pysam3_vh_keep_not_id(self.meta_headers, "contig", name)
  (pysam3_vh_with_meta(self, meta), n)
}

// ---------------------------------------------------------------------------
// 3. 规范回写 (to_lines / to_text)
// ---------------------------------------------------------------------------

///|
/// Serialize a single meta record back to its `##` line:
///   - tags non-empty & value non-empty → `##key=<value>` (value is the raw
///     inner string kept by the parser — exact round-trip, same rule as
///     `VcfFile::to_string`)
///   - tags non-empty & value empty (add_* constructor products) → rebuilt
///     from tags as `##key=<ID=...,Number=...,...>`, ID first, Description
///     wrapped in quotes when not already quoted
///   - tags empty → `##key=value`
pub fn pysam3_vh_meta_to_line(m : VcfMetaHeader) -> String {
  if m.tags.length() == 0 {
    return "##" + m.key + "=" + m.value
  }
  let inner = if m.value != "" {
    m.value
  } else {
    // Rebuild from tags: ID first (VCF convention), then the rest in
    // iteration order; Description gets quoting unless already present.
    let parts : Array[String] = []
    match m.tags.get("ID") {
      Some(id) => parts.push("ID=" + id)
      None => ()
    }
    for (k, v) in m.tags {
      if k != "ID" {
        let vv = if k == "Description" &&
          !(v.has_prefix("\"") && v.has_suffix("\"")) {
          "\"" + v + "\""
        } else {
          v
        }
        parts.push(k + "=" + vv)
      }
    }
    let sb = StringBuilder()
    for i = 0; i < parts.length(); i = i + 1 {
      if i > 0 {
        sb.write_char(',')
      }
      sb.write_string(parts[i])
    }
    sb.to_string()
  }
  "##" + m.key + "=<" + inner + ">"
}

///|
/// Serialize the header back to normalized `##` lines (no `#CHROM` line —
/// use `VcfFile::to_string` for a full document). Matches Pysam
/// `str(header.records)` iteration output, normalized.
pub fn VariantHeader::to_lines(self : VariantHeader) -> Array[String] {
  let out : Array[String] = []
  for m in self.meta_headers {
    out.push(pysam3_vh_meta_to_line(m))
  }
  out
}

///|
/// Header as text (one `##` line per record, `\n`-joined, trailing newline).
pub fn VariantHeader::to_text(self : VariantHeader) -> String {
  let lines = self.to_lines()
  let sb = StringBuilder()
  for line in lines {
    sb.write_string(line)
    sb.write_char('\n')
  }
  sb.to_string()
}

// ---------------------------------------------------------------------------
// 4. reheader (bcftools reheader 对照) — VcfFile 桥
// ---------------------------------------------------------------------------

///|
/// Normalize meta records whose raw `value` is empty while `tags` is
/// non-empty (add_* constructor products): rebuild each via
/// `pysam3_vh_meta_to_line` and re-parse, so the resulting raw value
/// round-trips correctly through `VcfFile::to_string` (which would
/// otherwise emit `##INFO=<>` for value-less structured records).
fn pysam3_vh_normalized_meta(
  meta : Array[VcfMetaHeader],
) -> Array[VcfMetaHeader] {
  let out : Array[VcfMetaHeader] = []
  for m in meta {
    if m.value == "" && m.tags.length() > 0 {
      let line = pysam3_vh_meta_to_line(m)
      match parse_vcf_meta_header(line) {
        Some(nm) => out.push(nm)
        None => out.push(m)
      }
    } else {
      out.push(m)
    }
  }
  out
}

///|
/// Replace the whole header of `self` (meta records + fixed header) with
/// `header`'s, keeping all records. Matches bcftools `reheader` semantics.
/// Value-less structured records (add_* products) are normalized first so
/// the result serializes losslessly via `VcfFile::to_string`. Records are
/// untouched — validation via `validate_header_refs` is the caller's
/// responsibility.
pub fn VcfFile::replace_header(
  self : VcfFile,
  header : VariantHeader,
) -> VcfFile {
  VcfFile::{
    meta_headers: pysam3_vh_normalized_meta(header.meta_headers),
    fixed_header: header.fixed_header,
    records: self.records,
  }
}

// ---------------------------------------------------------------------------
// 5. record↔header 引用校验 (bcftools validate 教学)
// ---------------------------------------------------------------------------

///|
/// Validate that every FILTER / INFO / FORMAT reference in `self.records`
/// is declared in the header. Undeclared references are reported as
/// deduplicated, order-preserving labels: `"filter:LowQual"`, `"info:DP"`,
/// `"format:GT"`. FILTER "PASS" / "." / "" are implicit and never reported.
/// Empty array = fully consistent. Teaching-grade equivalent of bcftools
/// view header-consistency warnings.
pub fn VcfFile::validate_header_refs(self : VcfFile) -> Array[String] {
  let header = self.header()
  let declared_filters = header.filters()
  let declared_info = header.info()
  let declared_formats = header.formats()
  let out : Array[String] = []
  let seen : Map[String, Bool] = Map([])
  let report = fn(label : String) -> Unit {
    match seen.get(label) {
      Some(_) => ()
      None => {
        seen.set(label, true)
        out.push(label)
      }
    }
  }
  for rec in self.records {
    // FILTER references
    for f in rec.filter {
      if f != "PASS" && f != "." && f != "" {
        match declared_filters.get(f) {
          Some(_) => ()
          None => report("filter:\{f}")
        }
      }
    }
    // INFO references
    for (k, _) in rec.info {
      match declared_info.get(k) {
        Some(_) => ()
        None => report("info:\{k}")
      }
    }
    // FORMAT references
    for f in rec.format_fields() {
      match declared_formats.get(f) {
        Some(_) => ()
        None => report("format:\{f}")
      }
    }
  }
  out
}
