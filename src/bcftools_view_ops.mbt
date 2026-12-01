// ============================================================================
// bcftools_view_ops — record selection for `bcftools view`:
// sample subsetting (-s), region filtering (-r) and simple QUAL/FILTER
// expressions (-i / -e). All operations are linear in the record count and
// work on the in-memory VcfFile.
// ============================================================================

///|
fn vcf_view_contains(arr : Array[String], needle : String) -> Bool {
  for s in arr {
    if s == needle {
      return true
    }
  }
  false
}

///|
/// Keep only the samples listed in `spec` (comma separated). A leading `^`
/// means "exclude these samples" instead. Unknown names are ignored.
pub fn vcf_view_select_samples(file : VcfFile, spec : String) -> VcfFile {
  let cols = match file.fixed_header {
    Some(h) => h.columns
    None => return file
  }
  if cols.length() <= 9 {
    return file
  }
  let exclude = spec.has_prefix("^")
  let body = if exclude { spec[1:spec.length()].to_owned() } else { spec }
  let wanted : Array[String] = []
  for part in body.split(",") {
    let name = part.to_owned()
    if name.length() > 0 {
      wanted.push(name)
    }
  }
  let keep : Array[String] = []
  for i = 9; i < cols.length(); i = i + 1 {
    let s = cols[i]
    let listed = vcf_view_contains(wanted, s)
    if (exclude && !listed) || (!exclude && listed) {
      keep.push(s)
    }
  }
  let new_cols : Array[String] = Array(capacity=9 + keep.length())
  for i = 0; i < 9 && i < cols.length(); i = i + 1 {
    new_cols.push(cols[i])
  }
  for s in keep {
    new_cols.push(s)
  }
  let records : Array[VcfRecord] = Array(capacity=file.records.length())
  for rec in file.records {
    let samples : Map[String, Array[String]] = Map([])
    for s in keep {
      match rec.samples.get(s) {
        Some(d) => samples.set(s, d)
        None => ()
      }
    }
    records.push(VcfRecord::{
      chrom: rec.chrom,
      pos: rec.pos,
      id: rec.id,
      ref_seq: rec.ref_seq,
      alt: rec.alt,
      qual: rec.qual,
      filter: rec.filter,
      info: rec.info,
      format: rec.format,
      samples,
    })
  }
  VcfFile::{
    meta_headers: file.meta_headers,
    fixed_header: Some(VcfFixedHeader::{ columns: new_cols, }),
    records,
  }
}

///|
/// Parse `chr`, `chr:pos` or `chr:start-end` (1-based, inclusive). A missing
/// start/end is represented by 0 (unbounded).
fn vcf_view_parse_region(region : String) -> (String, Int32, Int32) {
  match region.find(":") {
    None => (region, 0, 0)
    Some(cpos) => {
      let chrom = region[0:cpos].to_owned()
      let range = region[cpos + 1:region.length()].to_owned()
      match range.find("-") {
        None => {
          let p = parse_int(range)
          (chrom, p, p)
        }
        Some(dpos) =>
          (
            chrom,
            parse_int(range[0:dpos].to_owned()),
            parse_int(range[dpos + 1:range.length()].to_owned()),
          )
      }
    }
  }
}

///|
/// Keep records on `region` (`chr`, `chr:pos`, or `chr:start-end`).
pub fn vcf_view_select_region(file : VcfFile, region : String) -> VcfFile {
  let (chrom, start, end) = vcf_view_parse_region(region)
  let records : Array[VcfRecord] = Array(capacity=file.records.length())
  for rec in file.records {
    if rec.chrom == chrom &&
      (start == 0 || rec.pos >= start) &&
      (end == 0 || rec.pos <= end) {
      records.push(rec)
    }
  }
  VcfFile::{
    meta_headers: file.meta_headers,
    fixed_header: file.fixed_header,
    records,
  }
}

///|
fn vcf_view_qual(rec : VcfRecord) -> Double {
  match rec.qual {
    Some(q) => q
    None => -1.0
  }
}

///|
/// Minimal expression support: `QUAL` comparisons (`> >= < <= =`) and
/// `FILTER="PASS"` / `FILTER!="PASS"`. Unrecognised expressions keep records.
fn vcf_view_matches(rec : VcfRecord, expr : String) -> Bool {
  if expr.has_prefix("QUAL") {
    let rest = expr[4:expr.length()].to_owned()
    let q = vcf_view_qual(rec)
    if rest.has_prefix(">=") {
      return q >= parse_double(rest[2:rest.length()].to_owned()).unwrap_or(0.0)
    }
    if rest.has_prefix("<=") {
      return q <= parse_double(rest[2:rest.length()].to_owned()).unwrap_or(0.0)
    }
    if rest.has_prefix(">") {
      return q > parse_double(rest[1:rest.length()].to_owned()).unwrap_or(0.0)
    }
    if rest.has_prefix("<") {
      return q < parse_double(rest[1:rest.length()].to_owned()).unwrap_or(0.0)
    }
    if rest.has_prefix("=") {
      return q == parse_double(rest[1:rest.length()].to_owned()).unwrap_or(0.0)
    }
    return true
  }
  if expr.has_prefix("FILTER") {
    let rest = expr[6:expr.length()].to_owned()
    let negate = rest.has_prefix("!=")
    let raw = if negate {
      rest[2:rest.length()].to_owned()
    } else if rest.has_prefix("=") {
      rest[1:rest.length()].to_owned()
    } else {
      return true
    }
    let val = if raw.length() >= 2 &&
      raw.unsafe_get(0).to_int() == '"'.to_int() &&
      raw.unsafe_get(raw.length() - 1).to_int() == '"'.to_int() {
      raw[1:raw.length() - 1].to_owned()
    } else {
      raw
    }
    let hit = vcf_view_contains(rec.filter, val)
    return if negate { !hit } else { hit }
  }
  true
}

///|
/// Keep records whose expression result equals `keep_matching`. `-i` passes
/// `true`, `-e` passes `false`.
pub fn vcf_view_filter_expr(
  file : VcfFile,
  expr : String,
  keep_matching : Bool,
) -> VcfFile {
  let records : Array[VcfRecord] = Array(capacity=file.records.length())
  for rec in file.records {
    if vcf_view_matches(rec, expr) == keep_matching {
      records.push(rec)
    }
  }
  VcfFile::{
    meta_headers: file.meta_headers,
    fixed_header: file.fixed_header,
    records,
  }
}

///|
/// Keep records falling in any region listed in `text` (`-R` payload). Accepts
/// one region per line and comma-separated entries on each line.
pub fn vcf_view_select_regions(file : VcfFile, text : String) -> VcfFile {
  let specs : Array[(String, Int32, Int32)] = []
  for raw in text.split("\n") {
    let line = raw.to_owned()
    if line.length() == 0 || line.unsafe_get(0).to_int() == '#'.to_int() {
      continue
    }
    for part in line.split(",") {
      let s = part.to_owned()
      if s.length() > 0 {
        specs.push(vcf_view_parse_region(s))
      }
    }
  }
  if specs.length() == 0 {
    return file
  }
  let records : Array[VcfRecord] = Array(capacity=file.records.length())
  for rec in file.records {
    let mut hit = false
    for spec in specs {
      if rec.chrom == spec.0 &&
        (spec.1 == 0 || rec.pos >= spec.1) &&
        (spec.2 == 0 || rec.pos <= spec.2) {
        hit = true
        break
      }
    }
    if hit {
      records.push(rec)
    }
  }
  VcfFile::{
    meta_headers: file.meta_headers,
    fixed_header: file.fixed_header,
    records,
  }
}
