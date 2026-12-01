// ============================================================================
// bcftools_annotate — `bcftools annotate` (INFO field annotation).
//
// Supported sources:
//   - VCF (`second=`): records matched on (CHROM, POS, REF, ALT) copy the
//     requested INFO key from the source VCF.
//   - BED (`bed=`): any target record whose POS falls inside a BED interval
//     gets the interval name (4th column) written to the INFO key.
// Other `-c` mappings and left-alignment behaviour are not implemented.
// ============================================================================

///|
/// Copy INFO `key` from `source` records into matching `target` records.
pub fn vcf_annotate_info_from_vcf(
  target : VcfFile,
  source : VcfFile,
  key : String,
) -> VcfFile {
  let values : Map[String, String] = Map([])
  for rec in source.records {
    match rec.info.get(key) {
      Some(v) => values.set(vcf_record_key(rec), v)
      None => ()
    }
  }
  for rec in target.records {
    match values.get(vcf_record_key(rec)) {
      Some(v) => rec.info.set(key, v)
      None => ()
    }
  }
  VcfFile::{
    meta_headers: target.meta_headers,
    fixed_header: target.fixed_header,
    records: target.records,
  }
}

///|
/// Write the BED interval name (4th column) into INFO `key` for records whose
/// 1-based POS falls in `(start, end]`.
pub fn vcf_annotate_info_from_bed(
  target : VcfFile,
  bed : String,
  key : String,
) -> VcfFile {
  let regions : Array[(String, Int32, Int32, String)] = []
  for raw in bed.split("\n") {
    if raw.length() == 0 ||
      raw.has_prefix("#") ||
      raw.has_prefix("track") ||
      raw.has_prefix("browser") {
      continue
    }
    let cols = raw.split("\t").to_array()
    if cols.length() < 3 {
      continue
    }
    let chrom = cols[0].to_owned()
    let start = parse_int(cols[1].to_owned())
    let end = parse_int(cols[2].to_owned())
    if end <= start {
      continue
    }
    let name = if cols.length() > 3 { cols[3].to_owned() } else { "1" }
    regions.push((chrom, start, end, name))
  }
  for rec in target.records {
    for r in regions {
      if rec.chrom == r.0 && rec.pos > r.1 && rec.pos <= r.2 {
        rec.info.set(key, r.3)
        break
      }
    }
  }
  VcfFile::{
    meta_headers: target.meta_headers,
    fixed_header: target.fixed_header,
    records: target.records,
  }
}
