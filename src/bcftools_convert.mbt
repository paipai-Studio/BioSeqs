// ============================================================================
// bcftools_convert — `bcftools convert` (VCF → BCF).
//
// Builds a `BcfFile` from a parsed VCF and serializes it with the existing
// `BcfFile::to_bcf_bytes`. Only core fields are carried over (rid/pos/rlen/
// qual/id/ref/alt/filter); INFO and FORMAT/sample data are dropped, which is
// documented as a precision limitation.
// ============================================================================

///|
fn vcf_header_only_text(vcf : VcfFile) -> String {
  let text = vcf.to_string()
  let lines = text.split("\n").to_array()
  let sb = StringBuilder()
  for line in lines {
    let l = line.to_owned()
    sb.write_string(l)
    sb.write_string("\n")
    if l.has_prefix("#CHROM") {
      break
    }
  }
  sb.to_string()
}

///|
pub fn vcf_to_bcf_bytes(vcf : VcfFile) -> String {
  let header_text = vcf_header_only_text(vcf)
  let header = bcf_parse_header_text(header_text)
  let rid_map : Map[String, Int32] = Map([])
  for i = 0; i < header.contig_names.length(); i = i + 1 {
    rid_map.set(header.contig_names[i], i)
  }
  let records : Array[BcfRecord] = Array(capacity=vcf.records.length())
  for rec in vcf.records {
    let rid = rid_map.get(rec.chrom).unwrap_or(-1)
    let fids : Array[Int32] = []
    for f in rec.filter {
      if f == "PASS" {
        fids.push(0)
      }
    }
    records.push(BcfRecord::{
      rid,
      chrom: rec.chrom,
      pos: rec.pos,
      rlen: rec.ref_seq.length(),
      qual: rec.qual,
      id: join_str_array(rec.id, ";"),
      ref_seq: rec.ref_seq,
      alt: rec.alt,
      filter_ids: fids,
      info: [],
      formats: [],
      n_sample: 0,
      n_fmt: 0,
    })
  }
  BcfFile::{ header, records, }.to_bcf_bytes()
}
