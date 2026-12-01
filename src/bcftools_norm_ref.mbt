// ============================================================================
// bcftools_norm_ref — `bcftools norm -f REF` consistency filtering.
//
// Keeps records whose REF allele matches the reference FASTA
// (case-insensitive, `N` matches any base). Left-alignment and indel
// normalisation are not performed.
// ============================================================================

///|
fn norm_ref_upper(c : Int32) -> Int32 {
  if c >= 97 && c <= 122 {
    c - 32
  } else {
    c
  }
}

///|
fn norm_ref_matches(seq : String, off : Int32, ref_allele : String) -> Bool {
  if off < 0 || off + ref_allele.length() > seq.length() {
    return false
  }
  let n_upper = 78
  for i = 0; i < ref_allele.length(); i = i + 1 {
    let a = norm_ref_upper(seq.unsafe_get(off + i).to_int())
    let b = norm_ref_upper(ref_allele.unsafe_get(i).to_int())
    if a != b && a != n_upper && b != n_upper {
      return false
    }
  }
  true
}

///|
pub fn vcf_norm_check_ref(file : VcfFile, reference : String) -> VcfFile {
  let refs : Map[String, String] = Map([])
  for r in parse_fasta(reference) {
    refs.set(r.id, r.seq.to_string())
  }
  let records : Array[VcfRecord] = Array(capacity=file.records.length())
  for rec in file.records {
    let matched = match refs.get(rec.chrom) {
      Some(seq) => norm_ref_matches(seq, rec.pos - 1, rec.ref_seq)
      None => false
    }
    if matched {
      records.push(rec)
    }
  }
  VcfFile::{
    meta_headers: file.meta_headers,
    fixed_header: file.fixed_header,
    records,
  }
}
