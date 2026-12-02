// ============================================================================
// bcftools_norm_ref — `bcftools norm -f REF` consistency filtering + left-align.
//
// Keeps records whose REF allele matches the reference FASTA
// (case-insensitive, `N` matches any base), and left-aligns / normalises the
// survivors against the reference sequence.
//
// Left-alignment itself lives in `pysam_vcf_norm.mbt`
// (`vcf_norm_left_align` / `vcf_norm_trim_all`).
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
/// `bcftools norm -f REF`: drop records whose REF does not match the
/// reference, and left-align + trim the remaining variants.
pub fn vcf_norm_check_ref(file : VcfFile, reference : String) -> VcfFile {
  let refs : Map[String, String] = Map([])
  for r in parse_fasta(reference) {
    refs.set(r.id, r.seq.to_string())
  }
  let records : Array[VcfRecord] = Array(capacity=file.records.length())
  for rec in file.records {
    match refs.get(rec.chrom) {
      Some(seq) =>
        if norm_ref_matches(seq, rec.pos - 1, rec.ref_seq) {
          records.push(vcf_norm_left_align(rec, seq))
        }
      None => ()
    }
  }
  VcfFile::{
    meta_headers: file.meta_headers,
    fixed_header: file.fixed_header,
    records,
  }
}
