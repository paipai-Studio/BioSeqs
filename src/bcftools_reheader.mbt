// ============================================================================
// bcftools_reheader — replace the VCF header with a caller-supplied text
// payload (`header=`), keeping all records unchanged.
// ============================================================================

///|
pub fn vcf_reheader(file : VcfFile, header_text : String) -> VcfFile {
  let parsed = parse_vcf(header_text)
  VcfFile::{
    meta_headers: parsed.meta_headers,
    fixed_header: parsed.fixed_header,
    records: file.records,
  }
}
