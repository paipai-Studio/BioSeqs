// ============================================================================
// samtools_subsample — `samtools subsample -s FLOAT`.
//
// Records are kept deterministically: a FNV-1a hash of the read name is
// mapped to [0, 1) and compared against the requested fraction, so repeated
// runs on the same input select the same reads.
// ============================================================================

///|
fn subsample_hash(name : String) -> Int64 {
  let mut h : Int64 = 2166136261L
  for i = 0; i < name.length(); i = i + 1 {
    h = h ^ name.unsafe_get(i).to_int().to_int64()
    h = (h * 16777619L) & 0xFFFFFFFFL
  }
  h
}

///|
/// Keep a deterministic `fraction` of records (0.0..1.0) based on read name.
pub fn bam_subsample(bam : BamFile, fraction : Double) -> BamFile {
  let records : Array[BamRecord] = []
  let threshold = fraction * 4294967296.0
  for rec in bam.records {
    if subsample_hash(rec.qname).to_double() < threshold {
      records.push(rec)
    }
  }
  BamFile::{ header: bam.header, records, }
}
