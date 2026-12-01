// ============================================================================
// bam_bed_filter — `samtools view -L BED` region filtering.
// Keeps mapped records overlapping any BED interval (0-based, half-open).
// ============================================================================

///|
pub fn bam_filter_bed(bam : BamFile, bed : String) -> BamFile {
  let by_chrom : Map[String, Array[(Int32, Int32)]] = Map([])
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
    match by_chrom.get(chrom) {
      Some(list) => list.push((start, end))
      None => by_chrom.set(chrom, [(start, end)])
    }
  }
  let records : Array[BamRecord] = []
  for r in bam.records {
    if r.is_unmapped() ||
      r.ref_id < 0 ||
      r.ref_id >= bam.header.references.length() {
      continue
    }
    let name = bam.header.references[r.ref_id].name
    match by_chrom.get(name) {
      Some(list) => {
        let rs = r.pos
        let re = r.get_end() + 1
        for iv in list {
          if rs < iv.1 && re > iv.0 {
            records.push(r)
            break
          }
        }
      }
      None => ()
    }
  }
  BamFile::{ header: bam.header, records, }
}
