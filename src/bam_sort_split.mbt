// ============================================================================
// bam_sort_split — `samtools sort -n/-t` and `samtools split`.
//
// - sort -n: order records by query name.
// - sort -t TAG: order records by the string form of a tag value.
// - split: group records by their RG tag into `=== RG:<id> ===` sections.
// ============================================================================

///|
fn bss_compare(a : String, b : String) -> Int32 {
  let n = if a.length() < b.length() { a.length() } else { b.length() }
  let mut i = 0
  while i < n {
    let ca = a.unsafe_get(i).to_int()
    let cb = b.unsafe_get(i).to_int()
    if ca != cb {
      return if ca < cb { -1 } else { 1 }
    }
    i = i + 1
  }
  if a.length() < b.length() {
    -1
  } else if a.length() > b.length() {
    1
  } else {
    0
  }
}

///|
pub fn bam_sort_by_name(bam : BamFile) -> BamFile {
  let records = bam.records.copy()
  records.sort_by(fn(a : BamRecord, b : BamRecord) -> Int32 {
    bss_compare(a.qname, b.qname)
  })
  BamFile::{ header: bam.header, records, }
}

///|
fn bss_tag_string(rec : BamRecord, tag : String) -> String {
  match rec.get_tag(tag) {
    Some(BamTagValue::Str(s)) => s
    Some(BamTagValue::Int(v)) => v.to_string()
    Some(BamTagValue::Float(v)) => v.to_string()
    Some(BamTagValue::Char(c)) => c.to_int().to_string()
    _ => ""
  }
}

///|
pub fn bam_sort_by_tag(bam : BamFile, tag : String) -> BamFile {
  let records = bam.records.copy()
  records.sort_by(fn(a : BamRecord, b : BamRecord) -> Int32 {
    bss_compare(bss_tag_string(a, tag), bss_tag_string(b, tag))
  })
  BamFile::{ header: bam.header, records, }
}

///|
/// `samtools split`: group records by RG tag, emitting one `=== RG:<id> ===`
/// section per group (records without an RG tag go to `unknown`).
pub fn bam_split_by_rg(bam : BamFile) -> String {
  let order : Array[String] = []
  let groups : Map[String, Array[BamRecord]] = Map([])
  for r in bam.records {
    let rg = match r.get_tag("RG") {
      Some(BamTagValue::Str(s)) => s
      _ => "unknown"
    }
    match groups.get(rg) {
      Some(list) => list.push(r)
      None => {
        groups.set(rg, [r])
        order.push(rg)
      }
    }
  }
  let sb = StringBuilder()
  for rg in order {
    sb.write_string("=== RG:" + rg + " ===\n")
    sb.write_string(
      bam_to_sam_text(BamFile::{
        header: bam.header,
        records: groups.get(rg).unwrap(),
      }),
    )
  }
  sb.to_string()
}
