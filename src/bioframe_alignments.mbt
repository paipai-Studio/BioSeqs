/// bioframe_alignments.mbt — Bioframe alignment reading bridge.
///
/// Bioframe equivalent: `bioframe.read_alignments`. Accepts SAM text or BAM
/// bytes (auto-detected by the BAM magic) and returns alignment records with
/// their reference interval plus core SAM fields.

///|
pub suberror BfAlignmentError {
  BfAlignmentError(String)
}

///|
pub struct BfAlignmentRecord {
  interval : BedInterval
  query_name : String
  flag : Int32
  mapq : Int32?
  cigar : String
  is_reverse : Bool
}

///|
pub fn BfAlignmentRecord::interval(self : BfAlignmentRecord) -> BedInterval {
  self.interval
}

///|
pub fn BfAlignmentRecord::query_name(self : BfAlignmentRecord) -> String {
  self.query_name
}

///|
pub fn BfAlignmentRecord::flag(self : BfAlignmentRecord) -> Int32 {
  self.flag
}

///|
pub fn BfAlignmentRecord::mapq(self : BfAlignmentRecord) -> Int32? {
  self.mapq
}

///|
pub fn BfAlignmentRecord::cigar(self : BfAlignmentRecord) -> String {
  self.cigar
}

///|
pub fn BfAlignmentRecord::is_reverse(self : BfAlignmentRecord) -> Bool {
  self.is_reverse
}

///|
fn bf_alignment_matches(
  interval : BedInterval,
  chrom : String?,
  start : Int32,
  end_ : Int32?,
) -> Bool {
  let chrom_ok = match chrom {
    Some(name) => interval.chrom == name
    None => true
  }
  let end = match end_ {
    Some(value) => value
    None => 2147483647
  }
  chrom_ok && interval.start < end && start < interval.end
}

///|
/// Read alignments from SAM text or BAM bytes.
///
/// Unmapped records are skipped. `chrom`, `start` and `end_` filter by
/// reference interval overlap, mirroring `bioframe.read_alignments`.
pub fn bf_read_alignments(
  data : String,
  chrom~ : String? = None,
  start~ : Int32 = 0,
  end_~ : Int32? = None,
) -> Array[BfAlignmentRecord] raise BfAlignmentError {
  let out : Array[BfAlignmentRecord] = Array(capacity=0)
  if is_bam_magic(data) {
    let bam = parse_bam(data) catch {
      BamError(message) => raise BfAlignmentError(message)
    }
    for record in bam.records {
      if record.is_unmapped() {
        continue
      }
      let reference = record.get_reference_name(bam.header)
      if reference.length() == 0 || reference == "*" {
        continue
      }
      let reference_start = record.reference_start()
      let reference_end = record.reference_end()
      if reference_end <= reference_start {
        continue
      }
      let interval = BedInterval::new(reference, reference_start, reference_end)
      if bf_alignment_matches(interval, chrom, start, end_) {
        out.push({
          interval,
          query_name: record.qname,
          flag: record.flag,
          mapq: Some(record.mapq),
          cigar: record.cigarstring(),
          is_reverse: record.is_reverse(),
        })
      }
    }
  } else {
    let document = align_sam_parse(data) catch {
      AlignSamError(message) => raise BfAlignmentError(message)
    }
    for alignment in document.alignments {
      if alignment.is_unmapped() {
        continue
      }
      if alignment.target_coordinates.length() < 2 {
        continue
      }
      let reference = alignment.reference_name
      if reference.length() == 0 || reference == "*" {
        continue
      }
      let reference_start = alignment.target_coordinates[0]
      let reference_end = alignment.target_coordinates[alignment.target_coordinates.length() -
        1]
      if reference_end <= reference_start {
        continue
      }
      let interval = BedInterval::new(reference, reference_start, reference_end)
      if bf_alignment_matches(interval, chrom, start, end_) {
        out.push({
          interval,
          query_name: alignment.query_name,
          flag: alignment.flag,
          mapq: alignment.mapq,
          cigar: align_sam_cigar_string(alignment.cigar),
          is_reverse: alignment.is_reverse(),
        })
      }
    }
  }
  out
}

///|
/// Convenience wrapper returning only the reference intervals.
pub fn bf_read_alignments_intervals(
  data : String,
  chrom~ : String? = None,
  start~ : Int32 = 0,
  end_~ : Int32? = None,
) -> Array[BedInterval] raise BfAlignmentError {
  let records = bf_read_alignments(data, chrom~, start~, end_~)
  let out : Array[BedInterval] = Array(capacity=records.length())
  for record in records {
    out.push(record.interval)
  }
  out
}
