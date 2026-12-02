/// bioframe_bam.mbt — BAM records to sparse bedGraph / bigWig.
///
/// Bioframe equivalent: `bam_to_bigwig` (with a bedGraph intermediate).
/// Everything is in-memory: BAM records are already parsed, so this layer
/// performs no file, process, or external-tool I/O.

///|
fn bf_bam_record_usable(
  rec : BamRecord,
  min_mapq : Int32,
  include_duplicates : Bool,
  include_secondary : Bool,
  strand : String,
  read_group : String,
) -> Bool {
  if rec.is_unmapped() {
    return false
  }
  if !include_duplicates && rec.is_duplicate() {
    return false
  }
  if !include_secondary && (rec.is_secondary() || rec.is_supplementary()) {
    return false
  }
  if rec.mapq < min_mapq {
    return false
  }
  if strand == "+" && rec.is_reverse() {
    return false
  }
  if strand == "-" && !rec.is_reverse() {
    return false
  }
  if read_group.length() > 0 {
    let matches = match rec.get_tag("RG") {
      Some(BamTagValue::Str(v)) => v == read_group
      _ => false
    }
    if !matches {
      return false
    }
  }
  true
}

///|
/// Reference blocks for one record. By default deletions (`D`) and skips (`N`)
/// split blocks; `include_deletions` / `include_skips` bridge those gaps.
fn bf_bam_record_intervals(
  rec : BamRecord,
  include_deletions : Bool,
  include_skips : Bool,
) -> Array[(Int32, Int32)] {
  let out : Array[(Int32, Int32)] = Array(capacity=0)
  if rec.cigar.length() == 0 {
    return out
  }
  let mut rpos = rec.pos
  let mut block_start : Int32? = None
  for el in rec.cigar {
    match el.op {
      BamCigarOp::Match | BamCigarOp::Equal | BamCigarOp::Diff => {
        if block_start is None {
          block_start = Some(rpos)
        }
        rpos = rpos + el.length
      }
      BamCigarOp::Delete =>
        if include_deletions {
          if block_start is None {
            block_start = Some(rpos)
          }
          rpos = rpos + el.length
        } else {
          if block_start is Some(_) {
            out.push((block_start.unwrap(), rpos))
            block_start = None
          }
          rpos = rpos + el.length
        }
      BamCigarOp::Skip =>
        if include_skips {
          if block_start is None {
            block_start = Some(rpos)
          }
          rpos = rpos + el.length
        } else {
          if block_start is Some(_) {
            out.push((block_start.unwrap(), rpos))
            block_start = None
          }
          rpos = rpos + el.length
        }
      _ => ()
    }
  }
  if block_start is Some(_) {
    out.push((block_start.unwrap(), rpos))
  }
  out
}

///|
/// Depth segments from aligned BAM reads.
///
/// Each read contributes its reference-aligned blocks; deletions/skips split
/// blocks unless explicitly included. Unmapped, duplicate,
/// secondary/supplementary, low-MAPQ, wrong-strand, and wrong-read-group reads
/// are filtered by default.
pub fn bf_bam_to_bedgraph(
  bam_file : BamFile,
  min_mapq~ : Int32 = 0,
  include_duplicates~ : Bool = false,
  include_secondary~ : Bool = false,
  strand~ : String = ".",
  read_group~ : String = "",
  include_deletions~ : Bool = false,
  include_skips~ : Bool = false,
) -> Array[BfCoverageSegment] {
  let intervals : Array[BedInterval] = Array(capacity=bam_file.records.length())
  for rec in bam_file.records {
    if !bf_bam_record_usable(
        rec, min_mapq, include_duplicates, include_secondary, strand, read_group,
      ) {
      continue
    }
    let ref_name = rec.get_reference_name(bam_file.header)
    if ref_name == "*" {
      continue
    }
    for (s, e) in bf_bam_record_intervals(rec, include_deletions, include_skips) {
      if e > s {
        intervals.push(BedInterval::new(ref_name, s, e))
      }
    }
  }
  bf_coverage_bedgraph(intervals)
}

///|
/// Encode aligned BAM depth as bigWig bytes.
///
/// `chromsizes` supplies the bigWig target dictionary (name, length).
/// The returned bytes can be written by the caller; no external tool is used.
pub fn bf_bam_to_bigwig(
  bam_file : BamFile,
  chromsizes : Array[(String, Int32)],
  min_mapq~ : Int32 = 0,
  include_duplicates~ : Bool = false,
  include_secondary~ : Bool = false,
  strand~ : String = ".",
  read_group~ : String = "",
  include_deletions~ : Bool = false,
  include_skips~ : Bool = false,
) -> Array[Int32] raise BigWigError {
  let targets : Array[BigBedTarget] = Array(capacity=chromsizes.length())
  for (name, length) in chromsizes {
    targets.push(BigBedTarget::{ name, length, })
  }
  let segments = bf_bam_to_bedgraph(
    bam_file,
    min_mapq~,
    include_duplicates~,
    include_secondary~,
    strand~,
    read_group~,
    include_deletions~,
    include_skips~,
  )
  let wig : Array[BigWigInterval] = Array(capacity=segments.length())
  for seg in segments {
    wig.push(
      BigWigInterval::create(
        seg.chrom,
        seg.start,
        seg.end_,
        seg.depth.to_double(),
      ),
    )
  }
  bf_to_bigwig(targets, wig)
}
