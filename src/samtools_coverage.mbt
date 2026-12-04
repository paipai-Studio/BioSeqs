// ============================================================================
// samtools_coverage — `samtools coverage` and `samtools bedcov`.
//
// Both reuse a single difference-array depth pass per interval, the same
// technique used by `samtools ampliconstats`. Depth arrays are allocated per
// queried contig/interval, so extremely long contigs are memory-bound.
// ============================================================================

///|
/// Per-interval depth summary: overlapping read count, covered bases and the
/// summed depth. `start` is 0-based inclusive, `end` 0-based exclusive.
fn cov_region_stats(
  bam : BamFile,
  ref_id : Int32,
  start : Int32,
  end : Int32,
) -> (Int32, Int32, Int32) {
  let len = end - start
  if len <= 0 {
    return (0, 0, 0)
  }
  let diff : Array[Int32] = Array::make(len + 1, 0)
  let mut reads = 0
  for r in bam.records {
    if r.is_unmapped() || r.ref_id != ref_id {
      continue
    }
    let rs = r.pos
    let re = r.get_end() + 1
    if rs < end && re > start {
      reads = reads + 1
      let s = if rs > start { rs } else { start }
      let e = if re < end { re } else { end }
      if e > s {
        diff[s - start] = diff[s - start] + 1
        diff[e - start] = diff[e - start] - 1
      }
    }
  }
  let mut depth = 0
  let mut total = 0
  let mut covered = 0
  for i = 0; i < len; i = i + 1 {
    depth = depth + diff[i]
    total = total + depth
    if depth > 0 {
      covered = covered + 1
    }
  }
  (reads, covered, total)
}

///|
/// Mean MAPQ and mean base quality over reads overlapping an interval.
/// `samtools coverage` reports these as `meanbaseq` / `meanmapq`.
fn cov_region_mean_quals(
  bam : BamFile,
  ref_id : Int32,
  start : Int32,
  end : Int32,
) -> (Double, Double) {
  let mut mapq_sum = 0
  let mut n_reads = 0
  let mut bq_sum = 0
  let mut bq_cnt = 0
  for r in bam.records {
    if r.is_unmapped() || r.ref_id != ref_id {
      continue
    }
    let rs = r.pos
    let re = r.get_end() + 1
    if rs < end && re > start {
      n_reads = n_reads + 1
      mapq_sum = mapq_sum + r.mapq
      if r.qual != "*" && r.qual.length() > 0 {
        for i = 0; i < r.qual.length(); i = i + 1 {
          let q = r.qual.unsafe_get(i).to_int() - 33
          if q >= 0 {
            bq_sum = bq_sum + q
            bq_cnt = bq_cnt + 1
          }
        }
      }
    }
  }
  let mapq_mean = if n_reads > 0 {
    mapq_sum.to_double() / n_reads.to_double()
  } else {
    0.0
  }
  let bq_mean = if bq_cnt > 0 {
    bq_sum.to_double() / bq_cnt.to_double()
  } else {
    0.0
  }
  (mapq_mean, bq_mean)
}

///|
/// `samtools coverage`: one summary row per reference (or the contig selected
/// by `-r chr` / `chr:start-end`).
pub fn samtools_coverage_text(bam : BamFile, region : String?) -> String {
  let sb = StringBuilder()
  sb.write_string(
    "#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq\n",
  )
  let mut want_chrom = ""
  let mut want_start = 0
  let mut want_end = 0
  match region {
    Some(r) => {
      let (c, s, e) = vcf_view_parse_region(r)
      want_chrom = c
      want_start = s
      want_end = e
    }
    None => ()
  }
  for i = 0; i < bam.header.references.length(); i = i + 1 {
    let contig = bam.header.references[i]
    if want_chrom != "" && contig.name != want_chrom {
      continue
    }
    let start = if want_start > 0 { want_start } else { 1 }
    let end = if want_end > 0 { want_end } else { contig.length }
    let len = end - start + 1
    let (reads, covered, total) = cov_region_stats(bam, i, start - 1, end)
    let cov_pct = if len > 0 {
      covered.to_double() * 100.0 / len.to_double()
    } else {
      0.0
    }
    let mean = if len > 0 { total.to_double() / len.to_double() } else { 0.0 }
    let (mapq_mean, baseq_mean) = cov_region_mean_quals(bam, i, start - 1, end)
    sb.write_string(
      contig.name +
      "\t" +
      start.to_string() +
      "\t" +
      end.to_string() +
      "\t" +
      reads.to_string() +
      "\t" +
      covered.to_string() +
      "\t" +
      cov_pct.to_string() +
      "\t" +
      mean.to_string() +
      "\t" +
      baseq_mean.to_string() +
      "\t" +
      mapq_mean.to_string() +
      "\n",
    )
  }
  sb.to_string()
}

///|
/// `samtools bedcov`: BED interval columns followed by the summed depth over
/// that interval (0 when the contig is absent or uncovered).
pub fn samtools_bedcov_text(bam : BamFile, bed : String) -> String {
  let sb = StringBuilder()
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
    let ref_id = extra_contig_id(bam, chrom)
    let mut total = 0
    if ref_id >= 0 {
      let (_, _, summed) = cov_region_stats(bam, ref_id, start, end)
      total = summed
    }
    sb.write_string(
      chrom +
      "\t" +
      start.to_string() +
      "\t" +
      end.to_string() +
      "\t" +
      total.to_string() +
      "\n",
    )
  }
  sb.to_string()
}

///|
/// `samtools depth`: per-position depth on `contig`. With `all_sites` zero
/// depth positions are included; a non-empty BED limits output to the
/// corresponding 1-based intervals.
pub fn samtools_depth_text(
  bam : BamFile,
  contig : String,
  all_sites : Bool,
  bed : String,
) -> String {
  let ref_id = extra_contig_id(bam, contig)
  if ref_id < 0 {
    return ""
  }
  let ref_len = bam.header.references[ref_id].length
  let diff : Array[Int32] = Array::make(ref_len + 1, 0)
  for r in bam.records {
    if r.is_unmapped() || r.ref_id != ref_id {
      continue
    }
    let s = r.pos
    let e = r.get_end() + 1
    if e > s {
      diff[s] = diff[s] + 1
      diff[e] = diff[e] - 1
    }
  }
  let ranges : Array[(Int32, Int32)] = []
  if bed.length() > 0 {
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
      if chrom != contig {
        continue
      }
      let start = parse_int(cols[1].to_owned())
      let end = parse_int(cols[2].to_owned())
      if end > start {
        ranges.push((start + 1, end))
      }
    }
  }
  let sb = StringBuilder()
  let mut depth = 0
  let mut p = 0
  while p < ref_len {
    depth = depth + diff[p]
    let pos = p + 1
    let mut in_range = ranges.length() == 0
    for r in ranges {
      if pos >= r.0 && pos <= r.1 {
        in_range = true
        break
      }
    }
    if in_range && (all_sites || depth > 0) {
      sb.write_string(
        contig + "\t" + pos.to_string() + "\t" + depth.to_string() + "\n",
      )
    }
    p = p + 1
  }
  sb.to_string()
}
