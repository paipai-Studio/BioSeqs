// ============================================================================
// samtools_mpileup — `samtools mpileup` text output.
//
// Reuses `BamFile::mpileup` (base qualities 0) and renders the reduced
// column set `chrom pos ref bases qualities`.
// ============================================================================

///|
fn mpileup_ref_for(reference : String, contig : String) -> String {
  for r in parse_fasta(reference) {
    if r.id == contig {
      return r.seq.to_string()
    }
  }
  ""
}

///|
/// Render mpileup columns for `contig` between 1-based `start` and `end`
/// (`end == 0` means the whole reference). `ref_seq` is the full contig
/// sequence; missing reference bases are rendered as `N`.
pub fn samtools_mpileup_text(
  bam : BamFile,
  contig : String,
  start : Int32,
  end : Int32,
  ref_seq : String,
) -> String {
  let start0 = if start > 0 { start - 1 } else { 0 }
  let mut ref_len = 0
  for i = 0; i < bam.header.references.length(); i = i + 1 {
    if bam.header.references[i].name == contig {
      ref_len = bam.header.references[i].length
      break
    }
  }
  let stop = if end > 0 { end } else { ref_len }
  if stop <= start0 {
    return ""
  }
  let seq = if ref_seq.length() >= stop {
    ref_seq
  } else {
    ref_seq + "N".repeat(stop - ref_seq.length())
  }
  let lines = bam.mpileup(contig, start0, stop, seq)
  let sb = StringBuilder()
  for l in lines {
    sb.write_string(
      l.chrom +
      "\t" +
      l.pos.to_string() +
      "\t" +
      l.ref_base +
      "\t" +
      l.bases +
      "\t" +
      l.quals +
      "\n",
    )
  }
  sb.to_string()
}
