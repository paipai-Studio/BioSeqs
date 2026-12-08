// ============================================================================
// samtools_mpileup — `samtools mpileup` text output.
//
// Reuses `BamFile::mpileup` and renders the standard 6-column layout
// `chrom pos ref depth bases qualities` (matching samtools mpileup without
// BAQ; pass -B to samtools when diffing). Also exposes the base spectrum
// (A/C/G/T/N counts) and quality spectrum (Phred scores) per column.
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
/// sequence; missing reference bases are rendered as `N`. `min_mq` is the
/// samtools `-q` mapping-quality threshold (default 0, keep everything) and
/// `min_base_quality` the `-Q` base-quality threshold (default 13, matching
/// samtools). Positions inside the covered span whose bases are all filtered
/// out emit a depth-0 row with `*` bases/quals.
pub fn samtools_mpileup_text(
  bam : BamFile,
  contig : String,
  start : Int32,
  end : Int32,
  ref_seq : String,
  min_mq~ : Int32 = 0,
  min_base_quality~ : Int32 = 13,
  baq~ : Bool = false,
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
  let lines = bam.mpileup(
    contig,
    start0,
    stop,
    seq,
    min_base_quality~,
    min_mq~,
    baq~,
  )
  let sb = StringBuilder()
  for l in lines {
    sb.write_string(
      l.chrom +
      "\t" +
      l.pos.to_string() +
      "\t" +
      l.ref_base +
      "\t" +
      l.depth.to_string() +
      "\t" +
      l.bases +
      "\t" +
      l.quals +
      "\n",
    )
  }
  sb.to_string()
}

///|
/// Base spectrum of the read-base column: counts of A/C/G/T/N. `.`/`,`/`=`
/// (matches) count toward the reference base, upper/lower case (strand)
/// collapse onto the same letter, and `N`/`n` counts as unknown. Deletion
/// (`*`) / refskip (`>`/`<`) markers, indel sequences (`+<len>...` /
/// `-<len>...`) and the `$` end marker do not count; the `^` start marker
/// skips its mapping-quality byte (which may itself be a letter).
pub fn MpileupLine::base_counts(
  self : MpileupLine,
) -> (Int32, Int32, Int32, Int32, Int32) {
  let refb = to_uppercase(self.ref_base)
  let mut ca = 0
  let mut cc = 0
  let mut cg = 0
  let mut ct = 0
  let mut cn = 0
  let s = self.bases
  let mut i = 0
  while i < s.length() {
    let c = s.unsafe_get(i)
    let code = c.to_int()
    if c == '^' {
      // Skip the mapping-quality byte following the start marker.
      i = i + 2
      continue
    }
    if c == '+' || c == '-' {
      // Indel marker: skip the length digits and the indel sequence.
      i = i + 1
      let mut len = 0
      let mut digits = false
      while i < s.length() {
        let d = s.unsafe_get(i).to_int()
        if d >= 48 && d <= 57 {
          len = len * 10 + (d - 48)
          i = i + 1
          digits = true
        } else {
          break
        }
      }
      if digits {
        i = i + len
      }
      continue
    }
    if c == '.' || c == ',' || c == '=' {
      // Match: count toward the reference base.
      if refb == "A" {
        ca = ca + 1
      } else if refb == "C" {
        cc = cc + 1
      } else if refb == "G" {
        cg = cg + 1
      } else if refb == "T" {
        ct = ct + 1
      } else if refb == "N" {
        cn = cn + 1
      }
      i = i + 1
      continue
    }
    let upper = if code >= 97 && code <= 122 { code - 32 } else { code }
    if upper == 65 {
      ca = ca + 1
    } else if upper == 67 {
      cc = cc + 1
    } else if upper == 71 {
      cg = cg + 1
    } else if upper == 84 {
      ct = ct + 1
    } else if upper == 78 {
      cn = cn + 1
    }
    i = i + 1
  }
  (ca, cc, cg, ct, cn)
}

///|
/// Quality spectrum of the quality column: one Phred score per emitted base.
pub fn MpileupLine::qual_phreds(self : MpileupLine) -> Array[Int32] {
  let out : Array[Int32] = Array(capacity=self.quals.length())
  for i = 0; i < self.quals.length(); i = i + 1 {
    out.push(self.quals.unsafe_get(i).to_int() - 33)
  }
  out
}
