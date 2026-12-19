///|
/// Muon ATAC fragment file processing (`muon.atac.tl` alignment,
/// doc-level semantics for fragment counting and per-barcode quality
/// metrics; the fragment-file side of `muon.atac.io` / `count_fragments`).
///
/// A fragment file is the standard 10x `fragments.tsv(.gz)` format: one
/// fragment per line, tab separated `chrom start end barcode` with
/// 0-based half-open `start`/`end` (the 5' cut site of a fragment is
/// `start`).
///
/// Officially documented metrics ported here (teaching level where the
/// official implementation relies on pysam/Cython details):
///
/// - `count_fragments`: overlap counting of fragments against peak
///   intervals (any overlap of the half-open intervals on the same
///   chromosome) into a peak x barcode matrix.
/// - fragment length histogram (`end - start`).
/// - `nucleosome_signal`: per barcode ratio of mono-nucleosome fragments
///   (`147 <= len < 294`) over nucleosome-free fragments (`len < 147`),
///   the documented definition.
/// - `tss_enrichment`: per barcode, fragments' 5' cut sites aggregated
///   around TSS positions over `+-half_window` bp (default 2000, the
///   official window); enrichment = mean over the central +-50bp window
///   divided by the mean over the two flanks at 950-1000bp, a documented
///   approximation of the official center/flank definition.

///|
/// Parsed fragment line (10x format), teaching-level.
priv enum FragLine {
  /// Blank or comment line: skipped.
  Skip
  /// Malformed line (official parsers raise; the port surfaces this).
  Bad
  /// chrom, start, end, barcode (half-open interval).
  Frag(String, Int32, Int32, String)
}

///|
/// Integer parse (teaching port; handles an optional leading sign and
/// decimal digits only — the official `int()` accepts those forms for
/// fragment coordinates).
fn frag_parse_int(s : String) -> Int32? {
  let n = s.length()
  if n == 0 {
    return None
  }
  let mut i = 0
  let mut sign = 1
  let first = s.unsafe_get(0).to_int()
  if first == 45 {
    sign = -1
    i = 1
  } else if first == 43 {
    i = 1
  }
  if i >= n {
    return None
  }
  let mut value = 0
  while i < n {
    let c = s.unsafe_get(i).to_int()
    if c >= 48 && c <= 57 {
      value = value * 10 + (c - 48)
    } else {
      return None
    }
    i += 1
  }
  Some(sign * value)
}

///|
let frag_hash : UInt16 = '#'.to_int().to_uint16()

///|
fn frag_parse_line(line : String) -> FragLine {
  let t = line.trim().to_owned()
  if t.length() == 0 {
    return Skip
  }
  if t.unsafe_get(0) == frag_hash {
    return Skip
  }
  let parts : Array[String] = []
  for f in t.split("\t") {
    parts.push(f.to_owned())
  }
  if parts.length() < 4 {
    return Bad
  }
  let start = match frag_parse_int(parts[1]) {
    Some(v) => v
    None => return Bad
  }
  let end = match frag_parse_int(parts[2]) {
    Some(v) => v
    None => return Bad
  }
  Frag(parts[0], start, end, parts[3])
}

///|
/// Count fragments overlapping peaks (official `count_fragments`
/// semantics): returns the peak x barcode count matrix, or `None` when
/// the peak/barcode arrays are empty or a fragment line is malformed.
pub fn muon_atac_count_fragments(
  fragments_text : String,
  peak_chroms : Array[String],
  peak_starts : Array[Int32],
  peak_ends : Array[Int32],
  barcodes : Array[String],
) -> Array[Array[Double]]? {
  let np = peak_chroms.length()
  let nb = barcodes.length()
  if np == 0 ||
    nb == 0 ||
    peak_starts.length() != np ||
    peak_ends.length() != np {
    return None
  }
  let bc_idx : Map[String, Int32] = Map([], capacity=8)
  for i in 0..<nb {
    bc_idx[barcodes[i]] = i
  }
  let out = []
  for _i in 0..<np {
    out.push(Array::make(nb, 0.0))
  }
  for line in fragments_text.split("\n") {
    match frag_parse_line(line.to_owned()) {
      Skip => continue
      Bad => return None
      Frag(chrom, start, end, bc) =>
        match bc_idx.get(bc) {
          None => continue
          Some(b) =>
            for p in 0..<np {
              if peak_chroms[p] == chrom &&
                start < peak_ends[p] &&
                peak_starts[p] < end {
                out[p][b] += 1.0
              }
            }
        }
    }
  }
  Some(out)
}

///|
/// Fragment lengths (`end - start`) from a fragment file, in input order.
/// Returns `None` when a line is malformed.
pub fn muon_atac_fragment_lengths(fragments_text : String) -> Array[Int32]? {
  let out : Array[Int32] = []
  for line in fragments_text.split("\n") {
    match frag_parse_line(line.to_owned()) {
      Skip => continue
      Bad => return None
      Frag(_chrom, start, end, _bc) => out.push(end - start)
    }
  }
  Some(out)
}

///|
/// Nucleosome signal per barcode (documented muon metric): ratio of
/// mono-nucleosome fragments (length in [147, 294)) to nucleosome-free
/// fragments (length < 147). Returns the signal array plus both raw
/// counts, or `None` on malformed input. A barcode with zero nucleosome-
/// free fragments gets signal 0.0.
pub fn muon_atac_nucleosome_signal(
  fragments_text : String,
  barcodes : Array[String],
) -> (Array[Double], Array[Int32], Array[Int32])? {
  let nb = barcodes.length()
  if nb == 0 {
    return None
  }
  let bc_idx : Map[String, Int32] = Map([], capacity=8)
  for i in 0..<nb {
    bc_idx[barcodes[i]] = i
  }
  let n_free = Array::make(nb, 0)
  let n_mono = Array::make(nb, 0)
  for line in fragments_text.split("\n") {
    match frag_parse_line(line.to_owned()) {
      Skip => continue
      Bad => return None
      Frag(_chrom, start, end, bc) =>
        match bc_idx.get(bc) {
          None => continue
          Some(b) => {
            let len = end - start
            if len < 147 {
              n_free[b] += 1
            } else if len < 294 {
              n_mono[b] += 1
            }
          }
        }
    }
  }
  let signal = []
  for b in 0..<nb {
    signal.push(
      if n_free[b] > 0 {
        n_mono[b].to_double() / n_free[b].to_double()
      } else {
        0.0
      },
    )
  }
  Some((signal, n_free, n_mono))
}

///|
/// TSS enrichment per barcode (documented muon metric, teaching port):
/// fragments' 5' cut sites (`start`) are aggregated around the TSS
/// positions over `+-half_window` bp (default 2000, the official window)
/// into 1bp bins; enrichment = mean of the central +-50bp bins divided by
/// the mean of the two flanks at [950, 1000) bp distance. Returns the
/// enrichment per barcode plus the summed 5' profile (2 * half_window
/// bins, bin 0 = distance -half_window), or `None` on malformed input.
pub fn muon_atac_tss_enrichment(
  fragments_text : String,
  tss_chroms : Array[String],
  tss_positions : Array[Int32],
  barcodes : Array[String],
  half_window~ : Int32 = 2000,
) -> (Array[Double], Array[Array[Double]])? {
  let nb = barcodes.length()
  let nt = tss_chroms.length()
  if nb == 0 || nt == 0 || tss_positions.length() != nt {
    return None
  }
  if half_window < 1000 {
    return None
  }
  let bc_idx : Map[String, Int32] = Map([], capacity=8)
  for i in 0..<nb {
    bc_idx[barcodes[i]] = i
  }
  let width = 2 * half_window
  let profile = []
  for _b in 0..<nb {
    profile.push(Array::make(width, 0.0))
  }
  for line in fragments_text.split("\n") {
    match frag_parse_line(line.to_owned()) {
      Skip => continue
      Bad => return None
      Frag(chrom, start, _end, bc) =>
        match bc_idx.get(bc) {
          None => continue
          Some(b) =>
            for t_i in 0..<nt {
              if tss_chroms[t_i] == chrom {
                let dist = start - tss_positions[t_i]
                if dist >= -half_window && dist < half_window {
                  profile[b][dist + half_window] += 1.0
                }
              }
            }
        }
    }
  }
  // center window +-50bp; flanks at 950..1000 both sides
  let enrich = []
  for b in 0..<nb {
    let mut center_sum = 0.0
    for d in -50..<50 {
      center_sum += profile[b][d + half_window]
    }
    let mut flank_sum = 0.0
    let mut flank_n = 0
    for d in -half_window..<(-half_window + 50) {
      flank_sum += profile[b][d + half_window]
      flank_n += 1
    }
    for d in 950..<1000 {
      flank_sum += profile[b][d + half_window]
      flank_n += 1
    }
    let flank_mean = if flank_n > 0 {
      flank_sum / flank_n.to_double()
    } else {
      0.0
    }
    enrich.push(
      if flank_mean > 0.0 {
        center_sum / 100.0 / flank_mean
      } else {
        0.0
      },
    )
  }
  Some((enrich, profile))
}
