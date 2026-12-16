/// bioframe_extras.mbt — Bioframe extras: bigWig/bigBed/chromsizes/FASTA
/// bridges, run marking/merging, restriction digest, and mapped/gene coverage.

// ================================================================
// File I/O bridges
// ================================================================

///|
/// Read intervals from an in-memory bigWig file.
/// Equivalent to `bioframe.read_bigwig` over a region.
pub fn bf_read_bigwig(
  data : Array[Int32],
  chrom : String,
  start~ : Int32 = 0,
  end_~ : Int32? = None,
) -> Array[BigWigInterval] raise BigWigError {
  let file = bigwig_parse(data)
  file.intervals(chrom, start~, end_~)
}

///|
/// Read intervals from an in-memory bigBed file.
/// Equivalent to `bioframe.read_bigbed` over a region.
pub fn bf_read_bigbed(
  data : Array[Int32],
  chrom : String,
  start~ : Int32 = 0,
  end~ : Int32 = -1,
) -> Array[BigBedRecord] raise BigBedError {
  let file = bigbed_parse(data)
  file.search(chrom, start~, end~)
}

///|
/// Read a UCSC `<db>.chrom.sizes` text blob.
/// Equivalent to `bioframe.read_chromsizes` (no name filtering).
pub fn bf_read_chromsizes(content : String) -> Array[BfChromSize] {
  bf_fetch_chromsizes_from_file(content)
}

///|
/// Read a FASTA text blob into (name, sequence) pairs.
/// Equivalent to the record mapping produced by `bioframe.load_fasta`.
pub fn bf_load_fasta(content : String) -> Array[(String, String)] {
  simple_fasta_parser(content)
}

// ================================================================
// Runs
// ================================================================

///|
/// Sorted `(interval, run, value)` triples used by both run functions.
fn bf_mark_runs_with_values(
  intervals : Array[BedInterval],
  values : Array[String],
  reset_counter : Bool,
  allow_overlaps : Bool,
) -> Array[(BedInterval, Int32, String)] {
  let order : Array[Int32] = Array::make(intervals.length(), 0)
  for i = 0; i < order.length(); i = i + 1 {
    order[i] = i
  }
  order.sort_by(fn(a, b) {
    let x = intervals[a]
    let y = intervals[b]
    if x.chrom < y.chrom {
      -1
    } else if x.chrom > y.chrom {
      1
    } else if x.start < y.start {
      -1
    } else if x.start > y.start {
      1
    } else if x.end < y.end {
      -1
    } else if x.end > y.end {
      1
    } else {
      0
    }
  })
  let out : Array[(BedInterval, Int32, String)] = Array(
    capacity=intervals.length(),
  )
  let mut run = -1
  let mut has_last = false
  let mut last_chrom = ""
  let mut last_end = 0
  let mut last_value = ""
  for index in order {
    let iv = intervals[index]
    let value = if index < values.length() { values[index] } else { "" }
    let continuous = has_last &&
      iv.chrom == last_chrom &&
      value == last_value &&
      (if allow_overlaps { iv.start <= last_end } else { iv.start == last_end })
    if !continuous {
      if !has_last || iv.chrom != last_chrom {
        run = if reset_counter || !has_last { 0 } else { run + 1 }
      } else {
        run = run + 1
      }
    }
    out.push((iv, run, value))
    if has_last && iv.chrom == last_chrom && iv.end > last_end {
      last_end = iv.end
    } else {
      last_end = iv.end
    }
    last_chrom = iv.chrom
    last_value = value
    has_last = true
  }
  out
}

///|
/// Mark runs of spatially consecutive intervals sharing the same value.
/// Equivalent to `bioframe.mark_runs`: output is sorted by
/// (chrom, start, end), and run ids restart at 0 on each chromosome when
/// `reset_counter=true`.
pub fn bf_mark_runs(
  intervals : Array[BedInterval],
  values : Array[String],
  reset_counter~ : Bool = true,
  allow_overlaps~ : Bool = false,
) -> Array[(BedInterval, Int32)] {
  let marked = bf_mark_runs_with_values(
    intervals, values, reset_counter, allow_overlaps,
  )
  let out : Array[(BedInterval, Int32)] = Array(capacity=marked.length())
  for entry in marked {
    out.push((entry.0, entry.1))
  }
  out
}

///|
/// Merge runs of spatially consecutive intervals sharing the same value.
/// Equivalent to `bioframe.merge_runs` without the optional aggregation map.
pub fn bf_merge_runs(
  intervals : Array[BedInterval],
  values : Array[String],
  reset_counter~ : Bool = true,
  allow_overlaps~ : Bool = false,
) -> Array[(BedInterval, String)] {
  let marked = bf_mark_runs_with_values(
    intervals, values, reset_counter, allow_overlaps,
  )
  if marked.length() == 0 {
    return Array(capacity=0)
  }
  let out : Array[(BedInterval, String)] = Array(capacity=0)
  let mut current = marked[0].0
  let mut current_run = marked[0].1
  let mut current_value = marked[0].2
  for k = 1; k < marked.length(); k = k + 1 {
    let (iv, run, value) = marked[k]
    if run == current_run {
      let start = if iv.start < current.start {
        iv.start
      } else {
        current.start
      }
      let end = if iv.end > current.end { iv.end } else { current.end }
      current = BedInterval::new(current.chrom, start, end)
      let _ = value
    } else {
      out.push((current, current_value))
      current = iv
      current_run = run
      current_value = value
    }
  }
  out.push((current, current_value))
  out
}

// ================================================================
// Restriction digest
// ================================================================

///|
/// Recognition site and cut offset for common palindromic enzymes
/// (58 name entries incl. isoschizomer aliases).
fn bf_digest_site(enzyme : String) -> (String, Int32)? {
  match enzyme {
    "EcoRI" => Some(("GAATTC", 1))
    "HindIII" => Some(("AAGCTT", 1))
    "BamHI" => Some(("GGATCC", 1))
    "BglII" => Some(("AGATCT", 1))
    "PstI" => Some(("CTGCAG", 5))
    "XhoI" => Some(("CTCGAG", 1))
    "SalI" => Some(("GTCGAC", 1))
    "NotI" => Some(("GCGGCCGC", 2))
    "EcoRV" => Some(("GATATC", 3))
    "KpnI" => Some(("GGTACC", 5))
    "SacI" => Some(("GAGCTC", 5))
    "SmaI" => Some(("CCCGGG", 3))
    "AluI" => Some(("AGCT", 2))
    "HaeIII" => Some(("GGCC", 2))
    "MboI" => Some(("GATC", 0))
    "DpnII" => Some(("GATC", 0))
    "Sau3AI" => Some(("GATC", 0))
    "TaqI" => Some(("TCGA", 1))
    "MseI" => Some(("TTAA", 1))
    "NdeI" => Some(("CATATG", 2))
    "NcoI" => Some(("CCATGG", 1))
    "XbaI" => Some(("TCTAGA", 1))
    "SpeI" => Some(("ACTAGT", 1))
    "AgeI" => Some(("ACCGGT", 1))
    "DraI" => Some(("TTTAAA", 3))
    "AseI" => Some(("ATTAAT", 2))
    "HhaI" => Some(("GCGC", 3))
    "CfoI" => Some(("GCGC", 3))
    "HinP1I" => Some(("GCGC", 1))
    "BstUI" => Some(("CGCG", 2))
    "SphI" => Some(("GCATGC", 5))
    "NheI" => Some(("GCTAGC", 1))
    "BssHII" => Some(("GCGCGC", 1))
    "MluI" => Some(("ACGCGT", 1))
    "BfaI" => Some(("CTAG", 1))
    "NlaIII" => Some(("CATG", 4))
    "Tsp509I" => Some(("AATT", 0))
    "HpaI" => Some(("GTTAAC", 1))
    "BclI" => Some(("TGATCA", 1))
    "AatII" => Some(("GACGTC", 5))
    "ClaI" => Some(("ATCGAT", 2))
    "PvuII" => Some(("CAGCTG", 3))
    "NruI" => Some(("TCGCGA", 3))
    "SnaBI" => Some(("TACGTA", 3))
    "RsaI" => Some(("GTAC", 1))
    "AfeI" => Some(("AGCGCT", 3))
    "ScaI" => Some(("AGTACT", 3))
    "StuI" => Some(("AGTACT", 3))
    "MfeI" => Some(("CAATTG", 1))
    "AscI" => Some(("GGCGCGCC", 2))
    "PacI" => Some(("TTAATTAA", 3))
    "FseI" => Some(("GGCCGGCC", 2))
    "SbfI" => Some(("CCTGCAGG", 4))
    "PmeI" => Some(("GTTTAAAC", 3))
    "SspI" => Some(("AATATT", 3))
    "SwaI" => Some(("ATTTAAAT", 3))
    _ => None
  }
}

///|
fn bf_upper_ascii(c : UInt16) -> UInt16 {
  let code = c.to_int()
  if code >= 97 && code <= 122 {
    (code - 32).to_uint16()
  } else {
    c
  }
}

///|
/// Divide sequences into restriction fragments.
/// Equivalent to `bioframe.digest` for the bundled enzyme table.
/// Only forward-strand palindromic sites are recognized; unknown enzymes
/// return an empty array.
pub fn bf_digest(
  records : Array[(String, String)],
  enzyme : String,
) -> Array[BedInterval] {
  let (site, cut) = match bf_digest_site(enzyme) {
    Some(spec) => spec
    None => return Array(capacity=0)
  }
  let site_length = site.length()
  let out : Array[BedInterval] = Array(capacity=0)
  for record in records {
    let (chrom, sequence) = record
    let length = sequence.length()
    let cuts : Array[Int32] = Array(capacity=0)
    let mut i = 0
    while i + site_length <= length {
      let mut matched = true
      for k = 0; k < site_length; k = k + 1 {
        let left = bf_upper_ascii(sequence.unsafe_get(i + k))
        let right = bf_upper_ascii(site.unsafe_get(k))
        if left.to_int() != right.to_int() {
          matched = false
          break
        }
      }
      if matched {
        cuts.push(i + cut)
      }
      i = i + 1
    }
    cuts.sort_by(fn(x, y) { if x < y { -1 } else if x > y { 1 } else { 0 } })
    let mut previous = 0
    for position in cuts {
      if position > previous && position < length {
        out.push(BedInterval::new(chrom, previous, position))
        previous = position
      }
    }
    out.push(BedInterval::new(chrom, previous, length))
  }
  out
}

// ================================================================
// Coverage fractions
// ================================================================

///|
/// Fraction of each interval covered by gene intervals.
/// This is a base-pair coverage approximation of
/// `bioframe.frac_gene_coverage` (which counts transcript isoform overlaps).
pub fn bf_frac_gene_coverage(
  intervals : Array[BedInterval],
  genes : Array[BedInterval],
) -> Array[Double] {
  let covered = bf_coverage_per_interval(intervals, genes)
  let out : Array[Double] = Array::make(intervals.length(), 0.0)
  for i = 0; i < intervals.length(); i = i + 1 {
    let length = intervals[i].end - intervals[i].start
    if length > 0 {
      out[i] = covered[i].to_double() / length.to_double()
    } else {
      out[i] = 0.0 / 0.0
    }
  }
  out
}

///|
/// Fraction of mapped (non-N) bases for each interval using FASTA records.
/// Equivalent to `bioframe.frac_mapped`; absent chromosomes or empty
/// windows produce NaN.
pub fn bf_frac_mapped(
  intervals : Array[BedInterval],
  records : Array[(String, String)],
) -> Array[Double] {
  let sequences : Map[String, String] = Map([], capacity=records.length())
  for record in records {
    sequences[record.0] = record.1
  }
  let out : Array[Double] = Array::make(intervals.length(), 0.0)
  for i = 0; i < intervals.length(); i = i + 1 {
    let interval = intervals[i]
    let sequence = match sequences.get(interval.chrom) {
      Some(value) => value
      None => {
        out[i] = 0.0 / 0.0
        continue
      }
    }
    let start = if interval.start < 0 { 0 } else { interval.start }
    let end = if interval.end > sequence.length() {
      sequence.length()
    } else {
      interval.end
    }
    if end <= start {
      out[i] = 0.0 / 0.0
    } else {
      let mut mapped = 0
      for k = start; k < end; k = k + 1 {
        let c = bf_upper_ascii(sequence.unsafe_get(k))
        if c.to_int() != 78 {
          mapped = mapped + 1
        }
      }
      out[i] = mapped.to_double() / (end - start).to_double()
    }
  }
  out
}

// ================================================================
// pair_by_distance (official bioframe.extras.pair_by_distance)
// ================================================================

///|
/// One paired-interval result of `bf_pair_by_distance`.
pub struct BfPairDistance {
  /// First (upstream) interval of the pair.
  left : BedInterval
  /// Second (downstream) interval of the pair.
  right : BedInterval
  /// Original input index of the first interval.
  index_1 : Int32
  /// Original input index of the second interval.
  index_2 : Int32
  /// `|index_1 - index_2| - 1` on the original input order (matches the
  /// official implementation, which computes intervening counts from the
  /// pre-sort pandas index).
  intervening : Int32
}

///|
/// Bioframe equivalent: `pair_by_distance` (extras).
///
/// From an array of genomic intervals, find all unique pairs whose reference
/// distance `d` satisfies `min_sep < d < max_sep` (strict open interval,
/// matching the official probe-overlap semantics).  The reference is the
/// interval midpoint for `relative_to="midpoints"` (default) or the
/// inter-interval gap (`end` of the left interval to `start` of the right)
/// for `relative_to="endpoints"`.  Pairs are always on the same chromosome,
/// and the first interval of each pair is upstream of the second.
///
/// `intervening` is `|index_1 - index_2| - 1` on the *original input* order,
/// and pairs are filtered to
/// `min_intervening <= intervening <= max_intervening` (`max_intervening`
/// defaults to `len - 1` when left at the -1 sentinel).
///
/// Teaching-level differences from the official implementation: parameter
/// validation failures (min_sep >= max_sep, negative bounds, unknown
/// relative_to) return `None` instead of raising ValueError; the output
/// always carries the original indices (official `return_index=False` drops
/// them); the `suffixes`/`cols` knobs are not modeled and `keep_order`
/// sorts the output by (index_1, index_2).  Pair search is O(n^2) where the
/// official uses an interval overlap.
pub fn bf_pair_by_distance(
  intervals : Array[BedInterval],
  min_sep : Int32,
  max_sep : Int32,
  min_intervening~ : Int32 = 0,
  max_intervening~ : Int32 = -1,
  relative_to~ : String = "midpoints",
  keep_order~ : Bool = false,
) -> Array[BfPairDistance]? {
  if min_sep >= max_sep {
    return None
  }
  if min_sep < 0 {
    return None
  }
  if relative_to != "midpoints" && relative_to != "endpoints" {
    return None
  }
  if min_intervening < 0 {
    return None
  }
  let max_interv = if max_intervening < 0 {
    intervals.length() - 1
  } else {
    max_intervening
  }
  if min_intervening > max_interv {
    return None
  }
  // Sort by (chrom, start, end), remembering the original input index.
  let order : Array[(Int32, BedInterval)] = []
  let mut i : Int32 = 0
  for iv in intervals {
    order.push((i, iv))
    i = i + 1
  }
  order.sort_by(fn(a, b) { bf_pair_cmp_interval(a.1, b.1) })
  // Reference coordinates of each (sorted) interval.  In the official probe
  // construction the right probe of an interval uses its midpoint (or `end`),
  // while the left probe uses its midpoint (or `start`), so endpoints mode
  // needs two references per interval.
  let n = order.length()
  let ref_right : Array[Int32] = Array::make(n, 0)
  let ref_left : Array[Int32] = Array::make(n, 0)
  for k = 0; k < n; k = k + 1 {
    let iv = order[k].1
    if relative_to == "endpoints" {
      ref_right[k] = iv.end
      ref_left[k] = iv.start
    } else {
      let mid = (iv.start + iv.end) / 2
      ref_right[k] = mid
      ref_left[k] = mid
    }
  }
  let out : Array[BfPairDistance] = []
  for a = 0; a < n; a = a + 1 {
    let ia = order[a]
    for b = a + 1; b < n; b = b + 1 {
      let ib = order[b]
      if ia.1.chrom != ib.1.chrom {
        continue
      }
      let d = ref_left[b] - ref_right[a]
      if d <= min_sep || d >= max_sep {
        continue
      }
      let intervening = if ia.0 < ib.0 {
        ib.0 - ia.0 - 1
      } else {
        ia.0 - ib.0 - 1
      }
      if intervening < min_intervening || intervening > max_interv {
        continue
      }
      out.push({
        left: ia.1,
        right: ib.1,
        index_1: ia.0,
        index_2: ib.0,
        intervening,
      })
    }
  }
  if keep_order {
    out.sort_by(fn(a : BfPairDistance, b : BfPairDistance) -> Int32 {
      if a.index_1 != b.index_1 {
        a.index_1 - b.index_1
      } else {
        a.index_2 - b.index_2
      }
    })
  }
  Some(out)
}

///|
/// Sort intervals by (chrom, start, end) for `bf_pair_by_distance`.
fn bf_pair_cmp_interval(a : BedInterval, b : BedInterval) -> Int32 {
  let c = a.chrom.compare(b.chrom)
  if c != 0 {
    return c
  }
  if a.start != b.start {
    return a.start - b.start
  }
  a.end - b.end
}
