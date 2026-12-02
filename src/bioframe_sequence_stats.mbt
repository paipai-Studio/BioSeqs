/// bioframe_sequence_stats.mbt — Base composition of intervals against FASTA.
///
/// Bioframe equivalent: `frac_gc` (and the related `frac_at` / `n_content`).
/// Sequences are fetched from a `Fasta` index and counted case-insensitively.
/// For `"-"` strands the complement is counted (A↔T, C↔G), which keeps GC/AT/N
/// fractions unchanged but makes the per-base counts strand-aware.

///|
pub struct BfBaseComposition {
  length : Int32
  a : Int32
  c : Int32
  g : Int32
  t : Int32
  n : Int32
  other : Int32
  gc : Double
  at : Double
  gc_acgt : Double
  at_acgt : Double
  n_fraction : Double
}

///|
pub fn BfBaseComposition::length(self : BfBaseComposition) -> Int32 {
  self.length
}

///|
pub fn BfBaseComposition::a(self : BfBaseComposition) -> Int32 {
  self.a
}

///|
pub fn BfBaseComposition::c(self : BfBaseComposition) -> Int32 {
  self.c
}

///|
pub fn BfBaseComposition::g(self : BfBaseComposition) -> Int32 {
  self.g
}

///|
pub fn BfBaseComposition::t(self : BfBaseComposition) -> Int32 {
  self.t
}

///|
pub fn BfBaseComposition::n(self : BfBaseComposition) -> Int32 {
  self.n
}

///|
pub fn BfBaseComposition::other(self : BfBaseComposition) -> Int32 {
  self.other
}

///|
pub fn BfBaseComposition::gc(self : BfBaseComposition) -> Double {
  self.gc
}

///|
pub fn BfBaseComposition::at(self : BfBaseComposition) -> Double {
  self.at
}

///|
pub fn BfBaseComposition::gc_acgt(self : BfBaseComposition) -> Double {
  self.gc_acgt
}

///|
pub fn BfBaseComposition::at_acgt(self : BfBaseComposition) -> Double {
  self.at_acgt
}

///|
pub fn BfBaseComposition::n_fraction(self : BfBaseComposition) -> Double {
  self.n_fraction
}

///|
fn bf_empty_composition() -> BfBaseComposition {
  BfBaseComposition::{
    length: 0,
    a: 0,
    c: 0,
    g: 0,
    t: 0,
    n: 0,
    other: 0,
    gc: 0.0,
    at: 0.0,
    gc_acgt: 0.0,
    at_acgt: 0.0,
    n_fraction: 0.0,
  }
}

///|
fn bf_composition_of(sequence : String, strand : String) -> BfBaseComposition {
  let mut a = 0
  let mut c = 0
  let mut g = 0
  let mut t = 0
  let mut n = 0
  let mut other = 0
  for ch in sequence {
    let code = ch.to_int()
    let upper = if code >= 97 && code <= 122 { code - 32 } else { code }
    if upper == 65 {
      a = a + 1
    } else if upper == 67 {
      c = c + 1
    } else if upper == 71 {
      g = g + 1
    } else if upper == 84 {
      t = t + 1
    } else if upper == 78 {
      n = n + 1
    } else {
      other = other + 1
    }
  }
  let (a_out, t_out) = if strand == "-" { (t, a) } else { (a, t) }
  let (c_out, g_out) = if strand == "-" { (g, c) } else { (c, g) }
  let length = sequence.length()
  if length == 0 {
    return bf_empty_composition()
  }
  let total = length.to_double()
  let acgt = a_out + c_out + g_out + t_out
  let gc_acgt = if acgt > 0 {
    (c_out + g_out).to_double() / acgt.to_double()
  } else {
    0.0
  }
  let at_acgt = if acgt > 0 {
    (a_out + t_out).to_double() / acgt.to_double()
  } else {
    0.0
  }
  BfBaseComposition::{
    length,
    a: a_out,
    c: c_out,
    g: g_out,
    t: t_out,
    n,
    other,
    gc: (c_out + g_out).to_double() / total,
    at: (a_out + t_out).to_double() / total,
    gc_acgt,
    at_acgt,
    n_fraction: n.to_double() / total,
  }
}

///|
/// Base composition for each interval. `strands` is optional; missing entries
/// are treated as `"."` (no complement).
pub fn bf_base_composition(
  intervals : Array[BedInterval],
  fasta : Fasta,
  strands~ : Array[String] = [],
) -> Array[BfBaseComposition] {
  let out : Array[BfBaseComposition] = Array(capacity=intervals.length())
  for i = 0; i < intervals.length(); i = i + 1 {
    let iv = intervals[i]
    if !bf_interval_is_valid(iv) {
      out.push(bf_empty_composition())
      continue
    }
    let strand = if i < strands.length() { strands[i] } else { "." }
    let fetched = fasta.fetch(iv.chrom, iv.start, iv.end) catch { _ => None }
    match fetched {
      Some(seq) => out.push(bf_composition_of(seq.to_string(), strand))
      None => out.push(bf_empty_composition())
    }
  }
  out
}

///|
/// GC fraction for each interval.
///
/// `denominator="all"` (default) divides by all fetched bases (N included);
/// `denominator="acgt"` divides by A+C+G+T only.
pub fn bf_frac_gc(
  intervals : Array[BedInterval],
  fasta : Fasta,
  strands~ : Array[String] = [],
  denominator~ : String = "all",
) -> Array[Double] {
  let comp = bf_base_composition(intervals, fasta, strands~)
  let out : Array[Double] = Array(capacity=comp.length())
  let use_acgt = denominator == "acgt"
  for c in comp {
    out.push(if use_acgt { c.gc_acgt } else { c.gc })
  }
  out
}

///|
/// AT fraction for each interval. Same `denominator` options as `bf_frac_gc`.
pub fn bf_frac_at(
  intervals : Array[BedInterval],
  fasta : Fasta,
  strands~ : Array[String] = [],
  denominator~ : String = "all",
) -> Array[Double] {
  let comp = bf_base_composition(intervals, fasta, strands~)
  let out : Array[Double] = Array(capacity=comp.length())
  let use_acgt = denominator == "acgt"
  for c in comp {
    out.push(if use_acgt { c.at_acgt } else { c.at })
  }
  out
}

///|
/// N fraction N/(all fetched bases) for each interval.
pub fn bf_n_content(
  intervals : Array[BedInterval],
  fasta : Fasta,
  strands~ : Array[String] = [],
) -> Array[Double] {
  let comp = bf_base_composition(intervals, fasta, strands~)
  let out : Array[Double] = Array(capacity=comp.length())
  for c in comp {
    out.push(c.n_fraction)
  }
  out
}
