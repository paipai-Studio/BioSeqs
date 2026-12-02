// ============================================================================
// biotite_annotate_sse — Biotite-compatible per-residue secondary structure.
//
// `annotate_sse(array)` returns one symbol per residue, matching Biotite:
//   "a" = alpha helix, "b" = beta strand (incl. isolated bridge), "c" = coil.
//
// The existing `AtomArray::annotate_sse` keeps returning the richer
// `PseaResult` (H/E/C plus confidence). This module is the thin, Biotite
// shaped adapter on top of it.
//
// Limitation: the whole atom array is annotated; Biotite's optional
// chain-id filtering and per-residue "no CA" placeholders are not exposed.
// ============================================================================

///|
/// Convert PSEA-style codes ("H"/"E"/"C", case-insensitive, "B" bridge) into
/// Biotite symbols ("a"/"b"/"c").
pub fn sse_codes_to_biotite(codes : Array[String]) -> Array[String] {
  let out : Array[String] = Array(capacity=codes.length())
  for code in codes {
    let first = if code.length() > 0 {
      code.unsafe_get(0).unsafe_to_char()
    } else {
      'C'
    }
    if first == 'H' || first == 'h' {
      out.push("a")
    } else if first == 'E' || first == 'e' || first == 'B' || first == 'b' {
      out.push("b")
    } else {
      out.push("c")
    }
  }
  out
}

///|
/// Per-residue PSEA codes restricted to "H", "E" or "C".
pub fn annotate_sse_codes(array : AtomArray) -> Array[String] {
  let result = array.annotate_sse()
  let n = result.psea_n_residues()
  let codes : Array[String] = Array(capacity=n)
  for i = 0; i < n; i = i + 1 {
    codes.push(result.psea_get_ss(i))
  }
  codes
}

///|
/// Biotite-style secondary structure annotation, one symbol per residue.
pub fn annotate_sse(array : AtomArray) -> Array[String] {
  sse_codes_to_biotite(annotate_sse_codes(array))
}

///|
/// Counts of (alpha helix, beta strand, coil) in the annotation.
pub fn annotate_sse_counts(array : AtomArray) -> (Int32, Int32, Int32) {
  let codes = annotate_sse(array)
  let mut helix = 0
  let mut strand = 0
  let mut coil = 0
  for code in codes {
    if code == "a" {
      helix = helix + 1
    } else if code == "b" {
      strand = strand + 1
    } else {
      coil = coil + 1
    }
  }
  (helix, strand, coil)
}
