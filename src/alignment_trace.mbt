// ============================================================================
// alignment_trace — Biotite-compatible alignment trace table.
//
// An `AlignmentTrace` mirrors Biotite's `Alignment.trace` array shape
// `(k, n, 3)`: one entry per non-reference sequence and alignment column,
// each holding `(reference_pos, sequence_pos, code)`. Positions are 0-based
// indices into the ungapped sequences, and `code` is one of:
//   0 - both sequences contribute a residue to this column
//   1 - only the reference contributes (gap in the other sequence)
//   2 - only the other sequence contributes (gap in the reference)
//   3 - both sequences are gaps (invalid column, never produced by a
//       well-formed alignment)
// ============================================================================

///|
pub struct AlignmentTrace {
  depth : Int32
  length : Int32
  values : Array[Int32]
}

///|
pub fn AlignmentTrace::new(
  depth~ : Int32,
  length~ : Int32,
  values~ : Array[Int32],
) -> AlignmentTrace {
  AlignmentTrace::{ depth, length, values, }
}

///|
pub fn AlignmentTrace::depth(self : AlignmentTrace) -> Int32 {
  self.depth
}

///|
pub fn AlignmentTrace::length(self : AlignmentTrace) -> Int32 {
  self.length
}

///|
pub fn AlignmentTrace::values(self : AlignmentTrace) -> Array[Int32] {
  self.values
}

///|
pub fn AlignmentTrace::get(
  self : AlignmentTrace,
  depth_index : Int32,
  column : Int32,
) -> (Int32, Int32, Int32) {
  let base = (depth_index * self.length + column) * 3
  (self.values[base], self.values[base + 1], self.values[base + 2])
}

///|
pub fn alignment_trace_code_both() -> Int32 {
  0
}

///|
pub fn alignment_trace_code_reference_only() -> Int32 {
  1
}

///|
pub fn alignment_trace_code_sequence_only() -> Int32 {
  2
}

///|
pub fn alignment_trace_code_both_gap() -> Int32 {
  3
}

///|
/// Get the attached trace, or `None` if the alignment was never traced.
pub fn Alignment::trace(self : Alignment) -> AlignmentTrace? {
  self.trace
}

///|
/// Attach a trace, returning a new `Alignment`.
pub fn Alignment::set_trace(
  self : Alignment,
  trace : AlignmentTrace,
) -> Alignment {
  Alignment::{ ..self, trace: Some(trace), }
}

///|
/// Alignment length measured as the longest gapped sequence.
pub fn alignment_trace_length(align : Alignment) -> Int32 {
  let mut length = 0
  for item in align.sequences {
    if item.1.length() > length {
      length = item.1.length()
    }
  }
  length
}

///|
/// Build a trace table from the gapped sequences of an alignment.
///
/// The first sequence acts as the reference; every following sequence gets one
/// plane in the returned table.
pub fn alignment_build_trace(align : Alignment) -> AlignmentTrace {
  let n_seqs = align.sequences.length()
  let depth = if n_seqs > 1 { n_seqs - 1 } else { 0 }
  let length = alignment_trace_length(align)
  let values : Array[Int32] = Array(capacity=depth * length * 3)
  let reference = if n_seqs > 0 { align.sequences[0].1 } else { "" }
  for d = 0; d < depth; d = d + 1 {
    let sequence = align.sequences[d + 1].1
    let mut ref_pos = 0
    let mut seq_pos = 0
    for column = 0; column < length; column = column + 1 {
      let rc = if column < reference.length() {
        reference.unsafe_get(column).to_int()
      } else {
        '-'.to_int()
      }
      let sc = if column < sequence.length() {
        sequence.unsafe_get(column).to_int()
      } else {
        '-'.to_int()
      }
      let code = if rc != '-'.to_int() && sc != '-'.to_int() {
        alignment_trace_code_both()
      } else if rc != '-' {
        alignment_trace_code_reference_only()
      } else if sc != '-' {
        alignment_trace_code_sequence_only()
      } else {
        alignment_trace_code_both_gap()
      }
      values.push(ref_pos)
      values.push(seq_pos)
      values.push(code)
      if code == alignment_trace_code_both() ||
        code == alignment_trace_code_reference_only() {
        ref_pos = ref_pos + 1
      }
      if code == alignment_trace_code_both() ||
        code == alignment_trace_code_sequence_only() {
        seq_pos = seq_pos + 1
      }
    }
  }
  AlignmentTrace::new(depth~, length~, values~)
}

///|
/// Build a trace and attach it to the alignment.
pub fn alignment_with_trace(align : Alignment) -> Alignment {
  align.set_trace(alignment_build_trace(align))
}

///|
/// Remove gap characters from a gapped sequence.
pub fn alignment_strip_gaps(sequence : String) -> String {
  let buf = StringBuilder()
  for i = 0; i < sequence.length(); i = i + 1 {
    let c = sequence.unsafe_get(i).to_int()
    if c != '-'.to_int() && c != '.'.to_int() {
      buf.write_char(c.to_uint16().unsafe_to_char())
    }
  }
  buf.to_string()
}

///|
/// Rebuild the gapped `(reference, sequence)` pair for one trace plane.
///
/// `reference` and `sequence` must be the ungapped sequences.
pub fn AlignmentTrace::gapped_pair(
  self : AlignmentTrace,
  depth_index : Int32,
  reference : String,
  sequence : String,
) -> (String, String) {
  let ref_buf = StringBuilder()
  let seq_buf = StringBuilder()
  for column = 0; column < self.length; column = column + 1 {
    let (ref_pos, seq_pos, code) = self.get(depth_index, column)
    if code == alignment_trace_code_both() {
      ref_buf.write_char(reference.unsafe_get(ref_pos).unsafe_to_char())
      seq_buf.write_char(sequence.unsafe_get(seq_pos).unsafe_to_char())
    } else if code == alignment_trace_code_reference_only() {
      ref_buf.write_char(reference.unsafe_get(ref_pos).unsafe_to_char())
      seq_buf.write_char('-')
    } else if code == alignment_trace_code_sequence_only() {
      ref_buf.write_char('-')
      seq_buf.write_char(sequence.unsafe_get(seq_pos).unsafe_to_char())
    } else {
      ref_buf.write_char('-')
      seq_buf.write_char('-')
    }
  }
  (ref_buf.to_string(), seq_buf.to_string())
}
