///|
/// Tests for the P1-23 Alignment.trace batch.

///|
let trace_alignment : @src.Alignment = @src.alignment(
  [("ref", "ACGT-ACGT"), ("q1", "AC-TTACGT"), ("q2", "ACGT-AC-T")],
  "DNA",
  "trace test",
)

///|
test "p1_23_build_trace_shape" {
  let trace = @src.alignment_build_trace(trace_alignment)
  assert_eq(trace.depth(), 2)
  assert_eq(trace.length(), 9)
  assert_eq(trace.values().length(), 2 * 9 * 3)
}

///|
test "p1_23_trace_codes_and_positions" {
  let trace = @src.alignment_build_trace(trace_alignment)
  let (rp0, sp0, code0) = trace.get(0, 0)
  assert_eq(code0, @src.alignment_trace_code_both())
  assert_eq(rp0, 0)
  assert_eq(sp0, 0)
  let (rp2, sp2, code2) = trace.get(0, 2)
  assert_eq(code2, @src.alignment_trace_code_reference_only())
  assert_eq(rp2, 2)
  assert_eq(sp2, 2)
  let (rp4, sp4, code4) = trace.get(0, 4)
  assert_eq(code4, @src.alignment_trace_code_sequence_only())
  assert_eq(rp4, 4)
  assert_eq(sp4, 3)
}

///|
test "p1_23_both_gap_column_flagged" {
  let trace = @src.alignment_build_trace(trace_alignment)
  let (_, _, code) = trace.get(1, 4)
  assert_eq(code, @src.alignment_trace_code_both_gap())
}

///|
test "p1_23_gapped_pair_roundtrip" {
  let trace = @src.alignment_build_trace(trace_alignment)
  let ref_raw = @src.alignment_strip_gaps(trace_alignment.sequences[0].1)
  for d = 0; d < trace.depth(); d = d + 1 {
    let seq_raw = @src.alignment_strip_gaps(trace_alignment.sequences[d + 1].1)
    let (ref_gapped, seq_gapped) = trace.gapped_pair(d, ref_raw, seq_raw)
    assert_eq(ref_gapped, trace_alignment.sequences[0].1)
    assert_eq(seq_gapped, trace_alignment.sequences[d + 1].1)
  }
}

///|
test "p1_23_attach_and_read_trace" {
  let traced = @src.alignment_with_trace(trace_alignment)
  assert_true(traced.trace().is_some())
  assert_eq(traced.trace().unwrap().depth(), 2)
  assert_true(trace_alignment.trace().is_none())
  let retraced = trace_alignment.set_trace(
    @src.alignment_build_trace(trace_alignment),
  )
  assert_eq(retraced.trace().unwrap().length(), 9)
}
