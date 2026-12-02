///|
/// Tests for the P2-29 Biotite-style annotate_sse adapter.

///|
let annotate_sse_pdb : String = "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 10.00           C\n" +
  "ATOM      2  CA  GLY A   2       3.800   0.000   0.000  1.00 10.00           C\n" +
  "ATOM      3  CA  SER A   3       7.600   0.000   0.000  1.00 10.00           C\n" +
  "END\n"

///|
test "p2_29_symbol_mapping" {
  let mapped = @src.sse_codes_to_biotite(["H", "E", "C", "B", "h", "e", ""])
  assert_eq(mapped, ["a", "b", "c", "b", "a", "b", "c"])
}

///|
test "p2_29_per_residue_annotation_length_and_domain" {
  let array = @src.load_structure(annotate_sse_pdb, format="pdb") catch {
    _ => abort("load pdb")
  }
  let symbols = @src.annotate_sse(array)
  assert_eq(symbols.length(), 3)
  for symbol in symbols {
    assert_true(symbol == "a" || symbol == "b" || symbol == "c")
  }
  let codes = @src.annotate_sse_codes(array)
  assert_eq(codes.length(), 3)
  for code in codes {
    assert_true(code == "H" || code == "E" || code == "C")
  }
  let (helix, strand, coil) = @src.annotate_sse_counts(array)
  assert_eq(helix + strand + coil, 3)
}
