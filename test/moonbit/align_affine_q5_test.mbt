///|
/// Tests for Q5: affine-gap and local alignment (`align_optimal_affine`).

///|
fn q5_dna_matrix() -> @data.SubstitutionMatrix {
  @src.parse_matrix(
    "A C G T\nA 1 -1 -1 -1\nC -1 1 -1 -1\nG -1 -1 1 -1\nT -1 -1 -1 1\n",
  ).unwrap()
}

///|
test "Q5: global affine on identical sequences" {
  let matrix = q5_dna_matrix()
  let al = @src.align_optimal_affine(
    "ACGT",
    "ACGT",
    matrix,
    gap_open=-2.0,
    gap_extend=-0.5,
  )
  assert_eq(al.score(), 4.0)
  let seqs = al.get_gapped_sequences()
  assert_eq(seqs[0].1, "ACGT")
  assert_eq(seqs[1].1, "ACGT")
}

///|
test "Q5: local affine finds matching substring" {
  let matrix = q5_dna_matrix()
  let al = @src.align_optimal_affine(
    "TTACGTGG",
    "ACGT",
    matrix,
    gap_open=-2.0,
    gap_extend=-0.5,
    mode="local",
  )
  assert_eq(al.score(), 4.0)
  let seqs = al.get_gapped_sequences()
  assert_eq(seqs[0].1, "ACGT")
  assert_eq(seqs[1].1, "ACGT")
}

///|
test "Q5: affine gap on internal deletion" {
  let matrix = q5_dna_matrix()
  let al = @src.align_optimal_affine(
    "ACGT",
    "AGT",
    matrix,
    gap_open=-2.0,
    gap_extend=-0.5,
  )
  assert_eq(al.score(), 1.0)
  let seqs = al.get_gapped_sequences()
  assert_eq(seqs[0].1.length(), 4)
  assert_eq(seqs[1].1.length(), 4)
  assert_true(seqs[1].1.contains("-"))
}
