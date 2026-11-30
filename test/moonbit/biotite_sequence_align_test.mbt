///|
test "biotite_align_optimal_and_ungapped" {
  let optimal = @src.align_optimal("ACGT", "ACGT")
  assert_eq(optimal.sequence_count(), 2)
  assert_true(@moonbit.assert_num_close(optimal.identity(), 1.0, 1.0e-9))
  assert_true(optimal.score() > 0.0)
  let ungapped = @src.align_ungapped("ACGT", "ACCT")
  assert_true(@moonbit.assert_num_close(ungapped.identity(), 0.75, 1.0e-9))
  assert_true(@moonbit.assert_num_close(ungapped.score(), 2.0, 1.0e-9))
  assert_eq(@src.get_sequence_identity(ungapped), 0.75)
}

///|
test "biotite_align_multiple_sequences" {
  let align = @src.align_multiple_sequences(["ACGT", "ACGT", "ACCT"], ids=[
    "a", "b", "c",
  ])
  assert_eq(align.sequence_count(), 3)
  assert_eq(align.sequences[0].0, "a")
  assert_eq(align.sequences[0].1.length(), 4)
  assert_eq(align.sequences[2].1.length(), 4)
  let inserted = @src.align_multiple_sequences(["ACGT", "ACAGT"])
  assert_eq(inserted.sequence_count(), 2)
  assert_eq(inserted.sequences[0].1.length(), 5)
  assert_eq(inserted.sequences[1].1.length(), 5)
  assert_true(inserted.sequences[0].1.contains("-"))
  let matrix = @src.get_pairwise_sequence_identity(align)
  assert_eq(matrix.length(), 3)
  assert_true(@moonbit.assert_num_close(matrix[0][1], 1.0, 1.0e-9))
}

///|
test "biotite_kmer_aligner" {
  let aligner = @src.KmerAligner::build("TTACGTACGTGG", k=4)
  assert_eq(aligner.get_k(), 4)
  let align = aligner.align("ACGTACGT")
  assert_eq(align.sequence_count(), 2)
  assert_true(align.sequences[0].1.length() > 0)
  assert_true(align.score() > 0.0)
}

///|
test "biotite_cached_syncmer_selector" {
  let selector = @src.CachedSyncmerSelector::new(k=5, s=3, t=0)
  let first = selector.select("ACGTACGTACGT")
  let second = selector.select("ACGTACGTACGT")
  assert_eq(first.length(), second.length())
  for i = 0; i < first.length(); i = i + 1 {
    assert_eq(first[i], second[i])
  }
}

///|
test "biotite_permutations" {
  let perm = @src.Permutation::new([2, 0, 1])
  assert_eq(perm.apply(0), 2)
  let inverse = perm.invert()
  assert_eq(inverse.apply(2), 0)
  assert_eq(inverse.apply(0), 1)
  let random = @src.RandomPermutation::new(10, seed=42)
  assert_eq(random.len(), 10)
  let value = random.apply(3)
  assert_true(value >= 0 && value < 10)
  let inverse_random = random.invert()
  assert_eq(inverse_random.apply(value), 3)
}

///|
test "biotite_seed_extension_aligner" {
  let extender = @src.SeedExtension::new()
  let seed = @src.Seed::new(query_pos=2, target_pos=2, length=4)
  let align = extender.align("TTACGTACGTGG", "TTACGTACGTGG", seed)
  assert_eq(align.sequence_count(), 2)
  assert_true(align.score() > 0.0)
  assert_eq(align.description, "seed extension")
}

///|
fn p1_11_big_dna(n : Int32) -> String {
  let buf = StringBuilder()
  let bases = ['A', 'C', 'G', 'T']
  let mut state = 20261130
  for i = 0; i < n; i = i + 1 {
    state = (state * 1103515245 + 12345) & 0x7fffffff
    buf.write_char(bases[(state >> 16) % 4])
  }
  buf.to_string()
}

///|
test "biotite_kmer_aligner_banded_large_window" {
  let target = p1_11_big_dna(900)
  let aligner = @src.KmerAligner::build(target, k=15)
  let align = aligner.align(target)
  assert_eq(align.sequences[0].1.length(), align.sequences[1].1.length())
  assert_true(align.identity() > 0.99)
  assert_true(align.score() > 0.0)
}
