///|
/// Tests for B2: enumerating all optimal (tied) global alignments
/// (`align_optimal_all`), matching Biotite's `align_optimal` with
/// `max_number_of_alignments`.

///|
fn b2_dna_matrix() -> @data.SubstitutionMatrix {
  @src.parse_matrix(
    "A C G T\nA 1 -1 -1 -1\nC -1 1 -1 -1\nG -1 -1 1 -1\nT -1 -1 -1 1\n",
  ).unwrap()
}

///|
test "B2: unique optimum yields a single alignment" {
  let matrix = b2_dna_matrix()
  let all = @src.align_optimal_all("ACGT", "ACGT", matrix)
  assert_eq(all.length(), 1)
  assert_eq(all[0].score(), 4.0)
  let seqs = all[0].get_gapped_sequences()
  assert_eq(seqs[0].1, "ACGT")
  assert_eq(seqs[1].1, "ACGT")
}

///|
test "B2: tied gap placements are all enumerated" {
  let matrix = b2_dna_matrix()
  // "AA" vs "A": the second A aligns to a gap, which can be placed before or
  // after the matching column — two distinct optimal alignments (score 0).
  let all = @src.align_optimal_all("AA", "A", matrix)
  assert_eq(all.length(), 2)
  let mut seen_trailing_gap = false
  let mut seen_leading_gap = false
  for al in all {
    assert_eq(al.score(), 0.0)
    let seqs = al.get_gapped_sequences()
    let t = seqs[0].1
    let q = seqs[1].1
    assert_eq(t.length(), q.length())
    if t == "AA" && q == "A-" {
      seen_trailing_gap = true
    }
    if t == "AA" && q == "-A" {
      seen_leading_gap = true
    }
  }
  assert_true(seen_trailing_gap)
  assert_true(seen_leading_gap)
}

///|
test "B2: every enumerated alignment rescores to the optimum" {
  let matrix = b2_dna_matrix()
  let all = @src.align_optimal_all("ACGTT", "AGTT", matrix, gap_open=-2.0)
  let single = @src.align_optimal_matrix("ACGTT", "AGTT", matrix, gap_open=-2.0)
  assert_true(all.length() >= 1)
  for al in all {
    assert_eq(al.score(), single.score())
    let seqs = al.get_gapped_sequences()
    let recomputed = @src.alignment_recompute_score(
      al,
      match_score=1.0,
      mismatch=-1.0,
      gap_open=-2.0,
      gap_extend=-2.0,
    )
    assert_eq(recomputed, al.score())
    // Gapped strings stay consistent.
    assert_eq(seqs[0].1.length(), seqs[1].1.length())
  }
}

///|
test "B2: max_alignments caps the enumeration" {
  let matrix = b2_dna_matrix()
  // A longer repetitive pair has many ties; the cap must be respected.
  let all = @src.align_optimal_all(
    "AAAA",
    "AAA",
    matrix,
    gap_open=-1.0,
    max_alignments=3,
  )
  assert_eq(all.length(), 3)
  for al in all {
    assert_eq(al.score(), 2.0)
  }
}
