///|
/// Tests for interval × FASTA base composition (frac_gc / frac_at / n_content).

///|
test "bf_base_composition: GC/AT/N fractions" {
  let fasta = @src.Fasta::from_content(">chr1\nAACCGGTTNN\n")
  let comp = @src.bf_base_composition(
    [@src.BedInterval::new("chr1", 0, 4), @src.BedInterval::new("chr1", 0, 10)],
    fasta,
  )
  assert_eq(comp.length(), 2)
  assert_eq(comp[0].length, 4)
  assert_eq(comp[0].a, 2)
  assert_eq(comp[0].c, 2)
  assert_eq(comp[0].g, 0)
  assert_eq(comp[0].t, 0)
  assert_true((comp[0].gc - 0.5).abs() < 0.000001)
  assert_true((comp[0].at - 0.5).abs() < 0.000001)
  assert_eq(comp[1].n, 2)
  assert_true((comp[1].gc - 0.4).abs() < 0.000001)
  assert_true((comp[1].at - 0.4).abs() < 0.000001)
  assert_true((comp[1].n_fraction - 0.2).abs() < 0.000001)
}

///|
test "bf_base_composition: minus strand complements A/T and C/G" {
  let fasta = @src.Fasta::from_content(">chr1\nAACC\n")
  let comp = @src.bf_base_composition(
    [@src.BedInterval::new("chr1", 0, 4)],
    fasta,
    strands=["-"],
  )
  assert_eq(comp[0].a, 0)
  assert_eq(comp[0].c, 0)
  assert_eq(comp[0].g, 2)
  assert_eq(comp[0].t, 2)
  assert_true((comp[0].gc - 0.5).abs() < 0.000001)
}

///|
test "bf_base_composition: missing sequence and invalid interval yield empty" {
  let fasta = @src.Fasta::from_content(">chr1\nACGT\n")
  let comp = @src.bf_base_composition(
    [@src.BedInterval::new("chrX", 0, 4), @src.BedInterval::new("chr1", -1, 4)],
    fasta,
  )
  assert_eq(comp[0].length, 0)
  assert_true(comp[0].gc.abs() < 0.000001)
  assert_eq(comp[1].length, 0)
}

///|
test "bf_frac_gc / bf_frac_at / bf_n_content: convenience views" {
  let fasta = @src.Fasta::from_content(">chr1\nAACCGGTTNN\n")
  let intervals = [@src.BedInterval::new("chr1", 0, 10)]
  let gc = @src.bf_frac_gc(intervals, fasta)
  let at = @src.bf_frac_at(intervals, fasta)
  let n = @src.bf_n_content(intervals, fasta)
  assert_eq(gc.length(), 1)
  assert_true((gc[0] - 0.4).abs() < 0.000001)
  assert_true((at[0] - 0.4).abs() < 0.000001)
  assert_true((n[0] - 0.2).abs() < 0.000001)
}

///|
test "bf_frac_gc / bf_frac_at: acgt denominator ignores N" {
  let fasta = @src.Fasta::from_content(">chr1\nAACCGGTTNN\n")
  let intervals = [@src.BedInterval::new("chr1", 0, 10)]
  let gc_all = @src.bf_frac_gc(intervals, fasta)
  let gc_acgt = @src.bf_frac_gc(intervals, fasta, denominator="acgt")
  let at_acgt = @src.bf_frac_at(intervals, fasta, denominator="acgt")
  assert_true((gc_all[0] - 0.4).abs() < 0.000001)
  assert_true((gc_acgt[0] - 0.5).abs() < 0.000001)
  assert_true((at_acgt[0] - 0.5).abs() < 0.000001)
}
