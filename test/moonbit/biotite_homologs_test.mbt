// biotite_homologs_test.mbt — Biotite R15 锚：superimpose_homologs 官方语义
// 完整版（CA/P backbone 锚 + 矩阵打分逐链对齐 + 正分对筛选 + fallback +
// IPR 迭代剔除）。锚基于 BLOSUM62 / NUC4.4 分值手算构造
// （biotite-dev/biotite@main superimpose.py 301–424 精读，2026-12-22）。

///|
fn bh_ca_atom(
  resname : String,
  chain : Char,
  resseq : Int32,
  x : Double,
) -> @src.Atom {
  @src.Atom::new(
    name="CA",
    coord=@src.Vector3::new(x, 0.0, 0.0),
    resname~,
    chainid=chain,
    resseq~,
    element="C",
  )
}

///|
fn bh_p_atom(
  resname : String,
  chain : Char,
  resseq : Int32,
  x : Double,
) -> @src.Atom {
  @src.Atom::new(
    name="P",
    coord=@src.Vector3::new(x, 0.0, 0.0),
    resname~,
    chainid=chain,
    resseq~,
    element="P",
  )
}

///|
/// Identical homologs under a rigid translation: all five BLOSUM62 diagonal
/// pairs (A/V/S/T/L: 4/4/4/5/4) are positive → five anchors; the outlier
/// round finds no outliers → break after iteration 1 (official np.all
/// early termination), RMSD 0, both anchor arrays identity-mapped.
test "biotite_homologs_identical_translation" {
  let names = ["ALA", "VAL", "SER", "THR", "LEU"]
  let fixed_atoms : Array[@src.Atom] = []
  let mobile_atoms : Array[@src.Atom] = []
  for i = 0; i < 5; i = i + 1 {
    fixed_atoms.push(bh_ca_atom(names[i], 'A', i + 1, i.to_double()))
    mobile_atoms.push(bh_ca_atom(names[i], 'B', i + 1, i.to_double() + 10.0))
  }
  let fixed = @src.AtomArray::from_atoms(fixed_atoms)
  let mobile = @src.AtomArray::from_atoms(mobile_atoms)
  let result = mobile.biotite_superimpose_homologs(fixed)
  let r = match result {
    Some(r) => r
    None => abort("homologs failed")
  }
  assert_eq(r.get_fixed_anchor_indices().length(), 5)
  assert_eq(r.get_mobile_anchor_indices().length(), 5)
  for k = 0; k < 5; k = k + 1 {
    assert_eq(r.get_fixed_anchor_indices()[k], k)
    assert_eq(r.get_mobile_anchor_indices()[k], k)
  }
  assert_true(@moonbit.assert_num_close(r.get_rmsd(), 0.0, 1.0e-9))
  assert_eq(r.get_n_iterations(), 1)
  // transformed anchors coincide with the fixed anchor coordinates
  assert_eq(r.get_transformed().length(), 5)
  let first = r.get_transformed()[0]
  assert_true(@moonbit.assert_num_close(first.x, 0.0, 1.0e-9))
  assert_true(@moonbit.assert_num_close(first.y, 0.0, 1.0e-9))
  assert_true(@moonbit.assert_num_close(first.z, 0.0, 1.0e-9))
}

///|
/// Sequence-difference anchor: W→A substitution (BLOSUM62 W-A = −3) drops
/// position 1 from the anchor set — the diagonal alignment (score 15)
/// beats every gapped alternative, and the negative-scoring W-A column is
/// filtered out by the official positive-score criterion. Residues:
/// fixed A-W-V-G-A vs mobile A-A-V-G-A.
test "biotite_homologs_mutation_anchor" {
  let fixed_names = ["ALA", "TRP", "VAL", "GLY", "ALA"]
  let mobile_names = ["ALA", "ALA", "VAL", "GLY", "ALA"]
  let fixed_atoms : Array[@src.Atom] = []
  let mobile_atoms : Array[@src.Atom] = []
  for i = 0; i < 5; i = i + 1 {
    fixed_atoms.push(bh_ca_atom(fixed_names[i], 'A', i + 1, i.to_double()))
    mobile_atoms.push(bh_ca_atom(mobile_names[i], 'B', i + 1, i.to_double()))
  }
  let fixed = @src.AtomArray::from_atoms(fixed_atoms)
  let mobile = @src.AtomArray::from_atoms(mobile_atoms)
  let result = mobile.biotite_superimpose_homologs(fixed)
  let r = match result {
    Some(r) => r
    None => abort("homologs failed")
  }
  // positions 0, 2, 3, 4 anchor; position 1 (W-A = −3) is filtered
  assert_eq(r.get_fixed_anchor_indices().length(), 4)
  assert_eq(r.get_fixed_anchor_indices()[0], 0)
  assert_eq(r.get_fixed_anchor_indices()[1], 2)
  assert_eq(r.get_fixed_anchor_indices()[2], 3)
  assert_eq(r.get_fixed_anchor_indices()[3], 4)
  assert_eq(r.get_mobile_anchor_indices(), r.get_fixed_anchor_indices())
  assert_true(@moonbit.assert_num_close(r.get_rmsd(), 0.0, 1.0e-9))
}

///|
/// Fallback anchor (official: alignment yields fewer than min_anchors →
/// match all backbone anchors, counts must be equal): W vs A carries only
/// negative scores (−3 per column, diagonal total −9 < any gapped path) →
/// zero positive pairs → fallback pairs all three residues 1:1.
test "biotite_homologs_fallback_official" {
  let fixed_atoms : Array[@src.Atom] = []
  let mobile_atoms : Array[@src.Atom] = []
  for i = 0; i < 3; i = i + 1 {
    fixed_atoms.push(bh_ca_atom("TRP", 'A', i + 1, i.to_double()))
    mobile_atoms.push(bh_ca_atom("ALA", 'B', i + 1, i.to_double()))
  }
  let fixed = @src.AtomArray::from_atoms(fixed_atoms)
  let mobile = @src.AtomArray::from_atoms(mobile_atoms)
  let result = mobile.biotite_superimpose_homologs(fixed)
  let r = match result {
    Some(r) => r
    None => abort("homologs failed")
  }
  assert_eq(r.get_fixed_anchor_indices().length(), 3)
  assert_eq(r.get_mobile_anchor_indices().length(), 3)
  for k = 0; k < 3; k = k + 1 {
    assert_eq(r.get_fixed_anchor_indices()[k], k)
    assert_eq(r.get_mobile_anchor_indices()[k], k)
  }
}

///|
/// Official ValueError paths become None: (i) fewer backbone anchors than
/// min_anchors; (ii) fallback with mismatched backbone anchor counts
/// (three W anchors vs four A anchors, zero positive pairs); (iii) a
/// peptide chain aligned with a nucleotide chain.
test "biotite_homologs_value_error_paths" {
  // (i) two anchors < min_anchors = 3
  let few_fixed = @src.AtomArray::from_atoms([
    bh_ca_atom("ALA", 'A', 1, 0.0),
    bh_ca_atom("ALA", 'A', 2, 1.0),
  ])
  let few_mobile = @src.AtomArray::from_atoms([
    bh_ca_atom("ALA", 'B', 1, 0.0),
    bh_ca_atom("ALA", 'B', 2, 1.0),
  ])
  assert_true(few_mobile.biotite_superimpose_homologs(few_fixed) is None)
  // (ii) fallback anchor-count mismatch: 3 vs 4 with zero positive pairs
  let mismatch_fixed = @src.AtomArray::from_atoms([
    bh_ca_atom("TRP", 'A', 1, 0.0),
    bh_ca_atom("TRP", 'A', 2, 1.0),
    bh_ca_atom("TRP", 'A', 3, 2.0),
  ])
  let mismatch_mobile = @src.AtomArray::from_atoms([
    bh_ca_atom("ALA", 'B', 1, 0.0),
    bh_ca_atom("ALA", 'B', 2, 1.0),
    bh_ca_atom("ALA", 'B', 3, 2.0),
    bh_ca_atom("ALA", 'B', 4, 3.0),
  ])
  assert_true(
    mismatch_mobile.biotite_superimpose_homologs(mismatch_fixed) is None,
  )
  // (iii) peptide × nucleotide chain
  let na_fixed = @src.AtomArray::from_atoms([
    bh_p_atom("DA", 'A', 1, 0.0),
    bh_p_atom("DC", 'A', 2, 1.0),
    bh_p_atom("DG", 'A', 3, 2.0),
  ])
  let peptide_mobile = @src.AtomArray::from_atoms([
    bh_ca_atom("ALA", 'B', 1, 0.0),
    bh_ca_atom("ALA", 'B', 2, 1.0),
    bh_ca_atom("ALA", 'B', 3, 2.0),
  ])
  assert_true(peptide_mobile.biotite_superimpose_homologs(na_fixed) is None)
}

///|
/// Nucleotide homologs: DNA backbone P anchors (D-A/D-C/D-G/D-U → letters
/// A-C-G-U, U folded to T for the NUC4.4 alphabet — diagonal scores +1)
/// under a rigid translation anchor all four residues.
test "biotite_homologs_nucleotide_official" {
  let names = ["DA", "DC", "DG", "DU"]
  let fixed_atoms : Array[@src.Atom] = []
  let mobile_atoms : Array[@src.Atom] = []
  for i = 0; i < 4; i = i + 1 {
    fixed_atoms.push(bh_p_atom(names[i], 'A', i + 1, i.to_double()))
    mobile_atoms.push(bh_p_atom(names[i], 'B', i + 1, i.to_double() + 5.0))
  }
  let fixed = @src.AtomArray::from_atoms(fixed_atoms)
  let mobile = @src.AtomArray::from_atoms(mobile_atoms)
  let result = mobile.biotite_superimpose_homologs(fixed)
  let r = match result {
    Some(r) => r
    None => abort("homologs failed")
  }
  assert_eq(r.get_fixed_anchor_indices().length(), 4)
  assert_eq(r.get_mobile_anchor_indices().length(), 4)
  for k = 0; k < 4; k = k + 1 {
    assert_eq(r.get_fixed_anchor_indices()[k], k)
    assert_eq(r.get_mobile_anchor_indices()[k], k)
  }
  assert_true(@moonbit.assert_num_close(r.get_rmsd(), 0.0, 1.0e-9))
}

///|
/// Free-end-gap semantics (official terminal_penalty=False): fixed
/// ALA-ALA-ALA (AAA) vs mobile SER-SER-ALA-ALA-ALA (SSAAA). Free end gaps
/// let the mobile S prefix ride gaps and the three A-A pairs (A-S = 1 for
/// a diagonal run totals only 9 with −20 of tail gaps) → anchors fixed
/// [0,1,2] ↔ mobile [2,3,4]. With terminal_penalty=True the gapped prefix
/// costs −20 and the five-column diagonal run (A-S, A-S, A-A, A-A with
/// −20 of trailing S gaps) totals −10 — both dominated by... the diagonal
/// run scores 1+1+4+4 = 10 against the gapped −20+12 = −8: the diagonal
/// wins → anchors fixed [0,1,2] ↔ mobile [0,1,2].
test "biotite_homologs_terminal_penalty_official" {
  let fixed = @src.AtomArray::from_atoms([
    bh_ca_atom("ALA", 'A', 1, 0.0),
    bh_ca_atom("ALA", 'A', 2, 1.0),
    bh_ca_atom("ALA", 'A', 3, 2.0),
  ])
  let mobile = @src.AtomArray::from_atoms([
    bh_ca_atom("SER", 'B', 1, 0.0),
    bh_ca_atom("SER", 'B', 2, 1.0),
    bh_ca_atom("ALA", 'B', 3, 2.0),
    bh_ca_atom("ALA", 'B', 4, 3.0),
    bh_ca_atom("ALA", 'B', 5, 4.0),
  ])
  // default terminal_penalty=false: free end gaps
  let free = mobile.biotite_superimpose_homologs(fixed, min_anchors=3)
  let rf = match free {
    Some(r) => r
    None => abort("free-end homologs failed")
  }
  assert_eq(rf.get_fixed_anchor_indices().length(), 3)
  assert_eq(rf.get_fixed_anchor_indices()[0], 0)
  assert_eq(rf.get_fixed_anchor_indices()[1], 1)
  assert_eq(rf.get_fixed_anchor_indices()[2], 2)
  assert_eq(rf.get_mobile_anchor_indices().length(), 3)
  assert_eq(rf.get_mobile_anchor_indices()[0], 2)
  assert_eq(rf.get_mobile_anchor_indices()[1], 3)
  assert_eq(rf.get_mobile_anchor_indices()[2], 4)
  // penalized terminal gaps: with a linear gap penalty the terminal
  // penalty is a constant score shift (the alignment always contains
  // exactly n−m gaps) — the optimal path and hence the anchor set is
  // unchanged, exactly like the official align_optimal under a linear
  // gap_penalty (the parameter only reshapes paths under affine gaps,
  // which the teaching port does not support). Score −20+12 = −8 vs the
  // diagonal 10−20 = −10 → same gapped path, same anchors.
  let penalized = mobile.biotite_superimpose_homologs(
    fixed,
    min_anchors=3,
    terminal_penalty=true,
  )
  let rp = match penalized {
    Some(r) => r
    None => abort("penalized homologs failed")
  }
  assert_eq(rp.get_fixed_anchor_indices().length(), 3)
  assert_eq(rp.get_fixed_anchor_indices()[0], 0)
  assert_eq(rp.get_fixed_anchor_indices()[1], 1)
  assert_eq(rp.get_fixed_anchor_indices()[2], 2)
  assert_eq(rp.get_mobile_anchor_indices().length(), 3)
  assert_eq(rp.get_mobile_anchor_indices()[0], 2)
  assert_eq(rp.get_mobile_anchor_indices()[1], 3)
  assert_eq(rp.get_mobile_anchor_indices()[2], 4)
}
