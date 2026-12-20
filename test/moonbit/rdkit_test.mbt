///|
/// Tests for SMILES parsing + Morgan fingerprints (rdkit.mbt).
fn fp_equal(a : Array[Int32], b : Array[Int32]) -> Bool {
  if a.length() != b.length() {
    return false
  }
  let mut i = 0
  while i < a.length() {
    if a[i] != b[i] {
      return false
    }
    i = i + 1
  }
  true
}

///|
test "parse_smiles_ethanol" {
  let mol = @src.parse_smiles("CCO")
  assert_eq(mol.num_atoms(), 3)
  assert_eq(mol.num_bonds(), 2)
  assert_eq(mol.atom_symbols(), ["C", "C", "O"])
  // 两个单键
  assert_eq(mol.bond_triples()[0], (0, 1, 1))
  assert_eq(mol.bond_triples()[1], (1, 2, 1))
}

///|
test "parse_smiles_double_bond" {
  let mol = @src.parse_smiles("CC=C")
  assert_eq(mol.num_atoms(), 3)
  // 第二个键是双键
  assert_eq(mol.bond_triples()[1].2, 2)
}

///|
test "parse_smiles_ring_and_aromatic" {
  // 环己烷：6 碳 6 键（环闭合）
  let cyc = @src.parse_smiles("C1CCCCC1")
  assert_eq(cyc.num_atoms(), 6)
  assert_eq(cyc.num_bonds(), 6)

  // 苯：6 个芳香碳
  let benz = @src.parse_smiles("c1ccccc1")
  assert_eq(benz.num_atoms(), 6)
  assert_eq(benz.num_bonds(), 6)
}

///|
test "morgan_fingerprint_length_and_stability" {
  let m1 = @src.parse_smiles("CCO")
  let m2 = @src.parse_smiles("CCO")
  let fp1 = @src.morgan_fingerprint(m1, 2)
  let fp2 = @src.morgan_fingerprint(m2, 2)
  // n 原子 × (radius+1) 个哈希
  assert_eq(fp1.length(), 3 * 3)
  // 相同分子 → 相同指纹
  assert_true(fp_equal(fp1, fp2))
}

///|
test "morgan_fingerprint_distinguishes" {
  // 乙烷 CC vs 甲醇片段 CO：radius 1 的环境哈希不同
  let cc = @src.parse_smiles("CC")
  let co = @src.parse_smiles("CO")
  let fp_cc = @src.morgan_fingerprint(cc, 1)
  let fp_co = @src.morgan_fingerprint(co, 1)
  assert_true(!fp_equal(fp_cc, fp_co))
}

///|
/// Bracket atoms are consumed whole (official SMILES bracket
/// semantics): the element, aromatic flag and charge come from the
/// bracket, H counts / isotopes / stereo flags inside are consumed,
/// and ring-closure digits *after* a bracket atom close onto it — the
/// ring bond lands on the bracket atom, not on phantom atoms parsed
/// from the bracket interior.
test "parse_smiles_bracket_atoms_official" {
  // pyrrolidinium [NH2+]1CCCC1: 5 heavy atoms, the ring closes on N
  let pyr = @src.parse_smiles("[NH2+]1CCCC1")
  assert_eq(pyr.num_atoms(), 5)
  assert_eq(pyr.num_bonds(), 5)
  assert_eq(pyr.atoms[0].symbol, "N")
  assert_eq(pyr.atoms[0].charge, 1)
  assert_eq(pyr.atoms[0].aromatic, false)
  // closure bond N(atom 4) -> C(atom 0)
  assert_eq(pyr.bond_triples()[4], (4, 0, 1))
  // no phantom H atoms from the [NH2+] interior
  for a in pyr.atoms {
    assert_true(a.symbol != "H")
  }
  // pyrrole c1cc[nH]c1: the bracket aromatic N carries the ring closure
  let role = @src.parse_smiles("c1cc[nH]c1")
  assert_eq(role.num_atoms(), 5)
  assert_eq(role.num_bonds(), 5)
  assert_eq(role.atoms[3].symbol, "N")
  assert_eq(role.atoms[3].aromatic, true)
  assert_eq(role.atoms[3].charge, 0)
  assert_eq(role.bond_triples()[4], (4, 0, 1))
  // [nH]1cccc1: bracket aromatic N opens the ring (atom 0)
  let role2 = @src.parse_smiles("[nH]1cccc1")
  assert_eq(role2.num_atoms(), 5)
  assert_eq(role2.num_bonds(), 5)
  assert_eq(role2.atoms[0].symbol, "N")
  assert_eq(role2.atoms[0].aromatic, true)
  assert_eq(role2.bond_triples()[4], (4, 0, 1))
  // pyridinium [n+]1ccccc1: aromatic N, charge +1
  let pyridinium = @src.parse_smiles("[n+]1ccccc1")
  assert_eq(pyridinium.num_atoms(), 6)
  assert_eq(pyridinium.num_bonds(), 6)
  assert_eq(pyridinium.atoms[0].symbol, "N")
  assert_eq(pyridinium.atoms[0].aromatic, true)
  assert_eq(pyridinium.atoms[0].charge, 1)
  // charge grammar: digit counts and repeated signs
  let oxo = @src.parse_smiles("[O-2]")
  assert_eq(oxo.num_atoms(), 1)
  assert_eq(oxo.atoms[0].charge, -2)
  let ferric = @src.parse_smiles("[Fe+3]")
  assert_eq(ferric.num_atoms(), 1)
  assert_eq(ferric.atoms[0].symbol, "Fe")
  assert_eq(ferric.atoms[0].charge, 3)
  let ammonium = @src.parse_smiles("[NH4+]")
  assert_eq(ammonium.num_atoms(), 1)
  assert_eq(ammonium.atoms[0].symbol, "N")
  assert_eq(ammonium.atoms[0].charge, 1)
  let bisign = @src.parse_smiles("[O--]")
  assert_eq(bisign.num_atoms(), 1)
  assert_eq(bisign.atoms[0].charge, -2)
  // two-letter element inside a bracket with an H count and charge
  let se = @src.parse_smiles("[SeH-]")
  assert_eq(se.num_atoms(), 1)
  assert_eq(se.atoms[0].symbol, "Se")
  assert_eq(se.atoms[0].charge, -1)
  // stereo/isotope decorations are consumed ([13CH4] -> plain C)
  let iso = @src.parse_smiles("[13CH4]")
  assert_eq(iso.num_atoms(), 1)
  assert_eq(iso.atoms[0].symbol, "C")
  assert_eq(iso.atoms[0].charge, 0)
}

///|
/// The dot is a fragment separator: the chain ends and open ring /
/// branch state does not survive into the next fragment (official
/// SMILES fragment scoping — ring digits never span a dot).
test "parse_smiles_dot_fragments_official" {
  let mol = @src.parse_smiles("CCO.Cl")
  assert_eq(mol.num_atoms(), 4)
  assert_eq(mol.num_bonds(), 2)
  assert_eq(@src.rdkit_mol_fragments(mol).length(), 2)
  // a ring digit after the dot opens a fresh ring in the new fragment
  // (it can never close onto the pre-dot atom)
  let split = @src.parse_smiles("C1C.C1C")
  assert_eq(split.num_atoms(), 4)
  assert_eq(split.num_bonds(), 2)
  assert_eq(@src.rdkit_mol_fragments(split).length(), 2)
}
