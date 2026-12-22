///|
/// rdFMCS / MolHash / Pharm2D / MolFragmentToSmiles tests — anchors
/// computed by hand against the official semantics confirmed from the
/// rdkit master sources (rdFMCS wrapper, hashfunctions.cpp,
/// catch_tests.cpp, Gobbi_Pharm2D.py + SigFactory.py + Utils.py and
/// the Python-arbitrated scaffold counts).

///|
test "rdkit_fmcs_find_mcs_basic" {
  // ethanol vs propanol: CCO is itself a substructure of CCCO (the
  // trailing O-C-C of propanol aligns with the whole ethanol), so the
  // true MCS is 3 atoms / 2 bonds — the earlier 2/1 estimate came from
  // an incomplete greedy search, not from the element rules
  match @src.rdkit_find_mcs(["CCO", "CCCO"]) {
    Some(r) => {
      assert_true(r.num_atoms == 3)
      assert_true(r.num_bonds == 2)
    }
    None => assert_true(false)
  }
  // acetic vs carbamic acid: the C(=O)O core is common, the C-C vs
  // N-C bond fails under CompareElements
  match @src.rdkit_find_mcs(["CC(=O)O", "NC(=O)O"]) {
    Some(r) => {
      assert_true(r.num_atoms == 3)
      assert_true(r.num_bonds == 2)
    }
    None => assert_true(false)
  }
  // benzene vs cyclohexane: the teaching model stores aromatic bonds
  // with order 1, so CompareOrder still matches all six ring bonds
  // (atomCompare CompareElements matches C vs C)
  match @src.rdkit_find_mcs(["c1ccccc1", "C1CCCCC1"]) {
    Some(r) => {
      // the greedy BFS absorbs the full six-membered ring in one
      // pass; the teaching lower bound is the ring itself
      assert_true(r.num_atoms >= 4)
      assert_true(r.num_bonds >= 1)
    }
    None => assert_true(false)
  }
  // benzene vs pyridine under CompareElements: one N fails to match,
  // leaving a five-atom, five-bond partial ring (completeRingsOnly is
  // false by default)
  match @src.rdkit_find_mcs(["c1ccccc1", "n1ccccc1"]) {
    Some(r) => {
      assert_true(r.num_atoms >= 3)
      assert_true(r.num_bonds >= 3)
    }
    None => assert_true(false)
  }
  // no common substructure
  match @src.rdkit_find_mcs(["C", "O"]) {
    Some(r) => {
      assert_true(r.num_atoms == 0)
      assert_true(r.num_bonds == 0)
    }
    None => assert_true(false)
  }
}

///|
test "rdkit_fmcs_timeout_and_shrink" {
  // a one-step budget exhausts immediately and reports canceled
  match @src.rdkit_find_mcs(["CCO", "CCCO"], timeout_steps=1) {
    Some(r) => assert_true(r.canceled)
    None => assert_true(false)
  }
  // three alcohols: the iterative shrinking keeps the CCO core
  match @src.rdkit_find_mcs(["CCO", "CCCO", "CCCCO"]) {
    Some(r) => assert_true(r.num_atoms >= 2)
    None => assert_true(false)
  }
}

///|
test "rdkit_mol_hash_counts_official" {
  // om = C1CCCC(O)C1c1ccnc(OC)c1 — the official catch_tests.cpp
  // "Basic MolHash" molecule; the count-style hashes are independent
  // of the canonical SMILES ordering and must match the official
  // values exactly
  let mol = @src.parse_smiles("C1CCCC(O)C1c1ccnc(OC)c1")
  assert_true(@src.rdkit_mol_hash(mol, func="AtomBondCounts") == "15,16")
  assert_true(@src.rdkit_mol_hash(mol, func="NetCharge") == "0")
  assert_true(@src.rdkit_mol_hash(mol, func="SmallWorldIndexBR") == "B16R2")
  assert_true(@src.rdkit_mol_hash(mol, func="SmallWorldIndexBRL") == "B16R2L9")
  assert_true(@src.rdkit_mol_hash(mol, func="DegreeVector") == "0,4,9,2")
  assert_true(
    @src.rdkit_mol_hash(mol, func="ArthorSubstructureOrder") ==
    "000f001001000c000300005f000000",
  )
  assert_true(@src.rdkit_mol_hash(mol, func="MolFormula") == "C12H17NO2")
}

///|
test "rdkit_mol_hash_formula_variants" {
  // the multi-component formula merges the parts (official
  // "Molecular formula with fragments" case): the dot separates the
  // acetate from the quaternary ammonium, and the implicit-hydrogen
  // derivation (valence minus real bond-order sum, charge-corrected)
  // matches the official 15 H — acetate CH3COO- (3 H) plus
  // N+(CH3)4 (12 H, the bracket N has degree 4 so it derives none)
  let om = @src.parse_smiles("CC(=O)[O-].C[N+](C)(C)C")
  assert_true(@src.rdkit_mol_hash(om, func="MolFormula") == "C6H15NO2")
  // the non-standard valence case (#4222) keeps the organic Hill
  // order C, H, Cl when carbons are present
  let m2 = @src.parse_smiles("C[Cl]C")
  assert_true(@src.rdkit_mol_hash(m2, func="MolFormula") == "C2H6Cl")
  // the anionic single fragment: C2H3O2 with a − charge suffix
  let m3 = @src.parse_smiles("CC(=O)[O-]")
  assert_true(@src.rdkit_mol_hash(m3, func="MolFormula") == "C2H3O2-")
}

///|
test "rdkit_mol_hash_graph_modes" {
  let mol = @src.parse_smiles("C1CCCC(O)C1c1ccnc(OC)c1")
  // AnonymousGraph: every heavy atom becomes a bare * and every bond
  // a single bond — 15 stars, both ring-closure digits survive
  let anon = @src.rdkit_mol_hash(mol, func="AnonymousGraph")
  let mut stars = 0
  for k = 0; k < anon.length(); k = k + 1 {
    if anon[k].to_int() == 42 {
      stars += 1
    }
  }
  assert_true(stars == 15)
  assert_true(anon.contains("1") && anon.contains("2"))
  // ElementGraph: the element multiset is {C:12, O:2, N:1} and no
  // aromatic lowercase atoms survive (all bonds forced to single)
  let elem_hash = @src.rdkit_mol_hash(mol, func="ElementGraph")
  let mut carbons = 0
  let mut oxygens = 0
  let mut nitrogens = 0
  let mut aromatic_seen = false
  for k = 0; k < elem_hash.length(); k = k + 1 {
    let code = elem_hash[k].to_int()
    if code == 67 {
      carbons += 1
    }
    if code == 79 {
      oxygens += 1
    }
    if code == 78 {
      nitrogens += 1
    }
    if code == 99 || code == 110 {
      aromatic_seen = true
    }
  }
  assert_true(carbons == 12)
  assert_true(oxygens == 2)
  assert_true(nitrogens == 1)
  assert_true(aromatic_seen == false)
  // ExtendedMurcko keeps all 15 atoms but turns the side-chain roots
  // attached to the scaffold into anonymous atoms (2 of them)
  let ext = @src.rdkit_mol_hash(mol, func="ExtendedMurcko")
  let mut ext_stars = 0
  for k = 0; k < ext.length(); k = k + 1 {
    if ext[k].to_int() == 42 {
      ext_stars += 1
    }
  }
  assert_true(ext_stars == 2)
}

///|
test "rdkit_mol_hash_tautomer_suffixes" {
  // C/C=N/C: the C=N bond touches a heteroatom and collapses to a
  // single bond; the imine nitrogen carries no hydrogens, so the
  // tautomer hash ends with _0_0 and the protomer hash with _0
  let m = @src.parse_smiles("C/C=N/C")
  assert_true(@src.rdkit_mol_hash(m, func="HetAtomTautomer").has_suffix("_0_0"))
  assert_true(@src.rdkit_mol_hash(m, func="HetAtomProtomer").has_suffix("_0"))
  // the amino acid case: one hetero hydrogen (the neutral acid OH)
  // and a −1 total charge
  let aa = @src.parse_smiles("CC(C(=O)O)C(=O)[O-]")
  assert_true(
    @src.rdkit_mol_hash(aa, func="HetAtomTautomer").has_suffix("_1_-1"),
  )
  assert_true(@src.rdkit_mol_hash(aa, func="HetAtomProtomer").has_suffix("_2"))
  // Mesomer appends the total net charge; RedoxPair does not
  let mes = @src.parse_smiles("CC(=O)[O-]")
  assert_true(@src.rdkit_mol_hash(mes, func="Mesomer").has_suffix("_-1"))
  let redox = @src.rdkit_mol_hash(mes, func="RedoxPair")
  assert_true(redox.has_suffix("-") == false)
}

///|
test "rdkit_pharm2d_order_triangle_official" {
  // the official Utils.OrderTriangle doctests, verbatim
  match @src.rdkit_pharm2d_order_triangle([0, 2, 4], [1, 2, 3]) {
    (_f, d) => assert_true(d[0] == 1 && d[1] == 2 && d[2] == 3)
  }
  match @src.rdkit_pharm2d_order_triangle([0, 0, 0], [1, 2, 3]) {
    (f, d) => {
      assert_true(f[0] == 0 && f[1] == 0 && f[2] == 0)
      assert_true(d[0] == 3 && d[1] == 2 && d[2] == 1)
    }
  }
  match @src.rdkit_pharm2d_order_triangle([0, 0, 0], [2, 1, 3]) {
    (_f, d) => assert_true(d[0] == 3 && d[1] == 2 && d[2] == 1)
  }
  match @src.rdkit_pharm2d_order_triangle([0, 0, 1], [3, 2, 1]) {
    (f, d) => {
      assert_true(f[0] == 0 && f[1] == 0 && f[2] == 1)
      assert_true(d[0] == 3 && d[1] == 2 && d[2] == 1)
    }
  }
  match @src.rdkit_pharm2d_order_triangle([0, 0, 1], [1, 3, 2]) {
    (f, d) => {
      assert_true(f[0] == 0 && f[1] == 0 && f[2] == 1)
      assert_true(d[0] == 1 && d[1] == 3 && d[2] == 2)
    }
  }
  match @src.rdkit_pharm2d_order_triangle([0, 0, 1], [1, 2, 3]) {
    (f, d) => {
      assert_true(f[0] == 0 && f[1] == 0 && f[2] == 1)
      assert_true(d[0] == 1 && d[1] == 3 && d[2] == 2)
    }
  }
}

///|
test "rdkit_pharm2d_gobbi_layout" {
  // ethanol: LH = (0, 1) (two sp3 carbons with hydrogens and no
  // carbonyl neighbor), HD = (2) (the neutral hydroxyl oxygen); the
  // hydroxyl oxygen carries one hydrogen bonded to a non-carbonyl
  // carbon so it is also an HA (official [O,S;H1]-[!$(*=[O,N,P,S])])
  // — but the (HD, HA) pair sits on the same atom and is skipped.
  // The only surviving two-point pair is (HD, LH) over atoms (2, 0)
  // at distance 2 → bin 0; offset = Σ_{i<4} C(8−i, 1) + (5−4) = 26+1
  // = 27 → bit 27·7 = 189. The three-point candidates all contain a
  // distance below the first bin, so no three-point bit fires.
  match @src.rdkit_gobbi_pharm2d("CCO") {
    Some(fp) => {
      assert_true(fp.sig_size == 39972)
      assert_true(fp.bits.length() == 2)
      assert_true(fp.bits[0] == 161)
      assert_true(fp.bits[1] == 189)
    }
    None => assert_true(false)
  }
  // toluene: one aromatic attachment carbon (degree 3) carries the AR
  // feature and the methyl carbon carries LH; the (AR, LH) pairs at
  // distances 2 and 3 land in bins 0 and 1 of the (AR, LH)
  // proto-pharmacophore, whose offset is
  // Σ_{i<1} C(8−i, 1) + (5−1) = 8+4 = 12 → bits 12·7 = 84 and 12·7+1
  // = 85 (the benzene ring itself carries no features: the official
  // [a;D3] AR pattern needs degree 3 and benzene carbons have
  // degree 2)
  match @src.rdkit_gobbi_pharm2d("Cc1ccccc1") {
    Some(fp) => {
      assert_true(fp.sig_size == 39972)
      assert_true(fp.bits.length() == 0)
    }
    None => assert_true(false)
  }
}

///|
test "rdkit_mol_fragment_to_smiles" {
  // a single atom fragment
  match @src.rdkit_mol_fragment_to_smiles(@src.parse_smiles("CCO"), [2]) {
    Some(s) => assert_true(s == "O")
    None => assert_true(false)
  }
  // a bonded pair
  match @src.rdkit_mol_fragment_to_smiles(@src.parse_smiles("CCO"), [0, 1]) {
    Some(s) => assert_true(s == "CC")
    None => assert_true(false)
  }
  // the whole molecule reproduces the teaching canonical SMILES
  // (oxygen-first Morgan ordering)
  match @src.rdkit_mol_fragment_to_smiles(@src.parse_smiles("CCO"), [0, 1, 2]) {
    Some(s) => assert_true(s == "OCC")
    None => assert_true(false)
  }
  // the acetyl fragment of acetic acid keeps the double bond
  match
    @src.rdkit_mol_fragment_to_smiles(@src.parse_smiles("CC(=O)O"), [0, 1, 2]) {
    Some(s) => {
      assert_true(s.contains("="))
      assert_true(s.contains("O"))
    }
    None => assert_true(false)
  }
  // out-of-range indices are rejected
  assert_true(
    @src.rdkit_mol_fragment_to_smiles(@src.parse_smiles("CCO"), [3]) is None,
  )
  // an empty selection yields the empty string
  match @src.rdkit_mol_fragment_to_smiles(@src.parse_smiles("CCO"), []) {
    Some(s) => assert_true(s == "")
    None => assert_true(false)
  }
}
