///|
fn p05_nucleotide_pdb() -> String {
  "ATOM      1  N9  A   A   1       0.000   0.000   0.000  1.00  0.00           N\n" +
  "ATOM      2  C4  A   A   1       1.400   0.000   0.000  1.00  0.00           C\n" +
  "ATOM      3  N7  A   A   1       2.000   1.200   0.000  1.00  0.00           N\n" +
  "ATOM      4  C2  A   A   1       0.000  -1.400   0.000  1.00  0.00           C\n" +
  "ATOM      5  C6  A   A   1       1.800  -1.000   0.000  1.00  0.00           C\n" +
  "ATOM      6  O4' A   A   1      -1.000   0.000   1.000  1.00  0.00           O\n" +
  "ATOM      7  C1' A   A   1      -1.400   1.000   1.000  1.00  0.00           C\n" +
  "ATOM      8  O5' A   A   1      -2.000   0.000   0.000  1.00  0.00           O\n" +
  "ATOM      9  C5' A   A   1      -2.500   1.000   0.000  1.00  0.00           C\n" +
  "ATOM     10  C4' A   A   1      -2.000   2.000   1.000  1.00  0.00           C\n" +
  "ATOM     11  C3' A   A   1      -1.000   2.500   0.000  1.00  0.00           C\n" +
  "ATOM     12  O3' A   A   1      -1.000   3.500   0.000  1.00  0.00           O\n" +
  "ATOM     13  P   A   A   1      -3.000   0.000   0.000  1.00  0.00           P\n" +
  "ATOM     14  N1  T   A   2       0.000   0.000   3.500  1.00  0.00           N\n" +
  "ATOM     15  C2  T   A   2       1.400   0.000   3.500  1.00  0.00           C\n" +
  "ATOM     16  O2  T   A   2       2.000   1.000   3.500  1.00  0.00           O\n" +
  "ATOM     17  C4  T   A   2       0.000   1.400   3.500  1.00  0.00           C\n" +
  "ATOM     18  O4' T   A   2      -1.000   0.000   4.000  1.00  0.00           O\n" +
  "ATOM     19  C1' T   A   2      -1.400   1.000   4.000  1.00  0.00           C\n" +
  "ATOM     20  O5' T   A   2      -2.000   0.000   3.500  1.00  0.00           O\n" +
  "ATOM     21  C5' T   A   2      -2.500   1.000   3.500  1.00  0.00           C\n" +
  "ATOM     22  C4' T   A   2      -2.000   2.000   4.000  1.00  0.00           C\n" +
  "ATOM     23  C3' T   A   2      -1.000   2.500   3.500  1.00  0.00           C\n" +
  "ATOM     24  O3' T   A   2      -1.000   3.500   3.500  1.00  0.00           O\n" +
  "ATOM     25  P   T   A   2      -3.000   0.000   3.500  1.00  0.00           P\n" +
  "ATOM     26  O5' T   A   3      -3.000   0.000   6.000  1.00  0.00           O\n" +
  "ATOM     27  P   T   A   3      -4.000   0.000   6.000  1.00  0.00           P\n" +
  "END\n"
}

///|
test "g_map_nucleotide_and_base_pairs" {
  let array = @src.load_structure(p05_nucleotide_pdb(), format="pdb") catch {
    _ => abort("nucleotide PDB should parse")
  }
  let residue = array.slice(0, 13)
  let (code, exact) = @src.map_nucleotide(residue)
  assert_eq(code, Some("A"))
  assert_true(exact)
  let n1 = array.get_atom_name_indices("N1")
  assert_eq(n1.length(), 1)
  let pairs = [(0, n1[0])]
  let edges = @src.base_pairs_edge(array, pairs)
  assert_eq(edges.length(), 1)
  assert_eq(edges[0].0.to_string(), "Hoogsteen")
  assert_eq(edges[0].1.to_string(), "WatsonCrick")
  let glycosidic = @src.base_pairs_glycosidic_bond(array, pairs)
  assert_eq(glycosidic.length(), 1)
}

///|
test "g_base_stacking_and_dihedrals" {
  let array = @src.load_structure(p05_nucleotide_pdb(), format="pdb") catch {
    _ => abort("nucleotide PDB should parse")
  }
  let stacks = array.base_stacking()
  assert_eq(stacks.length(), 1)
  assert_true(stacks[0].distance() > 0.0 && stacks[0].distance() <= 5.5)
  let (alpha, beta, gamma, delta, epsilon, zeta) = @src.nucleotide_dihedral_backbone(
    array,
  )
  assert_eq(alpha.length(), 3)
  assert_eq(beta.length(), 3)
  assert_eq(gamma.length(), 3)
  assert_eq(delta.length(), 3)
  assert_eq(epsilon.length(), 3)
  assert_eq(zeta.length(), 3)
  let side = @src.nucleotide_dihedral_side_chain(array)
  assert_eq(side.length(), 3)
}

///|
test "p0_5_cif_set_component" {
  let entry = match
    @src.ccd_parse_mmcif(
      "data_TEST\n" +
      "_chem_comp.id TEST\n" +
      "_chem_comp.name \"Test\"\n" +
      "_chem_comp.type \"NON-POLYMER\"\n" +
      "_chem_comp.formula \"C\"\n" +
      "_chem_comp.one_letter_code X\n" +
      "loop_\n" +
      "_chem_comp_atom.comp_id\n" +
      "_chem_comp_atom.atom_id\n" +
      "_chem_comp_atom.type_symbol\n" +
      "_chem_comp_atom.charge\n" +
      "_chem_comp_atom.leaving_atom_flag\n" +
      "_chem_comp_atom.aromatic_flag\n" +
      "TEST C1 C 0 N N\n",
    ) {
    Some(value) => value
    None => abort("CCD should parse")
  }
  let file = @src.CIFFile::from_text("data_X\n")
  file.set_component(entry)
  assert_true(file.to_text().contains("_chem_comp_atom.atom_id"))
  match file.get_component() {
    Some(value) => assert_eq(value.id, "TEST")
    None => fail("written component should parse")
  }
  assert_eq(file.get_model_count(), 0)
}

///|
test "p0_5_cross_structure_stacking" {
  let atoms1 : Array[@src.SdfAtom] = Array(capacity=6)
  let atoms2 : Array[@src.SdfAtom] = Array(capacity=6)
  let bonds : Array[@src.SdfBond] = Array(capacity=6)
  for i = 0; i < 6; i = i + 1 {
    let angle = 60.0 * i.to_double() * 3.141592653589793 / 180.0
    atoms1.push(
      @src.SdfAtom::new(
        "C",
        1.4 * @math.cos(angle),
        1.4 * @math.sin(angle),
        0.0,
        0,
      ),
    )
    atoms2.push(
      @src.SdfAtom::new(
        "C",
        1.4 * @math.cos(angle),
        1.4 * @math.sin(angle),
        3.5,
        0,
      ),
    )
    bonds.push(@src.SdfBond::new(i, (i + 1) % 6, 4))
  }
  let first = @src.AtomArray::from_sdf_molecule(
    @src.SdfMolecule::new("a", atoms1, bonds),
  )
  let second = @src.AtomArray::from_sdf_molecule(
    @src.SdfMolecule::new("b", atoms2, bonds),
  )
  // 官方 rings.py 无 find_stacking_interactions_between（R13 移除编造
  // API）——两结构版交互官方不存在，仅保留环检测断言
  assert_eq(first.find_aromatic_rings().length(), 1)
  assert_eq(second.find_aromatic_rings().length(), 1)
}
