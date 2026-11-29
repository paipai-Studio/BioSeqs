///|
fn p03_pdb() -> String {
  "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C\n" +
  "ATOM      2  CB  ALA A   1       2.000   2.000   3.000  1.00  0.00           C\n" +
  "ATOM      3  CA  GLY A   2       3.000   2.000   3.000  1.00  0.00           C\n" +
  "ATOM      4  CB  GLY A   2       4.000   2.000   3.000  1.00  0.00           C\n" +
  "END\n"
}

///|
fn p03_array() -> @src.AtomArray {
  @src.load_structure(p03_pdb(), format="pdb") catch {
    _ => abort("valid PDB should parse")
  }
}

///|
test "p0_3_positions" {
  let array = p03_array()
  assert_eq(array.get_residue_positions([1]), [0, 1])
  assert_eq(array.get_residue_positions([2]), [2, 3])
  assert_eq(array.get_chain_positions(['A']), [0, 1, 2, 3])
  assert_eq(array.get_chain_positions(['B']), [])
  let residue_positions = array.get_all_residue_positions()
  assert_eq(residue_positions.length(), 2)
  assert_eq(residue_positions[1], [2, 3])
  let chain_positions = array.get_all_chain_positions()
  assert_eq(chain_positions.length(), 1)
  assert_eq(chain_positions[0].length(), 4)
  assert_eq(array.get_residue_starts_for([2]), [2])
  assert_eq(array.get_chain_starts_for(['A']), [0])
}

///|
test "p0_3_checks" {
  let array = p03_array()
  let duplicated = array.concatenate(array)
  let groups = duplicated.check_duplicate_atoms()
  assert_eq(groups.length(), 4)
  for group in groups {
    assert_eq(group.length(), 2)
  }
  let box = @src.BiotiteBox::from_unitcell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0)
  assert_eq(array.check_in_box(box), [])
  array.set_annotation_int("atom_id", [1, 2, 3, 4])
  assert_eq(array.check_atom_id_continuity(), [])
  array.set_annotation_int("atom_id", [1, 3, 4, 5])
  assert_eq(array.check_atom_id_continuity(), [(1, 3)])
  let linear = array.set_bonds(
    @src.BondList::new(n_atoms=4)
    .add(0, 1, bond_type=@src.bond_type_single())
    .add(1, 2, bond_type=@src.bond_type_single()),
  )
  ignore(linear)
  assert_true(array.check_linear_continuity())
  array.set_bonds(
    @src.BondList::new(n_atoms=4)
    .add(0, 1, bond_type=@src.bond_type_single())
    .add(1, 2, bond_type=@src.bond_type_single())
    .add(0, 2, bond_type=@src.bond_type_single()),
  )
  assert_false(array.check_linear_continuity())
}

///|
test "p0_3_stack_filter_and_concatenate" {
  let array = p03_array()
  array.set_annotation_str("entity_id", ["1", "1", "1", "1"])
  array.set_bonds(
    @src.BondList::new(n_atoms=4).add(0, 1, bond_type=@src.bond_type_single()),
  )
  let stack = array.stack()
  let filtered = stack.filter([true, false, true, false])
  assert_eq(filtered.n_models(), 1)
  assert_eq(filtered.len(), 2)
  assert_eq(filtered.get_residue_positions([1]), [0])
  assert_eq(filtered.get_residue_positions([2]), [1])
  assert_eq(filtered.get_bonds().len(), 0)
  let combined = stack.concatenate(stack)
  assert_eq(combined.n_models(), 1)
  assert_eq(combined.len(), 8)
  assert_eq(combined.get_bonds().len(), 2)
  assert_eq(combined.get_model(0).len(), 8)
}
