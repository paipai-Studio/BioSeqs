///|
fn biotite_atom_model_pdb() -> String {
  "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C\n" +
  "ATOM      2  CB  ALA A   1       4.000   5.000   6.000  1.00  0.00           C\n" +
  "END\n"
}

///|
test "biotite_atom_model_annotations" {
  let array = @src.load_structure(biotite_atom_model_pdb(), format="pdb") catch {
    _ => abort("valid PDB should parse")
  }
  array.set_annotation_str("entity_id", ["1", "1"])
  array.set_annotation_float("partial_charge", [0.5, -0.5])
  assert_eq(array.get_annotation_str("entity_id"), Some(["1", "1"]))
  match array.get_annotation_float("partial_charge") {
    Some(values) => {
      assert_eq(values.length(), 2)
      assert_true(@moonbit.assert_num_close(values[0], 0.5, 1.0e-9))
    }
    None => fail("float annotation should be readable")
  }
  assert_eq(array.get_annotation_int("charge"), Some([0, 0]))
  array.del_annotation("entity_id")
  assert_eq(array.get_annotation_str("entity_id"), None)
}

///|
test "biotite_atom_model_bonds_and_filter" {
  let array = @src.load_structure(biotite_atom_model_pdb(), format="pdb") catch {
    _ => abort("valid PDB should parse")
  }
  array.set_annotation_float("partial_charge", [0.5, -0.5])
  let bonds = @src.BondList::new(n_atoms=2).add(
    0,
    1,
    bond_type=@src.bond_type_double(),
  )
  array.set_bonds(bonds)
  let filtered = array.filter([true, false])
  assert_eq(filtered.len(), 1)
  assert_eq(filtered.get_bonds().len(), 0)
  match filtered.get_annotation_float("partial_charge") {
    Some(values) => {
      assert_eq(values.length(), 1)
      assert_true(@moonbit.assert_num_close(values[0], 0.5, 1.0e-9))
    }
    None => fail("filtered annotation should be preserved")
  }
  let kept_bond = array.filter([true, true])
  assert_eq(kept_bond.get_bonds().len(), 1)
}

///|
test "biotite_atom_model_copy_equal_slice" {
  let array = @src.load_structure(biotite_atom_model_pdb(), format="pdb") catch {
    _ => abort("valid PDB should parse")
  }
  array.set_annotation_str("entity_id", ["1", "1"])
  let copied = array.copy()
  assert_true(array.equal(copied))
  copied.set_annotation_str("entity_id", ["1", "2"])
  assert_false(array.equal(copied))
  let sliced = array.slice(0, 1)
  assert_eq(sliced.len(), 1)
  match sliced.get_annotation_str("entity_id") {
    Some(values) => assert_eq(values, ["1"])
    None => fail("slice should preserve annotations")
  }
}

///|
test "biotite_atom_model_repeat_stack" {
  let array = @src.load_structure(biotite_atom_model_pdb(), format="pdb") catch {
    _ => abort("valid PDB should parse")
  }
  array.set_bonds(
    @src.BondList::new(n_atoms=2).add(0, 1, bond_type=@src.bond_type_single()),
  )
  let repeated = array.repeat(2)
  assert_eq(repeated.len(), 4)
  assert_eq(repeated.get_bonds().len(), 2)
  let stack = array.stack()
  assert_eq(stack.n_models(), 1)
  assert_eq(stack.len(), 2)
  assert_eq(stack.get_model(0).len(), 2)
  let two_models = stack.append_model(array.coords)
  assert_eq(two_models.n_models(), 2)
}

///|
test "biotite_atom_model_box" {
  let array = @src.load_structure(biotite_atom_model_pdb(), format="pdb") catch {
    _ => abort("valid PDB should parse")
  }
  let box = @src.BiotiteBox::from_unitcell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0)
  array.set_box(Some(box))
  match array.get_box() {
    Some(value) =>
      assert_true(@moonbit.assert_num_close(value.volume(), 1000.0, 1.0e-6))
    None => fail("box should be preserved")
  }
  let copied = array.copy()
  assert_true(array.equal(copied))
}
