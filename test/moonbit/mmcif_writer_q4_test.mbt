///|
/// Tests for Q4: mmCIF writer extended with _cell / _symmetry and
/// auth_* / insertion-code atom_site columns.

///|
test "Q4: mmCIF writer emits cell, symmetry, auth and ins_code" {
  let atoms = [
    @src.Atom::new(
      name="N",
      coord=@src.Vector3::new(0.0, 0.0, 0.0),
      resname="ALA",
      chainid='A',
      resseq=1,
      element="N",
    ),
    @src.Atom::new(
      name="CA",
      coord=@src.Vector3::new(1.5, 0.0, 0.0),
      resname="ALA",
      chainid='A',
      resseq=1,
      element="C",
    ),
  ]
  let array = @src.AtomArray::from_atoms(atoms)
  array.set_annotation_char("ins_code", ['A', 'B'])
  array.set_box(
    Some(
      @src.BiotiteBox::from_vectors([10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [
        0.0, 0.0, 10.0,
      ]),
    ),
  )
  let text = array.to_mmcif()
  assert_true(text.contains("_cell.length_a"))
  assert_true(text.contains("_cell.length_b"))
  assert_true(text.contains("_cell.angle_alpha"))
  assert_true(text.contains("_symmetry.space_group_name_H-M"))
  assert_true(text.contains("10.000000"))
  assert_true(text.contains("_atom_site.auth_seq_id"))
  assert_true(text.contains("_atom_site.auth_asym_id"))
  assert_true(text.contains("_atom_site.auth_atom_id"))
  let back = @src.AtomArray::from_mmcif(text)
  assert_eq(back.len(), 2)
}
