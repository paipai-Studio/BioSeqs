///|
/// Tests for the P1-22 PDB CONECT connectivity batch.

///|
let conect_pdb : String = "ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 12.79           N\n" +
  "ATOM      2  CA  ALA A   1      10.200   6.900  -6.000  1.00 13.00           C\n" +
  "ATOM      3  N   GLY A   2      12.000   7.000  -5.000  1.00 14.00           N\n" +
  "ATOM      4  CA  GLY A   2      13.000   7.500  -4.000  1.00 14.00           C\n" +
  "CONECT    1    2\n" +
  "CONECT    2    1\n" +
  "CONECT    3    4\n" +
  "CONECT    4    3\n" +
  "END\n"

///|
let plain_pdb : String = "ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 12.79           N\n" +
  "ATOM      2  CA  ALA A   1      10.200   6.900  -6.000  1.00 13.00           C\n" +
  "END\n"

///|
test "p1_22_parse_conect_into_bond_list" {
  let structure = @src.parse_pdb(conect_pdb)
  let bonds = structure.get_bonds()
  assert_eq(bonds.len(), 2)
  assert_eq(bonds.get_neighbors(0), [1])
  assert_eq(bonds.get_neighbors(3), [2])
  assert_true(bonds.are_bonded(2, 3))
  assert_false(bonds.are_bonded(0, 2))
}

///|
test "p1_22_duplicate_conect_is_deduplicated" {
  let structure = @src.parse_pdb(conect_pdb)
  assert_eq(structure.get_bonds().len(), 2)
}

///|
test "p1_22_write_pdb_emits_conect_and_roundtrips" {
  let structure = @src.parse_pdb(conect_pdb)
  let text = @src.write_pdb(structure)
  assert_true(text.contains("CONECT"))
  let back = @src.parse_pdb(text)
  assert_eq(back.get_bonds().len(), 2)
  assert_true(back.get_bonds().are_bonded(0, 1))
}

///|
test "p1_22_absent_conect_keeps_empty_bonds" {
  let structure = @src.parse_pdb(plain_pdb)
  assert_eq(structure.get_bonds().len(), 0)
  assert_false(@src.write_pdb(structure).contains("CONECT"))
}

///|
test "p1_22_atom_array_prefers_conect" {
  let array = @src.AtomArray::from_pdb_text(conect_pdb)
  assert_eq(array.len(), 4)
  assert_eq(array.bonds.len(), 2)
  assert_true(array.bonds.are_bonded(0, 1))
}
