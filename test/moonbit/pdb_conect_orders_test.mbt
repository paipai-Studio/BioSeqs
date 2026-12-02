///|
/// Tests for PDB CONECT bond-order preservation (single/double/triple).

///|
fn pdb_conect_fixture() -> String {
  "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\nATOM      2  C   ALA A   1       1.000   0.000   0.000  1.00  0.00           C\nATOM      3  O   ALA A   1       2.000   0.000   0.000  1.00  0.00           O\nATOM      4  H   ALA A   1       3.000   0.000   0.000  1.00  0.00           H\nCONECT    1    2\nCONECT    1    3\nCONECT    1    3\nCONECT    1    4\nCONECT    1    4\nCONECT    1    4\nEND\n"
}

///|
test "parse_pdb: CONECT repetition encodes bond order" {
  let structure = @src.parse_pdb(pdb_conect_fixture())
  assert_eq(structure.bonds.len(), 3)
  assert_eq(structure.bonds.get_bond_type(0, 1).unwrap().to_string(), "SINGLE")
  assert_eq(structure.bonds.get_bond_type(0, 2).unwrap().to_string(), "DOUBLE")
  assert_eq(structure.bonds.get_bond_type(0, 3).unwrap().to_string(), "TRIPLE")
}

///|
test "write_pdb: CONECT bond order round-trips" {
  let structure = @src.parse_pdb(pdb_conect_fixture())
  let written = @src.write_pdb(structure)
  assert_true(written.contains("CONECT    1    4"))
  let back = @src.parse_pdb(written)
  assert_eq(back.bonds.len(), 3)
  assert_eq(back.bonds.get_bond_type(0, 1).unwrap().to_string(), "SINGLE")
  assert_eq(back.bonds.get_bond_type(0, 2).unwrap().to_string(), "DOUBLE")
  assert_eq(back.bonds.get_bond_type(0, 3).unwrap().to_string(), "TRIPLE")
}

///|
test "parse_pdb: bidirectional CONECT does not double bond order" {
  let text = "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\nATOM      2  C   ALA A   1       1.000   0.000   0.000  1.00  0.00           C\nCONECT    1    2\nCONECT    2    1\nEND\n"
  let structure = @src.parse_pdb(text)
  assert_eq(structure.bonds.len(), 1)
  assert_eq(structure.bonds.get_bond_type(0, 1).unwrap().to_string(), "SINGLE")
}
