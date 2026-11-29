///|
/// Tests for Biotite-style PDB semantic helpers.

///|
fn pdb_semantics_sample() -> String {
  "HEADER    TEST                                    01-JAN-00\n" +
  "CRYST1   50.000   50.000   50.000  90.00  90.00  90.00 P 1           1\n" +
  "REMARK 350 BIOMOLECULE: 1\n" +
  "REMARK 350   BIOMT1   1  1.000000  0.000000  0.000000        0.00000\n" +
  "REMARK 350   BIOMT2   1  0.000000  1.000000  0.000000        0.00000\n" +
  "REMARK 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000\n" +
  "REMARK 350   BIOMT1   2 -1.000000  0.000000  0.000000        0.50000\n" +
  "REMARK 350   BIOMT2   2  0.000000 -1.000000  0.000000        0.50000\n" +
  "REMARK 350   BIOMT3   2  0.000000  0.000000  1.000000        0.00000\n" +
  "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C\n" +
  "ATOM      2  CB  ALA A   1       4.000   5.000   6.000  1.00  0.00           C\n" +
  "END\n"
}

///|
test "pdb_semantics_model_count" {
  assert_eq(@src.pdb_get_model_count(pdb_semantics_sample()), 1)
  let two_models = "MODEL        1\nATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nENDMDL\nMODEL        2\nATOM      1  CA  ALA A   1       1.000   0.000   0.000  1.00  0.00           C\nENDMDL\n"
  assert_eq(@src.pdb_get_model_count(two_models), 2)
}

///|
test "pdb_semantics_unit_cell" {
  match @src.pdb_get_unit_cell(pdb_semantics_sample()) {
    Some(box) =>
      assert_true(@moonbit.assert_num_close(box.volume(), 125000.0, 1.0e-6))
    None => fail("CRYST1 should be parsed")
  }
  match @src.pdb_get_unit_cell("ATOM\n") {
    Some(_) => fail("absent CRYST1 should return None")
    None => ()
  }
}

///|
test "pdb_semantics_list_assemblies" {
  let ids = @src.pdb_list_assemblies(pdb_semantics_sample())
  assert_eq(ids.length(), 1)
  assert_eq(ids[0], "1")
  assert_eq(@src.pdb_assembly_count(pdb_semantics_sample()), 1)
}

///|
test "pdb_semantics_get_assembly" {
  let assembly = @src.pdb_get_assembly(pdb_semantics_sample()) catch {
    _ => abort("valid REMARK 350 assembly should be generated")
  }
  assert_eq(assembly.len(), 4)
  assert_true(@moonbit.assert_num_close(assembly.get_coord(0).x, 1.0, 1.0e-6))
  assert_true(@moonbit.assert_num_close(assembly.get_coord(2).x, 24.0, 1.0e-6))
  assert_true(@moonbit.assert_num_close(assembly.get_coord(2).y, 23.0, 1.0e-6))
  assert_true(@moonbit.assert_num_close(assembly.get_coord(2).z, 3.0, 1.0e-6))
}

///|
test "pdb_semantics_get_sequence" {
  let sequences = @src.pdb_get_sequence(pdb_semantics_sample())
  assert_eq(sequences.get("A"), Some("A"))
}
