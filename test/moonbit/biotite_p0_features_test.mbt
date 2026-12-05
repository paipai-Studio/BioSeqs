///|
fn p0_pdb_sample() -> String {
  "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C\n" +
  "ATOM      2  CB  ALA A   1       4.000   5.000   6.000  1.00  0.00           C\n" +
  "END\n"
}

///|
fn p0_sdf_sample() -> String {
  let mol = @src.SdfMolecule::new(
    "test",
    [
      @src.SdfAtom::new("C", 0.0, 0.0, 0.0, 0),
      @src.SdfAtom::new("O", 1.2, 0.0, 0.0, 0),
    ],
    [@src.SdfBond::new(0, 1, 2)],
  )
  @src.sdf_to_string(mol)
}

///|
fn p0_ccd_sample() -> String {
  "data_TEST\n" +
  "_chem_comp.id TEST\n" +
  "_chem_comp.name \"Test ligand\"\n" +
  "_chem_comp.type \"NON-POLYMER\"\n" +
  "_chem_comp.formula \"C O\"\n" +
  "_chem_comp.one_letter_code X\n" +
  "loop_\n" +
  "_chem_comp_atom.comp_id\n" +
  "_chem_comp_atom.atom_id\n" +
  "_chem_comp_atom.type_symbol\n" +
  "_chem_comp_atom.charge\n" +
  "_chem_comp_atom.leaving_atom_flag\n" +
  "_chem_comp_atom.aromatic_flag\n" +
  "TEST C1 C 0 N N\n" +
  "TEST O1 O -1 N N\n" +
  "loop_\n" +
  "_chem_comp_bond.comp_id\n" +
  "_chem_comp_bond.atom_id_1\n" +
  "_chem_comp_bond.atom_id_2\n" +
  "_chem_comp_bond.value_order\n" +
  "_chem_comp_bond.aromatic_flag\n" +
  "TEST C1 O1 DOUB N\n"
}

///|
test "p0_ccd_parse_and_database" {
  let entry = match @src.ccd_parse_mmcif(p0_ccd_sample()) {
    Some(value) => value
    None => abort("valid CCD mmCIF should parse")
  }
  assert_eq(entry.id, "TEST")
  assert_eq(entry.name, "Test ligand")
  assert_eq(entry.atoms.length(), 2)
  assert_eq(entry.bonds.length(), 1)
  assert_eq(@src.ccd_get_atom_property(entry, "O1", "charge"), Some("-1"))
  assert_eq(
    @src.ccd_get_bond_property(entry, "C1", "O1", "order"),
    Some("DOUB"),
  )
  let db = @src.CcdDatabase::new()
  db.load_mmcif(p0_ccd_sample())
  assert_eq(db.len(), 1)
  match db.get("TEST") {
    Some(value) => assert_eq(value.atoms.length(), 2)
    None => fail("database should contain TEST")
  }
  assert_true(@src.get_ccd("ALA") is Some(_))
}

///|
test "p0_mol_preserves_bond_order" {
  let file = @src.MOLFile::from_text(p0_sdf_sample()) catch {
    _ => abort("valid MOL should parse")
  }
  let array = file.get_structure()
  assert_eq(array.get_bonds().len(), 1)
  let bond = array.get_bonds().get_bonds()[0]
  assert_eq(bond.bond_type.to_string(), "DOUBLE")
  let rewritten = @src.MOLFile::from_text(file.to_text()) catch {
    _ => abort("written MOL should parse")
  }
  assert_eq(rewritten.get_structure().get_bonds().len(), 1)
  assert_eq(
    rewritten.get_structure().get_bonds().get_bonds()[0].bond_type.to_string(),
    "DOUBLE",
  )
}

///|
test "p0_pqr_preserves_charge_radius" {
  let text = "ATOM      1  N   ALA A   1      -0.415   7.123  12.345  -0.415700  14.0100\n" +
    "ATOM      2  CA  ALA A   1       0.021   8.234  11.111   0.021300  12.0110\n"
  let file = @src.PQRFile::from_text(text) catch {
    _ => abort("valid PQR should parse")
  }
  let array = file.get_structure() catch {
    _ => abort("PQR parse should succeed")
  }
  match array.get_annotation_float("charge") {
    Some(values) =>
      assert_true(@moonbit.assert_num_close(values[0], -0.4157, 1.0e-9))
    None => fail("PQR charge annotation should exist")
  }
  match array.get_annotation_float("radius") {
    Some(values) =>
      assert_true(@moonbit.assert_num_close(values[0], 14.01, 1.0e-9))
    None => fail("PQR radius annotation should exist")
  }
  file.set_structure(array)
  let reread = @src.PQRFile::from_text(file.to_text()) catch {
    _ => abort("written PQR should parse")
  }
  let array2 = reread.get_structure() catch {
    _ => abort("rewritten PQR should parse")
  }
  match array2.get_annotation_float("charge") {
    Some(values) =>
      assert_true(@moonbit.assert_num_close(values[0], -0.4157, 1.0e-4))
    None => fail("rewritten PQR charge should exist")
  }
}

///|
test "p0_pdbqt_preserves_charge_type" {
  let text = "ATOM      1  N   ALA A   1       0.000   0.000   0.000  0.000  N\n" +
    "ATOM      2  CA  ALA A   1       1.500   0.000   0.000  0.000  C\nEND\n"
  let file = @src.PDBQTFile::from_text(text)
  let array = file.get_structure()
  match array.get_annotation_str("atom_type") {
    Some(values) => assert_eq(values[0], "N")
    None => fail("PDBQT atom_type annotation should exist")
  }
  file.set_structure(array)
  let reread = @src.PDBQTFile::from_text(file.to_text())
  assert_eq(reread.get_structure().len(), 2)
}

///|
test "p0_binary_cif_write_roundtrip" {
  let array = @src.load_structure(p0_pdb_sample(), format="pdb") catch {
    _ => abort("valid PDB should parse")
  }
  array.set_annotation_int("atom_id", [11, 12])
  array.set_annotation_char("ins_code", [' ', 'A'])
  let original = @src.BinaryCIFFile::from_bytes(@src.binary_cif_sample_bytes()) catch {
    _ => abort("valid BinaryCIF should parse")
  }
  original.set_structure(array)
  let bytes = original.to_bytes()
  let reread = @src.BinaryCIFFile::from_bytes(bytes) catch {
    _ => abort("written BinaryCIF should parse")
  }
  let array2 = reread.get_structure() catch {
    _ => abort("written BinaryCIF structure should convert")
  }
  assert_eq(array2.len(), 2)
  assert_eq(array2.get_name(0), "CA")
  assert_true(@moonbit.assert_num_close(array2.get_coord(0).x, 1.0, 1.0e-6))
  assert_true(@moonbit.assert_num_close(array2.get_coord(1).z, 6.0, 1.0e-6))
}

///|
test "p0_pdb_model_stack_and_box" {
  let text = "CRYST1   50.000   50.000   50.000  90.00  90.00  90.00 P 1           1\n" +
    "MODEL        1\n" +
    "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\n" +
    "ENDMDL\n" +
    "MODEL        2\n" +
    "ATOM      1  CA  ALA A   1       1.000   0.000   0.000  1.00  0.00           C\n" +
    "ENDMDL\n"
  let file = @src.PDBFile::from_text(text)
  let stack = file.get_structure_stack() catch {
    _ => abort("stack should parse")
  }
  assert_eq(stack.n_models(), 2)
  let first = file.get_structure() catch { _ => abort("model should parse") }
  match first.get_box() {
    Some(box) =>
      assert_true(@moonbit.assert_num_close(box.volume(), 125000.0, 1.0e-6))
    None => fail("CRYST1 box should be attached")
  }
}

///|
test "p0_format_detection_pqr_bcif" {
  let pqr = "ATOM      1  N   ALA A   1      -0.415   7.123  12.345  -0.415700  14.0100\n" +
    "ATOM      2  CA  ALA A   1       0.021   8.234  11.111   0.021300  12.0110\n"
  assert_eq(@src.biotite_detect_structure_format(pqr), "pqr")
  assert_eq(
    @src.biotite_detect_binary_structure_format(@src.binary_cif_sample_bytes()),
    "bcif",
  )
}
