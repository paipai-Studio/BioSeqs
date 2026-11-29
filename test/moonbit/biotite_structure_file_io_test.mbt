///|
fn biotite_struct_io_pdb() -> String {
  "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C\n" +
  "ATOM      2  CB  ALA A   1       4.000   5.000   6.000  1.00  0.00           C\n" +
  "END\n"
}

///|
fn biotite_struct_io_gro() -> String {
  "TITLE\n" +
  "2\n" +
  "    1ALA     CA    1   0.100   0.200   0.300\n" +
  "    1ALA     CB    2   0.400   0.500   0.600\n"
}

///|
fn biotite_struct_io_sdf() -> String {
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
test "biotite_pdb_file_read_and_write" {
  let file = @src.PDBFile::from_text(biotite_struct_io_pdb())
  assert_eq(file.get_model_count(), 1)
  let array = file.get_structure() catch {
    _ => abort("valid PDB should parse")
  }
  assert_eq(array.len(), 2)
  assert_eq(array.get_res_name(0), "ALA")
  assert_eq(file.get_sequence().get("A"), Some("A"))
  file.set_structure(array)
  let reparsed = @src.PDBFile::from_text(file.to_text())
  let array2 = reparsed.get_structure() catch {
    _ => abort("written PDB should parse")
  }
  assert_eq(array2.len(), 2)
  assert_true(@moonbit.assert_num_close(array2.get_coord(1).x, 4.0, 1.0e-6))
}

///|
test "biotite_cif_file_read_and_write" {
  let file = @src.CIFFile::from_text(@src.sample_mmcif_content())
  let array = file.get_structure()
  assert_eq(array.len(), 6)
  assert_eq(file.get_block().name, "1ABC")
  file.set_structure(array)
  let reparsed = @src.CIFFile::from_text(file.to_text())
  assert_eq(reparsed.get_structure().len(), 6)
}

///|
test "biotite_binary_cif_file_read" {
  let file = @src.BinaryCIFFile::from_bytes(@src.binary_cif_sample_bytes()) catch {
    _ => abort("valid BinaryCIF should parse")
  }
  assert_true(file.num_blocks() > 0)
  let array = file.get_structure() catch {
    _ => abort("BinaryCIF structure conversion should succeed")
  }
  assert_true(array.len() > 0)
  assert_true(file.to_bytes().length() > 0)
}

///|
test "biotite_gro_file_roundtrip" {
  let file = @src.GROFile::from_text(biotite_struct_io_gro())
  let array = file.get_structure()
  assert_eq(array.len(), 2)
  assert_true(@moonbit.assert_num_close(array.get_coord(0).x, 1.0, 1.0e-9))
  file.set_structure(array)
  let reparsed = @src.GROFile::from_text(file.to_text())
  let array2 = reparsed.get_structure()
  assert_eq(array2.len(), 2)
  assert_true(@moonbit.assert_num_close(array2.get_coord(1).x, 4.0, 1.0e-2))
}

///|
test "biotite_mol_file_roundtrip" {
  let file = @src.MOLFile::from_text(biotite_struct_io_sdf()) catch {
    _ => abort("valid MOL should parse")
  }
  let array = file.get_structure()
  assert_eq(array.len(), 2)
  file.set_structure(array, name="test")
  let reparsed = @src.MOLFile::from_text(file.to_text()) catch {
    _ => abort("written MOL should parse")
  }
  assert_eq(reparsed.get_structure().len(), 2)
}

///|
test "biotite_sdf_file_read" {
  let text = biotite_struct_io_sdf() + biotite_struct_io_sdf()
  let file = @src.SDFile::from_text(text)
  assert_eq(file.len(), 2)
  let second = file.get_structure(index=1) catch {
    _ => abort("SDF record should convert")
  }
  assert_eq(second.len(), 2)
  let array = file.get_structure() catch { _ => abort("SDF should convert") }
  file.set_structure(array, name="rebuilt") catch {
    _ => abort("SDF writing should succeed")
  }
  assert_eq(file.len(), 1)
  assert_true(file.to_text().contains("rebuilt"))
}

///|
test "biotite_pdbqt_file_roundtrip" {
  let text = "ATOM      1  N   ALA A   1       0.000   0.000   0.000  0.000  N\n" +
    "ATOM      2  CA  ALA A   1       1.500   0.000   0.000  0.000  C\nEND\n"
  let file = @src.PDBQTFile::from_text(text)
  let array = file.get_structure()
  assert_eq(array.len(), 2)
  file.set_structure(array)
  let reparsed = @src.PDBQTFile::from_text(file.to_text())
  assert_eq(reparsed.get_structure().len(), 2)
}

///|
test "biotite_pqr_file_roundtrip" {
  let text = "ATOM      1  N   ALA A   1      -0.415   7.123  12.345  -0.415700  14.0100\n" +
    "ATOM      2  CA  ALA A   1       0.021   8.234  11.111   0.021300  12.0110\n"
  let file = @src.PQRFile::from_text(text) catch {
    _ => abort("valid PQR should parse")
  }
  let array = file.get_structure() catch {
    _ => abort("PQR parse should succeed")
  }
  assert_eq(array.len(), 2)
  file.set_structure(array)
  let reparsed = @src.PQRFile::from_text(file.to_text()) catch {
    _ => abort("written PQR should parse")
  }
  assert_eq(reparsed.get_structure().len(), 2)
}

///|
test "biotite_structure_format_detection" {
  assert_eq(
    @src.biotite_detect_structure_format(biotite_struct_io_pdb()),
    "pdb",
  )
  assert_eq(
    @src.biotite_detect_structure_format(@src.sample_mmcif_content()),
    "cif",
  )
  assert_eq(
    @src.biotite_detect_structure_format(biotite_struct_io_gro()),
    "gro",
  )
  assert_eq(
    @src.biotite_detect_structure_format(biotite_struct_io_sdf()),
    "sdf",
  )
  let array = @src.load_structure_auto(biotite_struct_io_pdb()) catch {
    _ => abort("auto-detected PDB should load")
  }
  assert_eq(array.len(), 2)
}
