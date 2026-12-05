///|
/// Tests for the Biotite-style unified I/O, geometry and alignment helpers.

///|
fn bio_io_test_pdb() -> String {
  "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\n" +
  "ATOM      2  CB  ALA A   1       1.000   0.000   0.000  1.00  0.00           C\n" +
  "END\n"
}

///|
test "biotite_io_load_pdb" {
  let arr = @src.load_structure(bio_io_test_pdb(), format="pdb") catch {
    _ => abort("valid PDB text should parse")
  }
  assert_eq(arr.len(), 2)
  assert_eq(arr.get_res_name(0), "ALA")
  assert_eq(arr.get_name(0), "CA")
}

///|
test "biotite_io_pdb_roundtrip" {
  let arr = @src.load_structure(bio_io_test_pdb(), format="pdb") catch {
    _ => abort("valid PDB text should parse")
  }
  let out = @src.save_structure(arr, format="pdb") catch {
    _ => abort("PDB writing should succeed")
  }
  let arr2 = @src.load_structure(out, format="pdb") catch {
    _ => abort("written PDB should parse")
  }
  assert_eq(arr2.len(), 2)
  assert_true(@moonbit.assert_num_close(arr2.get_coord(1).x, 1.0, 1.0e-6))
}

///|
test "biotite_io_load_gro" {
  let text = "TITLE\n2\n    1ALA  CA        1   0.000   0.000   0.000\n    2ALA  CB       2   0.150   0.000   0.000\n1.00000 0.00000 0.00000 0.00000 1.00000 0.00000 0.00000 0.00000 1.00000\n"
  let arr = @src.load_structure(text, format="gro") catch {
    _ => abort("valid GRO text should parse")
  }
  assert_eq(arr.len(), 2)
  assert_true(@moonbit.assert_num_close(arr.get_coord(1).x, 1.5, 1.0e-9))
}

///|
test "biotite_io_load_pdbqt" {
  let text = "ATOM      1  N   ALA A   1       0.000   0.000   0.000  0.000  N\n" +
    "ATOM      2  CA  ALA A   1       1.500   0.000   0.000  0.000  C\nEND\n"
  let arr = @src.load_structure(text, format="pdbqt") catch {
    _ => abort("valid PDBQT text should parse")
  }
  assert_eq(arr.len(), 2)
  assert_eq(arr.get_name(0), "N")
  assert_eq(arr.get_res_name(0), "ALA")
}

///|
test "biotite_io_load_pqr" {
  let text = "ATOM      1  N   ALA A   1      -0.415   7.123  12.345  -0.415700  14.0100\n" +
    "ATOM      2  CA  ALA A   1       0.021   8.234  11.111   0.021300  12.0110\n"
  let arr = @src.load_structure(text, format="pqr") catch {
    _ => abort("valid PQR text should parse")
  }
  assert_eq(arr.len(), 2)
  assert_true(@moonbit.assert_num_close(arr.get_coord(0).y, 7.123, 1.0e-9))
}

///|
test "biotite_io_load_mmcif" {
  let arr = @src.load_structure(@src.sample_mmcif_content(), format="cif") catch {
    _ => abort("valid mmCIF text should parse")
  }
  assert_eq(arr.len(), 6)
  assert_eq(arr.get_res_name(0), "MET")
}

///|
test "biotite_io_stack_single_model" {
  let stack = @src.load_structure_stack(bio_io_test_pdb(), format="pdb") catch {
    _ => abort("valid PDB text should parse")
  }
  assert_eq(stack.n_models(), 1)
  assert_eq(stack.len(), 2)
}

///|
test "biotite_geometry_centroid_translate" {
  let arr = @src.load_structure(bio_io_test_pdb(), format="pdb") catch {
    _ => abort("valid PDB text should parse")
  }
  let centroid = arr.centroid()
  assert_true(@moonbit.assert_num_close(centroid.x, 0.5, 1.0e-9))
  assert_true(@moonbit.assert_num_close(centroid.y, 0.0, 1.0e-9))
  let moved = arr.translate(@src.Vector3::new(1.0, 2.0, 3.0))
  assert_true(@moonbit.assert_num_close(moved.get_coord(0).x, 1.0, 1.0e-9))
  assert_true(@moonbit.assert_num_close(moved.get_coord(0).y, 2.0, 1.0e-9))
  assert_true(@moonbit.assert_num_close(moved.get_coord(0).z, 3.0, 1.0e-9))
}

///|
test "biotite_geometry_rotate_about_axis" {
  let arr = @src.load_structure(bio_io_test_pdb(), format="pdb") catch {
    _ => abort("valid PDB text should parse")
  }
  let rotated = arr.rotate_about_axis(@src.Vector3::unit_z(), @math.PI / 2.0)
  assert_true(@moonbit.assert_num_close(rotated.get_coord(0).x, 0.0, 1.0e-9))
  assert_true(@moonbit.assert_num_close(rotated.get_coord(0).y, 0.0, 1.0e-9))
}

///|
test "biotite_geometry_index_distance_and_displacement" {
  let arr = @src.load_structure(bio_io_test_pdb(), format="pdb") catch {
    _ => abort("valid PDB text should parse")
  }
  match arr.index_distance(0, 1) {
    Some(d) => assert_true(@moonbit.assert_num_close(d, 1.0, 1.0e-9))
    None => fail("distance should be defined")
  }
  let moved = arr.translate(@src.Vector3::new(0.0, 0.0, 1.0))
  match arr.index_displacement(moved, 0) {
    Some(v) => assert_true(@moonbit.assert_num_close(v.z, 1.0, 1.0e-9))
    None => fail("displacement should be defined")
  }
}

///|
test "biotite_geometry_residue_wise" {
  let arr = @src.load_structure(bio_io_test_pdb(), format="pdb") catch {
    _ => abort("valid PDB text should parse")
  }
  assert_eq(arr.residue_iter().length(), 1)
  assert_eq(arr.chain_iter().length(), 1)
  let spread = arr.spread_residue_wise([2.0])
  assert_eq(spread.length(), 2)
  assert_eq(spread[0], 2.0)
  assert_eq(spread[1], 2.0)
  let per_residue = arr.apply_residue_wise(fn(residue) {
    residue.len().to_double()
  })
  assert_eq(per_residue.length(), 1)
  assert_eq(per_residue[0], 2.0)
}

///|
test "biotite_alignment_identity" {
  let id = @src.alignment_identity("ACGT", "AC-T")
  assert_true(@moonbit.assert_num_close(id, 0.75, 1.0e-9))
  let matrix = @src.alignment_identity_matrix(["ACGT", "AC-T"])
  assert_eq(matrix.length(), 2)
  assert_true(@moonbit.assert_num_close(matrix[0][1], 0.75, 1.0e-9))
  assert_true(@moonbit.assert_num_close(matrix[1][0], 0.75, 1.0e-9))
  assert_eq(matrix[0][0], 1.0)
}

///|
test "biotite_alignment_find_subsequence_and_symbol" {
  let positions = @src.find_subsequence("AAAA", "AA")
  assert_eq(positions.length(), 3)
  assert_eq(positions[0], 0)
  assert_eq(positions[1], 1)
  assert_eq(positions[2], 2)
  let syms = @src.find_symbol("ACGTAC", 'A')
  assert_eq(syms.length(), 2)
  assert_eq(@src.find_symbol_first("ACGTAC", 'A'), Some(0))
  assert_eq(@src.find_symbol_last("ACGTAC", 'A'), Some(4))
  assert_eq(@src.find_symbol_first("ACGT", 'T'), Some(3))
}

///|
test "biotite_alignment_cigar_roundtrip" {
  let cigar = @src.write_alignment_to_cigar("ACGT", "AC-T")
  let (ref2, query2) = @src.read_alignment_from_cigar(cigar, "ACGT", "ACT")
  assert_eq(ref2, "ACGT")
  assert_eq(query2, "AC-T")
}
