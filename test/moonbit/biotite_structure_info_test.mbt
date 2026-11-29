///|
/// Tests for Biotite-style structure.info helpers.

///|
test "biotite_info_residue_names" {
  let amino = @src.amino_acid_names()
  assert_true(amino.contains("ALA"))
  assert_true(amino.contains("TRP"))
  assert_eq(amino.length(), 25)
  let nucleotides = @src.nucleotide_names()
  assert_true(nucleotides.contains("DA"))
  assert_true(nucleotides.contains("U"))
  assert_eq(nucleotides.length(), 8)
  assert_true(@src.all_residues().contains("HEM"))
  assert_true(@src.ion_names().contains("ZN"))
  assert_eq(@src.carbohydrate_names().length(), 0)
}

///|
test "biotite_info_residue_metadata" {
  assert_eq(@src.full_name("ALA"), "ALANINE")
  assert_eq(@src.one_letter_code("ALA"), "A")
  assert_eq(@src.link_type("ALA"), "L-peptide linking")
  assert_eq(@src.link_type("DA"), "DNA linking")
  assert_eq(@src.full_name("XXX"), "")
  match @src.residue("ALA") {
    Some(entry) => assert_eq(entry.id, "ALA")
    None => fail("ALA should be in the CCD table")
  }
  match @src.residue("XXX") {
    Some(_) => fail("unknown residue should return None")
    None => ()
  }
}

///|
test "biotite_info_atomic_properties" {
  assert_true(@moonbit.assert_num_close(@src.mass("C"), 12.011, 1.0e-9))
  assert_true(@moonbit.assert_num_close(@src.mass("O"), 15.999, 1.0e-9))
  let ms = @src.masses(["C", "O"])
  assert_eq(ms.length(), 2)
  assert_true(@moonbit.assert_num_close(ms[0], 12.011, 1.0e-9))
  assert_eq(@src.atomic_number("C"), 6)
  assert_eq(@src.atomic_number("ZN"), 30)
  assert_eq(@src.atomic_number("XX"), 0)
  assert_true(@src.vdw_radius_single("C") > 0.0)
  assert_true(
    @moonbit.assert_num_close(@src.vdw_radius_protor("C"), 1.70, 1.0e-9),
  )
}

///|
test "biotite_info_bonds_in_residue" {
  let bonds = @src.bonds_in_residue("ALA")
  assert_true(bonds.contains(("N", "CA")))
  assert_true(bonds.contains(("CA", "C")))
  assert_true(bonds.contains(("CA", "CB")))
  assert_true(bonds.contains(("C", "O")))
  assert_eq(@src.bonds_in_residue("XXX").length(), 0)
}

///|
test "biotite_info_from_template" {
  let template = @src.from_template("ALA") catch {
    _ => abort("ALA template should exist")
  }
  assert_eq(template.len(), 6)
  assert_eq(template.get_name(0), "N")
  assert_eq(template.get_res_name(0), "ALA")
  assert_eq(template.get_coord(0).x, 0.0)
}

///|
test "biotite_info_standardize_order" {
  let atoms : Array[@src.Atom] = [
    @src.Atom::new(
      name="CB",
      coord=@src.Vector3::new(0.0, 0.0, 0.0),
      resname="ALA",
    ),
    @src.Atom::new(
      name="N",
      coord=@src.Vector3::new(0.0, 0.0, 0.0),
      resname="ALA",
    ),
    @src.Atom::new(
      name="CA",
      coord=@src.Vector3::new(0.0, 0.0, 0.0),
      resname="ALA",
    ),
    @src.Atom::new(
      name="C",
      coord=@src.Vector3::new(0.0, 0.0, 0.0),
      resname="ALA",
    ),
  ]
  let arr = @src.AtomArray::from_atoms(atoms)
  let ordered = arr.standardize_order()
  assert_eq(ordered.get_name(0), "N")
  assert_eq(ordered.get_name(1), "CA")
  assert_eq(ordered.get_name(2), "C")
  assert_eq(ordered.get_name(3), "CB")
}
