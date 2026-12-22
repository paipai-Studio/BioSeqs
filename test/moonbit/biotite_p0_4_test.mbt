///|
fn p04_cif_multi_model() -> String {
  "data_TEST\n" +
  "_cell.length_a 10.0\n" +
  "_cell.length_b 10.0\n" +
  "_cell.length_c 10.0\n" +
  "_cell.angle_alpha 90.0\n" +
  "_cell.angle_beta 90.0\n" +
  "_cell.angle_gamma 90.0\n" +
  "loop_\n" +
  "_atom_site.group_PDB\n" +
  "_atom_site.id\n" +
  "_atom_site.type_symbol\n" +
  "_atom_site.label_atom_id\n" +
  "_atom_site.label_comp_id\n" +
  "_atom_site.label_asym_id\n" +
  "_atom_site.auth_seq_id\n" +
  "_atom_site.Cartn_x\n" +
  "_atom_site.Cartn_y\n" +
  "_atom_site.Cartn_z\n" +
  "_atom_site.occupancy\n" +
  "_atom_site.B_iso_or_equiv\n" +
  "_atom_site.pdbx_PDB_model_num\n" +
  "ATOM 1 C CA ALA A 1 0.0 0.0 0.0 1.0 0.0 1\n" +
  "ATOM 2 C CA ALA A 1 1.0 0.0 0.0 1.0 0.0 2\n"
}

///|
fn p04_ccd() -> String {
  "data_TEST\n" +
  "_chem_comp.id TEST\n" +
  "_chem_comp.name \"Test ligand\"\n" +
  "_chem_comp.type \"NON-POLYMER\"\n" +
  "_chem_comp.formula \"C O\"\n" +
  "loop_\n" +
  "_chem_comp_atom.comp_id\n" +
  "_chem_comp_atom.atom_id\n" +
  "_chem_comp_atom.type_symbol\n" +
  "_chem_comp_atom.charge\n" +
  "_chem_comp_atom.leaving_atom_flag\n" +
  "_chem_comp_atom.aromatic_flag\n" +
  "_chem_comp_atom.pdbx_model_Cartn_x_ideal\n" +
  "_chem_comp_atom.pdbx_model_Cartn_y_ideal\n" +
  "_chem_comp_atom.pdbx_model_Cartn_z_ideal\n" +
  "TEST C1 C 0 N N 0.0 0.0 0.0\n" +
  "TEST O1 O -1 N N 1.2 0.0 0.0\n" +
  "loop_\n" +
  "_chem_comp_bond.comp_id\n" +
  "_chem_comp_bond.atom_id_1\n" +
  "_chem_comp_bond.atom_id_2\n" +
  "_chem_comp_bond.value_order\n" +
  "_chem_comp_bond.aromatic_flag\n" +
  "TEST C1 O1 DOUB N\n"
}

///|
fn p04_genbank() -> String {
  "LOCUS       TEST               6 bp    DNA     linear   PRI 01-JAN-2000\n" +
  "DEFINITION  Test sequence.\n" +
  "ACCESSION   TEST\n" +
  "VERSION     TEST.1\n" +
  "FEATURES             Location/Qualifiers\n" +
  "     source          1..6\n" +
  "                     /organism=\"synthetic\"\n" +
  "ORIGIN\n" +
  "        1 acgtac\n" +
  "//\n"
}

///|
test "p0_4_cif_multi_model_and_cell" {
  let file = @src.CIFFile::from_text(p04_cif_multi_model())
  let stack = file.get_structure_stack() catch {
    _ => abort("stack should parse")
  }
  assert_eq(stack.n_models(), 2)
  let model0 = file.get_structure(model=0)
  let model1 = file.get_structure(model=1)
  assert_eq(model0.len(), 1)
  assert_true(@moonbit.assert_num_close(model0.get_coord(0).x, 0.0, 1.0e-9))
  assert_true(@moonbit.assert_num_close(model1.get_coord(0).x, 1.0, 1.0e-9))
  match file.get_unit_cell() {
    Some(box) =>
      assert_true(@moonbit.assert_num_close(box.volume(), 1000.0, 1.0e-6))
    None => fail("cell should parse")
  }
}

///|
test "p0_4_ccd_template" {
  let array = @src.AtomArray::from_ccd_mmcif(p04_ccd())
  match array {
    Some(value) => {
      assert_eq(value.len(), 2)
      assert_eq(value.get_bonds().len(), 1)
      assert_true(@moonbit.assert_num_close(value.get_coord(1).x, 1.2, 1.0e-9))
      assert_eq(
        value.get_bonds().get_bonds()[0].bond_type.to_string(),
        "DOUBLE",
      )
    }
    None => fail("CCD template should exist")
  }
  let entry = match @src.ccd_parse_mmcif(p04_ccd()) {
    Some(value) => value
    None => abort("CCD entry should parse")
  }
  let zero = @src.AtomArray::from_ccd_entry(entry)
  assert_eq(zero.len(), 2)
  assert_eq(zero.get_bonds().len(), 1)
}

///|
test "p0_4_genbank_set_annotation" {
  let file = @src.GenBankFile::from_text(p04_genbank())
  let annotation = file.get_annotation()
  assert_eq(annotation.features.length(), 1)
  file.set_annotation(annotation)
  assert_true(file.to_text().contains("FEATURES"))
  assert_true(file.to_text().contains("/organism=\"synthetic\""))
  let reparsed = @src.GenBankFile::from_text(file.to_text())
  assert_eq(reparsed.get_annotation().features.length(), 1)
  match file.get_record() {
    Some(record) => assert_eq(record.sequence(), "ACGTAC")
    None => fail("GenBank record should exist")
  }
}

///|
test "p0_4_aromatic_ring_and_stacking" {
  let atoms : Array[@src.SdfAtom] = Array(capacity=13)
  let bonds : Array[@src.SdfBond] = Array(capacity=12)
  for i = 0; i < 6; i = i + 1 {
    let angle = 60.0 * i.to_double() * 3.141592653589793 / 180.0
    atoms.push(
      @src.SdfAtom::new(
        "C",
        1.4 * @math.cos(angle),
        1.4 * @math.sin(angle),
        0.0,
        0,
      ),
    )
    bonds.push(@src.SdfBond::new(i, (i + 1) % 6, 4))
  }
  for i = 0; i < 6; i = i + 1 {
    let angle = 60.0 * i.to_double() * 3.141592653589793 / 180.0
    atoms.push(
      @src.SdfAtom::new(
        "C",
        1.4 * @math.cos(angle),
        1.4 * @math.sin(angle),
        3.5,
        0,
      ),
    )
    bonds.push(@src.SdfBond::new(6 + i, 6 + (i + 1) % 6, 4))
  }
  atoms.push(@src.SdfAtom::new("N", 0.0, 0.0, 7.0, 1))
  let array = @src.AtomArray::from_sdf_molecule(
    @src.SdfMolecule::new("stack", atoms, bonds),
  )
  let rings = array.find_aromatic_rings()
  assert_eq(rings.length(), 2)
  let stacks = array.find_stacking_interactions()
  assert_eq(stacks.length(), 1)
  assert_eq(stacks[0].stacking_type, @src.BiotiteRingPiStacking::Parallel)
  // charge 注解由 SDF 导入路径写入（int 轨道），缺失时官方
  // BadStructureError 对应教学版 None
  let cations = array.find_pi_cation_interactions().unwrap()
  assert_eq(cations.length(), 1)
  assert_eq(cations[0].atom_index, 12)
}
