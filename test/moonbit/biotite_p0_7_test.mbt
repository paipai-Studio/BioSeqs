///|
test "p0_7_rigid_transformation_from_alignment" {
  let mobile : Array[Double] = [
    0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0,
  ]
  let fixed : Array[Double] = [
    2.0, 3.0, 0.0, 2.0, 4.0, 0.0, 1.0, 3.0, 0.0, 1.0, 4.0, 0.0,
  ]
  let transform = @src.BiotiteRigidTransformation::from_alignment(fixed, mobile)
  let applied = transform.apply_to_coords(mobile)
  assert_eq(applied.length(), fixed.length())
  for i = 0; i < applied.length(); i = i + 1 {
    assert_true((applied[i] - fixed[i]).abs() < 1.0e-9)
  }
  assert_true(transform.rmsd(fixed, mobile) < 1.0e-9)
}

///|
test "p0_7_coplanar_superimpose_identity" {
  let atoms = [
    @src.AtomCoordinate::new(0.0, 0.0, 0.0),
    @src.AtomCoordinate::new(1.39, 0.0, 0.0),
    @src.AtomCoordinate::new(0.0, 1.39, 0.0),
    @src.AtomCoordinate::new(1.39, 1.39, 0.0),
  ]
  let (_transformed, rmsd) = @src.superimpose(atoms, atoms.copy())
  assert_true(rmsd < 1.0e-9)
}

///|
fn p07_cis_trans_array(second_sugar_x : Double) -> @src.AtomArray {
  let atoms : Array[@src.Atom] = [
    @src.Atom::new(
      name="N9",
      coord=@src.Vector3::new(0.0, 0.0, 0.0),
      resname="G",
      chainid='A',
      resseq=1,
    ),
    @src.Atom::new(
      name="C8",
      coord=@src.Vector3::new(1.0, 0.0, 0.0),
      resname="G",
      chainid='A',
      resseq=1,
    ),
    @src.Atom::new(
      name="N7",
      coord=@src.Vector3::new(2.0, 0.0, 0.0),
      resname="G",
      chainid='A',
      resseq=1,
    ),
    @src.Atom::new(
      name="C1'",
      coord=@src.Vector3::new(-1.0, 0.0, 0.0),
      resname="G",
      chainid='A',
      resseq=1,
    ),
    @src.Atom::new(
      name="N1",
      coord=@src.Vector3::new(4.0, 0.0, 0.0),
      resname="C",
      chainid='A',
      resseq=2,
    ),
    @src.Atom::new(
      name="C2",
      coord=@src.Vector3::new(5.0, 0.0, 0.0),
      resname="C",
      chainid='A',
      resseq=2,
    ),
    @src.Atom::new(
      name="N3",
      coord=@src.Vector3::new(6.0, 0.0, 0.0),
      resname="C",
      chainid='A',
      resseq=2,
    ),
    @src.Atom::new(
      name="C1'",
      coord=@src.Vector3::new(second_sugar_x, 0.0, 0.0),
      resname="C",
      chainid='A',
      resseq=2,
    ),
  ]
  @src.AtomArray::from_atoms(atoms)
}

///|
test "p0_7_base_pair_cis_trans" {
  let cis = @src.base_pairs_edge_cis_trans(p07_cis_trans_array(3.0), [(0, 4)])
  assert_eq(cis.length(), 1)
  assert_true(cis[0].2)
  let trans = @src.base_pairs_edge_cis_trans(p07_cis_trans_array(5.0), [(0, 4)])
  assert_eq(trans.length(), 1)
  assert_false(trans[0].2)
}

///|
fn p07_stacking_array(
  second : Array[(Double, Double, Double)],
) -> @src.AtomArray {
  let names = ["N1", "C2", "N3"]
  let first : Array[(Double, Double, Double)] = [
    (0.0, 0.0, 0.0),
    (1.0, 0.0, 0.0),
    (0.0, 1.0, 0.0),
  ]
  let atoms : Array[@src.Atom] = []
  for i = 0; i < 3; i = i + 1 {
    let (x, y, z) = first[i]
    atoms.push(
      @src.Atom::new(
        name=names[i],
        coord=@src.Vector3::new(x, y, z),
        resname="A",
        chainid='A',
        resseq=1,
      ),
    )
  }
  for i = 0; i < 3; i = i + 1 {
    let (x, y, z) = second[i]
    atoms.push(
      @src.Atom::new(
        name=names[i],
        coord=@src.Vector3::new(x, y, z),
        resname="A",
        chainid='A',
        resseq=2,
      ),
    )
  }
  @src.AtomArray::from_atoms(atoms)
}

///|
test "p0_7_base_stacking_types" {
  let parallel = p07_stacking_array([
    (0.0, 0.0, 3.0),
    (1.0, 0.0, 3.0),
    (0.0, 1.0, 3.0),
  ]).base_stacking()
  assert_eq(parallel.length(), 1)
  assert_eq(parallel[0].stacking_type(), "parallel")

  let antiparallel = p07_stacking_array([
    (0.0, 0.0, 3.0),
    (0.0, 1.0, 3.0),
    (1.0, 0.0, 3.0),
  ]).base_stacking()
  assert_eq(antiparallel.length(), 1)
  assert_eq(antiparallel[0].stacking_type(), "antiparallel")

  let t_shaped = p07_stacking_array([
    (0.0, 0.0, 0.0),
    (0.0, 1.0, 0.0),
    (0.0, 0.0, 1.0),
  ]).base_stacking()
  assert_eq(t_shaped.length(), 1)
  assert_eq(t_shaped[0].stacking_type(), "t_shaped")
}

///|
test "p0_7_evalue_uses_supplied_k" {
  let matrix : Array[Array[Double]] = [[1.0, -1.0], [-1.0, 1.0]]
  let freqs : Array[Double] = [0.5, 0.5]
  let low = @src.BiotiteEValueEstimator::estimate_with_k(matrix, freqs, k=0.25).evalue(
    2.0, 10, 20,
  )
  let high = @src.BiotiteEValueEstimator::estimate_with_k(matrix, freqs, k=0.5).evalue(
    2.0, 10, 20,
  )
  assert_true((high - 2.0 * low).abs() < 1.0e-12)
}

///|
test "p0_7_cigar_pad_is_gap" {
  let cigar = @src.BiotiteCigar::from_string("2M1P2M")
  let (reference, read) = cigar.to_alignment("ACGT", "ACGT")
  assert_eq(reference, "AC-GT")
  assert_eq(read, "AC-GT")
}

///|
fn p07_complex_assembly_cif() -> String {
  "data_TEST\n" +
  "_cell.length_a 10.0\n" +
  "_cell.length_b 10.0\n" +
  "_cell.length_c 10.0\n" +
  "_cell.angle_alpha 90.0\n" +
  "_cell.angle_beta 90.0\n" +
  "_cell.angle_gamma 90.0\n" +
  "loop_\n" +
  "_pdbx_struct_assembly.id\n" +
  "_pdbx_struct_assembly.details\n" +
  "1 author\n" +
  "loop_\n" +
  "_pdbx_struct_assembly_gen.assembly_id\n" +
  "_pdbx_struct_assembly_gen.oper_expression\n" +
  "_pdbx_struct_assembly_gen.asym_id_list\n" +
  "1 (1,2)(3) A\n" +
  "loop_\n" +
  "_pdbx_struct_oper_list.id\n" +
  "_pdbx_struct_oper_list.matrix[1][1]\n" +
  "_pdbx_struct_oper_list.matrix[1][2]\n" +
  "_pdbx_struct_oper_list.matrix[1][3]\n" +
  "_pdbx_struct_oper_list.matrix[2][1]\n" +
  "_pdbx_struct_oper_list.matrix[2][2]\n" +
  "_pdbx_struct_oper_list.matrix[2][3]\n" +
  "_pdbx_struct_oper_list.matrix[3][1]\n" +
  "_pdbx_struct_oper_list.matrix[3][2]\n" +
  "_pdbx_struct_oper_list.matrix[3][3]\n" +
  "_pdbx_struct_oper_list.vector[1]\n" +
  "_pdbx_struct_oper_list.vector[2]\n" +
  "_pdbx_struct_oper_list.vector[3]\n" +
  "1 1 0 0 0 1 0 0 0 1 0 0 0\n" +
  "2 1 0 0 0 1 0 0 0 1 10 0 0\n" +
  "3 1 0 0 0 1 0 0 0 1 0 5 0\n" +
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
  "ATOM 1 C CA ALA A 1 0.0 0.0 0.0 1.0 0.0\n"
}

///|
test "p0_7_cif_assembly_cartesian_product" {
  let file = @src.CIFFile::from_text(p07_complex_assembly_cif())
  let assembly = file.get_assembly() catch {
    _ => abort("valid assembly should expand")
  }
  assert_eq(assembly.len(), 2)
  assert_true((assembly.coords[0].x - 0.0).abs() < 1.0e-9)
  assert_true((assembly.coords[0].y - 5.0).abs() < 1.0e-9)
  assert_true((assembly.coords[1].x - 10.0).abs() < 1.0e-9)
  assert_true((assembly.coords[1].y - 5.0).abs() < 1.0e-9)
  assert_true(assembly.chain_ids[0] != assembly.chain_ids[1])
}

///|
test "p0_7_kmer_flank_retained" {
  let aligner = @src.KmerAligner::build("GGGGACGTACGTCCCC", k=4)
  let align = aligner.align("ACGTACGT")
  assert_eq(align.sequences[0].1.length(), align.sequences[1].1.length())
  assert_true(align.sequences[0].1.contains("GGGG"))
  assert_true(align.sequences[0].1.contains("CCCC"))
  assert_true(align.sequences[1].1.contains("-"))
}

///|
fn p07_nucleotide_atoms() -> @src.AtomArray {
  let elements = [
    "P", "O", "O", "O", "C", "C", "O", "C", "O", "C", "C", "N", "C", "N", "C", "C",
    "N", "N", "C", "N", "C",
  ]
  let atoms : Array[@src.Atom] = Array(capacity=elements.length())
  for i = 0; i < elements.length(); i = i + 1 {
    atoms.push(
      @src.Atom::new(
        name="",
        coord=@src.Vector3::new(i.to_double(), 0.0, 0.0),
        resname="DA",
        chainid='A',
        resseq=1,
        element=elements[i],
      ),
    )
  }
  @src.AtomArray::from_atoms(atoms)
}

///|
test "p0_7_create_atom_names_nucleotide" {
  let named = @src.create_atom_names(p07_nucleotide_atoms())
  assert_eq(named.names[0], "P")
  assert_eq(named.names[3], "O5'")
  assert_eq(named.names[10], "C1'")
  assert_eq(named.names[11], "N9")
  assert_eq(named.names[20], "C4")
}

///|
fn p08_wc_pair_array() -> @src.AtomArray {
  let atoms : Array[@src.Atom] = [
    @src.Atom::new(
      name="N1",
      coord=@src.Vector3::new(0.0, 0.0, 0.0),
      resname="G",
      chainid='A',
      resseq=1,
      element="N",
    ),
    @src.Atom::new(
      name="O6",
      coord=@src.Vector3::new(0.0, 3.0, 0.0),
      resname="G",
      chainid='A',
      resseq=1,
      element="O",
    ),
    @src.Atom::new(
      name="N2",
      coord=@src.Vector3::new(3.0, 0.0, 0.0),
      resname="G",
      chainid='A',
      resseq=1,
      element="N",
    ),
    @src.Atom::new(
      name="N9",
      coord=@src.Vector3::new(2.0, 0.0, 0.0),
      resname="G",
      chainid='A',
      resseq=1,
      element="N",
    ),
    @src.Atom::new(
      name="C2",
      coord=@src.Vector3::new(0.0, 1.0, 0.0),
      resname="G",
      chainid='A',
      resseq=1,
      element="C",
    ),
    @src.Atom::new(
      name="N3",
      coord=@src.Vector3::new(0.0, 0.0, 2.9),
      resname="C",
      chainid='A',
      resseq=2,
      element="N",
    ),
    @src.Atom::new(
      name="N4",
      coord=@src.Vector3::new(0.0, 3.0, 2.9),
      resname="C",
      chainid='A',
      resseq=2,
      element="N",
    ),
    @src.Atom::new(
      name="O2",
      coord=@src.Vector3::new(3.0, 0.0, 2.9),
      resname="C",
      chainid='A',
      resseq=2,
      element="O",
    ),
    @src.Atom::new(
      name="N1",
      coord=@src.Vector3::new(4.0, 0.0, 2.9),
      resname="C",
      chainid='A',
      resseq=2,
      element="N",
    ),
  ]
  @src.AtomArray::from_atoms(atoms)
}

///|
test "p0_8_base_pair_interaction" {
  let interactions = @src.base_pairs_interaction(p08_wc_pair_array(), [(0, 5)])
  assert_eq(interactions.length(), 1)
  assert_true(interactions[0].donor_acceptor_pairs().length() >= 3)
  let description = interactions[0].to_string()
  assert_true(description.contains("N1>N3"))
  assert_true(description.contains("N4>O6"))
  assert_true(description.contains("cis"))
}

///|
test "p0_8_evalue_matrix_table" {
  let from_table = @src.BiotiteEValueEstimator::for_matrix("BLOSUM62")
  let explicit = @src.BiotiteEValueEstimator::new(
    lambda=0.3176,
    k=0.134,
    h=0.40,
  )
  assert_true(
    (from_table.bit_score(10.0) - explicit.bit_score(10.0)).abs() < 1.0e-12,
  )
  let unknown = @src.BiotiteEValueEstimator::for_matrix("unknown")
  let default = @src.BiotiteEValueEstimator::new()
  assert_true(
    (unknown.bit_score(10.0) - default.bit_score(10.0)).abs() < 1.0e-12,
  )
}
