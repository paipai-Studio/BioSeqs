///|
fn p06_pdb() -> String {
  "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C\n" +
  "ATOM      2  CB  ALA A   1       4.000   5.000   6.000  1.00  0.00           C\n" +
  "END\n"
}

///|
test "i_newick_roundtrip_and_distances" {
  let tree = match @src.from_newick("((A:1,B:1):1,C:2);") {
    Some(value) => value
    None => abort("valid Newick should parse")
  }
  assert_eq(tree.get_terminals().length(), 3)
  assert_eq(tree.distance("A", "B"), Some(2.0))
  assert_eq(tree.distance("A", "C"), Some(4.0))
  let leaf_distances = tree.get_leaf_distances()
  assert_eq(leaf_distances.length(), 3)
  assert_true(tree.to_newick().contains("A:1"))
  let binary = match @src.from_newick("((A:1,B:1,C:1):1,D:2);") {
    Some(value) => value
    None => abort("valid Newick should parse")
  }
  let resolved = binary.as_binary()
  assert_true(resolved.is_bifurcating())
}

///|
test "i_graphics_alignment_and_feature_map" {
  let alignment = @src.biotite3_plot_alignment(["ACGT", "ACCT"], names=[
    "a", "b",
  ])
  assert_true(alignment.contains("<table"))
  let array = @src.biotite3_plot_alignment_array([
    ["ACGT", "ACCT"],
    ["AAAA", "AAAT"],
  ])
  assert_true(array.contains("alignment"))
  let annotation = @src.GFFFile::from_text(
    "##gff-version 3\n" +
    "chr1\ttest\tgene\t1\t10\t.\t+\t.\tID=g1\n" +
    "chr1\ttest\tCDS\t2\t8\t.\t-\t0\tID=c1\n",
  ).get_annotation()
  let feature_map = @src.biotite3_plot_feature_map(annotation, 12)
  assert_true(feature_map.contains("<svg"))
  assert_true(feature_map.contains("gene"))
  let plotter = @src.biotite3_array_plotter(names=["a", "b"])
  assert_true(plotter.plot(["ACGT", "ACCT"]).contains("<table"))
}

///|
test "p0_6_structure_analysis_ext" {
  let array = @src.load_structure(p06_pdb(), format="pdb") catch {
    _ => abort("valid PDB should parse")
  }
  let stack = array.stack().append_model(array.coords)
  let average = stack.average()
  assert_eq(average.len(), 2)
  assert_true(@moonbit.assert_num_close(average.get_coord(0).x, 1.0, 1.0e-9))
  let rdf = array.rdf(r_max=5.0, n_bins=10)
  assert_eq(rdf.n_bins, 10)
  let named = @src.create_atom_names(array)
  assert_eq(named.names[0], "C1")
  assert_eq(named.names[1], "C2")
  let coords1 : Array[@src.AtomCoordinate] = [
    @src.AtomCoordinate::new(0.0, 0.0, 0.0),
    @src.AtomCoordinate::new(1.0, 0.0, 0.0),
    @src.AtomCoordinate::new(0.0, 1.0, 0.0),
  ]
  let coords2 : Array[@src.AtomCoordinate] = [
    @src.AtomCoordinate::new(1.0, 0.0, 0.0),
    @src.AtomCoordinate::new(2.0, 0.0, 0.0),
    @src.AtomCoordinate::new(1.0, 1.0, 0.0),
  ]
  let result = @src.superimpose_structural_homologs(coords1, coords2)
  assert_true(result.rmsd >= 0.0)
}

///|
test "p0_6_ungapped_padding" {
  let longer_first = @src.align_ungapped("ACGT", "ACG")
  assert_eq(longer_first.sequences[0].1, "ACGT")
  assert_eq(longer_first.sequences[1].1, "ACG-")
  assert_true(@moonbit.assert_num_close(longer_first.score(), 3.0, 1.0e-9))
  let longer_second = @src.align_ungapped("ACG", "ACGT")
  assert_eq(longer_second.sequences[0].1, "ACG-")
  assert_eq(longer_second.sequences[1].1, "ACGT")
}

///|
test "p0_6_kmer_seed_chaining" {
  let aligner = @src.KmerAligner::build("TTACGTTTTACGTGG", k=4)
  let align = aligner.align("ACGTACGT")
  assert_true(
    align.sequences[0].1.contains("-") || align.sequences[1].1.contains("-"),
  )
  assert_true(align.score() > 0.0)
}

///|
test "p0_6_glycosidic_negative_angle_is_syn" {
  let atoms : Array[@src.Atom] = [
    @src.Atom::new(
      name="O4'",
      coord=@src.Vector3::new(0.0, 1.0, 0.0),
      resname="C",
      chainid='A',
      resseq=1,
    ),
    @src.Atom::new(
      name="C1'",
      coord=@src.Vector3::new(0.0, 0.0, 0.0),
      resname="C",
      chainid='A',
      resseq=1,
    ),
    @src.Atom::new(
      name="N1",
      coord=@src.Vector3::new(1.0, 0.0, 0.0),
      resname="C",
      chainid='A',
      resseq=1,
    ),
    @src.Atom::new(
      name="C2",
      coord=@src.Vector3::new(1.0, 1.0, -1.0),
      resname="C",
      chainid='A',
      resseq=1,
    ),
  ]
  let array = @src.AtomArray::from_atoms(atoms)
  let bonds = @src.base_pairs_glycosidic_bond(array, [(0, 0)])
  assert_eq(bonds.length(), 1)
  assert_eq(bonds[0].to_string(), "Syn")
}

///|
test "p0_6_base_pair_edges_from_hbonds" {
  let atoms : Array[@src.Atom] = [
    @src.Atom::new(
      name="N1",
      coord=@src.Vector3::new(0.0, 0.0, 0.0),
      resname="G",
      chainid='A',
      resseq=1,
    ),
    @src.Atom::new(
      name="O6",
      coord=@src.Vector3::new(0.0, 3.0, 0.0),
      resname="G",
      chainid='A',
      resseq=1,
    ),
    @src.Atom::new(
      name="N2",
      coord=@src.Vector3::new(3.0, 0.0, 0.0),
      resname="G",
      chainid='A',
      resseq=1,
    ),
    @src.Atom::new(
      name="N9",
      coord=@src.Vector3::new(2.0, 0.0, 0.0),
      resname="G",
      chainid='A',
      resseq=1,
    ),
    @src.Atom::new(
      name="N3",
      coord=@src.Vector3::new(0.0, 0.0, 2.9),
      resname="C",
      chainid='A',
      resseq=2,
    ),
    @src.Atom::new(
      name="N4",
      coord=@src.Vector3::new(0.0, 3.0, 2.9),
      resname="C",
      chainid='A',
      resseq=2,
    ),
    @src.Atom::new(
      name="O2",
      coord=@src.Vector3::new(3.0, 0.0, 2.9),
      resname="C",
      chainid='A',
      resseq=2,
    ),
    @src.Atom::new(
      name="N1",
      coord=@src.Vector3::new(4.0, 0.0, 2.9),
      resname="C",
      chainid='A',
      resseq=2,
    ),
  ]
  let array = @src.AtomArray::from_atoms(atoms)
  let edges = @src.base_pairs_edge(array, [(0, 4)])
  assert_eq(edges.length(), 1)
  assert_eq(edges[0].0.to_string(), "WatsonCrick")
  assert_eq(edges[0].1.to_string(), "WatsonCrick")
}

///|
test "p0_6_map_nucleotide_rmsd" {
  let names = ["N1", "C2", "N2", "N3", "C4", "C5", "C6", "O6", "N7", "C8", "N9"]
  let coords : Array[@src.Vector3] = [
    @src.Vector3::new(1.39, 2.408, 0.0),
    @src.Vector3::new(0.0, 2.408, 0.0),
    @src.Vector3::new(-0.481, 3.658, 0.0),
    @src.Vector3::new(-0.695, 1.204, 0.0),
    @src.Vector3::new(0.0, 0.0, 0.0),
    @src.Vector3::new(1.39, 0.0, 0.0),
    @src.Vector3::new(2.085, 1.204, 0.0),
    @src.Vector3::new(3.214, 1.694, 0.0),
    @src.Vector3::new(0.967, -1.303, 0.0),
    @src.Vector3::new(0.272, -2.483, 0.0),
    @src.Vector3::new(-0.423, -1.303, 0.0),
  ]
  let atoms : Array[@src.Atom] = []
  for i = 0; i < names.length(); i = i + 1 {
    atoms.push(
      @src.Atom::new(
        name=names[i],
        coord=coords[i],
        resname="UNK",
        chainid='A',
        resseq=1,
      ),
    )
  }
  let residue = @src.AtomArray::from_atoms(atoms)
  let (code, exact) = @src.map_nucleotide(residue)
  assert_eq(code, Some("G"))
  assert_false(exact)
}

///|
fn p06_assembly_cif() -> String {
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
  "1 1,2 A\n" +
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
test "p0_6_cif_assembly_expansion" {
  let file = @src.CIFFile::from_text(p06_assembly_cif())
  assert_eq(file.list_assemblies().length(), 1)
  let assembly = file.get_assembly() catch {
    _ => abort("valid assembly should expand")
  }
  assert_eq(assembly.len(), 2)
  assert_true(@moonbit.assert_num_close(assembly.coords[0].x, 0.0, 1.0e-9))
  assert_true(@moonbit.assert_num_close(assembly.coords[1].x, 10.0, 1.0e-9))
}
