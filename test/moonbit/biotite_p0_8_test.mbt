///|
test "k_sequence_graph" {
  let graph = @src.BiotiteSGraph::new(["A", "B", "C"])
  graph.add_edge("A", "B")
  graph.add_edge("B", "C")
  assert_eq(graph.node_count(), 3)
  assert_eq(graph.edge_count(), 2)
  assert_true(graph.has_node("B"))
  assert_eq(graph.neighbors("A"), ["B"])
  assert_eq(graph.shortest_path("A", "C"), ["A", "B", "C"])
  match graph.topological_sort() {
    Some(order) => assert_eq(order, ["A", "B", "C"])
    None => abort("acyclic graph should sort")
  }
  let cyclic = @src.BiotiteSGraph::from_sequence("ABA")
  match cyclic.topological_sort() {
    Some(_) => abort("cyclic graph should not sort")
    None => ()
  }
  let components = graph.connected_components()
  assert_eq(components.length(), 1)
}

///|
test "k_structure_info_residue_props" {
  assert_true(@src.is_amino_acid("ALA"))
  assert_true(@src.is_nucleotide("DA"))
  let atoms = @src.residue_atoms("ALA")
  assert_true(atoms.contains("CA"))
  assert_eq(@src.atom_element("CA"), "C")
  assert_true(@src.atom_is_backbone("CA"))
  assert_false(@src.atom_is_backbone("CB"))
  let dna_atoms = @src.residue_atoms("DA")
  assert_true(dna_atoms.contains("P"))
  assert_true(dna_atoms.contains("C1'"))
}

///|
fn p08_pdb_assembly() -> String {
  "HEADER    TEST\n" +
  "REMARK 350\n" +
  "REMARK 350 BIOMOLECULE: 1\n" +
  "REMARK 350 APPLY THE FOLLOWING TO CHAINS: A\n" +
  "REMARK 350   BIOMT1   1  1.000000 0.000000 0.000000  0.00000\n" +
  "REMARK 350   BIOMT2   1  0.000000 1.000000 0.000000  0.00000\n" +
  "REMARK 350   BIOMT3   1  0.000000 0.000000 1.000000  0.00000\n" +
  "REMARK 350   BIOMT1   2  1.000000 0.000000 0.000000 10.00000\n" +
  "REMARK 350   BIOMT2   2  0.000000 1.000000 0.000000  0.00000\n" +
  "REMARK 350   BIOMT3   2  0.000000 0.000000 1.000000  0.00000\n" +
  "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\n" +
  "END\n"
}

///|
test "k_pdb_assembly_chain_rename" {
  let assembly = @src.pdb_get_assembly(p08_pdb_assembly()) catch {
    _ => abort("valid PDB assembly should expand")
  }
  assert_eq(assembly.len(), 2)
  assert_true((assembly.coords[0].x - 0.0).abs() < 1.0e-9)
  assert_true((assembly.coords[1].x - 10.0).abs() < 1.0e-9)
  assert_true(assembly.chain_ids[0] != assembly.chain_ids[1])
}

///|
test "p1_9_create_atom_names_mse" {
  let elements = ["N", "C", "C", "O", "C", "C", "S", "C"]
  let atoms : Array[@src.Atom] = Array(capacity=elements.length())
  for i = 0; i < elements.length(); i = i + 1 {
    atoms.push(
      @src.Atom::new(
        name="",
        coord=@src.Vector3::new(i.to_double(), 0.0, 0.0),
        resname="MSE",
        chainid='A',
        resseq=1,
        element=elements[i],
      ),
    )
  }
  let named = @src.create_atom_names(@src.AtomArray::from_atoms(atoms))
  assert_eq(named.names[0], "N")
  assert_eq(named.names[1], "CA")
  assert_eq(named.names[6], "SE")
  assert_eq(named.names[7], "CE")
}

///|
test "p0_9_evalue_more_matrices" {
  let blosum45 = @src.BiotiteEValueEstimator::for_matrix("BLOSUM45")
  let explicit45 = @src.BiotiteEValueEstimator::new(
    lambda=0.229,
    k=0.029,
    h=0.18,
  )
  assert_true(
    (blosum45.bit_score(10.0) - explicit45.bit_score(10.0)).abs() < 1.0e-12,
  )
  let pam30 = @src.BiotiteEValueEstimator::for_matrix("PAM30")
  let explicit30 = @src.BiotiteEValueEstimator::new(
    lambda=0.340,
    k=0.130,
    h=0.74,
  )
  assert_true(
    (pam30.bit_score(10.0) - explicit30.bit_score(10.0)).abs() < 1.0e-12,
  )
}

///|
test "p0_9_create_atom_names_oxt" {
  let elements = ["N", "C", "C", "O", "C", "O"]
  let atoms : Array[@src.Atom] = Array(capacity=elements.length())
  for i = 0; i < elements.length(); i = i + 1 {
    atoms.push(
      @src.Atom::new(
        name="",
        coord=@src.Vector3::new(i.to_double(), 0.0, 0.0),
        resname="ALA",
        chainid='A',
        resseq=1,
        element=elements[i],
      ),
    )
  }
  let named = @src.create_atom_names(@src.AtomArray::from_atoms(atoms))
  assert_eq(named.names[3], "O")
  assert_eq(named.names[5], "OXT")
}

///|
test "k2_sequence_graph_ext" {
  let graph = @src.BiotiteSGraph::new(["A", "B", "C", "D"])
  graph.add_edge("A", "B")
  graph.add_edge("C", "D")
  assert_eq(graph.get_distance("A", "B"), 1)
  assert_eq(graph.get_distance("A", "D"), -1)
  let colors = graph.color_by_components()
  assert_eq(colors["A"], colors["B"])
  assert_true(colors["A"] != colors["C"])
  let align_graph = @src.BiotiteSGraph::from_alignment(["ACGT", "AGGT"])
  assert_true(align_graph.neighbors("C").contains("G"))
}

///|
test "k2_structure_info_atom_props" {
  assert_true(@src.residue_is_standard("ALA"))
  assert_false(@src.residue_is_standard("XYZ"))
  assert_true(@src.residue_atom_count("ALA") >= 5)
  match @src.atom_properties("ALA", "CA") {
    Some(atom) => assert_eq(atom.element, "C")
    None => abort("CA should exist")
  }
  let bonds = @src.residue_bonds("ALA")
  assert_true(bonds.length() >= 0)
}

///|
test "k2_pdb_assembly_roundtrip" {
  let assembly = @src.pdb_get_assembly(p08_pdb_assembly()) catch {
    _ => abort("valid PDB assembly should expand")
  }
  let reloaded = @src.load_structure(assembly.to_pdb_string(), format="pdb") catch {
    _ => abort("serialized PDB should parse")
  }
  assert_eq(reloaded.len(), assembly.len())
  for i = 0; i < reloaded.len(); i = i + 1 {
    assert_true((reloaded.coords[i].x - assembly.coords[i].x).abs() < 1.0e-3)
    assert_true((reloaded.coords[i].y - assembly.coords[i].y).abs() < 1.0e-3)
  }
}
