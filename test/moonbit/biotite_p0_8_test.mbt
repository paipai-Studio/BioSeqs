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
