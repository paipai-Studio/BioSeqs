///|
fn j_atom_array() -> @src.AtomArray {
  let atoms : Array[@src.Atom] = [
    @src.Atom::new(
      name="CA",
      coord=@src.Vector3::new(0.0, 0.0, 0.0),
      resname="ALA",
      chainid='A',
      resseq=1,
      element="C",
    ),
    @src.Atom::new(
      name="N",
      coord=@src.Vector3::new(1.5, 0.0, 1.0),
      resname="ALA",
      chainid='A',
      resseq=1,
      element="N",
    ),
    @src.Atom::new(
      name="O",
      coord=@src.Vector3::new(0.0, 1.5, -1.0),
      resname="ALA",
      chainid='A',
      resseq=1,
      element="O",
    ),
  ]
  @src.AtomArray::from_atoms(atoms)
}

///|
test "j_plot_atoms" {
  let svg = @src.biotite3_plot_atoms(j_atom_array())
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("<circle"))
  assert_true(svg.contains("#3050F8"))
  let flat = @src.biotite3_plot_atoms(
    j_atom_array(),
    color_by_element=false,
    color="#123456",
  )
  assert_true(flat.contains("#123456"))
}

///|
test "j_plot_nucleotide_helix" {
  let atoms : Array[@src.Atom] = [
    @src.Atom::new(
      name="P",
      coord=@src.Vector3::new(0.0, 0.0, 0.0),
      resname="A",
      chainid='A',
      resseq=1,
    ),
    @src.Atom::new(
      name="P",
      coord=@src.Vector3::new(1.0, 0.0, 2.0),
      resname="A",
      chainid='A',
      resseq=2,
    ),
    @src.Atom::new(
      name="P",
      coord=@src.Vector3::new(0.0, 0.0, 4.0),
      resname="A",
      chainid='A',
      resseq=3,
    ),
  ]
  let svg = @src.biotite3_plot_nucleotide_helix(
    @src.AtomArray::from_atoms(atoms),
  )
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("<path"))
  assert_true(svg.contains("<circle"))
}

///|
test "j_clepaps" {
  let svg = @src.biotite3_clepaps(["ACGT", "AC-T"], names=["a", "b"])
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("monospace"))
  assert_true(svg.contains(">A<"))
  assert_true(svg.contains(">G<"))
}
