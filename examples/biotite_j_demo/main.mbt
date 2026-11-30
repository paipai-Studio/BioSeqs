///|
/// J demo: 3D atom rendering, nucleotide helix and CLEPAPS alignment.
///
/// Run: moon run examples/biotite_j_demo/
fn main {
  let atoms : Array[@bio.Atom] = [
    @bio.Atom::new(
      name="CA",
      coord=@bio.Vector3::new(0.0, 0.0, 0.0),
      resname="ALA",
      chainid='A',
      resseq=1,
      element="C",
    ),
    @bio.Atom::new(
      name="N",
      coord=@bio.Vector3::new(1.5, 0.0, 1.0),
      resname="ALA",
      chainid='A',
      resseq=1,
      element="N",
    ),
    @bio.Atom::new(
      name="O",
      coord=@bio.Vector3::new(0.0, 1.5, -1.0),
      resname="ALA",
      chainid='A',
      resseq=1,
      element="O",
    ),
  ]
  let array = @bio.AtomArray::from_atoms(atoms)
  println("=== plot_atoms ===")
  println(@bio.biotite3_plot_atoms(array, width=200, height=200))

  println("=== plot_nucleotide_helix ===")
  println(@bio.biotite3_plot_nucleotide_helix(array, width=200, height=300))

  println("=== CLEPAPS ===")
  println(@bio.biotite3_clepaps(["ACGT", "AC-T"], names=["seq1", "seq2"]))

  println("=== dendrogram ===")
  println(@bio.biotite3_plot_dendrogram("(A:0.1,B:0.2);", 200, 120))

  println("=== plasmid map ===")
  println(
    @bio.biotite3_plot_plasmid_map(1000, [("gene", 100, 300, "#0072B2")], 60),
  )
}
