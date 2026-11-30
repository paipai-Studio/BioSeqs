// Companion program that evaluates the same hard-coded structure-analysis
// cases as test/python/python_structure_reference.py and emits results as
// JSON. The two outputs are diffed by test/python/structure_compare.sh to
// verify the MoonBit implementation against an independent NumPy reference.
//
// Run:  moon run cmd/structure_compare

///|
struct Case {
  name : String
  result : String
}

///|
/// Format a double with 6 decimal places (rounded half up).
fn fmt6(x : Double) -> String {
  let neg = x < 0.0
  let a = if neg { 0.0 - x } else { x }
  let scaled = (a * 1000000.0 + 0.5).floor()
  let ip = (scaled / 1000000.0).floor().to_int()
  let fp = (scaled - ip.to_double() * 1000000.0).to_int()
  let sb = StringBuilder()
  if neg {
    sb.write_string("-")
  }
  sb.write_string(ip.to_string())
  sb.write_string(".")
  let fs = fp.to_string()
  let mut k = fs.length()
  while k < 6 {
    sb.write_string("0")
    k = k + 1
  }
  sb.write_string(fs)
  sb.to_string()
}

///|
fn record(cases : Array[Case], name : String, values : Array[Double]) -> Unit {
  let sb = StringBuilder()
  for i = 0; i < values.length(); i = i + 1 {
    if i > 0 {
      sb.write_string(",")
    }
    sb.write_string(fmt6(values[i]))
  }
  cases.push(Case::{ name, result: sb.to_string(), })
}

///|
fn main {
  let cases : Array[Case] = Array(capacity=0)
  // RDF case: same 10-atom system as the unit test. Must match
  // test/python/python_structure_reference.py exactly.
  let coords : Array[Array[Double]] = [
    [0.0, 0.0, 0.0],
    [1.0, 0.5, 0.0],
    [2.5, 1.0, 0.5],
    [4.0, 0.0, 1.0],
    [5.5, 2.0, 0.0],
    [7.0, 1.0, 2.0],
    [0.0, 4.0, 0.0],
    [3.0, 4.0, 1.0],
    [6.0, 4.5, 0.5],
    [2.0, 6.0, 2.0],
  ]
  let atoms : Array[@lib.Atom] = Array(capacity=coords.length())
  for c in coords {
    atoms.push(
      @lib.Atom::new(
        name="C",
        coord=@lib.Vector3::new(c[0], c[1], c[2]),
        resname="C",
        element="C",
      ),
    )
  }
  let rdf = @lib.compute_rdf(atoms, r_max=8.0, n_bins=16)
  record(cases, "rdf_g_r", rdf.g_r)

  // Superposition RMSD after an arbitrary rotation and translation.
  let reference : Array[Array[Double]] = [
    [0.0, 0.0, 0.0],
    [1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0],
    [1.0, 1.0, 0.0],
    [0.5, 0.5, 1.0],
  ]
  let mobile : Array[Array[Double]] = [
    [2.0, 3.0, 4.0],
    [2.866, 3.5, 4.0],
    [1.134, 3.5, 4.0],
    [2.0, 4.0, 4.0],
    [2.0, 3.5, 5.0],
  ]
  record(cases, "rmsd_sup", [@lib.mdanalysis_rmsd(reference, mobile)])

  // Watson-Crick A-U pair: distance between representative atoms and type.
  let base_atoms : Array[@lib.Atom] = [
    @lib.Atom::new(
      name="N9",
      coord=@lib.Vector3::new(0.0, 0.0, 0.0),
      resname="A",
      chainid='A',
      resseq=1,
      element="N",
    ),
    @lib.Atom::new(
      name="N1",
      coord=@lib.Vector3::new(1.0, 0.0, 0.0),
      resname="A",
      chainid='A',
      resseq=1,
      element="N",
    ),
    @lib.Atom::new(
      name="N6",
      coord=@lib.Vector3::new(2.0, 0.0, 0.0),
      resname="A",
      chainid='A',
      resseq=1,
      element="N",
    ),
    @lib.Atom::new(
      name="N1",
      coord=@lib.Vector3::new(4.0, 0.0, 0.0),
      resname="U",
      chainid='B',
      resseq=2,
      element="N",
    ),
    @lib.Atom::new(
      name="O2",
      coord=@lib.Vector3::new(3.0, 0.0, 0.0),
      resname="U",
      chainid='B',
      resseq=2,
      element="O",
    ),
    @lib.Atom::new(
      name="O4",
      coord=@lib.Vector3::new(5.0, 0.0, 0.0),
      resname="U",
      chainid='B',
      resseq=2,
      element="O",
    ),
  ]
  let bps = @lib.detect_basepairs(base_atoms)
  let mut distance = 0.0
  let mut is_wc = 0.0
  if bps.length() > 0 {
    distance = bps[0].distance
    if bps[0].pair_type == "WC" {
      is_wc = 1.0
    }
  }
  record(cases, "basepair_wc", [distance, is_wc])

  // emit JSON
  let sb = StringBuilder()
  sb.write_string("[\n")
  for i = 0; i < cases.length(); i = i + 1 {
    let c = cases[i]
    sb.write_string("  {\"name\": \"")
    sb.write_string(c.name)
    sb.write_string("\", \"result\": \"")
    sb.write_string(c.result)
    sb.write_string("\"}")
    if i + 1 < cases.length() {
      sb.write_string(",")
    }
    sb.write_string("\n")
  }
  sb.write_string("]\n")
  println(sb.to_string())
}
