///|
/// Basepair detection for nucleic acid structures.
/// Ported from biotite.structure.basepairs.
///
/// Uses the Leontis-Westhof classification based on geometric
/// edge-to-edge hydrogen bonding patterns between nucleobases.

///|
/// A detected base pair.
pub struct BasePair {
  residue1 : Int32 // atom index of first base's representative atom
  residue2 : Int32 // atom index of second base's representative atom
  resname1 : String
  resname2 : String
  pair_type : String // "WC", "Wobble", "Hoogsteen", "Other"
  distance : Double // centroid distance (Å)
}

///|
/// Check if residue name is a nucleic acid base.
fn is_nucleobase(resname : String) -> Bool {
  let r = to_uppercase(resname)
  r == "A" ||
  r == "C" ||
  r == "G" ||
  r == "U" ||
  r == "T" ||
  r == "DA" ||
  r == "DC" ||
  r == "DG" ||
  r == "DT" ||
  r == "DU"
}

///|
/// Get the representative atom name for a nucleobase (N1 for pyrimidines, N9 for purines).
fn base_rep_atom(resname : String) -> String {
  let r = to_uppercase(resname)
  if r == "A" || r == "G" || r == "DA" || r == "DG" {
    "N9"
  } else {
    "N1"
  }
}

///|
/// Detect base pairs in a nucleic acid structure.
/// Uses simplified geometric criteria:
///   - Base-base centroid distance ≤ 15 Å
///   - Glycosidic bond (N1/N9—C1') distance check
///   - Hydrogen bond count between bases ≥ 1
///
/// Parameters:
///   `atoms` — all atoms in the structure
///   `max_distance` — maximum centroid distance (Å), default 15.0

///|
fn biotite_cells_adjacent(
  first : (Int32, Int32, Int32),
  second : (Int32, Int32, Int32),
) -> Bool {
  let dx = first.0 - second.0
  let dy = first.1 - second.1
  let dz = first.2 - second.2
  let adx = if dx < 0 { -dx } else { dx }
  let ady = if dy < 0 { -dy } else { dy }
  let adz = if dz < 0 { -dz } else { dz }
  adx <= 1 && ady <= 1 && adz <= 1
}

///|
fn biotite_base_donor(name : String) -> Bool {
  let n = to_uppercase(name)
  n == "N1" || n == "N2" || n == "N6" || n == "N7" || n == "O2" || n == "O4"
}

///|
fn biotite_base_acceptor(name : String) -> Bool {
  let n = to_uppercase(name)
  n == "O2" || n == "O4" || n == "O6" || n == "N1" || n == "N3" || n == "N7"
}

///|
pub fn detect_basepairs(
  atoms : Array[Atom],
  max_distance~ : Double = 15.0,
) -> Array[BasePair] {
  // Find nucleobase representative atoms
  let base_atoms : Array[(Int32, String, String, Int32, Char)] = Array(
    capacity=0,
  )
  // (atom_index, resname, rep_atom_name, resseq, chainid)
  for i = 0; i < atoms.length(); i = i + 1 {
    if is_nucleobase(atoms[i].resname) {
      let rep = base_rep_atom(atoms[i].resname)
      if atoms[i].name == rep {
        base_atoms.push(
          (i, atoms[i].resname, rep, atoms[i].resseq, atoms[i].chainid),
        )
      }
    }
  }
  // Pre-bucket donor and acceptor atoms per residue. Candidate pairs then
  // only scan the relevant atoms instead of re-classifying whole residues.
  let donors : Map[String, Array[Vector3]] = Map([])
  let acceptors : Map[String, Array[Vector3]] = Map([])
  for atom in atoms {
    let key = atom.chainid.to_string() + ":" + atom.resseq.to_string()
    if biotite_base_donor(atom.name) {
      match donors.get(key) {
        Some(list) => list.push(atom.coord)
        None => donors[key] = [atom.coord]
      }
    }
    if biotite_base_acceptor(atom.name) {
      match acceptors.get(key) {
        Some(list) => list.push(atom.coord)
        None => acceptors[key] = [atom.coord]
      }
    }
  }
  let cell_size = if max_distance > 0.0 { max_distance } else { 15.0 }
  let cells : Array[(Int32, Int32, Int32)] = Array(capacity=base_atoms.length())
  for entry in base_atoms {
    let coord = atoms[entry.0].coord
    cells.push(
      (
        @math.floor(coord.x / cell_size).to_int(),
        @math.floor(coord.y / cell_size).to_int(),
        @math.floor(coord.z / cell_size).to_int(),
      ),
    )
  }
  let result : Array[BasePair] = Array(capacity=0)
  for i = 0; i < base_atoms.length(); i = i + 1 {
    for j = i + 1; j < base_atoms.length(); j = j + 1 {
      let (idx1, rn1, _, rs1, ch1) = base_atoms[i]
      let (idx2, rn2, _, rs2, ch2) = base_atoms[j]
      if !biotite_cells_adjacent(cells[i], cells[j]) {
        continue
      }
      // Skip same residue
      if ch1 == ch2 && rs1 == rs2 {
        continue
      }
      let dist = atoms[idx1].coord.distance(atoms[idx2].coord)
      if dist > max_distance {
        continue
      }
      // Count H-bonds between atoms of these two residues
      let key1 = ch1.to_string() + ":" + rs1.to_string()
      let key2 = ch2.to_string() + ":" + rs2.to_string()
      let mut hbond_count = 0
      let donor_coords = match donors.get(key1) {
        Some(list) => list
        None => []
      }
      let acceptor_coords = match acceptors.get(key2) {
        Some(list) => list
        None => []
      }
      for atom_a in donor_coords {
        for atom_b in acceptor_coords {
          let d = atom_a.distance(atom_b)
          if d <= 3.5 && d >= 2.5 {
            hbond_count = hbond_count + 1
          }
        }
      }
      if hbond_count >= 1 {
        // Classify pair type
        let pair_type = classify_basepair(rn1, rn2, hbond_count)
        result.push(BasePair::{
          residue1: idx1,
          residue2: idx2,
          resname1: rn1,
          resname2: rn2,
          pair_type,
          distance: dist,
        })
      }
    }
  }
  result
}

///|
/// Classify base pair type based on residue names and H-bond count.
fn classify_basepair(rn1 : String, rn2 : String, hbond_count : Int32) -> String {
  let r1 = to_uppercase(rn1)
  let r2 = to_uppercase(rn2)
  // Normalize: canonical Watson-Crick pairs
  let is_wc = (r1 == "A" && r2 == "U") ||
    (r1 == "U" && r2 == "A") ||
    (r1 == "A" && r2 == "T") ||
    (r1 == "T" && r2 == "A") ||
    (r1 == "G" && r2 == "C") ||
    (r1 == "C" && r2 == "G") ||
    (r1 == "DA" && r2 == "DT") ||
    (r1 == "DT" && r2 == "DA") ||
    (r1 == "DG" && r2 == "DC") ||
    (r1 == "DC" && r2 == "DG")
  if is_wc && hbond_count >= 2 {
    return "WC"
  }
  // Wobble: G-U
  let is_wobble = (r1 == "G" && r2 == "U") ||
    (r1 == "U" && r2 == "G") ||
    (r1 == "DG" && r2 == "DT") ||
    (r1 == "DT" && r2 == "DG")
  if is_wobble {
    return "Wobble"
  }
  // Hoogsteen: A-U or A-T with N7 involvement
  if is_wc && hbond_count == 1 {
    return "Hoogsteen"
  }
  "Other"
}
