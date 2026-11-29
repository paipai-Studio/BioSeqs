///|
pub enum NucleotideEdge {
  WatsonCrick
  Hoogsteen
  Sugar
}

///|
pub enum GlycosidicBond {
  Anti
  Syn
}

///|
pub struct BaseStacking {
  residue1 : Int32
  residue2 : Int32
  distance : Double
  angle : Double
  stacking_type : String
}

///|
pub fn BaseStacking::residue1(self : BaseStacking) -> Int32 {
  self.residue1
}

///|
pub fn BaseStacking::residue2(self : BaseStacking) -> Int32 {
  self.residue2
}

///|
pub fn BaseStacking::distance(self : BaseStacking) -> Double {
  self.distance
}

///|
pub fn BaseStacking::angle(self : BaseStacking) -> Double {
  self.angle
}

///|
pub fn BaseStacking::stacking_type(self : BaseStacking) -> String {
  self.stacking_type
}

///|
fn biotite_nucleotide_is_base(res_name : String) -> Bool {
  let name = to_uppercase(res_name)
  name == "A" ||
  name == "C" ||
  name == "G" ||
  name == "T" ||
  name == "U" ||
  name == "DA" ||
  name == "DC" ||
  name == "DG" ||
  name == "DT" ||
  name == "DU"
}

///|
fn biotite_nucleotide_common_atoms(res_name : String) -> Array[String] {
  let name = to_uppercase(res_name)
  if name == "A" || name == "DA" {
    ["N1", "C2", "N3", "C4", "C5", "C6", "N6", "N7", "C8", "N9"]
  } else if name == "G" || name == "DG" {
    ["N1", "C2", "N2", "N3", "C4", "C5", "C6", "O6", "N7", "C8", "N9"]
  } else if name == "C" || name == "DC" {
    ["N1", "C2", "O2", "N3", "C4", "N4", "C5", "C6"]
  } else if name == "T" || name == "DT" || name == "U" || name == "DU" {
    ["N1", "C2", "O2", "N3", "C4", "O4", "C5", "C6"]
  } else {
    []
  }
}

///|
fn biotite_nucleotide_one_letter(res_name : String) -> String {
  let name = to_uppercase(res_name)
  if name == "A" || name == "DA" {
    "A"
  } else if name == "G" || name == "DG" {
    "G"
  } else if name == "C" || name == "DC" {
    "C"
  } else if name == "T" || name == "DT" {
    "T"
  } else if name == "U" || name == "DU" {
    "U"
  } else {
    ""
  }
}

///|
pub fn map_nucleotide(
  residue : AtomArray,
  min_atoms_per_base~ : Int32 = 3,
  rmsd_cutoff~ : Double = 0.28,
) -> (String?, Bool) {
  ignore(rmsd_cutoff)
  let res_name = if residue.len() > 0 { residue.res_names[0] } else { "" }
  let exact = biotite_nucleotide_is_base(res_name)
  if exact {
    return (Some(biotite_nucleotide_one_letter(res_name)), true)
  }
  let names : Map[String, Bool] = Map([])
  for i = 0; i < residue.len(); i = i + 1 {
    names[to_uppercase(residue.names[i])] = true
  }
  let candidates = ["A", "G", "C", "T", "U"]
  let mut best = ""
  let mut best_count = 0
  for code in candidates {
    let common = biotite_nucleotide_common_atoms(code)
    let mut count = 0
    for atom_name in common {
      if names.contains(atom_name) {
        count = count + 1
      }
    }
    if count > best_count {
      best_count = count
      best = code
    }
  }
  if best_count < min_atoms_per_base {
    (None, false)
  } else {
    (Some(best), false)
  }
}

///|
fn AtomArray::biotite_residue_atom_index(
  self : AtomArray,
  start : Int32,
  end : Int32,
  atom_name : String,
) -> Int32? {
  for i = start; i < end; i = i + 1 {
    if to_uppercase(self.names[i]) == to_uppercase(atom_name) {
      return Some(i)
    }
  }
  None
}

///|
fn AtomArray::biotite_residue_has_atom(
  self : AtomArray,
  start : Int32,
  end : Int32,
  atom_name : String,
) -> Bool {
  match self.biotite_residue_atom_index(start, end, atom_name) {
    Some(_) => true
    None => false
  }
}

///|
pub fn AtomArray::base_pairs(
  self : AtomArray,
  max_distance~ : Double = 15.0,
) -> Array[(Int32, Int32)] {
  let atoms : Array[Atom] = Array(capacity=self.len())
  for i = 0; i < self.len(); i = i + 1 {
    atoms.push(
      Atom::new(
        name=self.names[i],
        coord=self.coords[i],
        resname=self.res_names[i],
        chainid=self.chain_ids[i],
        resseq=self.res_ids[i],
        element=self.elements[i],
      ),
    )
  }
  let pairs = detect_basepairs(atoms, max_distance~)
  let result : Array[(Int32, Int32)] = Array(capacity=pairs.length())
  for pair in pairs {
    result.push((pair.residue1, pair.residue2))
  }
  result
}

///|
fn AtomArray::biotite_pair_edges(
  self : AtomArray,
  first : Int32,
  second : Int32,
) -> (NucleotideEdge, NucleotideEdge) {
  let starts = self.get_residue_starts()
  let ends = self.get_residue_ends()
  let mut first_res = 0
  let mut second_res = 0
  for i = 0; i < starts.length(); i = i + 1 {
    if starts[i] <= first && first < ends[i] {
      first_res = i
    }
    if starts[i] <= second && second < ends[i] {
      second_res = i
    }
  }
  let first_start = starts[first_res]
  let first_end = ends[first_res]
  let second_start = starts[second_res]
  let second_end = ends[second_res]
  let first_edge = if self.biotite_residue_has_atom(
      first_start, first_end, "N7",
    ) {
    NucleotideEdge::Hoogsteen
  } else if self.biotite_residue_has_atom(first_start, first_end, "O2'") {
    NucleotideEdge::Sugar
  } else {
    NucleotideEdge::WatsonCrick
  }
  let second_edge = if self.biotite_residue_has_atom(
      second_start, second_end, "N7",
    ) {
    NucleotideEdge::Hoogsteen
  } else if self.biotite_residue_has_atom(second_start, second_end, "O2'") {
    NucleotideEdge::Sugar
  } else {
    NucleotideEdge::WatsonCrick
  }
  (first_edge, second_edge)
}

///|
pub fn base_pairs_edge(
  atom_array : AtomArray,
  base_pairs : Array[(Int32, Int32)],
) -> Array[(NucleotideEdge, NucleotideEdge)] {
  let result : Array[(NucleotideEdge, NucleotideEdge)] = Array(
    capacity=base_pairs.length(),
  )
  for pair in base_pairs {
    result.push(atom_array.biotite_pair_edges(pair.0, pair.1))
  }
  result
}

///|
fn AtomArray::biotite_glycosidic_orientation(
  self : AtomArray,
  first : Int32,
  second : Int32,
) -> GlycosidicBond {
  let starts = self.get_residue_starts()
  let ends = self.get_residue_ends()
  let mut first_res = 0
  for i = 0; i < starts.length(); i = i + 1 {
    if starts[i] <= first && first < ends[i] {
      first_res = i
    }
  }
  let start = starts[first_res]
  let end = ends[first_res]
  let o4 = self.biotite_residue_atom_index(start, end, "O4'")
  let c1 = self.biotite_residue_atom_index(start, end, "C1'")
  let n9 = self.biotite_residue_atom_index(start, end, "N9")
  let c4 = self.biotite_residue_atom_index(start, end, "C4")
  let n1 = self.biotite_residue_atom_index(start, end, "N1")
  let c2 = self.biotite_residue_atom_index(start, end, "C2")
  let angle = match (o4, c1, n9, c4, n1, c2) {
    (Some(a), Some(b), Some(c), Some(d), _, _) => self.dihedral(a, b, c, d)
    (Some(a), Some(b), _, _, Some(c), Some(d)) => self.dihedral(a, b, c, d)
    _ => None
  }
  match angle {
    Some(value) =>
      if value >= 0.0 && value < 90.0 {
        GlycosidicBond::Syn
      } else {
        GlycosidicBond::Anti
      }
    None => GlycosidicBond::Anti
  }
}

///|
pub fn base_pairs_glycosidic_bond(
  atom_array : AtomArray,
  base_pairs : Array[(Int32, Int32)],
) -> Array[GlycosidicBond] {
  let result : Array[GlycosidicBond] = Array(capacity=base_pairs.length())
  for pair in base_pairs {
    result.push(atom_array.biotite_glycosidic_orientation(pair.0, pair.1))
  }
  result
}

///|
fn AtomArray::biotite_base_center_normal(
  self : AtomArray,
  start : Int32,
  end : Int32,
) -> (Vector3, Vector3) {
  let indices : Array[Int32] = []
  for i = start; i < end; i = i + 1 {
    let name = to_uppercase(self.names[i])
    if name == "N1" ||
      name == "C2" ||
      name == "N3" ||
      name == "C4" ||
      name == "C5" ||
      name == "C6" ||
      name == "N7" ||
      name == "C8" ||
      name == "N9" ||
      name == "O2" ||
      name == "N2" ||
      name == "O6" ||
      name == "N4" ||
      name == "O4" {
      indices.push(i)
    }
  }
  if indices.length() < 3 {
    return (Vector3::zero(), Vector3::unit_z())
  }
  let mut center = Vector3::zero()
  for idx in indices {
    center = center.add(self.coords[idx])
  }
  center = center.scale(1.0 / indices.length().to_double())
  let first = self.coords[indices[0]].sub(center)
  let second = self.coords[indices[1]].sub(center)
  let normal = first.cross(second)
  (
    center,
    if normal.norm() < 1.0e-8 {
      Vector3::unit_z()
    } else {
      normal.normalize()
    },
  )
}

///|
fn AtomArray::biotite_residue_base_atom_count(
  self : AtomArray,
  start : Int32,
  end : Int32,
) -> Int32 {
  let mut count = 0
  for i = start; i < end; i = i + 1 {
    let name = to_uppercase(self.names[i])
    if name == "N1" ||
      name == "C2" ||
      name == "N3" ||
      name == "C4" ||
      name == "C5" ||
      name == "C6" ||
      name == "N7" ||
      name == "C8" ||
      name == "N9" ||
      name == "O2" ||
      name == "N2" ||
      name == "O6" ||
      name == "N4" ||
      name == "O4" {
      count = count + 1
    }
  }
  count
}

///|
pub fn AtomArray::base_stacking(
  self : AtomArray,
  max_distance~ : Double = 5.5,
) -> Array[BaseStacking] {
  let starts = self.get_residue_starts()
  let ends = self.get_residue_ends()
  let centers : Array[Vector3] = Array(capacity=starts.length())
  let normals : Array[Vector3] = Array(capacity=starts.length())
  let base_indices : Array[Int32] = []
  for i = 0; i < starts.length(); i = i + 1 {
    if biotite_nucleotide_is_base(self.res_names[starts[i]]) &&
      self.biotite_residue_base_atom_count(starts[i], ends[i]) >= 3 {
      let (center, normal) = self.biotite_base_center_normal(starts[i], ends[i])
      centers.push(center)
      normals.push(normal)
      base_indices.push(i)
    }
  }
  let result : Array[BaseStacking] = []
  for i = 0; i < base_indices.length(); i = i + 1 {
    for j = i + 1; j < base_indices.length(); j = j + 1 {
      let distance = centers[i].distance(centers[j])
      if distance > max_distance {
        continue
      }
      let mut angle = normals[i].angle_degrees(normals[j])
      if angle > 90.0 {
        angle = 180.0 - angle
      }
      if angle <= 30.0 {
        result.push(BaseStacking::{
          residue1: base_indices[i],
          residue2: base_indices[j],
          distance,
          angle,
          stacking_type: "parallel",
        })
      }
    }
  }
  result
}

///|
fn AtomArray::biotite_nucleotide_dihedral(
  self : AtomArray,
  residue_index : Int32,
  atoms : Array[String],
) -> Double? {
  let starts = self.get_residue_starts()
  let ends = self.get_residue_ends()
  if residue_index < 0 || residue_index >= starts.length() {
    return None
  }
  let start = starts[residue_index]
  let end = ends[residue_index]
  let a = self.biotite_residue_atom_index(start, end, atoms[0])
  let b = self.biotite_residue_atom_index(start, end, atoms[1])
  let c = self.biotite_residue_atom_index(start, end, atoms[2])
  let d = self.biotite_residue_atom_index(start, end, atoms[3])
  match (a, b, c, d) {
    (Some(ai), Some(bi), Some(ci), Some(di)) => self.dihedral(ai, bi, ci, di)
    _ => None
  }
}

///|
pub fn nucleotide_dihedral_backbone(
  atom_array : AtomArray,
) -> (
  Array[Double?],
  Array[Double?],
  Array[Double?],
  Array[Double?],
  Array[Double?],
  Array[Double?],
) {
  let starts = atom_array.get_residue_starts()
  let n = starts.length()
  let alpha : Array[Double?] = Array::make(n, None)
  let beta : Array[Double?] = Array::make(n, None)
  let gamma : Array[Double?] = Array::make(n, None)
  let delta : Array[Double?] = Array::make(n, None)
  let epsilon : Array[Double?] = Array::make(n, None)
  let zeta : Array[Double?] = Array::make(n, None)
  for i = 0; i < n; i = i + 1 {
    if !biotite_nucleotide_is_base(atom_array.res_names[starts[i]]) {
      continue
    }
    beta[i] = atom_array.biotite_nucleotide_dihedral(i, [
      "P", "O5'", "C5'", "C4'",
    ])
    gamma[i] = atom_array.biotite_nucleotide_dihedral(i, [
      "O5'", "C5'", "C4'", "C3'",
    ])
    delta[i] = atom_array.biotite_nucleotide_dihedral(i, [
      "C5'", "C4'", "C3'", "O3'",
    ])
    if i > 0 {
      let prev_start = starts[i - 1]
      let prev_end = starts[i]
      if atom_array.chain_ids[prev_start] == atom_array.chain_ids[starts[i]] {
        let prev_o3 = atom_array.biotite_residue_atom_index(
          prev_start, prev_end, "O3'",
        )
        let p = atom_array.biotite_residue_atom_index(
          starts[i],
          atom_array.get_residue_ends()[i],
          "P",
        )
        let o5 = atom_array.biotite_residue_atom_index(
          starts[i],
          atom_array.get_residue_ends()[i],
          "O5'",
        )
        let c5 = atom_array.biotite_residue_atom_index(
          starts[i],
          atom_array.get_residue_ends()[i],
          "C5'",
        )
        match (prev_o3, p, o5, c5) {
          (Some(a), Some(b), Some(c), Some(d)) =>
            alpha[i] = atom_array.dihedral(a, b, c, d)
          _ => ()
        }
      }
    }
    if i + 1 < n &&
      atom_array.chain_ids[starts[i]] == atom_array.chain_ids[starts[i + 1]] {
      let next_start = starts[i + 1]
      let next_end = atom_array.get_residue_ends()[i + 1]
      let c4 = atom_array.biotite_residue_atom_index(
        starts[i],
        atom_array.get_residue_ends()[i],
        "C4'",
      )
      let c3 = atom_array.biotite_residue_atom_index(
        starts[i],
        atom_array.get_residue_ends()[i],
        "C3'",
      )
      let o3 = atom_array.biotite_residue_atom_index(
        starts[i],
        atom_array.get_residue_ends()[i],
        "O3'",
      )
      let next_p = atom_array.biotite_residue_atom_index(
        next_start, next_end, "P",
      )
      let next_o5 = atom_array.biotite_residue_atom_index(
        next_start, next_end, "O5'",
      )
      match (c4, c3, o3, next_p) {
        (Some(a), Some(b), Some(c), Some(d)) =>
          epsilon[i] = atom_array.dihedral(a, b, c, d)
        _ => ()
      }
      match (c3, o3, next_p, next_o5) {
        (Some(a), Some(b), Some(c), Some(d)) =>
          zeta[i] = atom_array.dihedral(a, b, c, d)
        _ => ()
      }
    }
  }
  (alpha, beta, gamma, delta, epsilon, zeta)
}

///|
pub fn nucleotide_dihedral_side_chain(atom_array : AtomArray) -> Array[Double?] {
  let starts = atom_array.get_residue_starts()
  let ends = atom_array.get_residue_ends()
  let result : Array[Double?] = Array(capacity=starts.length())
  for i = 0; i < starts.length(); i = i + 1 {
    if !biotite_nucleotide_is_base(atom_array.res_names[starts[i]]) {
      result.push(None)
      continue
    }
    let o4 = atom_array.biotite_residue_atom_index(starts[i], ends[i], "O4'")
    let c1 = atom_array.biotite_residue_atom_index(starts[i], ends[i], "C1'")
    let n9 = atom_array.biotite_residue_atom_index(starts[i], ends[i], "N9")
    let c4 = atom_array.biotite_residue_atom_index(starts[i], ends[i], "C4")
    let n1 = atom_array.biotite_residue_atom_index(starts[i], ends[i], "N1")
    let c2 = atom_array.biotite_residue_atom_index(starts[i], ends[i], "C2")
    let angle = match (o4, c1, n9, c4, n1, c2) {
      (Some(a), Some(b), Some(c), Some(d), _, _) =>
        atom_array.dihedral(a, b, c, d)
      (Some(a), Some(b), _, _, Some(c), Some(d)) =>
        atom_array.dihedral(a, b, c, d)
      _ => None
    }
    result.push(angle)
  }
  result
}

///|
pub fn NucleotideEdge::to_string(self : NucleotideEdge) -> String {
  match self {
    WatsonCrick => "WatsonCrick"
    Hoogsteen => "Hoogsteen"
    Sugar => "Sugar"
  }
}

///|
pub fn GlycosidicBond::to_string(self : GlycosidicBond) -> String {
  match self {
    Anti => "Anti"
    Syn => "Syn"
  }
}
