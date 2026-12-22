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
  name == "DU" ||
  name == "I" ||
  name == "DI"
}

///|
fn biotite_nucleotide_common_atoms(res_name : String) -> Array[String] {
  let name = to_uppercase(res_name)
  if name == "A" || name == "DA" {
    ["N1", "C2", "N3", "C4", "C5", "C6", "N6", "N7", "C8", "N9"]
  } else if name == "G" || name == "DG" {
    ["N1", "C2", "N2", "N3", "C4", "C5", "C6", "O6", "N7", "C8", "N9"]
  } else if name == "I" || name == "DI" {
    ["N1", "C2", "N3", "C4", "C5", "C6", "O6", "N7", "C8", "N9"]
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
  } else if name == "I" || name == "DI" {
    "I"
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
fn biotite_nucleotide_reference_coords(code : String) -> Map[String, Vector3] {
  let result : Map[String, Vector3] = Map([])
  result["C4"] = Vector3::new(0.0, 0.0, 0.0)
  result["C5"] = Vector3::new(1.39, 0.0, 0.0)
  result["C6"] = Vector3::new(2.085, 1.204, 0.0)
  result["N1"] = Vector3::new(1.39, 2.408, 0.0)
  result["C2"] = Vector3::new(0.0, 2.408, 0.0)
  result["N3"] = Vector3::new(-0.695, 1.204, 0.0)
  if code == "A" || code == "G" || code == "I" {
    result["N9"] = Vector3::new(-0.423, -1.303, 0.0)
    result["C8"] = Vector3::new(0.272, -2.483, 0.0)
    result["N7"] = Vector3::new(0.967, -1.303, 0.0)
    if code == "A" {
      result["N6"] = Vector3::new(3.315, 1.737, 0.0)
    } else {
      result["O6"] = Vector3::new(3.214, 1.694, 0.0)
      if code == "G" {
        result["N2"] = Vector3::new(-0.481, 3.658, 0.0)
      }
    }
  } else {
    result["O2"] = Vector3::new(-0.615, 3.473, 0.0)
    if code == "C" {
      result["N4"] = Vector3::new(-0.665, -1.152, 0.0)
    } else {
      result["O4"] = Vector3::new(-0.615, -1.065, 0.0)
    }
  }
  result["C1'"] = Vector3::new(0.0, -3.0, 0.0)
  result["C2'"] = Vector3::new(1.0, -4.2, 0.0)
  result["C3'"] = Vector3::new(2.3, -3.8, 0.0)
  result["C4'"] = Vector3::new(2.2, -2.4, 0.0)
  result["O4'"] = Vector3::new(1.0, -1.8, 0.0)
  result["O3'"] = Vector3::new(3.2, -4.6, 0.0)
  if code != "T" && code != "DT" {
    result["O2'"] = Vector3::new(1.2, -5.4, 0.0)
  }
  result
}

///|
fn biotite_nucleotide_match_atoms(
  code : String,
  include_sugar : Bool,
) -> Array[String] {
  let result = biotite_nucleotide_common_atoms(code).copy()
  if include_sugar {
    for atom_name in ["C1'", "C2'", "C3'", "C4'", "O4'", "O3'"] {
      if !result.contains(atom_name) {
        result.push(atom_name)
      }
    }
    if code == "A" || code == "C" || code == "G" || code == "U" {
      result.push("O2'")
    }
  }
  result
}

///|
/// 教学简化版（按原子名精确匹配 + 首现参考坐标）。官方语义版（Olson2001
/// 标准参考帧 + RMSD 最佳匹配 + 逐候选收紧）见 `biotite_map_nucleotide`。
pub fn map_nucleotide(
  residue : AtomArray,
  min_atoms_per_base~ : Int32 = 3,
  rmsd_cutoff~ : Double = 0.28,
  include_sugar~ : Bool = false,
) -> (String?, Bool) {
  let res_name = if residue.len() > 0 { residue.res_names[0] } else { "" }
  let exact = biotite_nucleotide_is_base(res_name)
  if exact {
    return (Some(biotite_nucleotide_one_letter(res_name)), true)
  }
  if residue.len() == 0 {
    return (None, false)
  }
  let coords : Map[String, Vector3] = Map([])
  for i = 0; i < residue.len(); i = i + 1 {
    coords[to_uppercase(residue.names[i])] = residue.coords[i]
  }
  let candidates = ["A", "G", "C", "T", "U", "I"]
  let mut best = ""
  let mut best_count = 0
  let mut best_rmsd = 1.0e30
  for code in candidates {
    let reference = biotite_nucleotide_reference_coords(code)
    let residue_points : Array[AtomCoordinate] = []
    let reference_points : Array[AtomCoordinate] = []
    for atom_name in biotite_nucleotide_match_atoms(code, include_sugar) {
      match (coords.get(atom_name), reference.get(atom_name)) {
        (Some(point), Some(ref_point)) => {
          residue_points.push(AtomCoordinate::new(point.x, point.y, point.z))
          reference_points.push(
            AtomCoordinate::new(ref_point.x, ref_point.y, ref_point.z),
          )
        }
        _ => ()
      }
    }
    let count = residue_points.length()
    if count < min_atoms_per_base {
      continue
    }
    let rmsd = if count >= 3 {
      let (_, value) = superimpose(residue_points, reference_points)
      value
    } else {
      0.0
    }
    let clearly_better = rmsd < best_rmsd - 1.0e-9
    let nearly_equal = rmsd <= best_rmsd + 1.0e-9
    if clearly_better || (nearly_equal && count > best_count) {
      best = code
      best_count = count
      best_rmsd = rmsd
    }
  }
  if best_count < min_atoms_per_base || best_rmsd > rmsd_cutoff {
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
/// 教学简化版（仅 N/O 原子距离判定）。官方 DSSR 语义版（五准则 + 标准碱基
/// 参考帧映射 + unique 去重）见 `AtomArray::biotite_base_pairs`。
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
fn biotite_nucleotide_edge_atoms(
  code : String,
  edge : NucleotideEdge,
) -> Array[String] {
  let purine = code == "A" || code == "G" || code == "I"
  match edge {
    NucleotideEdge::WatsonCrick =>
      if purine {
        ["N1", "C2", "N6", "O6"]
      } else {
        ["N3", "C4", "N4", "O4"]
      }
    NucleotideEdge::Hoogsteen =>
      if purine {
        ["N7", "C8", "N6", "O6"]
      } else {
        ["N3", "C2", "O2"]
      }
    NucleotideEdge::Sugar =>
      if purine {
        ["N3", "C4", "N9"]
      } else {
        ["N1", "C2", "O2"]
      }
  }
}

///|
/// Hydrogen-bond role of a base atom: 1 = donor, -1 = acceptor, 0 = neither.
/// Based on the standard tautomers of A/G/C/T/U.
fn biotite_nucleotide_atom_role(code : String, atom_name : String) -> Int32 {
  let name = to_uppercase(atom_name)
  if code == "A" {
    if name == "N6" {
      1
    } else if name == "N1" || name == "N3" || name == "N7" {
      -1
    } else {
      0
    }
  } else if code == "G" {
    if name == "N1" || name == "N2" {
      1
    } else if name == "O6" || name == "N3" || name == "N7" {
      -1
    } else {
      0
    }
  } else if code == "I" {
    if name == "N1" {
      1
    } else if name == "O6" || name == "N3" || name == "N7" {
      -1
    } else {
      0
    }
  } else if code == "C" {
    if name == "N4" {
      1
    } else if name == "O2" {
      -1
    } else {
      0
    }
  } else if code == "T" || code == "U" {
    if name == "O2" || name == "O4" {
      -1
    } else {
      0
    }
  } else {
    0
  }
}

///|
fn biotite_nucleotide_edge_atom_set(code : String) -> Map[String, Bool] {
  let result : Map[String, Bool] = Map([])
  for
    edge in [
      NucleotideEdge::WatsonCrick,
      NucleotideEdge::Hoogsteen,
      NucleotideEdge::Sugar,
    ] {
    for atom_name in biotite_nucleotide_edge_atoms(code, edge) {
      result[atom_name] = true
    }
  }
  result
}

///|
fn AtomArray::biotite_residue_edge_from_hbonds(
  self : AtomArray,
  start : Int32,
  end : Int32,
  other_start : Int32,
  other_end : Int32,
) -> NucleotideEdge? {
  let code = biotite_nucleotide_one_letter(self.res_names[start])
  let other_code = biotite_nucleotide_one_letter(self.res_names[other_start])
  if code.length() == 0 || other_code.length() == 0 {
    return None
  }
  let code_set = biotite_nucleotide_edge_atom_set(code)
  let other_set = biotite_nucleotide_edge_atom_set(other_code)
  let participating : Map[String, Bool] = Map([])
  let mut has_hbond = false
  for i = start; i < end; i = i + 1 {
    let atom_name = to_uppercase(self.names[i])
    if !code_set.contains(atom_name) {
      continue
    }
    for j = other_start; j < other_end; j = j + 1 {
      let other_name = to_uppercase(self.names[j])
      if !other_set.contains(other_name) {
        continue
      }
      let distance = self.coords[i].distance(self.coords[j])
      if distance >= 2.5 && distance <= 3.4 {
        participating[atom_name] = true
        has_hbond = true
      }
    }
  }
  if !has_hbond {
    return None
  }
  let wc_atoms = biotite_nucleotide_edge_atoms(
    code,
    NucleotideEdge::WatsonCrick,
  )
  let hoogsteen_atoms = biotite_nucleotide_edge_atoms(
    code,
    NucleotideEdge::Hoogsteen,
  )
  let sugar_atoms = biotite_nucleotide_edge_atoms(code, NucleotideEdge::Sugar)
  let mut wc_count = 0
  let mut hoogsteen_count = 0
  let mut sugar_count = 0
  for atom_name in participating.keys() {
    if wc_atoms.contains(atom_name) {
      wc_count = wc_count + 1
    }
    if hoogsteen_atoms.contains(atom_name) {
      hoogsteen_count = hoogsteen_count + 1
    }
    if sugar_atoms.contains(atom_name) {
      sugar_count = sugar_count + 1
    }
  }
  if wc_count == 0 && hoogsteen_count == 0 && sugar_count == 0 {
    return None
  }
  if wc_count > 0 && wc_count >= hoogsteen_count && wc_count >= sugar_count {
    Some(NucleotideEdge::WatsonCrick)
  } else if sugar_count > 0 && sugar_count >= hoogsteen_count {
    Some(NucleotideEdge::Sugar)
  } else if hoogsteen_count > 0 {
    Some(NucleotideEdge::Hoogsteen)
  } else {
    Some(NucleotideEdge::WatsonCrick)
  }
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
  let first_edge = match
    self.biotite_residue_edge_from_hbonds(
      first_start, first_end, second_start, second_end,
    ) {
    Some(edge) => edge
    None =>
      if self.biotite_residue_has_atom(first_start, first_end, "N7") {
        NucleotideEdge::Hoogsteen
      } else if self.biotite_residue_has_atom(first_start, first_end, "O2'") {
        NucleotideEdge::Sugar
      } else {
        NucleotideEdge::WatsonCrick
      }
  }
  let second_edge = match
    self.biotite_residue_edge_from_hbonds(
      second_start, second_end, first_start, first_end,
    ) {
    Some(edge) => edge
    None =>
      if self.biotite_residue_has_atom(second_start, second_end, "N7") {
        NucleotideEdge::Hoogsteen
      } else if self.biotite_residue_has_atom(second_start, second_end, "O2'") {
        NucleotideEdge::Sugar
      } else {
        NucleotideEdge::WatsonCrick
      }
  }
  (first_edge, second_edge)
}

///|
/// 教学简化版（距离近似 hydrogen bond 的边分类）。官方 Leontis-Westhof
/// 语义版见 `biotite_base_pairs_edge`。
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
  _second : Int32,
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
      if value >= -90.0 && value <= 90.0 {
        GlycosidicBond::Syn
      } else {
        GlycosidicBond::Anti
      }
    None => GlycosidicBond::Anti
  }
}

///|
/// 教学简化版（二面角 Syn/Anti 判定）。官方 CIS/TRANS 语义版见
/// `biotite_base_pairs_glycosidic_bond`。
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
fn AtomArray::biotite_glycosidic_vector(
  self : AtomArray,
  start : Int32,
  end : Int32,
) -> Vector3? {
  let c1 = self.biotite_residue_atom_index(start, end, "C1'")
  let n9 = self.biotite_residue_atom_index(start, end, "N9")
  let n1 = self.biotite_residue_atom_index(start, end, "N1")
  match (c1, n9, n1) {
    (Some(sugar), Some(anchor), _) =>
      Some(self.coords[sugar].sub(self.coords[anchor]))
    (Some(sugar), _, Some(anchor)) =>
      Some(self.coords[sugar].sub(self.coords[anchor]))
    _ => None
  }
}

///|
fn AtomArray::biotite_base_pair_is_cis(
  self : AtomArray,
  first_start : Int32,
  first_end : Int32,
  second_start : Int32,
  second_end : Int32,
) -> Bool {
  let (first_center, _) = self.biotite_base_center_normal(
    first_start, first_end,
  )
  let (second_center, _) = self.biotite_base_center_normal(
    second_start, second_end,
  )
  let axis = second_center.sub(first_center)
  match
    (
      self.biotite_glycosidic_vector(first_start, first_end),
      self.biotite_glycosidic_vector(second_start, second_end),
    ) {
    (Some(first_vector), Some(second_vector)) =>
      first_vector.dot(axis) * second_vector.dot(axis) >= 0.0
    _ => true
  }
}

///|
/// 教学简化版（边分类 + cis/trans 组合判定）。官方语义版见
/// `biotite_base_pairs_edge` + `biotite_base_pairs_glycosidic_bond`。
pub fn base_pairs_edge_cis_trans(
  atom_array : AtomArray,
  base_pairs : Array[(Int32, Int32)],
) -> Array[(NucleotideEdge, NucleotideEdge, Bool)] {
  let result : Array[(NucleotideEdge, NucleotideEdge, Bool)] = Array(
    capacity=base_pairs.length(),
  )
  let starts = atom_array.get_residue_starts()
  let ends = atom_array.get_residue_ends()
  for pair in base_pairs {
    let (first_edge, second_edge) = atom_array.biotite_pair_edges(
      pair.0,
      pair.1,
    )
    let mut first_res = 0
    let mut second_res = 0
    for i = 0; i < starts.length(); i = i + 1 {
      if starts[i] <= pair.0 && pair.0 < ends[i] {
        first_res = i
      }
      if starts[i] <= pair.1 && pair.1 < ends[i] {
        second_res = i
      }
    }
    let is_cis = atom_array.biotite_base_pair_is_cis(
      starts[first_res],
      ends[first_res],
      starts[second_res],
      ends[second_res],
    )
    result.push((first_edge, second_edge, is_cis))
  }
  result
}

///|
pub struct BasePairInteraction {
  residue1 : Int32
  residue2 : Int32
  edge1 : NucleotideEdge
  edge2 : NucleotideEdge
  is_cis : Bool
  donor_acceptor_pairs : Array[(String, String)]
}

///|
pub fn BasePairInteraction::residue1(self : BasePairInteraction) -> Int32 {
  self.residue1
}

///|
pub fn BasePairInteraction::residue2(self : BasePairInteraction) -> Int32 {
  self.residue2
}

///|
pub fn BasePairInteraction::edge1(self : BasePairInteraction) -> NucleotideEdge {
  self.edge1
}

///|
pub fn BasePairInteraction::edge2(self : BasePairInteraction) -> NucleotideEdge {
  self.edge2
}

///|
pub fn BasePairInteraction::is_cis(self : BasePairInteraction) -> Bool {
  self.is_cis
}

///|
pub fn BasePairInteraction::donor_acceptor_pairs(
  self : BasePairInteraction,
) -> Array[(String, String)] {
  self.donor_acceptor_pairs
}

///|
pub fn BasePairInteraction::to_string(self : BasePairInteraction) -> String {
  let pairs = StringBuilder()
  let mut count = 0
  for pair in self.donor_acceptor_pairs {
    if count > 0 {
      pairs.write_string(",")
    }
    pairs.write_string(pair.0 + ">" + pair.1)
    count = count + 1
  }
  let orientation = if self.is_cis { "cis" } else { "trans" }
  self.edge1.to_string() +
  "-" +
  self.edge2.to_string() +
  "-" +
  orientation +
  ":" +
  pairs.to_string()
}

///|
pub fn base_pairs_interaction(
  atom_array : AtomArray,
  base_pairs : Array[(Int32, Int32)],
) -> Array[BasePairInteraction] {
  let result : Array[BasePairInteraction] = Array(capacity=base_pairs.length())
  let starts = atom_array.get_residue_starts()
  let ends = atom_array.get_residue_ends()
  for pair in base_pairs {
    let (first_edge, second_edge) = atom_array.biotite_pair_edges(
      pair.0,
      pair.1,
    )
    let mut first_res = 0
    let mut second_res = 0
    for i = 0; i < starts.length(); i = i + 1 {
      if starts[i] <= pair.0 && pair.0 < ends[i] {
        first_res = i
      }
      if starts[i] <= pair.1 && pair.1 < ends[i] {
        second_res = i
      }
    }
    let first_start = starts[first_res]
    let first_end = ends[first_res]
    let second_start = starts[second_res]
    let second_end = ends[second_res]
    let (first_center, _) = atom_array.biotite_base_center_normal(
      first_start, first_end,
    )
    let (second_center, _) = atom_array.biotite_base_center_normal(
      second_start, second_end,
    )
    let axis = second_center.sub(first_center)
    let first_code = biotite_nucleotide_one_letter(
      atom_array.res_names[first_start],
    )
    let second_code = biotite_nucleotide_one_letter(
      atom_array.res_names[second_start],
    )
    let first_set = biotite_nucleotide_edge_atom_set(first_code)
    let second_set = biotite_nucleotide_edge_atom_set(second_code)
    let pairs : Array[(String, String)] = []
    let mut projection_sum = 0.0
    for i = first_start; i < first_end; i = i + 1 {
      let first_name = to_uppercase(atom_array.names[i])
      if !first_set.contains(first_name) {
        continue
      }
      for j = second_start; j < second_end; j = j + 1 {
        let second_name = to_uppercase(atom_array.names[j])
        if !second_set.contains(second_name) {
          continue
        }
        let distance = atom_array.coords[i].distance(atom_array.coords[j])
        if distance < 2.5 || distance > 3.4 {
          continue
        }
        let first_element = atom_array.elements[i]
        let second_element = atom_array.elements[j]
        let first_role = biotite_nucleotide_atom_role(first_code, first_name)
        let second_role = biotite_nucleotide_atom_role(second_code, second_name)
        let mut donor_coord = atom_array.coords[i]
        let mut acceptor_coord = atom_array.coords[j]
        let mut has_pair = false
        if first_role == 1 && second_role == -1 {
          pairs.push((first_name, second_name))
          donor_coord = atom_array.coords[i]
          acceptor_coord = atom_array.coords[j]
          has_pair = true
        } else if first_role == -1 && second_role == 1 {
          pairs.push((second_name, first_name))
          donor_coord = atom_array.coords[j]
          acceptor_coord = atom_array.coords[i]
          has_pair = true
        } else if first_role == 0 || second_role == 0 {
          if first_element == "N" && second_element == "O" {
            pairs.push((first_name, second_name))
            donor_coord = atom_array.coords[i]
            acceptor_coord = atom_array.coords[j]
            has_pair = true
          } else if first_element == "O" && second_element == "N" {
            pairs.push((second_name, first_name))
            donor_coord = atom_array.coords[j]
            acceptor_coord = atom_array.coords[i]
            has_pair = true
          } else if first_element == "N" && second_element == "N" {
            pairs.push((first_name, second_name))
          }
        }
        if has_pair {
          projection_sum = projection_sum +
            acceptor_coord.sub(donor_coord).dot(axis)
        }
      }
    }
    let has_glycosidic = match
      (
        atom_array.biotite_glycosidic_vector(first_start, first_end),
        atom_array.biotite_glycosidic_vector(second_start, second_end),
      ) {
      (Some(_), Some(_)) => true
      _ => false
    }
    let is_cis = if has_glycosidic {
      atom_array.biotite_base_pair_is_cis(
        first_start, first_end, second_start, second_end,
      )
    } else {
      projection_sum >= 0.0
    }
    result.push(BasePairInteraction::{
      residue1: first_res,
      residue2: second_res,
      edge1: first_edge,
      edge2: second_edge,
      is_cis,
      donor_acceptor_pairs: pairs,
    })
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
  parallel_angle~ : Double = 30.0,
  t_shaped_angle~ : Double = 60.0,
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
      let raw_angle = normals[i].angle_degrees(normals[j])
      let angle = if raw_angle > 90.0 { 180.0 - raw_angle } else { raw_angle }
      let stacking_type = if raw_angle <= parallel_angle {
        "parallel"
      } else if raw_angle >= 180.0 - parallel_angle {
        "antiparallel"
      } else if angle >= t_shaped_angle {
        "t_shaped"
      } else {
        continue
      }
      result.push(BaseStacking::{
        residue1: base_indices[i],
        residue2: base_indices[j],
        distance,
        angle,
        stacking_type,
      })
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
            if atom_array.coords[a].distance(atom_array.coords[b]) < 2.0 {
              alpha[i] = atom_array.dihedral(a, b, c, d)
            }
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
          if atom_array.coords[c].distance(atom_array.coords[d]) < 2.0 {
            epsilon[i] = atom_array.dihedral(a, b, c, d)
          }
        _ => ()
      }
      match (c3, o3, next_p, next_o5) {
        (Some(a), Some(b), Some(c), Some(d)) =>
          if atom_array.coords[c].distance(atom_array.coords[d]) < 2.0 {
            zeta[i] = atom_array.dihedral(a, b, c, d)
          }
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
