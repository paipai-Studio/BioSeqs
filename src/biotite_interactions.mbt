///|
pub struct AromaticPiStacking {
  ring1 : Array[Int32]
  ring2 : Array[Int32]
  distance : Double
  angle : Double
  offset : Double
  stacking_type : String
}

///|
pub fn AromaticPiStacking::ring1(self : AromaticPiStacking) -> Array[Int32] {
  self.ring1
}

///|
pub fn AromaticPiStacking::ring2(self : AromaticPiStacking) -> Array[Int32] {
  self.ring2
}

///|
pub fn AromaticPiStacking::distance(self : AromaticPiStacking) -> Double {
  self.distance
}

///|
pub fn AromaticPiStacking::angle(self : AromaticPiStacking) -> Double {
  self.angle
}

///|
pub fn AromaticPiStacking::offset(self : AromaticPiStacking) -> Double {
  self.offset
}

///|
pub fn AromaticPiStacking::stacking_type(self : AromaticPiStacking) -> String {
  self.stacking_type
}

///|
pub struct AromaticPiCation {
  ring : Array[Int32]
  atom_index : Int32
  distance : Double
  angle : Double
}

///|
pub fn AromaticPiCation::ring(self : AromaticPiCation) -> Array[Int32] {
  self.ring
}

///|
pub fn AromaticPiCation::atom_index(self : AromaticPiCation) -> Int32 {
  self.atom_index
}

///|
pub fn AromaticPiCation::distance(self : AromaticPiCation) -> Double {
  self.distance
}

///|
pub fn AromaticPiCation::angle(self : AromaticPiCation) -> Double {
  self.angle
}

///|
fn AtomArray::biotite_ring_atoms(self : AtomArray) -> Array[Atom] {
  let atoms : Array[Atom] = Array(capacity=self.len())
  for i = 0; i < self.len(); i = i + 1 {
    let coord = self.coords[i]
    atoms.push(
      Atom::new(
        name=self.names[i],
        coord~,
        resname=self.res_names[i],
        chainid=self.chain_ids[i],
        resseq=self.res_ids[i],
        element=self.elements[i],
      ),
    )
  }
  atoms
}

///|
fn AtomArray::biotite_bond_adjacency(self : AtomArray) -> Array[Array[Int32]] {
  let adjacency : Array[Array[Int32]] = Array(capacity=self.len())
  for _i = 0; _i < self.len(); _i = _i + 1 {
    adjacency.push([])
  }
  for bond in self.bonds.get_bonds() {
    if bond.atom1 >= 0 &&
      bond.atom1 < self.len() &&
      bond.atom2 >= 0 &&
      bond.atom2 < self.len() {
      adjacency[bond.atom1].push(bond.atom2)
      adjacency[bond.atom2].push(bond.atom1)
    }
  }
  adjacency
}

///|
fn biotite_cycle_key(ring : Array[Int32]) -> String {
  let sorted : Array[Int32] = Array(capacity=ring.length())
  for value in ring {
    sorted.push(value)
  }
  sorted.sort()
  let sb = StringBuilder()
  for value in sorted {
    sb.write_string(value.to_string())
    sb.write_char(',')
  }
  sb.to_string()
}

///|
fn biotite_collect_cycles(
  start : Int32,
  current : Int32,
  parent : Int32,
  adjacency : Array[Array[Int32]],
  path : Array[Int32],
  rings : Array[Array[Int32]],
  max_size : Int32,
) -> Unit {
  if path.length() > max_size {
    return
  }
  for neighbour in adjacency[current] {
    if neighbour == parent {
      continue
    }
    if neighbour == start && path.length() >= 3 {
      rings.push(path.copy())
      continue
    }
    if path.contains(neighbour) || path.length() >= max_size {
      continue
    }
    path.push(neighbour)
    biotite_collect_cycles(
      start, neighbour, current, adjacency, path, rings, max_size,
    )
    ignore(path.pop())
  }
}

///|
fn AtomArray::biotite_bond_rings(
  self : AtomArray,
  max_size : Int32,
) -> Array[Ring] {
  let adjacency = self.biotite_bond_adjacency()
  let raw : Array[Array[Int32]] = []
  for start = 0; start < self.len(); start = start + 1 {
    if adjacency[start].length() == 0 {
      continue
    }
    biotite_collect_cycles(start, start, -1, adjacency, [start], raw, max_size)
  }
  let seen : Map[String, Bool] = Map([])
  let result : Array[Ring] = []
  for ring in raw {
    let key = biotite_cycle_key(ring)
    if seen.contains(key) {
      continue
    }
    seen[key] = true
    result.push(Ring::{
      atom_indices: ring,
      size: ring.length(),
      is_aromatic: self.biotite_ring_is_aromatic(ring),
    })
  }
  result
}

///|
fn AtomArray::biotite_ring_bond_type(
  self : AtomArray,
  first : Int32,
  second : Int32,
) -> BondType? {
  for bond in self.bonds.get_bonds() {
    if (bond.atom1 == first && bond.atom2 == second) ||
      (bond.atom1 == second && bond.atom2 == first) {
      return Some(bond.bond_type)
    }
  }
  None
}

///|
fn AtomArray::biotite_ring_is_aromatic(
  self : AtomArray,
  ring : Array[Int32],
) -> Bool {
  if ring.length() != 5 && ring.length() != 6 {
    return false
  }
  for index in ring {
    let element = to_uppercase(self.elements[index])
    if element != "C" && element != "N" && element != "O" && element != "S" {
      return false
    }
  }
  let aromatic_annotation = self.get_annotation_bool("aromatic")
  let mut aromatic_bonds = 0
  let mut double_bonds = 0
  for i = 0; i < ring.length(); i = i + 1 {
    let first = ring[i]
    let second = ring[(i + 1) % ring.length()]
    match self.biotite_ring_bond_type(first, second) {
      Some(bond_type) =>
        if bond_type.to_string() == "AROMATIC" {
          aromatic_bonds = aromatic_bonds + 1
        } else if bond_type.to_string() == "DOUBLE" {
          double_bonds = double_bonds + 1
        }
      None => ()
    }
  }
  if aromatic_bonds == ring.length() {
    return true
  }
  match aromatic_annotation {
    Some(values) => {
      let mut all_aromatic = true
      for index in ring {
        if index >= values.length() || !values[index] {
          all_aromatic = false
          break
        }
      }
      if all_aromatic {
        return true
      }
    }
    None => ()
  }
  if ring.length() == 6 && double_bonds == 3 {
    return true
  }
  if ring.length() == 5 && double_bonds == 2 {
    return true
  }
  false
}

///|
pub fn AtomArray::find_aromatic_rings(
  self : AtomArray,
  max_size~ : Int32 = 7,
) -> Array[Ring] {
  let rings = if self.bonds.len() > 0 {
    self.biotite_bond_rings(max_size)
  } else {
    detect_rings(self.biotite_ring_atoms(), max_size~)
  }
  let result : Array[Ring] = []
  for ring in rings {
    if ring.is_aromatic {
      result.push(ring)
    }
  }
  result
}

///|
fn AtomArray::biotite_ring_center(self : AtomArray, ring : Ring) -> Vector3 {
  let mut center = Vector3::zero()
  for atom_index in ring.atom_indices {
    center = center.add(self.coords[atom_index])
  }
  let n = ring.atom_indices.length()
  if n == 0 {
    center
  } else {
    center.scale(1.0 / n.to_double())
  }
}

///|
fn AtomArray::biotite_ring_normal(self : AtomArray, ring : Ring) -> Vector3 {
  let n = ring.atom_indices.length()
  if n < 3 {
    return Vector3::unit_z()
  }
  let center = self.biotite_ring_center(ring)
  let first = self.coords[ring.atom_indices[0]].sub(center)
  let second = self.coords[ring.atom_indices[1]].sub(center)
  let normal = first.cross(second)
  if normal.norm() < 1.0e-8 {
    Vector3::unit_z()
  } else {
    normal.normalize()
  }
}

///|
fn biotite_ring_contains(ring : Ring, atom_index : Int32) -> Bool {
  for value in ring.atom_indices {
    if value == atom_index {
      return true
    }
  }
  false
}

///|
pub fn AtomArray::find_stacking_interactions(
  self : AtomArray,
  max_distance~ : Double = 6.0,
  max_offset~ : Double = 2.5,
) -> Array[AromaticPiStacking] {
  let rings = self.find_aromatic_rings()
  let result : Array[AromaticPiStacking] = []
  for i = 0; i < rings.length(); i = i + 1 {
    let center1 = self.biotite_ring_center(rings[i])
    let normal1 = self.biotite_ring_normal(rings[i])
    for j = i + 1; j < rings.length(); j = j + 1 {
      let center2 = self.biotite_ring_center(rings[j])
      let normal2 = self.biotite_ring_normal(rings[j])
      let distance = center1.distance(center2)
      if distance > max_distance {
        continue
      }
      let mut angle = normal1.angle_degrees(normal2)
      if angle > 90.0 {
        angle = 180.0 - angle
      }
      let delta = center2.sub(center1)
      let normal_component = normal1.scale(delta.dot(normal1))
      let offset = delta.sub(normal_component).norm()
      if offset > max_offset {
        continue
      }
      if angle <= 30.0 {
        result.push(AromaticPiStacking::{
          ring1: rings[i].atom_indices,
          ring2: rings[j].atom_indices,
          distance,
          angle,
          offset,
          stacking_type: "parallel",
        })
      } else if angle >= 60.0 && offset <= 2.0 {
        result.push(AromaticPiStacking::{
          ring1: rings[i].atom_indices,
          ring2: rings[j].atom_indices,
          distance,
          angle,
          offset,
          stacking_type: "t-shaped",
        })
      }
    }
  }
  result
}

///|
pub fn AtomArray::find_stacking_interactions_between(
  self : AtomArray,
  other : AtomArray,
  max_distance~ : Double = 6.0,
  max_offset~ : Double = 2.5,
) -> Array[AromaticPiStacking] {
  let first_rings = self.find_aromatic_rings()
  let second_rings = other.find_aromatic_rings()
  let result : Array[AromaticPiStacking] = []
  for first in first_rings {
    let center1 = self.biotite_ring_center(first)
    let normal1 = self.biotite_ring_normal(first)
    for second in second_rings {
      let center2 = other.biotite_ring_center(second)
      let normal2 = other.biotite_ring_normal(second)
      let distance = center1.distance(center2)
      if distance > max_distance {
        continue
      }
      let mut angle = normal1.angle_degrees(normal2)
      if angle > 90.0 {
        angle = 180.0 - angle
      }
      let delta = center2.sub(center1)
      let normal_component = normal1.scale(delta.dot(normal1))
      let offset = delta.sub(normal_component).norm()
      if offset > max_offset {
        continue
      }
      if angle <= 30.0 {
        result.push(AromaticPiStacking::{
          ring1: first.atom_indices,
          ring2: second.atom_indices,
          distance,
          angle,
          offset,
          stacking_type: "parallel",
        })
      } else if angle >= 60.0 && offset <= 2.0 {
        result.push(AromaticPiStacking::{
          ring1: first.atom_indices,
          ring2: second.atom_indices,
          distance,
          angle,
          offset,
          stacking_type: "t-shaped",
        })
      }
    }
  }
  result
}

///|
fn AtomArray::biotite_is_cation(self : AtomArray, atom_index : Int32) -> Bool {
  let element = self.elements[atom_index]
  if element == "N" ||
    element == "K" ||
    element == "Na" ||
    element == "Ca" ||
    element == "Mg" ||
    element == "Fe" ||
    element == "Zn" ||
    element == "Mn" {
    return true
  }
  match self.get_annotation_float("charge") {
    Some(values) =>
      if atom_index < values.length() {
        values[atom_index] > 0.5
      } else {
        false
      }
    None => false
  }
}

///|
pub fn AtomArray::find_pi_cation_interactions(
  self : AtomArray,
  max_distance~ : Double = 6.0,
) -> Array[AromaticPiCation] {
  let rings = self.find_aromatic_rings()
  let result : Array[AromaticPiCation] = []
  for ring in rings {
    let center = self.biotite_ring_center(ring)
    let normal = self.biotite_ring_normal(ring)
    for atom_index = 0; atom_index < self.len(); atom_index = atom_index + 1 {
      if biotite_ring_contains(ring, atom_index) ||
        !self.biotite_is_cation(atom_index) {
        continue
      }
      let distance = center.distance(self.coords[atom_index])
      if distance > max_distance {
        continue
      }
      let direction = self.coords[atom_index].sub(center)
      let mut angle = normal.angle_degrees(direction)
      if angle > 90.0 {
        angle = 180.0 - angle
      }
      if angle <= 30.0 {
        result.push(AromaticPiCation::{
          ring: ring.atom_indices,
          atom_index,
          distance,
          angle,
        })
      }
    }
  }
  result
}
