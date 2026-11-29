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
pub fn AtomArray::find_aromatic_rings(
  self : AtomArray,
  max_size~ : Int32 = 7,
) -> Array[Ring] {
  let rings = detect_rings(self.biotite_ring_atoms(), max_size~)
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
