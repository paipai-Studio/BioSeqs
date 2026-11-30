///|
/// SVD Superimposer module - structure superposition and RMSD.
/// Inspired by Biopython Bio.PDB.SVDSuperimposer.
///
/// The optimal rotation is computed with the quaternion method (Horn),
/// which stays well defined for coplanar point sets where a 3x3 SVD basis
/// is ambiguous.

///|
/// Represents 3D coordinates of an atom.
pub struct AtomCoordinate {
  x : Double
  y : Double
  z : Double
}

///|
/// Create a new AtomCoordinate.
pub fn AtomCoordinate::new(
  x : Double,
  y : Double,
  z : Double,
) -> AtomCoordinate {
  AtomCoordinate::{ x, y, z, }
}

///|
/// Convert to array.
pub fn AtomCoordinate::to_array(self : AtomCoordinate) -> Array[Double] {
  [self.x, self.y, self.z]
}

///|
/// Calculate distance between two atoms.
pub fn AtomCoordinate::distance(
  self : AtomCoordinate,
  other : AtomCoordinate,
) -> Double {
  let dx = self.x - other.x
  let dy = self.y - other.y
  let dz = self.z - other.z
  (dx * dx + dy * dy + dz * dz).sqrt()
}

///|
/// SVD Superimposer struct.
pub struct SVDSuperimposer {
  rot : Array[Array[Double]]
  tran : Array[Double]
  rmsd : Double
}

///|
/// Create a new SVDSuperimposer.
pub fn SVDSuperimposer::new() -> SVDSuperimposer {
  SVDSuperimposer::{
    rot: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    tran: [0.0, 0.0, 0.0],
    rmsd: 0.0,
  }
}

///|
/// Set atoms for superimposition.
pub fn SVDSuperimposer::set(
  atoms1 : Array[AtomCoordinate],
  atoms2 : Array[AtomCoordinate],
) -> SVDSuperimposer {
  let n = atoms1.length()
  if n != atoms2.length() || n == 0 {
    return SVDSuperimposer::new()
  }
  let moving : Array[QsPoint] = Array(capacity=n)
  let target : Array[QsPoint] = Array(capacity=n)
  for i = 0; i < n; i = i + 1 {
    moving.push(QsPoint::new(atoms1[i].x, atoms1[i].y, atoms1[i].z))
    target.push(QsPoint::new(atoms2[i].x, atoms2[i].y, atoms2[i].z))
  }
  let result = qs_superimpose(target, moving)
  SVDSuperimposer::{
    rot: result.rotation,
    tran: result.translation,
    rmsd: result.rmsd,
  }
}

///|
/// Get rotation matrix.
pub fn SVDSuperimposer::get_rotation(
  self : SVDSuperimposer,
) -> Array[Array[Double]] {
  self.rot
}

///|
/// Get translation vector.
pub fn SVDSuperimposer::get_translation(
  self : SVDSuperimposer,
) -> Array[Double] {
  self.tran
}

///|
/// Get RMSD.
pub fn SVDSuperimposer::get_rmsd(self : SVDSuperimposer) -> Double {
  self.rmsd
}

///|
/// Apply transformation to coordinates.
pub fn SVDSuperimposer::apply(
  self : SVDSuperimposer,
  coords : Array[AtomCoordinate],
) -> Array[AtomCoordinate] {
  let result : Array[AtomCoordinate] = Array(capacity=coords.length())
  let r = self.rot
  for i = 0; i < coords.length(); i = i + 1 {
    let point = coords[i]
    result.push(
      AtomCoordinate::new(
        r[0][0] * point.x + r[0][1] * point.y + r[0][2] * point.z + self.tran[0],
        r[1][0] * point.x + r[1][1] * point.y + r[1][2] * point.z + self.tran[1],
        r[2][0] * point.x + r[2][1] * point.y + r[2][2] * point.z + self.tran[2],
      ),
    )
  }
  result
}

///|
/// Superimpose two sets of atoms.
pub fn superimpose(
  atoms1 : Array[AtomCoordinate],
  atoms2 : Array[AtomCoordinate],
) -> (Array[AtomCoordinate], Double) {
  let superimposer = SVDSuperimposer::set(atoms1, atoms2)
  let transformed = superimposer.apply(atoms1)
  (transformed, superimposer.rmsd)
}

///|
/// Calculate RMSD between two sets of coordinates.
pub fn calculate_rmsd(
  coords1 : Array[AtomCoordinate],
  coords2 : Array[AtomCoordinate],
) -> Double {
  let n = coords1.length()
  if n != coords2.length() || n == 0 {
    return 0.0
  }

  let mut sum_sq = 0.0
  let mut i = 0
  while i < n {
    let dx = coords1[i].x - coords2[i].x
    let dy = coords1[i].y - coords2[i].y
    let dz = coords1[i].z - coords2[i].z
    sum_sq = sum_sq + dx * dx + dy * dy + dz * dz
    i = i + 1
  }

  (sum_sq / n.to_double()).sqrt()
}
