///|
/// Biotite-style geometry and iteration helpers for `AtomArray`.
///
/// These functions mirror the convenience layer of
/// `biotite.structure` (translate / rotate / centroid / displacement /
/// residue- and chain-wise operations). They intentionally return new
/// `AtomArray` values instead of mutating the input.

///|
/// Internal helper: slice an AtomArray by atom index range.
fn biotite_geometry_slice(
  arr : AtomArray,
  start : Int32,
  stop : Int32,
) -> AtomArray {
  let n = arr.len()
  let s = if start < 0 { 0 } else if start > n { n } else { start }
  let e = if stop < s { s } else if stop > n { n } else { stop }
  if s >= e {
    return AtomArray::new()
  }
  let coords : Array[Vector3] = Array(capacity=e - s)
  let names : Array[String] = Array(capacity=e - s)
  let res_names : Array[String] = Array(capacity=e - s)
  let chain_ids : Array[Char] = Array(capacity=e - s)
  let res_ids : Array[Int32] = Array(capacity=e - s)
  let elements : Array[String] = Array(capacity=e - s)
  let b_factors : Array[Double] = Array(capacity=e - s)
  let occupancies : Array[Double] = Array(capacity=e - s)
  let altlocs : Array[Char] = Array(capacity=e - s)
  let indices : Array[Int32] = Array(capacity=e - s)
  for i in s..<e {
    coords.push(arr.coords[i])
    names.push(arr.names[i])
    res_names.push(arr.res_names[i])
    chain_ids.push(arr.chain_ids[i])
    res_ids.push(arr.res_ids[i])
    elements.push(arr.elements[i])
    b_factors.push(arr.b_factors[i])
    occupancies.push(arr.occupancies[i])
    altlocs.push(arr.altlocs[i])
    indices.push(i)
  }
  AtomArray::{
    coords,
    names,
    res_names,
    chain_ids,
    res_ids,
    elements,
    b_factors,
    occupancies,
    altlocs,
    annotations: aa_filter_annotations(arr.annotations, indices),
    bonds: aa_remap_bonds(arr.bonds, indices),
    box: arr.box,
  }
}

///|
/// Internal helper: select atoms by arbitrary indices.
fn biotite_geometry_take(arr : AtomArray, indices : Array[Int32]) -> AtomArray {
  let coords : Array[Vector3] = Array(capacity=indices.length())
  let names : Array[String] = Array(capacity=indices.length())
  let res_names : Array[String] = Array(capacity=indices.length())
  let chain_ids : Array[Char] = Array(capacity=indices.length())
  let res_ids : Array[Int32] = Array(capacity=indices.length())
  let elements : Array[String] = Array(capacity=indices.length())
  let b_factors : Array[Double] = Array(capacity=indices.length())
  let occupancies : Array[Double] = Array(capacity=indices.length())
  let altlocs : Array[Char] = Array(capacity=indices.length())
  let kept_indices : Array[Int32] = Array(capacity=indices.length())
  let n = arr.len()
  for idx in indices {
    if idx < 0 || idx >= n {
      continue
    }
    coords.push(arr.coords[idx])
    names.push(arr.names[idx])
    res_names.push(arr.res_names[idx])
    chain_ids.push(arr.chain_ids[idx])
    res_ids.push(arr.res_ids[idx])
    elements.push(arr.elements[idx])
    b_factors.push(arr.b_factors[idx])
    occupancies.push(arr.occupancies[idx])
    altlocs.push(arr.altlocs[idx])
    kept_indices.push(idx)
  }
  AtomArray::{
    coords,
    names,
    res_names,
    chain_ids,
    res_ids,
    elements,
    b_factors,
    occupancies,
    altlocs,
    annotations: aa_filter_annotations(arr.annotations, kept_indices),
    bonds: aa_remap_bonds(arr.bonds, kept_indices),
    box: arr.box,
  }
}

///|
/// Geometric centroid of all atoms. Returns the origin for an empty array.
pub fn AtomArray::centroid(self : AtomArray) -> Vector3 {
  let n = self.len()
  if n == 0 {
    return Vector3::zero()
  }
  let mut x = 0.0
  let mut y = 0.0
  let mut z = 0.0
  for c in self.coords {
    x = x + c.x
    y = y + c.y
    z = z + c.z
  }
  let d = n.to_double()
  Vector3::new(x / d, y / d, z / d)
}

///|
/// Translate all coordinates by a vector.
pub fn AtomArray::translate(
  self : AtomArray,
  translation : Vector3,
) -> AtomArray {
  let coords : Array[Vector3] = Array(capacity=self.len())
  for c in self.coords {
    coords.push(c.add(translation))
  }
  AtomArray::{
    coords,
    names: self.names,
    res_names: self.res_names,
    chain_ids: self.chain_ids,
    res_ids: self.res_ids,
    elements: self.elements,
    b_factors: self.b_factors,
    occupancies: self.occupancies,
    altlocs: self.altlocs,
    annotations: self.annotations,
    bonds: self.bonds,
    box: self.box,
  }
}

///|
/// Rotate all coordinates around the origin.
pub fn AtomArray::rotate(
  self : AtomArray,
  rotation : RotationMatrix3,
) -> AtomArray {
  let coords : Array[Vector3] = Array(capacity=self.len())
  for c in self.coords {
    coords.push(rotation.transform(c))
  }
  AtomArray::{
    coords,
    names: self.names,
    res_names: self.res_names,
    chain_ids: self.chain_ids,
    res_ids: self.res_ids,
    elements: self.elements,
    b_factors: self.b_factors,
    occupancies: self.occupancies,
    altlocs: self.altlocs,
    annotations: self.annotations,
    bonds: self.bonds,
    box: self.box,
  }
}

///|
/// Rotate all coordinates around their centroid.
pub fn AtomArray::rotate_centered(
  self : AtomArray,
  rotation : RotationMatrix3,
) -> AtomArray {
  let center = self.centroid()
  let coords : Array[Vector3] = Array(capacity=self.len())
  for c in self.coords {
    coords.push(rotation.transform(c.sub(center)).add(center))
  }
  AtomArray::{
    coords,
    names: self.names,
    res_names: self.res_names,
    chain_ids: self.chain_ids,
    res_ids: self.res_ids,
    elements: self.elements,
    b_factors: self.b_factors,
    occupancies: self.occupancies,
    altlocs: self.altlocs,
    annotations: self.annotations,
    bonds: self.bonds,
    box: self.box,
  }
}

///|
/// Rotate all coordinates around an arbitrary axis through `support`.
pub fn AtomArray::rotate_about_axis(
  self : AtomArray,
  axis : Vector3,
  angle : Double,
  support~ : Vector3 = Vector3::zero(),
) -> AtomArray {
  let rotation = RotationMatrix3::rotation_axis_angle(axis, angle)
  let coords : Array[Vector3] = Array(capacity=self.len())
  for c in self.coords {
    coords.push(rotation.transform(c.sub(support)).add(support))
  }
  AtomArray::{
    coords,
    names: self.names,
    res_names: self.res_names,
    chain_ids: self.chain_ids,
    res_ids: self.res_ids,
    elements: self.elements,
    b_factors: self.b_factors,
    occupancies: self.occupancies,
    altlocs: self.altlocs,
    annotations: self.annotations,
    bonds: self.bonds,
    box: self.box,
  }
}

///|
/// Distance between two atoms by index.
pub fn AtomArray::index_distance(
  self : AtomArray,
  i : Int32,
  j : Int32,
) -> Double? {
  let n = self.len()
  if i < 0 || j < 0 || i >= n || j >= n {
    return None
  }
  Some(self.coords[i].distance(self.coords[j]))
}

///|
/// Per-atom displacement vectors from `self` to `other`.
/// The result length is the smaller of the two atom counts.
pub fn AtomArray::displacement(
  self : AtomArray,
  other : AtomArray,
) -> Array[Vector3] {
  let n = if self.len() < other.len() { self.len() } else { other.len() }
  let result : Array[Vector3] = Array(capacity=n)
  for i in 0..<n {
    result.push(other.coords[i].sub(self.coords[i]))
  }
  result
}

///|
/// Displacement vector of a single atom from `self` to `other`.
pub fn AtomArray::index_displacement(
  self : AtomArray,
  other : AtomArray,
  i : Int32,
) -> Vector3? {
  if i < 0 || i >= self.len() || i >= other.len() {
    return None
  }
  Some(other.coords[i].sub(self.coords[i]))
}

///|
/// Atom indices whose atom name equals `name`.
pub fn AtomArray::get_atom_name_indices(
  self : AtomArray,
  name : String,
) -> Array[Int32] {
  let result : Array[Int32] = Array(capacity=0)
  for i in 0..<self.len() {
    if self.names[i] == name {
      result.push(i)
    }
  }
  result
}

///|
/// Iterate residues as independent AtomArray slices.
pub fn AtomArray::residue_iter(self : AtomArray) -> Array[AtomArray] {
  let starts = self.get_residue_starts()
  let ends = self.get_residue_ends()
  let result : Array[AtomArray] = Array(capacity=starts.length())
  for i in 0..<starts.length() {
    result.push(biotite_geometry_slice(self, starts[i], ends[i]))
  }
  result
}

///|
/// Iterate chains as independent AtomArray slices.
pub fn AtomArray::chain_iter(self : AtomArray) -> Array[AtomArray] {
  let starts = self.get_chain_starts()
  let ends = self.get_chain_ends()
  let result : Array[AtomArray] = Array(capacity=starts.length())
  for i in 0..<starts.length() {
    result.push(biotite_geometry_slice(self, starts[i], ends[i]))
  }
  result
}

///|
/// Apply a function to every residue slice and return one value per residue.
pub fn AtomArray::apply_residue_wise(
  self : AtomArray,
  f : (AtomArray) -> Double,
) -> Array[Double] {
  let residues = self.residue_iter()
  let result : Array[Double] = Array(capacity=residues.length())
  for residue in residues {
    result.push(f(residue))
  }
  result
}

///|
/// Broadcast per-residue values to every atom of the corresponding residue.
/// Missing values are treated as 0.0.
pub fn AtomArray::spread_residue_wise(
  self : AtomArray,
  values : Array[Double],
) -> Array[Double] {
  let starts = self.get_residue_starts()
  let ends = self.get_residue_ends()
  let result : Array[Double] = Array(capacity=self.len())
  for ri in 0..<starts.length() {
    let v = if ri < values.length() { values[ri] } else { 0.0 }
    for _i in starts[ri]..<ends[ri] {
      result.push(v)
    }
  }
  result
}

///|
/// Apply a function to every chain slice and return one value per chain.
pub fn AtomArray::apply_chain_wise(
  self : AtomArray,
  f : (AtomArray) -> Double,
) -> Array[Double] {
  let chains = self.chain_iter()
  let result : Array[Double] = Array(capacity=chains.length())
  for chain in chains {
    result.push(f(chain))
  }
  result
}

///|
/// Broadcast per-chain values to every atom of the corresponding chain.
/// Missing values are treated as 0.0.
pub fn AtomArray::spread_chain_wise(
  self : AtomArray,
  values : Array[Double],
) -> Array[Double] {
  let starts = self.get_chain_starts()
  let ends = self.get_chain_ends()
  let result : Array[Double] = Array(capacity=self.len())
  for ci in 0..<starts.length() {
    let v = if ci < values.length() { values[ci] } else { 0.0 }
    for _i in starts[ci]..<ends[ci] {
      result.push(v)
    }
  }
  result
}

///|
/// Group atom indices into connected molecules.
pub fn AtomArray::get_molecule_indices(self : AtomArray) -> Array[Array[Int32]] {
  let labels = self.connected_components()
  let mut n_molecules = 0
  for label in labels {
    if label + 1 > n_molecules {
      n_molecules = label + 1
    }
  }
  let result : Array[Array[Int32]] = Array(capacity=n_molecules)
  for _i in 0..<n_molecules {
    result.push([])
  }
  for i in 0..<labels.length() {
    result[labels[i]].push(i)
  }
  result
}

///|
/// Boolean masks, one per connected molecule.
pub fn AtomArray::get_molecule_masks(self : AtomArray) -> Array[Array[Bool]] {
  let indices = self.get_molecule_indices()
  let result : Array[Array[Bool]] = Array(capacity=indices.length())
  for group in indices {
    let mask : Array[Bool] = Array::make(self.len(), false)
    for idx in group {
      mask[idx] = true
    }
    result.push(mask)
  }
  result
}

///|
/// Iterate connected molecules as independent AtomArray slices.
pub fn AtomArray::molecule_iter(self : AtomArray) -> Array[AtomArray] {
  let indices = self.get_molecule_indices()
  let result : Array[AtomArray] = Array(capacity=indices.length())
  for group in indices {
    result.push(biotite_geometry_take(self, group))
  }
  result
}
