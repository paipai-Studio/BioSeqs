// ============================================================================
// structure_substructure — Biotite-style `Substructure` view.
//
// A `Substructure` references a subset of atoms in an existing `AtomArray`
// without copying it. Coordinate setters write through to the parent array,
// matching Biotite's view semantics. `to_atom_array` materialises an
// independent copy.
//
// Limitation: annotations are exposed read-only through getters; there is no
// generic annotation setter and no automatic bond remapping in the view.
// ============================================================================

///|
/// Error raised by substructure operations.
pub suberror SubstructureError {
  SubstructureError(String)
}

///|
/// A read/write view of selected atoms in an `AtomArray`.
pub struct Substructure {
  array : AtomArray
  indices : Array[Int32]
}

///|
/// Create a view over the given atom indices.
pub fn AtomArray::substructure(
  self : AtomArray,
  indices : Array[Int32],
) -> Substructure raise SubstructureError {
  for index in indices {
    if index < 0 || index >= self.len() {
      raise SubstructureError(
        "atom index " + index.to_string() + " is out of range",
      )
    }
  }
  Substructure::{ array: self, indices, }
}

///|
pub fn Substructure::len(self : Substructure) -> Int32 {
  self.indices.length()
}

///|
pub fn Substructure::get_indices(self : Substructure) -> Array[Int32] {
  self.indices
}

///|
/// The underlying atom array.
pub fn Substructure::get_parent(self : Substructure) -> AtomArray {
  self.array
}

///|
fn Substructure::parent_index(
  self : Substructure,
  index : Int32,
) -> Int32 raise SubstructureError {
  if index < 0 || index >= self.indices.length() {
    raise SubstructureError(
      "substructure index " + index.to_string() + " is out of range",
    )
  }
  self.indices[index]
}

///|
pub fn Substructure::get_coord(
  self : Substructure,
  index : Int32,
) -> Vector3 raise SubstructureError {
  self.array.coords[self.parent_index(index)]
}

///|
/// Write a coordinate through the view to the parent array.
pub fn Substructure::set_coord(
  self : Substructure,
  index : Int32,
  coord : Vector3,
) -> Unit raise SubstructureError {
  self.array.coords[self.parent_index(index)] = coord
}

///|
pub fn Substructure::update_coords(
  self : Substructure,
  coords : Array[Vector3],
) -> Unit raise SubstructureError {
  if coords.length() != self.indices.length() {
    raise SubstructureError(
      "expected " +
      self.indices.length().to_string() +
      " coordinates, got " +
      coords.length().to_string(),
    )
  }
  for i = 0; i < coords.length(); i = i + 1 {
    self.array.coords[self.indices[i]] = coords[i]
  }
}

///|
pub fn Substructure::get_atom_name(
  self : Substructure,
  index : Int32,
) -> String raise SubstructureError {
  self.array.names[self.parent_index(index)]
}

///|
pub fn Substructure::get_res_name(
  self : Substructure,
  index : Int32,
) -> String raise SubstructureError {
  self.array.res_names[self.parent_index(index)]
}

///|
pub fn Substructure::get_chain_id(
  self : Substructure,
  index : Int32,
) -> Char raise SubstructureError {
  self.array.chain_ids[self.parent_index(index)]
}

///|
pub fn Substructure::get_res_id(
  self : Substructure,
  index : Int32,
) -> Int32 raise SubstructureError {
  self.array.res_ids[self.parent_index(index)]
}

///|
pub fn Substructure::get_element(
  self : Substructure,
  index : Int32,
) -> String raise SubstructureError {
  self.array.elements[self.parent_index(index)]
}

///|
/// Select a sub-view using a mask over this substructure's atoms.
pub fn Substructure::filter(
  self : Substructure,
  mask : Array[Bool],
) -> Substructure raise SubstructureError {
  let selected : Array[Int32] = Array(capacity=self.indices.length())
  for i = 0; i < self.indices.length(); i = i + 1 {
    if i < mask.length() && mask[i] {
      selected.push(self.indices[i])
    }
  }
  Substructure::{ array: self.array, indices: selected, }
}

///|
/// Materialise the selected atoms as an independent `AtomArray`.
///
/// Bonds are remapped by `AtomArray::filter`.
pub fn Substructure::to_atom_array(self : Substructure) -> AtomArray {
  let mask : Array[Bool] = Array::make(self.array.len(), false)
  for index in self.indices {
    mask[index] = true
  }
  self.array.filter(mask)
}
