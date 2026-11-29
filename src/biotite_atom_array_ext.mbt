///|
fn aa_positions_for_int(
  values : Array[Int32],
  wanted : Array[Int32],
) -> Array[Int32] {
  let result : Array[Int32] = []
  for i = 0; i < values.length(); i = i + 1 {
    for value in wanted {
      if values[i] == value {
        result.push(i)
        break
      }
    }
  }
  result
}

///|
fn aa_positions_for_char(
  values : Array[Char],
  wanted : Array[Char],
) -> Array[Int32] {
  let result : Array[Int32] = []
  for i = 0; i < values.length(); i = i + 1 {
    for value in wanted {
      if values[i] == value {
        result.push(i)
        break
      }
    }
  }
  result
}

///|
pub fn AtomArray::get_residue_positions(
  self : AtomArray,
  res_ids : Array[Int32],
) -> Array[Int32] {
  aa_positions_for_int(self.res_ids, res_ids)
}

///|
pub fn AtomArray::get_chain_positions(
  self : AtomArray,
  chain_ids : Array[Char],
) -> Array[Int32] {
  aa_positions_for_char(self.chain_ids, chain_ids)
}

///|
pub fn AtomArray::get_all_residue_positions(
  self : AtomArray,
) -> Array[Array[Int32]] {
  let starts = self.get_residue_starts()
  let ends = self.get_residue_ends()
  let result : Array[Array[Int32]] = Array(capacity=starts.length())
  for i = 0; i < starts.length(); i = i + 1 {
    let positions : Array[Int32] = Array(capacity=ends[i] - starts[i])
    for j = starts[i]; j < ends[i]; j = j + 1 {
      positions.push(j)
    }
    result.push(positions)
  }
  result
}

///|
pub fn AtomArray::get_all_chain_positions(
  self : AtomArray,
) -> Array[Array[Int32]] {
  let starts = self.get_chain_starts()
  let ends = self.get_chain_ends()
  let result : Array[Array[Int32]] = Array(capacity=starts.length())
  for i = 0; i < starts.length(); i = i + 1 {
    let positions : Array[Int32] = Array(capacity=ends[i] - starts[i])
    for j = starts[i]; j < ends[i]; j = j + 1 {
      positions.push(j)
    }
    result.push(positions)
  }
  result
}

///|
pub fn AtomArray::get_residue_starts_for(
  self : AtomArray,
  res_ids : Array[Int32],
) -> Array[Int32] {
  let starts = self.get_residue_starts()
  let result : Array[Int32] = Array(capacity=starts.length())
  for start in starts {
    for value in res_ids {
      if self.res_ids[start] == value {
        result.push(start)
        break
      }
    }
  }
  result
}

///|
pub fn AtomArray::get_chain_starts_for(
  self : AtomArray,
  chain_ids : Array[Char],
) -> Array[Int32] {
  let starts = self.get_chain_starts()
  let result : Array[Int32] = Array(capacity=starts.length())
  for start in starts {
    for value in chain_ids {
      if self.chain_ids[start] == value {
        result.push(start)
        break
      }
    }
  }
  result
}

///|
pub fn AtomArray::check_duplicate_atoms(
  self : AtomArray,
) -> Array[Array[Int32]] {
  let groups : Map[String, Array[Int32]] = Map([])
  for i = 0; i < self.len(); i = i + 1 {
    let key = self.chain_ids[i].to_string() +
      "/" +
      self.res_ids[i].to_string() +
      "/" +
      self.res_names[i] +
      "/" +
      self.altlocs[i].to_string() +
      "/" +
      self.names[i]
    match groups.get(key) {
      Some(values) => values.push(i)
      None => groups[key] = [i]
    }
  }
  let result : Array[Array[Int32]] = []
  for _key, values in groups {
    if values.length() > 1 {
      result.push(values)
    }
  }
  result
}

///|
pub fn AtomArray::check_in_box(
  self : AtomArray,
  box : BiotiteBox,
) -> Array[Int32] {
  let coords : Array[Double] = Array(capacity=self.len() * 3)
  for coord in self.coords {
    coords.push(coord.x)
    coords.push(coord.y)
    coords.push(coord.z)
  }
  let fractions = box.coord_to_fraction(coords)
  let result : Array[Int32] = []
  for i = 0; i < self.len(); i = i + 1 {
    let x = fractions[i * 3]
    let y = fractions[i * 3 + 1]
    let z = fractions[i * 3 + 2]
    if x < 0.0 || x >= 1.0 || y < 0.0 || y >= 1.0 || z < 0.0 || z >= 1.0 {
      result.push(i)
    }
  }
  result
}

///|
pub fn AtomArray::check_atom_id_continuity(
  self : AtomArray,
) -> Array[(Int32, Int32)] {
  let gaps : Array[(Int32, Int32)] = []
  match self.get_annotation_int("atom_id") {
    Some(ids) =>
      for i = 1; i < ids.length(); i = i + 1 {
        if ids[i] != ids[i - 1] + 1 {
          gaps.push((ids[i - 1], ids[i]))
        }
      }
    None => ()
  }
  gaps
}

///|
pub fn AtomArray::check_linear_continuity(self : AtomArray) -> Bool {
  let n = self.len()
  let adjacency : Array[Array[Int32]] = Array(capacity=n)
  for _i = 0; _i < n; _i = _i + 1 {
    adjacency.push([])
  }
  for bond in self.bonds.get_bonds() {
    if bond.atom1 >= 0 && bond.atom1 < n && bond.atom2 >= 0 && bond.atom2 < n {
      adjacency[bond.atom1].push(bond.atom2)
      adjacency[bond.atom2].push(bond.atom1)
    }
  }
  for neighbours in adjacency {
    if neighbours.length() > 2 {
      return false
    }
  }
  let visited : Array[Bool] = Array::make(n, false)
  for start = 0; start < n; start = start + 1 {
    if visited[start] || adjacency[start].length() == 0 {
      continue
    }
    let stack : Array[Int32] = [start]
    visited[start] = true
    let mut nodes = 0
    let mut degree_sum = 0
    while stack.length() > 0 {
      let node = stack.pop().unwrap()
      nodes = nodes + 1
      degree_sum = degree_sum + adjacency[node].length()
      for neighbour in adjacency[node] {
        if !visited[neighbour] {
          visited[neighbour] = true
          stack.push(neighbour)
        }
      }
    }
    if degree_sum / 2 >= nodes {
      return false
    }
  }
  true
}

///|
pub fn AtomArrayStack::filter(
  self : AtomArrayStack,
  mask : Array[Bool],
) -> AtomArrayStack {
  let models : Array[Array[Vector3]] = Array(capacity=self.n_models())
  for model_index = 0
      model_index < self.n_models()
      model_index = model_index + 1 {
    let model = self.get_model(model_index)
    models.push(model.filter(mask).coords)
  }
  let kept : Array[Int32] = []
  for i = 0; i < self.len(); i = i + 1 {
    if i < mask.length() && mask[i] {
      kept.push(i)
    }
  }
  let names : Array[String] = Array(capacity=kept.length())
  let res_names : Array[String] = Array(capacity=kept.length())
  let chain_ids : Array[Char] = Array(capacity=kept.length())
  let res_ids : Array[Int32] = Array(capacity=kept.length())
  let elements : Array[String] = Array(capacity=kept.length())
  let b_factors : Array[Double] = Array(capacity=kept.length())
  let occupancies : Array[Double] = Array(capacity=kept.length())
  let altlocs : Array[Char] = Array(capacity=kept.length())
  for i in kept {
    names.push(self.names[i])
    res_names.push(self.res_names[i])
    chain_ids.push(self.chain_ids[i])
    res_ids.push(self.res_ids[i])
    elements.push(self.elements[i])
    b_factors.push(self.b_factors[i])
    occupancies.push(self.occupancies[i])
    altlocs.push(self.altlocs[i])
  }
  AtomArrayStack::{
    coords_stack: models,
    names,
    res_names,
    chain_ids,
    res_ids,
    elements,
    b_factors,
    occupancies,
    altlocs,
    annotations: aa_filter_annotations(self.annotations, kept),
    bonds: aa_remap_bonds(self.bonds, kept),
    box: self.box,
  }
}

///|
pub fn AtomArrayStack::concatenate(
  self : AtomArrayStack,
  other : AtomArrayStack,
) -> AtomArrayStack {
  let n_models = if self.n_models() < other.n_models() {
    self.n_models()
  } else {
    other.n_models()
  }
  let models : Array[Array[Vector3]] = Array(capacity=n_models)
  for m = 0; m < n_models; m = m + 1 {
    let merged : Array[Vector3] = Array(capacity=self.len() + other.len())
    for coord in self.coords_stack[m] {
      merged.push(coord)
    }
    for coord in other.coords_stack[m] {
      merged.push(coord)
    }
    models.push(merged)
  }
  let names : Array[String] = Array(capacity=self.len() + other.len())
  let res_names : Array[String] = Array(capacity=self.len() + other.len())
  let chain_ids : Array[Char] = Array(capacity=self.len() + other.len())
  let res_ids : Array[Int32] = Array(capacity=self.len() + other.len())
  let elements : Array[String] = Array(capacity=self.len() + other.len())
  let b_factors : Array[Double] = Array(capacity=self.len() + other.len())
  let occupancies : Array[Double] = Array(capacity=self.len() + other.len())
  let altlocs : Array[Char] = Array(capacity=self.len() + other.len())
  for i = 0; i < self.len(); i = i + 1 {
    names.push(self.names[i])
    res_names.push(self.res_names[i])
    chain_ids.push(self.chain_ids[i])
    res_ids.push(self.res_ids[i])
    elements.push(self.elements[i])
    b_factors.push(self.b_factors[i])
    occupancies.push(self.occupancies[i])
    altlocs.push(self.altlocs[i])
  }
  for i = 0; i < other.len(); i = i + 1 {
    names.push(other.names[i])
    res_names.push(other.res_names[i])
    chain_ids.push(other.chain_ids[i])
    res_ids.push(other.res_ids[i])
    elements.push(other.elements[i])
    b_factors.push(other.b_factors[i])
    occupancies.push(other.occupancies[i])
    altlocs.push(other.altlocs[i])
  }
  let mut bonds = self.bonds
  for bond in other.bonds.get_bonds() {
    bonds = bonds.add(
      bond.atom1 + self.len(),
      bond.atom2 + self.len(),
      bond_type=bond.bond_type,
    )
  }
  AtomArrayStack::{
    coords_stack: models,
    names,
    res_names,
    chain_ids,
    res_ids,
    elements,
    b_factors,
    occupancies,
    altlocs,
    annotations: aa_concat_annotations(self.annotations, other.annotations),
    bonds,
    box: None,
  }
}

///|
pub fn AtomArrayStack::get_residue_positions(
  self : AtomArrayStack,
  res_ids : Array[Int32],
) -> Array[Int32] {
  aa_positions_for_int(self.res_ids, res_ids)
}

///|
pub fn AtomArrayStack::get_chain_positions(
  self : AtomArrayStack,
  chain_ids : Array[Char],
) -> Array[Int32] {
  aa_positions_for_char(self.chain_ids, chain_ids)
}
