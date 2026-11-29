///|
pub fn AtomArrayStack::average(self : AtomArrayStack) -> AtomArray {
  if self.n_models() == 0 || self.len() == 0 {
    return AtomArray::new()
  }
  let coords : Array[Vector3] = Array(capacity=self.len())
  for i = 0; i < self.len(); i = i + 1 {
    let mut x = 0.0
    let mut y = 0.0
    let mut z = 0.0
    for m = 0; m < self.n_models(); m = m + 1 {
      x = x + self.coords_stack[m][i].x
      y = y + self.coords_stack[m][i].y
      z = z + self.coords_stack[m][i].z
    }
    let n = self.n_models().to_double()
    coords.push(Vector3::new(x / n, y / n, z / n))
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
fn AtomArray::biotite_atom_coordinates(
  self : AtomArray,
) -> Array[AtomCoordinate] {
  let result : Array[AtomCoordinate] = Array(capacity=self.len())
  for i = 0; i < self.len(); i = i + 1 {
    let coord = self.coords[i]
    result.push(AtomCoordinate::{ x: coord.x, y: coord.y, z: coord.z, })
  }
  result
}

///|
fn AtomArray::biotite_atoms_for_analysis(self : AtomArray) -> Array[Atom] {
  let result : Array[Atom] = Array(capacity=self.len())
  for i = 0; i < self.len(); i = i + 1 {
    result.push(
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
  result
}

///|
pub fn AtomArray::rdf(
  self : AtomArray,
  r_max~ : Double = 12.0,
  n_bins~ : Int32 = 100,
  box_size~ : Array[Double]? = None,
) -> RDFResult {
  compute_rdf(self.biotite_atoms_for_analysis(), r_max~, n_bins~, box_size~)
}

///|
pub fn AtomArray::density(
  self : AtomArray,
  nx~ : Int32,
  ny~ : Int32,
  nz~ : Int32,
  xlen~ : Double,
  ylen~ : Double,
  zlen~ : Double,
  resolution~ : Double = 2.0,
  b_factor~ : Double = 0.0,
) -> DensityMap {
  density_from_atoms(
    self.biotite_atoms_for_analysis(),
    nx~,
    ny~,
    nz~,
    xlen~,
    ylen~,
    zlen~,
    resolution~,
    b_factor~,
  )
}

///|
pub fn create_atom_names(array : AtomArray) -> AtomArray {
  let starts = array.get_residue_starts()
  let ends = array.get_residue_ends()
  let names : Array[String] = Array(capacity=array.len())
  for r = 0; r < starts.length(); r = r + 1 {
    let counts : Map[String, Int32] = Map([])
    for i = starts[r]; i < ends[r]; i = i + 1 {
      let element = array.elements[i]
      let count = counts.get(element).unwrap_or(0) + 1
      counts[element] = count
      names.push(element + count.to_string())
    }
  }
  AtomArray::{ ..array, names, }
}

///|
pub fn superimpose_structural_homologs(
  atoms1 : Array[AtomCoordinate],
  atoms2 : Array[AtomCoordinate],
  threshold_sigma~ : Double = 3.0,
  max_iterations~ : Int32 = 10,
) -> RobustSuperimpositionResult {
  superimpose_homologs(atoms1, atoms2, threshold_sigma~, max_iterations~)
}
