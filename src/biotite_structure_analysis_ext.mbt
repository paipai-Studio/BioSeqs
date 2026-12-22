///|
/// Average coordinates over all models.
/// B-factors, occupancies, altlocs and annotations are inherited from the
/// first model; bonds and the unit cell are preserved unchanged.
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
fn biotite3_residue_name_template(res_name : String) -> Array[String] {
  match to_uppercase(res_name) {
    "ALA" => ["N", "CA", "C", "O", "CB"]
    "ARG" => ["N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"]
    "ASN" => ["N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"]
    "ASP" => ["N", "CA", "C", "O", "CB", "CG", "OD1", "OD2"]
    "CYS" => ["N", "CA", "C", "O", "CB", "SG"]
    "GLN" => ["N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2"]
    "GLU" => ["N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2"]
    "GLY" => ["N", "CA", "C", "O"]
    "HIS" => ["N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"]
    "ILE" => ["N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1"]
    "LEU" => ["N", "CA", "C", "O", "CB", "CG", "CD1", "CD2"]
    "LYS" => ["N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"]
    "MET" => ["N", "CA", "C", "O", "CB", "CG", "SD", "CE"]
    "MSE" => ["N", "CA", "C", "O", "CB", "CG", "SE", "CE"]
    "SEC" => ["N", "CA", "C", "O", "CB", "SE"]
    "PYL" => ["N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"]
    "HOH" => ["O"]
    "PHE" => ["N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"]
    "PRO" => ["N", "CA", "C", "O", "CB", "CG", "CD"]
    "SER" => ["N", "CA", "C", "O", "CB", "OG"]
    "THR" => ["N", "CA", "C", "O", "CB", "OG1", "CG2"]
    "TRP" =>
      [
        "N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2",
        "CZ3", "CH2",
      ]
    "TYR" =>
      ["N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"]
    "VAL" => ["N", "CA", "C", "O", "CB", "CG1", "CG2"]
    "DA" =>
      [
        "P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "C1'",
        "N9", "C8", "N7", "C5", "C6", "N6", "N1", "C2", "N3", "C4",
      ]
    "DC" =>
      [
        "P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "C1'",
        "N1", "C2", "O2", "N3", "C4", "N4", "C5", "C6",
      ]
    "DG" =>
      [
        "P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "C1'",
        "N9", "C8", "N7", "C5", "C6", "O6", "N1", "C2", "N2", "N3", "C4",
      ]
    "DT" =>
      [
        "P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "C1'",
        "N1", "C2", "O2", "N3", "C4", "O4", "C5", "C7", "C6",
      ]
    "A" =>
      [
        "P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'",
        "C1'", "N9", "C8", "N7", "C5", "C6", "N6", "N1", "C2", "N3", "C4",
      ]
    "C" =>
      [
        "P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'",
        "C1'", "N1", "C2", "O2", "N3", "C4", "N4", "C5", "C6",
      ]
    "G" =>
      [
        "P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'",
        "C1'", "N9", "C8", "N7", "C5", "C6", "O6", "N1", "C2", "N2", "N3", "C4",
      ]
    "U" =>
      [
        "P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'",
        "C1'", "N1", "C2", "O2", "N3", "C4", "O4", "C5", "C6",
      ]
    _ => []
  }
}

///|
fn biotite3_template_element(atom_name : String) -> String {
  if atom_name.length() == 0 {
    ""
  } else {
    atom_name.unsafe_get(0).unsafe_to_char().to_string()
  }
}

///|
pub fn create_atom_names(array : AtomArray) -> AtomArray {
  let starts = array.get_residue_starts()
  let ends = array.get_residue_ends()
  let names : Array[String] = Array(capacity=array.len())
  for r = 0; r < starts.length(); r = r + 1 {
    let template = biotite3_residue_name_template(array.res_names[starts[r]])
    let used : Array[Bool] = Array::make(template.length(), false)
    let counts : Map[String, Int32] = Map([])
    for i = starts[r]; i < ends[r]; i = i + 1 {
      let element = array.elements[i]
      let original = to_uppercase(array.names[i])
      let mut assigned = ""
      for t = 0; t < template.length(); t = t + 1 {
        if !used[t] && template[t] == original {
          assigned = template[t]
          used[t] = true
          break
        }
      }
      if assigned.length() == 0 {
        for t = 0; t < template.length(); t = t + 1 {
          if !used[t] && biotite3_template_element(template[t]) == element {
            assigned = template[t]
            used[t] = true
            break
          }
        }
      }
      if assigned.length() == 0 && element == "O" && template.length() > 0 {
        let mut has_unused_oxygen = false
        for t = 0; t < template.length(); t = t + 1 {
          if !used[t] && biotite3_template_element(template[t]) == "O" {
            has_unused_oxygen = true
          }
        }
        if !has_unused_oxygen {
          assigned = "OXT"
        }
      }
      if assigned.length() == 0 {
        let count = counts.get(element).unwrap_or(0) + 1
        counts[element] = count
        assigned = element + count.to_string()
      }
      names.push(assigned)
    }
  }
  AtomArray::{ ..array, names, }
}

///|
/// Structural homolog superimposition — legacy convenience wrapper kept for
/// the historical API; it delegates to the official-semantics
/// `superimpose_homologs` (the official superimpose.py provides no
/// structural-variant on main — only the sequence-aligned variant).
pub fn superimpose_structural_homologs(
  atoms1 : Array[AtomCoordinate],
  atoms2 : Array[AtomCoordinate],
  min_anchors~ : Int32 = 3,
  max_iterations~ : Int32 = 10,
  lower_quantile~ : Double = 0.25,
  upper_quantile~ : Double = 0.75,
  outlier_threshold~ : Double = 1.5,
) -> RobustSuperimpositionResult {
  superimpose_homologs(
    atoms1,
    atoms2,
    min_anchors~,
    max_iterations~,
    lower_quantile~,
    upper_quantile~,
    outlier_threshold~,
  )
}
