// biotite_info_protor.mbt - official radii.py ProtOr port (Round 13).
//
// Official semantics verified against upstream source on 2026-12-21
// (biotite-dev/biotite@main src/biotite/structure/info/radii.py, 283
// lines, plus info/bonds.py for the CCD bond-type mapping):
//
// - vdw_radius_protor(res_name, atom_name): estimate the heavy-atom
//   Van-der-Waals radius including the volume of normally bonded
//   hydrogens (ProtOr dataset, Tsai et al. 1999). The atom's element,
//   valency and hydrogen count come from the CCD bond table; the radius
//   is looked up in the ProtOr group table keyed by (element, valency,
//   H count). Hydrogen atoms are not meaningful (official ValueError →
//   teaching None); unknown atoms (official KeyError) and atoms without
//   a ProtOr group (e.g. monoatomic ions, selenium) yield None.
// - _calculate_protor_radii: every bond is processed in both directions;
//   for each non-hydrogen atom the valency increments per bond and the
//   H count increments per bonded hydrogen. Elements outside
//   C/N/O/S get an empty group (officially "nonexistent entry") → None.
//   Atoms without any bond (monoatomic ions) have no group → None.
// - _PROTOR_RADII is transcribed verbatim, including the F/CL/BR/I rows
//   that the official source takes from the single-atom table (note the
//   official BR value 1.85 differs from the 1.83 of the single-atom
//   table — kept verbatim).
// - CCD subset: the teaching port carries the chem_comp_bond rows of the
//   20 standard amino acids plus HOH (biotite_ccd_bond_table, sourced
//   from the RCSB data API — the same authoritative category the
//   official internal CCD subset is built from). Element mapping uses
//   ccd_atom_element with the official _guess_element fallback (officially
//   the element comes from the CCD type_symbol column; the teaching subset
//   residues have no ambiguous atom names such as the 'SE' of MSE or the
//   'HG' of PHG, which are outside the subset).
// - bond_type(res_name, a1, a2): official info/bonds.py helper over the
//   same table, mapping (value_order, aromatic_flag) to the seven bond
//   types; both atom orders are tried.

///|
/// ProtOr group radii (official `_PROTOR_RADII`, verbatim): key is
/// (element, valency, H count).
fn biotite_protor_group_radius(
  element : String,
  valency : Int32,
  h_count : Int32,
) -> Double? {
  let element = to_uppercase(element)
  let valency = valency
  let h_count = h_count
  match (element, valency, h_count) {
    ("C", 3, 0) => Some(1.61)
    ("C", 3, 1) => Some(1.76)
    ("C", 4, 1) => Some(1.88)
    ("C", 4, 2) => Some(1.88)
    ("C", 4, 3) => Some(1.88)
    ("N", 3, 0) => Some(1.64)
    ("N", 3, 1) => Some(1.64)
    ("N", 3, 2) => Some(1.64)
    ("N", 4, 3) => Some(1.64)
    ("O", 1, 0) => Some(1.42)
    ("O", 2, 1) => Some(1.46)
    ("S", 1, 0) => Some(1.77)
    // Not official, added for completeness (MET) — official comment
    ("S", 2, 0) => Some(1.77)
    ("S", 2, 1) => Some(1.77)
    // the four halogen rows are taken from the single-atom table by the
    // official source (BR kept at 1.85 verbatim)
    ("F", 1, 0) => Some(1.47)
    ("CL", 1, 0) => Some(1.75)
    ("BR", 1, 0) => Some(1.85)
    ("I", 1, 0) => Some(1.98)
    _ => None
  }
}

///|
/// CCD bond rows for one residue from the teaching subset table (official
/// `bonds_in_residue`: the chem_comp_bond rows mapped through
/// BOND_TYPES; empty when the residue is unknown to the subset).
pub fn biotite_bonds_in_residue(
  res_name : String,
) -> Array[(String, String, BondType)] {
  let upper = to_uppercase(res_name)
  let out : Array[(String, String, BondType)] = []
  for row in biotite_ccd_bond_table {
    if row.res_name == upper {
      let aromatic_flag = if row.aromatic { "Y" } else { "N" }
      // official BOND_TYPES: (SING/DOUB/TRIP/QUAD, N/Y) → bond type
      let bond_type : BondType? = match (row.order, aromatic_flag) {
        ("sing", "N") => Some(BondType::Single)
        ("doub", "N") => Some(BondType::Double)
        ("trip", "N") => Some(BondType::Triple)
        ("quad", "N") => Some(BondType::Quadruple)
        ("sing", "Y") => Some(BondType::AromaticSingle)
        ("doub", "Y") => Some(BondType::AromaticDouble)
        ("trip", "Y") => Some(BondType::AromaticTriple)
        _ => None
      }
      match bond_type {
        Some(bt) => out.push((row.atom1, row.atom2, bt))
        None => ()
      }
    }
  }
  out
}

///|
/// Element of one atom of one residue (official `_elements_in_residue`:
/// the CCD type_symbol column of chem_comp_atom). Unknown atoms fall back
/// to the official `_guess_element` name rules.
fn biotite_ccd_element_of(res_name : String, atom_name : String) -> String {
  let from_ccd = ccd_atom_element(to_uppercase(res_name), atom_name)
  if from_ccd.length() > 0 {
    return to_uppercase(from_ccd)
  }
  ccd_guess_element(atom_name)
}

///|
/// ProtOr radii for all atoms of one residue (official
/// `_calculate_protor_radii`): group each non-hydrogen atom by
/// (element, valency, H count) over both directions of every CCD bond,
/// then look the group up in the ProtOr table. Atoms without a bond or
/// without a C/N/O/S group map to None.
fn biotite_calculate_protor_radii(res_name : String) -> Map[String, Double?] {
  let upper = to_uppercase(res_name)
  let bonds = biotite_bonds_in_residue(upper)
  let radii : Map[String, Double?] = Map([])
  // seed every atom of the residue (official dict.fromkeys(elements) —
  // atoms without any bond, e.g. monoatomic ions, have no group)
  for row in biotite_ccd_bond_table {
    if row.res_name == upper {
      radii[row.atom1] = None
      radii[row.atom2] = None
    }
  }
  if bonds.length() == 0 {
    return radii
  }
  // group per atom: [element, valency, H count] (official group list)
  let groups : Map[String, (String, Int32, Int32)] = Map([])
  for bond in bonds {
    let (atom1, atom2, _bt) = bond
    // both directions: the main atom gains valency, the partner's
    // hydrogens count for the main atom when it is hydrogen
    for pair in [(atom1, atom2), (atom2, atom1)] {
      let (main_atom, bound_atom) = pair
      let element = biotite_ccd_element_of(upper, main_atom)
      // ProtOr radii for hydrogens are not meaningful (official skip)
      if element == "H" || element == "D" {
        continue
      }
      // only these elements have ProtOr groups (official C/N/O/S check)
      if element != "C" && element != "N" && element != "O" && element != "S" {
        // empty group marker → nonexistent entry
        groups[main_atom] = ("", 0, 0)
        continue
      }
      let existing = groups.get(main_atom)
      let (element0, valency, h_count) = match existing {
        Some(triple) => triple
        None => (element, 0, 0)
      }
      let bound_element = biotite_ccd_element_of(upper, bound_atom)
      let h_add = if bound_element == "H" || bound_element == "D" {
        1
      } else {
        0
      }
      groups[main_atom] = (element0, valency + 1, h_count + h_add)
    }
  }
  // look up the group radii (official _PROTOR_RADII.get(tuple(group)))
  for atom in groups.keys() {
    let (element, valency, h_count) = groups[atom]
    if element == "" {
      // nonexistent entry: keep the None seed
      continue
    }
    radii[atom] = biotite_protor_group_radius(element, valency, h_count)
  }
  radii
}

///|
/// Estimate the Van-der-Waals radius of a heavy atom of one residue from
/// the ProtOr dataset (official `vdw_radius_protor`), including the volume
/// of its normally bonded hydrogens. Especially useful for crystal
/// structures without resolved hydrogens. Returns None when the radius
/// cannot be estimated: for hydrogen atoms (official ValueError), unknown
/// atom names (official KeyError) and atoms without a ProtOr group (e.g.
/// monoatomic ions or selenium).
///
/// Official doctest: vdw_radius_protor("GLY", "CA") == 1.88.
pub fn biotite_vdw_radius_protor(
  res_name : String,
  atom_name : String,
) -> Double? {
  let upper = to_uppercase(res_name)
  let element = biotite_ccd_element_of(upper, atom_name)
  // hydrogen atoms (and names starting with H whose element is unknown)
  // are not meaningful (official ValueError → teaching None)
  if element == "H" || element == "D" {
    return None
  }
  let radii = biotite_calculate_protor_radii(upper)
  match radii.get(atom_name) {
    Some(radius) => radius
    None => None // official KeyError when the residue lacks the atom
  }
}

///|
/// Bond type of two atoms of one residue from the CCD subset (official
/// `bond_type` in info/bonds.py): both atom orders are tried; no bond,
/// unknown atoms or unknown residues yield None.
pub fn biotite_bond_type_in_residue(
  res_name : String,
  atom_name1 : String,
  atom_name2 : String,
) -> BondType? {
  let upper = to_uppercase(res_name)
  let mut found : BondType? = None
  for bond in biotite_bonds_in_residue(upper) {
    let (a1, a2, bt) = bond
    if (a1 == atom_name1 && a2 == atom_name2) ||
      (a1 == atom_name2 && a2 == atom_name1) {
      found = Some(bt)
    }
  }
  found
}
