///|
/// Biotite-style `structure.info` helpers built on the existing CCD table.
///
/// The full CCD has tens of thousands of components. This module exposes the
/// stable, commonly used subset already bundled with BioSeqs and leaves the
/// door open for an external CCD path later.

///|
/// Look up a residue template.
pub fn residue(code : String) -> CcdEntry? {
  ccd_lookup(code.to_upper())
}

///|
/// Human-readable residue name.
pub fn full_name(code : String) -> String {
  match ccd_lookup(code.to_upper()) {
    Some(entry) => entry.name
    None => ""
  }
}

///|
/// One-letter code for an amino acid or nucleotide residue.
pub fn one_letter_code(code : String) -> String {
  ccd_one_letter(code.to_upper())
}

///|
/// Chemical link type, e.g. `L-peptide linking` or `DNA linking`.
pub fn link_type(code : String) -> String {
  match ccd_lookup(code.to_upper()) {
    Some(entry) => entry.comp_type
    None => ""
  }
}

///|
/// Atomic mass in Da. Returns 0.0 for unknown elements.
pub fn mass(element : String) -> Double {
  atom_mass(element)
}

///|
/// Atomic masses for an array of element symbols.
pub fn masses(elements : Array[String]) -> Array[Double] {
  let result : Array[Double] = Array(capacity=elements.length())
  for element in elements {
    result.push(atom_mass(element))
  }
  result
}

///|
/// Atomic number for common elements. Returns 0 for unknown symbols.
pub fn atomic_number(element : String) -> Int32 {
  match element.trim().to_upper() {
    "H" => 1
    "HE" => 2
    "LI" => 3
    "BE" => 4
    "B" => 5
    "C" => 6
    "N" => 7
    "O" => 8
    "F" => 9
    "NE" => 10
    "NA" => 11
    "MG" => 12
    "AL" => 13
    "SI" => 14
    "P" => 15
    "S" => 16
    "CL" => 17
    "AR" => 18
    "K" => 19
    "CA" => 20
    "SC" => 21
    "TI" => 22
    "V" => 23
    "CR" => 24
    "MN" => 25
    "FE" => 26
    "CO" => 27
    "NI" => 28
    "CU" => 29
    "ZN" => 30
    "GA" => 31
    "GE" => 32
    "AS" => 33
    "SE" => 34
    "BR" => 35
    "KR" => 36
    "RB" => 37
    "SR" => 38
    "Y" => 39
    "ZR" => 40
    "NB" => 41
    "MO" => 42
    "TC" => 43
    "RU" => 44
    "RH" => 45
    "PD" => 46
    "AG" => 47
    "CD" => 48
    "IN" => 49
    "SN" => 50
    "SB" => 51
    "TE" => 52
    "I" => 53
    "XE" => 54
    "CS" => 55
    "BA" => 56
    "LA" => 57
    "CE" => 58
    "PR" => 59
    "ND" => 60
    "PM" => 61
    "SM" => 62
    "EU" => 63
    "GD" => 64
    "TB" => 65
    "DY" => 66
    "HO" => 67
    "ER" => 68
    "TM" => 69
    "YB" => 70
    "LU" => 71
    "HF" => 72
    "TA" => 73
    "W" => 74
    "RE" => 75
    "OS" => 76
    "IR" => 77
    "PT" => 78
    "AU" => 79
    "HG" => 80
    "TL" => 81
    "PB" => 82
    "BI" => 83
    "PO" => 84
    "AT" => 85
    "RN" => 86
    "FR" => 87
    "RA" => 88
    "AC" => 89
    "TH" => 90
    "PA" => 91
    "U" => 92
    _ => 0
  }
}

///|
/// Single-atom van der Waals radius (Å).
pub fn vdw_radius_single(element : String) -> Double {
  atom_vdw_radius(element)
}

///|
/// ProtOr van der Waals radius (Å) for common elements.
/// Falls back to the single-atom radius for elements outside the table.
pub fn vdw_radius_protor(element : String) -> Double {
  match element.trim().to_upper() {
    "H" => 1.10
    "C" => 1.70
    "N" => 1.55
    "O" => 1.52
    "F" => 1.47
    "P" => 1.80
    "S" => 1.80
    "CL" => 1.75
    "BR" => 1.85
    "I" => 1.98
    "SE" => 1.90
    "SI" => 2.10
    _ => atom_vdw_radius(element)
  }
}

///|
/// Sorted list of amino-acid residue names in the bundled CCD table.
pub fn amino_acid_names() -> Array[String] {
  let result : Array[String] = Array(capacity=0)
  for code, entry in ccd_standard_table() {
    if entry.comp_type.contains("peptide linking") {
      result.push(code)
    }
  }
  result.sort()
  result
}

///|
/// Sorted list of nucleotide residue names in the bundled CCD table.
pub fn nucleotide_names() -> Array[String] {
  let result : Array[String] = Array(capacity=0)
  for code, entry in ccd_standard_table() {
    if entry.comp_type == "DNA linking" || entry.comp_type == "RNA linking" {
      result.push(code)
    }
  }
  result.sort()
  result
}

///|
/// Carbohydrate residue names. The bundled table currently has none.
pub fn carbohydrate_names() -> Array[String] {
  []
}

///|
/// Common monoatomic ion names.
pub fn ion_names() -> Array[String] {
  ["CA", "CL", "CU", "FE", "K", "MG", "MN", "NA", "ZN"]
}

///|
/// All residue names bundled in the CCD table.
pub fn all_residues() -> Array[String] {
  let result : Array[String] = Array(capacity=0)
  for code, _entry in ccd_standard_table() {
    result.push(code)
  }
  result.sort()
  result
}

///|
/// Standard amino-acid bond pairs used when the bundled CCD entry has no
/// explicit bond list.
fn biotite_info_standard_bonds() -> Array[(String, String)] {
  [
    ("N", "CA"),
    ("CA", "C"),
    ("C", "O"),
    ("CA", "CB"),
    ("CA", "OXT"),
    ("CB", "CG"),
    ("CG", "CD"),
    ("CD", "CE"),
    ("CE", "NZ"),
    ("CG", "ND1"),
    ("ND1", "CE1"),
    ("CE1", "NE2"),
    ("NE2", "CD2"),
    ("CD2", "CG"),
    ("CB", "OG"),
    ("CB", "OG1"),
    ("CB", "SG"),
    ("CG", "OD1"),
    ("OD1", "ND2"),
    ("CG", "ND1"),
    ("CD2", "CG"),
    ("CB", "CZ"),
    ("CZ", "OH"),
  ]
}

///|
/// Bond pairs inside a residue template. Uses explicit CCD bonds when
/// available, otherwise the standard amino-acid bond table filtered to atoms
/// present in the template.
pub fn bonds_in_residue(code : String) -> Array[(String, String)] {
  let result : Array[(String, String)] = Array(capacity=0)
  let entry = match ccd_lookup(code.to_upper()) {
    Some(e) => e
    None => return result
  }
  if entry.bonds.length() > 0 {
    for bond in entry.bonds {
      result.push((bond.atom1, bond.atom2))
    }
    return result
  }
  let present : Map[String, Bool] = Map([])
  for atom in entry.atoms {
    present[atom.name] = true
  }
  for (a, b) in biotite_info_standard_bonds() {
    if present.get(a) == Some(true) && present.get(b) == Some(true) {
      result.push((a, b))
    }
  }
  result
}

///|
/// Build an AtomArray from a residue template. All atoms start at the origin;
/// the caller can subsequently apply coordinates or a rigid transformation.
pub fn from_template(res_name : String) -> AtomArray raise StructureIOError {
  let entry = match ccd_lookup(res_name.to_upper()) {
    Some(e) => e
    None => raise StructureIOError("Unknown residue template: \{res_name}")
  }
  let atoms : Array[Atom] = Array(capacity=entry.atoms.length())
  for atom in entry.atoms {
    atoms.push(
      Atom::new(
        name=atom.name,
        coord=Vector3::zero(),
        resname=entry.id,
        chainid='A',
        resseq=1,
        element=atom.element,
        charge=atom.charge,
      ),
    )
  }
  AtomArray::from_atoms(atoms)
}

///|
/// Reorder atoms inside each residue to the CCD template order.
/// Unknown atoms are kept at the end of their residue in their original order.
pub fn AtomArray::standardize_order(self : AtomArray) -> AtomArray {
  let all_atoms = self.to_atoms()
  let starts = self.get_residue_starts()
  let ends = self.get_residue_ends()
  let reordered : Array[Atom] = Array(capacity=all_atoms.length())
  for ri in 0..<starts.length() {
    let s = starts[ri]
    let e = ends[ri]
    let rank : Map[String, Int32] = Map([])
    match ccd_lookup(self.res_names[s].to_upper()) {
      Some(entry) =>
        for i in 0..<entry.atoms.length() {
          rank[entry.atoms[i].name] = i
        }
      None => ()
    }
    let indices : Array[Int32] = Array(capacity=e - s)
    for i in s..<e {
      indices.push(i)
    }
    indices.sort_by(fn(a, b) {
      let ra = rank.get(self.names[a]).unwrap_or(999)
      let rb = rank.get(self.names[b]).unwrap_or(999)
      if ra < rb {
        -1
      } else if ra > rb {
        1
      } else {
        a - b
      }
    })
    for idx in indices {
      reordered.push(all_atoms[idx])
    }
  }
  AtomArray::from_atoms(reordered)
}

///|
/// Atom names of a residue template, in CCD order.
pub fn residue_atoms(code : String) -> Array[String] {
  match ccd_lookup(code.to_upper()) {
    Some(entry) => {
      let result : Array[String] = Array(capacity=entry.atoms.length())
      for atom in entry.atoms {
        result.push(atom.name)
      }
      result
    }
    None => []
  }
}

///|
pub fn is_amino_acid(code : String) -> Bool {
  link_type(code).contains("peptide")
}

///|
pub fn is_nucleotide(code : String) -> Bool {
  let kind = link_type(code)
  kind.contains("DNA") || kind.contains("RNA") || kind.contains("nucleotide")
}

///|
/// Heuristic element symbol from an atom name (first alphabetic character).
/// Metal ions with two-letter symbols should use the element column instead.
pub fn atom_element(atom_name : String) -> String {
  let name = atom_name.trim().to_owned()
  if name.length() == 0 {
    ""
  } else {
    let first = name.unsafe_get(0).unsafe_to_char()
    if first >= '0' && first <= '9' && name.length() > 1 {
      name.unsafe_get(1).unsafe_to_char().to_string()
    } else {
      first.to_string()
    }
  }
}

///|
pub fn atom_is_backbone(atom_name : String) -> Bool {
  match to_uppercase(atom_name) {
    "N"
    | "CA"
    | "C"
    | "O"
    | "OXT"
    | "P"
    | "OP1"
    | "OP2"
    | "O5'"
    | "C5'"
    | "C4'"
    | "C3'"
    | "O3'"
    | "C2'"
    | "C1'" => true
    _ => false
  }
}

///|
pub fn residue_bonds(code : String) -> Array[CcdBond] {
  match ccd_lookup(code.to_upper()) {
    Some(entry) => entry.bonds.copy()
    None => []
  }
}

///|
pub fn atom_properties(code : String, atom_name : String) -> CcdAtom? {
  match ccd_lookup(code.to_upper()) {
    Some(entry) => {
      let target = to_uppercase(atom_name)
      let mut found : CcdAtom? = None
      for atom in entry.atoms {
        if to_uppercase(atom.name) == target {
          found = Some(atom)
        }
      }
      found
    }
    None => None
  }
}

///|
pub fn residue_is_standard(code : String) -> Bool {
  match ccd_lookup(code.to_upper()) {
    Some(_) => true
    None => false
  }
}

///|
pub fn residue_atom_count(code : String) -> Int32 {
  residue_atoms(code).length()
}
