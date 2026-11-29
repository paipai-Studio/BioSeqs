///|
fn ccd_bond_type_from_order(order : String, aromatic : Bool) -> BondType {
  if aromatic {
    bond_type_aromatic()
  } else {
    let value = order.trim()
    if value == "DOUB" || value == "DOUBLE" || value == "2" {
      bond_type_double()
    } else if value == "TRIP" || value == "TRIPLE" || value == "3" {
      bond_type_triple()
    } else if value == "QUAD" || value == "QUADRUPLE" || value == "4" {
      BondType::Quadruple
    } else if value == "AROM" || value == "AROMATIC" {
      bond_type_aromatic()
    } else {
      bond_type_single()
    }
  }
}

///|
fn ccd_loop_header_index(headers : Array[String], name : String) -> Int32 {
  for i = 0; i < headers.length(); i = i + 1 {
    let header = headers[i]
    if header == name ||
      header == "_" + name ||
      header == "chem_comp_atom." + name {
      return i
    }
  }
  -1
}

///|
fn ccd_parse_coordinates(content : String) -> Map[String, Vector3] {
  let result : Map[String, Vector3] = Map([])
  let block = parse_mmcif(content)
  match block.get_category("chem_comp_atom") {
    Some(rows) =>
      if rows.length() >= 2 {
        let headers = rows[0]
        let name_idx = ccd_loop_header_index(headers, "atom_id")
        let x_idx = ccd_loop_header_index(headers, "pdbx_model_Cartn_x_ideal")
        let y_idx = ccd_loop_header_index(headers, "pdbx_model_Cartn_y_ideal")
        let z_idx = ccd_loop_header_index(headers, "pdbx_model_Cartn_z_ideal")
        let x_idx_alt = ccd_loop_header_index(headers, "model_Cartn_x")
        let y_idx_alt = ccd_loop_header_index(headers, "model_Cartn_y")
        let z_idx_alt = ccd_loop_header_index(headers, "model_Cartn_z")
        if name_idx >= 0 {
          for i = 1; i < rows.length(); i = i + 1 {
            let row = rows[i]
            if name_idx < row.length() {
              let x_index = if x_idx >= 0 { x_idx } else { x_idx_alt }
              let y_index = if y_idx >= 0 { y_idx } else { y_idx_alt }
              let z_index = if z_idx >= 0 { z_idx } else { z_idx_alt }
              let x = if x_index >= 0 && x_index < row.length() {
                parse_double(row[x_index]).unwrap_or(0.0)
              } else {
                0.0
              }
              let y = if y_index >= 0 && y_index < row.length() {
                parse_double(row[y_index]).unwrap_or(0.0)
              } else {
                0.0
              }
              let z = if z_index >= 0 && z_index < row.length() {
                parse_double(row[z_index]).unwrap_or(0.0)
              } else {
                0.0
              }
              result[row[name_idx]] = Vector3::new(x, y, z)
            }
          }
        }
      }
    None => ()
  }
  result
}

///|
pub fn AtomArray::from_ccd_entry(
  entry : CcdEntry,
  res_name~ : String = "",
  chain_id~ : Char = 'A',
  res_id~ : Int32 = 1,
  coordinates~ : Map[String, Vector3]? = None,
) -> AtomArray {
  let coordinates_map = match coordinates {
    Some(value) => value
    None => Map([])
  }
  let name = if res_name.length() > 0 { res_name } else { entry.id }
  let atoms : Array[Atom] = Array(capacity=entry.atoms.length())
  let aromatic_values : Array[Bool] = Array(capacity=entry.atoms.length())
  let leaving_values : Array[Bool] = Array(capacity=entry.atoms.length())
  let index_map : Map[String, Int32] = Map([])
  for i = 0; i < entry.atoms.length(); i = i + 1 {
    let ccd_atom = entry.atoms[i]
    let coord = match coordinates_map.get(ccd_atom.name) {
      Some(value) => value
      None => Vector3::zero()
    }
    aromatic_values.push(ccd_atom.aromatic)
    leaving_values.push(ccd_atom.leaving_atom)
    index_map[ccd_atom.name] = i
    atoms.push(
      Atom::new(
        name=ccd_atom.name,
        coord~,
        resname=name,
        chainid=chain_id,
        resseq=res_id,
        element=ccd_atom.element,
        charge=ccd_atom.charge,
      ),
    )
  }
  let array = AtomArray::from_atoms(atoms)
  let mut bonds = BondList::new(n_atoms=array.len())
  for bond in entry.bonds {
    match (index_map.get(bond.atom1), index_map.get(bond.atom2)) {
      (Some(first), Some(second)) =>
        bonds = bonds.add(
          first,
          second,
          bond_type=ccd_bond_type_from_order(bond.order, bond.aromatic),
        )
      _ => ()
    }
  }
  array.set_bonds(bonds)
  array.set_annotation_bool("aromatic", aromatic_values)
  array.set_annotation_bool("leaving_atom", leaving_values)
  array
}

///|
pub fn AtomArray::from_ccd_mmcif(
  content : String,
  res_name~ : String = "",
  chain_id~ : Char = 'A',
  res_id~ : Int32 = 1,
) -> AtomArray? {
  match ccd_parse_mmcif(content) {
    Some(entry) =>
      Some(
        AtomArray::from_ccd_entry(
          entry,
          res_name~,
          chain_id~,
          res_id~,
          coordinates=Some(ccd_parse_coordinates(content)),
        ),
      )
    None => None
  }
}

///|
pub fn ccd_entry_to_mmcif(entry : CcdEntry) -> String {
  let sb = StringBuilder()
  sb.write_string("data_" + entry.id + "\n")
  sb.write_string("_chem_comp.id " + entry.id + "\n")
  sb.write_string("_chem_comp.name \"" + entry.name + "\"\n")
  sb.write_string("_chem_comp.type \"" + entry.comp_type + "\"\n")
  sb.write_string("_chem_comp.formula \"" + entry.formula + "\"\n")
  sb.write_string("_chem_comp.one_letter_code " + entry.one_letter_code + "\n")
  sb.write_string("_chem_comp.mon_nstd_parent_comp_id " + entry.parent + "\n")
  sb.write_string("loop_\n")
  sb.write_string("_chem_comp_atom.comp_id\n")
  sb.write_string("_chem_comp_atom.atom_id\n")
  sb.write_string("_chem_comp_atom.type_symbol\n")
  sb.write_string("_chem_comp_atom.charge\n")
  sb.write_string("_chem_comp_atom.leaving_atom_flag\n")
  sb.write_string("_chem_comp_atom.aromatic_flag\n")
  sb.write_string("_chem_comp_atom.pdbx_model_Cartn_x_ideal\n")
  sb.write_string("_chem_comp_atom.pdbx_model_Cartn_y_ideal\n")
  sb.write_string("_chem_comp_atom.pdbx_model_Cartn_z_ideal\n")
  for atom in entry.atoms {
    sb.write_string(entry.id + " " + atom.name + " " + atom.element + " ")
    sb.write_string(atom.charge.to_string() + " ")
    sb.write_string(if atom.leaving_atom { "Y " } else { "N " })
    sb.write_string(if atom.aromatic { "Y " } else { "N " })
    sb.write_string("0.0 0.0 0.0\n")
  }
  sb.write_string("loop_\n")
  sb.write_string("_chem_comp_bond.comp_id\n")
  sb.write_string("_chem_comp_bond.atom_id_1\n")
  sb.write_string("_chem_comp_bond.atom_id_2\n")
  sb.write_string("_chem_comp_bond.value_order\n")
  sb.write_string("_chem_comp_bond.aromatic_flag\n")
  for bond in entry.bonds {
    sb.write_string(entry.id + " " + bond.atom1 + " " + bond.atom2 + " ")
    sb.write_string(bond.order + " ")
    sb.write_string(if bond.aromatic { "Y" } else { "N" })
    sb.write_char('\n')
  }
  sb.to_string()
}
