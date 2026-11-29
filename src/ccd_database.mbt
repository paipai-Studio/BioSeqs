///|
pub struct CcdDatabase {
  entries : Map[String, CcdEntry]
}

///|
pub fn CcdDatabase::new() -> CcdDatabase {
  { entries: Map([]), }
}

///|
pub fn CcdDatabase::from_builtin() -> CcdDatabase {
  { entries: ccd_standard_table(), }
}

///|
pub fn CcdDatabase::len(self : CcdDatabase) -> Int32 {
  self.entries.keys().count()
}

///|
pub fn CcdDatabase::add_entry(self : CcdDatabase, entry : CcdEntry) -> Unit {
  self.entries[entry.id] = entry
}

///|
pub fn CcdDatabase::get(self : CcdDatabase, code : String) -> CcdEntry? {
  match self.entries.get(code) {
    Some(entry) => Some(entry)
    None => ccd_lookup(code)
  }
}

///|
fn ccd_trim_quotes(value : String) -> String {
  let text = value.trim()
  if text.length() >= 2 &&
    text.unsafe_get(0) == '"'.to_int().to_uint16() &&
    text.unsafe_get(text.length() - 1) == '"'.to_int().to_uint16() {
    text[1:text.length() - 1].to_owned()
  } else {
    text.to_owned()
  }
}

///|
fn ccd_normalize_key(key : String) -> String {
  if key.length() > 0 && key.unsafe_get(0) == '_'.to_int().to_uint16() {
    key[1:].to_owned()
  } else {
    key
  }
}

///|
fn ccd_item_value(block : MmcifDataBlock, key : String) -> String? {
  let normalized = ccd_normalize_key(key)
  let dot = match normalized.find(".") {
    Some(index) => index
    None => return None
  }
  let category = normalized[0:dot].to_owned()
  match block.get_category(category) {
    Some(rows) =>
      for row in rows {
        if row.length() >= 2 && ccd_normalize_key(row[0]) == normalized {
          return Some(ccd_trim_quotes(row[1]))
        }
      }
    None => ()
  }
  None
}

///|
fn ccd_loop_index(headers : Array[String], key : String) -> Int32 {
  let normalized = ccd_normalize_key(key)
  for i = 0; i < headers.length(); i = i + 1 {
    if ccd_normalize_key(headers[i]) == normalized {
      return i
    }
  }
  -1
}

///|
fn ccd_row_value(
  row : Array[String],
  index : Int32,
  default : String,
) -> String {
  if index >= 0 && index < row.length() {
    ccd_trim_quotes(row[index])
  } else {
    default
  }
}

///|
fn ccd_parse_bool(value : String) -> Bool {
  value == "Y" || value == "YES" || value == "1" || value == "true"
}

///|
fn ccd_parse_int(value : String) -> Int32 {
  let text = value.trim()
  if text.length() > 0 && text.unsafe_get(0) == '-'.to_int().to_uint16() {
    -parse_int(text[1:].to_owned())
  } else {
    parse_int(text.to_owned())
  }
}

///|
pub fn ccd_parse_mmcif(content : String) -> CcdEntry? {
  let block = parse_mmcif(content)
  let code = match ccd_item_value(block, "_chem_comp.id") {
    Some(value) => value
    None =>
      if block.name.length() > 0 && block.name != "default" {
        block.name
      } else {
        return None
      }
  }
  let atoms : Array[CcdAtom] = Array(capacity=0)
  match block.get_category("chem_comp_atom") {
    Some(rows) =>
      if rows.length() >= 2 {
        let headers = rows[0]
        let name_idx = ccd_loop_index(headers, "_chem_comp_atom.atom_id")
        let element_idx = ccd_loop_index(headers, "_chem_comp_atom.type_symbol")
        let charge_idx = ccd_loop_index(headers, "_chem_comp_atom.charge")
        let leaving_idx = ccd_loop_index(
          headers, "_chem_comp_atom.leaving_atom_flag",
        )
        let aromatic_idx = ccd_loop_index(
          headers, "_chem_comp_atom.aromatic_flag",
        )
        for i = 1; i < rows.length(); i = i + 1 {
          let row = rows[i]
          atoms.push(CcdAtom::{
            name: ccd_row_value(row, name_idx, ""),
            element: ccd_row_value(row, element_idx, ""),
            charge: ccd_parse_int(ccd_row_value(row, charge_idx, "0")),
            leaving_atom: ccd_parse_bool(ccd_row_value(row, leaving_idx, "N")),
            aromatic: ccd_parse_bool(ccd_row_value(row, aromatic_idx, "N")),
          })
        }
      }
    None => ()
  }
  let bonds : Array[CcdBond] = Array(capacity=0)
  match block.get_category("chem_comp_bond") {
    Some(rows) =>
      if rows.length() >= 2 {
        let headers = rows[0]
        let atom1_idx = ccd_loop_index(headers, "_chem_comp_bond.atom_id_1")
        let atom2_idx = ccd_loop_index(headers, "_chem_comp_bond.atom_id_2")
        let order_idx = ccd_loop_index(headers, "_chem_comp_bond.value_order")
        let aromatic_idx = ccd_loop_index(
          headers, "_chem_comp_bond.aromatic_flag",
        )
        for i = 1; i < rows.length(); i = i + 1 {
          let row = rows[i]
          bonds.push(CcdBond::{
            atom1: ccd_row_value(row, atom1_idx, ""),
            atom2: ccd_row_value(row, atom2_idx, ""),
            order: ccd_row_value(row, order_idx, "SING"),
            aromatic: ccd_parse_bool(ccd_row_value(row, aromatic_idx, "N")),
          })
        }
      }
    None => ()
  }
  Some(CcdEntry::{
    id: code,
    name: ccd_item_value(block, "_chem_comp.name").unwrap_or(""),
    comp_type: ccd_item_value(block, "_chem_comp.type").unwrap_or(""),
    formula: ccd_item_value(block, "_chem_comp.formula").unwrap_or(""),
    atoms,
    bonds,
    parent: ccd_item_value(block, "_chem_comp.mon_nstd_parent_comp_id").unwrap_or(
      "",
    ),
    one_letter_code: ccd_item_value(block, "_chem_comp.one_letter_code").unwrap_or(
      "",
    ),
  })
}

///|
pub fn CcdDatabase::load_mmcif(self : CcdDatabase, content : String) -> Unit {
  match ccd_parse_mmcif(content) {
    Some(entry) => self.add_entry(entry)
    None => ()
  }
}

///|
pub fn CcdDatabase::load_mmcif_directory(
  self : CcdDatabase,
  contents : Map[String, String],
) -> Unit {
  for _code, content in contents {
    self.load_mmcif(content)
  }
}

///|
pub fn get_ccd(code : String) -> CcdEntry? {
  ccd_lookup(code)
}

///|
pub fn get_ccd_from(database : CcdDatabase, code : String) -> CcdEntry? {
  database.get(code)
}

///|
pub fn ccd_get_atom(entry : CcdEntry, atom_name : String) -> CcdAtom? {
  for atom in entry.atoms {
    if atom.name == atom_name {
      return Some(atom)
    }
  }
  None
}

///|
pub fn ccd_get_atom_property(
  entry : CcdEntry,
  atom_name : String,
  property : String,
) -> String? {
  match ccd_get_atom(entry, atom_name) {
    Some(atom) =>
      if property == "element" {
        Some(atom.element)
      } else if property == "charge" {
        Some(atom.charge.to_string())
      } else if property == "leaving_atom" {
        Some(if atom.leaving_atom { "Y" } else { "N" })
      } else if property == "aromatic" {
        Some(if atom.aromatic { "Y" } else { "N" })
      } else {
        Some(atom.name)
      }
    None => None
  }
}

///|
pub fn ccd_get_bond_property(
  entry : CcdEntry,
  atom1 : String,
  atom2 : String,
  property : String,
) -> String? {
  for bond in entry.bonds {
    if (bond.atom1 == atom1 && bond.atom2 == atom2) ||
      (bond.atom1 == atom2 && bond.atom2 == atom1) {
      if property == "aromatic" {
        return Some(if bond.aromatic { "Y" } else { "N" })
      }
      return Some(bond.order)
    }
  }
  None
}
