///|
fn cif_header_index(headers : Array[String], name : String) -> Int32 {
  for i = 0; i < headers.length(); i = i + 1 {
    let header = headers[i]
    if header == name || header == "_" + name || header.has_suffix("." + name) {
      return i
    }
  }
  -1
}

///|
fn cif_cell_value(block : MmcifDataBlock, key : String) -> Double? {
  match block.get_category("cell") {
    Some(rows) =>
      for row in rows {
        if row.length() >= 2 && row[0] == key {
          return parse_double(row[1])
        }
      }
    None => ()
  }
  None
}

///|
pub fn AtomArray::from_mmcif_models(text : String) -> Array[AtomArray] {
  let all = AtomArray::from_mmcif(text)
  let block = parse_mmcif(text)
  match block.get_category("atom_site") {
    Some(rows) =>
      if rows.length() >= 2 && rows.length() - 1 == all.len() {
        let headers = rows[0]
        let model_idx = cif_header_index(headers, "pdbx_PDB_model_num")
        if model_idx >= 0 {
          let model_numbers : Array[Int32] = []
          for i = 1; i < rows.length(); i = i + 1 {
            let row = rows[i]
            let value = if model_idx < row.length() {
              parse_int(row[model_idx])
            } else {
              1
            }
            if !model_numbers.contains(value) {
              model_numbers.push(value)
            }
          }
          let result : Array[AtomArray] = Array(capacity=model_numbers.length())
          for model in model_numbers {
            let mask : Array[Bool] = Array(capacity=rows.length() - 1)
            for i = 1; i < rows.length(); i = i + 1 {
              let row = rows[i]
              let value = if model_idx < row.length() {
                parse_int(row[model_idx])
              } else {
                1
              }
              mask.push(value == model)
            }
            result.push(all.filter(mask))
          }
          return result
        }
      }
    None => ()
  }
  [all]
}

///|
pub fn CIFFile::get_structure_stack(
  self : CIFFile,
) -> AtomArrayStack raise StructureIOError {
  let models = AtomArray::from_mmcif_models(self.text)
  if models.length() == 0 {
    raise StructureIOError("mmCIF structure contains no models")
  }
  let mut stack = AtomArrayStack::from_atom_array(models[0])
  for i = 1; i < models.length(); i = i + 1 {
    stack = stack.append_model(models[i].coords)
  }
  stack
}

///|
pub fn CIFFile::get_structure_model(
  self : CIFFile,
  model~ : Int32 = 0,
) -> AtomArray raise StructureIOError {
  let stack = self.get_structure_stack()
  if model < 0 || model >= stack.n_models() {
    raise StructureIOError("mmCIF model index out of range")
  }
  stack.get_model(model)
}

///|
pub fn CIFFile::get_unit_cell(self : CIFFile) -> BiotiteBox? {
  let block = parse_mmcif(self.text)
  let a = match cif_cell_value(block, "cell.length_a") {
    Some(value) => value
    None => return None
  }
  let b = match cif_cell_value(block, "cell.length_b") {
    Some(value) => value
    None => return None
  }
  let c = match cif_cell_value(block, "cell.length_c") {
    Some(value) => value
    None => return None
  }
  let alpha = match cif_cell_value(block, "cell.angle_alpha") {
    Some(value) => value
    None => return None
  }
  let beta = match cif_cell_value(block, "cell.angle_beta") {
    Some(value) => value
    None => return None
  }
  let gamma = match cif_cell_value(block, "cell.angle_gamma") {
    Some(value) => value
    None => return None
  }
  Some(BiotiteBox::from_unitcell(a, b, c, alpha, beta, gamma))
}

///|
pub fn CIFFile::list_assemblies(self : CIFFile) -> Array[String] {
  let block = parse_mmcif(self.text)
  let result : Array[String] = []
  match block.get_category("pdbx_struct_assembly") {
    Some(rows) =>
      if rows.length() >= 2 {
        let idx = cif_header_index(rows[0], "id")
        if idx >= 0 {
          for i = 1; i < rows.length(); i = i + 1 {
            if idx < rows[i].length() {
              result.push(rows[i][idx])
            }
          }
        }
      }
    None => ()
  }
  result
}

///|
pub fn CIFFile::get_component(self : CIFFile) -> CcdEntry? {
  ccd_parse_mmcif(self.text)
}

///|
pub fn CIFFile::get_sse(
  self : CIFFile,
) -> Array[(String, Int32, Int32, String)] {
  let result : Array[(String, Int32, Int32, String)] = []
  let block = parse_mmcif(self.text)
  match block.get_category("struct_conf") {
    Some(rows) =>
      if rows.length() >= 2 {
        let headers = rows[0]
        let chain_idx = cif_header_index(headers, "beg_label_asym_id")
        let start_idx = cif_header_index(headers, "beg_label_seq_id")
        let end_idx = cif_header_index(headers, "end_label_seq_id")
        let type_idx = cif_header_index(headers, "conf_type_id")
        if chain_idx >= 0 && start_idx >= 0 && end_idx >= 0 {
          for i = 1; i < rows.length(); i = i + 1 {
            let row = rows[i]
            if chain_idx < row.length() &&
              start_idx < row.length() &&
              end_idx < row.length() {
              let compact_type = if type_idx >= 0 && type_idx < row.length() {
                row[type_idx]
              } else {
                ""
              }
              result.push(
                (
                  row[chain_idx],
                  parse_int(row[start_idx]),
                  parse_int(row[end_idx]),
                  compact_type,
                ),
              )
            }
          }
        }
      }
    None => ()
  }
  result
}

///|
pub fn CIFFile::set_component(self : CIFFile, entry : CcdEntry) -> Unit {
  self.text = ccd_entry_to_mmcif(entry)
}

///|
pub fn CIFFile::get_model_count(self : CIFFile) -> Int32 {
  let block = parse_mmcif(self.text)
  match block.get_category("atom_site") {
    Some(rows) =>
      if rows.length() < 2 {
        0
      } else {
        AtomArray::from_mmcif_models(self.text).length()
      }
    None => 0
  }
}

///|
pub fn CIFFile::get_sequence(self : CIFFile) -> Map[String, String] {
  let result : Map[String, String] = Map([])
  let block = parse_mmcif(self.text)
  match block.get_category("entity_poly") {
    Some(rows) =>
      if rows.length() >= 2 {
        let headers = rows[0]
        let seq_idx = cif_header_index(headers, "pdbx_seq_one_letter_code_can")
        let id_idx = cif_header_index(headers, "entity_id")
        if seq_idx >= 0 {
          for i = 1; i < rows.length(); i = i + 1 {
            if seq_idx < rows[i].length() {
              let key = if id_idx >= 0 && id_idx < rows[i].length() {
                rows[i][id_idx]
              } else {
                i.to_string()
              }
              result[key] = rows[i][seq_idx]
            }
          }
        }
      }
    None => ()
  }
  result
}
