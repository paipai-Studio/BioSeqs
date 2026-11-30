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
fn cif_split_list(value : String) -> Array[String] {
  let result : Array[String] = []
  for part in value.split(",") {
    let token = part.trim().to_owned()
    if token.length() > 0 {
      result.push(token)
    }
  }
  result
}

///|
fn cif_oper_token_ids(token : String) -> Array[String] {
  let result : Array[String] = []
  let mut cleaned = ""
  for i = 0; i < token.length(); i = i + 1 {
    let c = token.unsafe_get(i).unsafe_to_char()
    if c != '(' && c != ')' && c != ' ' {
      cleaned = cleaned + c.to_string()
    }
  }
  if cleaned.length() == 0 {
    return result
  }
  match cleaned.find("-") {
    Some(pos) => {
      let first = parse_int(cleaned[0:pos].to_owned())
      let second = parse_int(cleaned[pos + 1:].to_owned())
      if first <= second && second - first < 100 {
        for value = first; value <= second; value = value + 1 {
          result.push(value.to_string())
        }
      } else {
        result.push(cleaned)
      }
    }
    None => result.push(cleaned)
  }
  result
}

///|
/// Split an oper_expression into operand groups.
/// Parenthesised groups form a Cartesian product, while a bare comma list
/// is a union of independent operations.
fn cif_parse_oper_groups(expression : String) -> Array[Array[String]] {
  let groups : Array[Array[String]] = []
  let mut depth = 0
  let mut current = ""
  let mut has_group = false
  for i = 0; i < expression.length(); i = i + 1 {
    let c = expression.unsafe_get(i).unsafe_to_char()
    if c == '(' {
      if depth == 0 {
        current = ""
        has_group = true
      } else {
        current = current + c.to_string()
      }
      depth = depth + 1
    } else if c == ')' {
      depth = depth - 1
      if depth == 0 {
        let tokens = cif_split_list(current)
        let ids : Array[String] = []
        for token in tokens {
          for id in cif_oper_token_ids(token) {
            ids.push(id)
          }
        }
        groups.push(ids)
        current = ""
      } else {
        current = current + c.to_string()
      }
    } else {
      current = current + c.to_string()
    }
  }
  if !has_group {
    let tokens = cif_split_list(expression)
    let ids : Array[String] = []
    for token in tokens {
      for id in cif_oper_token_ids(token) {
        ids.push(id)
      }
    }
    if ids.length() > 0 {
      groups.push(ids)
    }
  }
  groups
}

///|
fn cif_oper_combinations(groups : Array[Array[String]]) -> Array[Array[String]] {
  let result : Array[Array[String]] = []
  if groups.length() == 0 {
    return result
  }
  if groups.length() == 1 {
    for id in groups[0] {
      result.push([id])
    }
    return result
  }
  let mut combinations : Array[Array[String]] = [[]]
  for group in groups {
    let next : Array[Array[String]] = []
    for prefix in combinations {
      for id in group {
        let combo = prefix.copy()
        combo.push(id)
        next.push(combo)
      }
    }
    combinations = next
  }
  combinations
}

///|
fn cif_expand_oper_expression(expression : String) -> Array[Array[String]] {
  cif_oper_combinations(cif_parse_oper_groups(expression))
}

///|
fn cif_matmul3(a : Array[Double], b : Array[Double]) -> Array[Double] {
  let result : Array[Double] = Array::make(9, 0.0)
  for i = 0; i < 3; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      let mut total = 0.0
      for k = 0; k < 3; k = k + 1 {
        total = total + a[i * 3 + k] * b[k * 3 + j]
      }
      result[i * 3 + j] = total
    }
  }
  result
}

///|
fn cif_compose_opers(operands : Array[Array[Double]]) -> Array[Double] {
  let mut rot : Array[Double] = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]
  let mut tran : Array[Double] = [0.0, 0.0, 0.0]
  for oper in operands {
    let next_tran : Array[Double] = [
      oper[0] * tran[0] + oper[1] * tran[1] + oper[2] * tran[2] + oper[9],
      oper[3] * tran[0] + oper[4] * tran[1] + oper[5] * tran[2] + oper[10],
      oper[6] * tran[0] + oper[7] * tran[1] + oper[8] * tran[2] + oper[11],
    ]
    rot = cif_matmul3(oper, rot)
    tran = next_tran
  }
  [
    rot[0],
    rot[1],
    rot[2],
    rot[3],
    rot[4],
    rot[5],
    rot[6],
    rot[7],
    rot[8],
    tran[0],
    tran[1],
    tran[2],
  ]
}

///|
fn cif_build_oper_map(
  rows : Array[Array[String]],
) -> Map[String, Array[Double]] {
  let result : Map[String, Array[Double]] = Map([])
  if rows.length() < 2 {
    return result
  }
  let headers = rows[0]
  let id_idx = cif_header_index(headers, "id")
  if id_idx < 0 {
    return result
  }
  for i = 1; i < rows.length(); i = i + 1 {
    let row = rows[i]
    if id_idx >= row.length() {
      continue
    }
    let values : Array[Double] = Array::make(12, 0.0)
    for r = 0; r < 3; r = r + 1 {
      for c = 0; c < 3; c = c + 1 {
        let key = "matrix[" +
          (r + 1).to_string() +
          "][" +
          (c + 1).to_string() +
          "]"
        let idx = cif_header_index(headers, key)
        if idx >= 0 && idx < row.length() {
          let fallback = if r == c { 1.0 } else { 0.0 }
          values[r * 3 + c] = parse_double(row[idx]).unwrap_or(fallback)
        } else if r == c {
          values[r * 3 + c] = 1.0
        }
      }
      let vector_key = "vector[" + (r + 1).to_string() + "]"
      let vector_idx = cif_header_index(headers, vector_key)
      if vector_idx >= 0 && vector_idx < row.length() {
        values[9 + r] = parse_double(row[vector_idx]).unwrap_or(0.0)
      }
    }
    result[row[id_idx]] = values
  }
  result
}

///|
fn cif_assembly_mask(array : AtomArray, chains : Array[String]) -> Array[Bool] {
  let mask : Array[Bool] = Array(capacity=array.len())
  for i = 0; i < array.len(); i = i + 1 {
    if chains.length() == 0 {
      mask.push(true)
    } else {
      let chain = array.chain_ids[i]
      let mut selected = false
      for value in chains {
        if value.length() > 0 && value.unsafe_get(0).unsafe_to_char() == chain {
          selected = true
        }
      }
      mask.push(selected)
    }
  }
  mask
}

///|
fn cif_apply_oper(array : AtomArray, oper : Array[Double]) -> AtomArray {
  let coords : Array[Vector3] = Array(capacity=array.len())
  for i = 0; i < array.len(); i = i + 1 {
    let point = array.coords[i]
    let x = oper[0] * point.x + oper[1] * point.y + oper[2] * point.z + oper[9]
    let y = oper[3] * point.x + oper[4] * point.y + oper[5] * point.z + oper[10]
    let z = oper[6] * point.x + oper[7] * point.y + oper[8] * point.z + oper[11]
    coords.push(Vector3::new(x, y, z))
  }
  AtomArray::{ ..array, coords, }
}

///|
fn cif_chain_alphabet(index : Int32) -> Char {
  let symbols = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"
  let position = if index < 0 { 0 } else { index % 62 }
  symbols.unsafe_get(position).unsafe_to_char()
}

///|
fn cif_rename_chains(array : AtomArray, copy_index : Int32) -> AtomArray {
  let mapping : Map[Char, Char] = Map([])
  let chain_ids : Array[Char] = Array(capacity=array.len())
  let mut next_slot = 0
  for i = 0; i < array.len(); i = i + 1 {
    let old = array.chain_ids[i]
    let mapped = match mapping.get(old) {
      Some(value) => value
      None => {
        let value = cif_chain_alphabet(copy_index * 26 + next_slot)
        mapping[old] = value
        next_slot = next_slot + 1
        value
      }
    }
    chain_ids.push(mapped)
  }
  AtomArray::{ ..array, chain_ids, }
}

///|
pub fn CIFFile::get_assembly(
  self : CIFFile,
  assembly_id~ : String = "",
  model~ : Int32 = 0,
) -> AtomArray raise StructureIOError {
  let ids = self.list_assemblies()
  if ids.length() == 0 {
    raise StructureIOError("mmCIF contains no biological assembly")
  }
  let target = if assembly_id.length() == 0 { ids[0] } else { assembly_id }
  if !ids.contains(target) {
    raise StructureIOError("Unknown biological assembly: \{target}")
  }
  let block = parse_mmcif(self.text)
  let gen_rows = match block.get_category("pdbx_struct_assembly_gen") {
    Some(rows) => rows
    None =>
      raise StructureIOError("mmCIF contains no assembly generation table")
  }
  let oper_rows = match block.get_category("pdbx_struct_oper_list") {
    Some(rows) => rows
    None => raise StructureIOError("mmCIF contains no symmetry operation table")
  }
  let operations = cif_build_oper_map(oper_rows)
  let structure = self.get_structure(model~)
  if gen_rows.length() < 2 {
    return structure
  }
  let headers = gen_rows[0]
  let assembly_idx = cif_header_index(headers, "assembly_id")
  let oper_idx = cif_header_index(headers, "oper_expression")
  let asym_idx = cif_header_index(headers, "asym_id_list")
  if assembly_idx < 0 || oper_idx < 0 {
    raise StructureIOError("mmCIF assembly table is missing required columns")
  }
  let mut result = AtomArray::new()
  let mut has_result = false
  let mut copy_index = 0
  for i = 1; i < gen_rows.length(); i = i + 1 {
    let row = gen_rows[i]
    if assembly_idx >= row.length() || row[assembly_idx] != target {
      continue
    }
    let combinations = cif_expand_oper_expression(row[oper_idx])
    let chains = if asym_idx >= 0 && asym_idx < row.length() {
      cif_split_list(row[asym_idx])
    } else {
      []
    }
    let subset = structure.filter(cif_assembly_mask(structure, chains))
    for oper_ids in combinations {
      let operands : Array[Array[Double]] = []
      let mut complete = true
      for oper_id in oper_ids {
        match operations.get(oper_id) {
          Some(oper) => operands.push(oper)
          None => complete = false
        }
      }
      if complete && operands.length() > 0 {
        let oper = cif_compose_opers(operands)
        let transformed = cif_rename_chains(
          cif_apply_oper(subset, oper),
          copy_index,
        )
        if has_result {
          result = result.concatenate(transformed)
        } else {
          result = transformed
          has_result = true
        }
        copy_index = copy_index + 1
      }
    }
  }
  if !has_result {
    raise StructureIOError("No symmetry operation generated the assembly")
  }
  result.set_box(self.get_unit_cell())
  result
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
