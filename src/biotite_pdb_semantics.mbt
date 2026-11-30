///|
/// Biotite-style PDB semantic helpers.
///
/// Adds the `biotite.structure.io.pdb` convenience layer on top of the
/// existing PDB parser: model count, unit cell, biological assembly listing
/// and generation, and chain sequences.

///|
/// Split a text line into whitespace-separated tokens.
fn biotite_pdb_tokens(line : StringView) -> Array[String] {
  let result : Array[String] = Array(capacity=0)
  for part in line.split(" ") {
    let token = part.trim()
    if token.length() > 0 {
      result.push(token.to_owned())
    }
  }
  result
}

///|
/// Count the number of models in PDB text.
pub fn pdb_get_model_count(content : String) -> Int32 {
  let lines = content.split("\n").to_array()
  let mut count = 0
  let mut has_atoms = false
  for line in lines {
    if line.length() >= 5 && line[0:5] == "MODEL" {
      count = count + 1
    } else if line.length() >= 6 &&
      (line[0:6] == "ATOM  " || line[0:6] == "HETATM") {
      has_atoms = true
    }
  }
  if count == 0 && has_atoms {
    1
  } else {
    count
  }
}

///|
/// Parse the CRYST1 unit cell. Returns `None` if no CRYST1 record is present.
pub fn pdb_get_unit_cell(content : String) -> BiotiteBox? {
  for line in content.split("\n").to_array() {
    if line.length() < 54 || line[0:6] != "CRYST1" {
      continue
    }
    let a = pdb_parse_double_fast(line[6:15].trim())
    let b = pdb_parse_double_fast(line[15:24].trim())
    let c = pdb_parse_double_fast(line[24:33].trim())
    let alpha = pdb_parse_double_fast(line[33:40].trim())
    let beta = pdb_parse_double_fast(line[40:47].trim())
    let gamma = pdb_parse_double_fast(line[47:54].trim())
    return Some(BiotiteBox::from_unitcell(a, b, c, alpha, beta, gamma))
  }
  None
}

///|
/// List biological assembly identifiers from REMARK 350 records.
pub fn pdb_list_assemblies(content : String) -> Array[String] {
  let result : Array[String] = Array(capacity=0)
  for line in content.split("\n").to_array() {
    if !line.has_prefix("REMARK 350") {
      continue
    }
    match line.find("BIOMOLECULE:") {
      Some(pos) => {
        let id = line[pos + 12:].trim().to_owned()
        if id.length() > 0 && !result.contains(id) {
          result.push(id)
        }
      }
      None => ()
    }
  }
  result
}

///|
/// Number of biological assemblies listed in REMARK 350.
pub fn pdb_assembly_count(content : String) -> Int32 {
  pdb_list_assemblies(content).length()
}

///|
/// Internal: collect chain IDs from APPLY/AND CHAINS lines of one assembly.
fn biotite_pdb_assembly_chains(lines : Array[StringView]) -> Array[String] {
  let chains : Array[String] = Array(capacity=0)
  for line in lines {
    let marker = if line.find("APPLY THE FOLLOWING TO CHAINS:") != None {
      Some("APPLY THE FOLLOWING TO CHAINS:")
    } else if line.find("AND CHAINS:") != None {
      Some("AND CHAINS:")
    } else {
      None
    }
    match marker {
      Some(key) => {
        let pos = line.find(key).unwrap()
        let rest = line[pos + key.length():]
        for part in rest.split(",") {
          let chain = part.trim().to_owned()
          if chain.length() > 0 && !chains.contains(chain) {
            chains.push(chain)
          }
        }
      }
      None => ()
    }
  }
  chains
}

///|
/// Internal: parse BIOMT rows into rotation matrices and translations.
fn biotite_pdb_assembly_transforms(
  lines : Array[StringView],
) -> (Array[Array[Double]], Array[Array[Double]]) {
  let rotations : Array[Array[Double]] = Array(capacity=0)
  let translations : Array[Array[Double]] = Array(capacity=0)
  for line in lines {
    let mut pos = -1
    match line.find("BIOMT") {
      Some(p) => pos = p
      None => continue
    }
    if pos + 5 >= line.length() {
      continue
    }
    let type_idx = match line.get_char(pos + 5) {
      Some(c) => c.to_int() - 48
      None => 0
    }
    if type_idx < 1 || type_idx > 3 {
      continue
    }
    let tokens = biotite_pdb_tokens(line[pos + 6:])
    if tokens.length() < 5 {
      continue
    }
    let row_idx = pdb_parse_int_fast(tokens[0]) - 1
    if row_idx < 0 {
      continue
    }
    while rotations.length() <= row_idx {
      rotations.push(Array::make(9, 0.0))
      translations.push(Array::make(3, 0.0))
    }
    let r1 = pdb_parse_double_fast(tokens[1])
    let r2 = pdb_parse_double_fast(tokens[2])
    let r3 = pdb_parse_double_fast(tokens[3])
    let t = pdb_parse_double_fast(tokens[4])
    rotations[row_idx][(type_idx - 1) * 3] = r1
    rotations[row_idx][(type_idx - 1) * 3 + 1] = r2
    rotations[row_idx][(type_idx - 1) * 3 + 2] = r3
    translations[row_idx][type_idx - 1] = t
  }
  (rotations, translations)
}

///|
/// Generate a biological assembly from PDB text.
///
/// `assembly_id` defaults to the first assembly. Chains listed in the
/// APPLY/AND CHAINS records are selected; if none are listed, all atoms are
/// used. BIOMT translations are interpreted as fractional coordinates when a
/// CRYST1 unit cell is present, otherwise as Cartesian offsets.
pub fn pdb_get_assembly(
  content : String,
  assembly_id~ : String = "",
  model~ : Int32 = 0,
) -> AtomArray raise StructureIOError {
  let lines = content.split("\n").to_array()
  let ids = pdb_list_assemblies(content)
  if ids.length() == 0 {
    raise StructureIOError("PDB contains no biological assembly (REMARK 350)")
  }
  let target = if assembly_id.length() == 0 { ids[0] } else { assembly_id }
  if !ids.contains(target) {
    raise StructureIOError("Unknown biological assembly: \{target}")
  }

  let mut in_block = false
  let block_lines : Array[StringView] = Array(capacity=0)
  for line in lines {
    if line.has_prefix("REMARK 350") {
      match line.find("BIOMOLECULE:") {
        Some(pos) => {
          let id = line[pos + 12:].trim().to_owned()
          if in_block && id != target {
            break
          }
          if id == target {
            in_block = true
          }
        }
        None => if in_block { block_lines.push(line) }
      }
    } else if in_block {
      break
    }
  }

  let structure = parse_pdb(content)
  let models = structure.get_models()
  if model < 0 || model >= models.length() {
    raise StructureIOError("model index \{model} out of range")
  }
  let all = AtomArray::from_atoms(models[model].get_atoms())
  let chains = biotite_pdb_assembly_chains(block_lines)
  let selected = if chains.length() == 0 {
    all
  } else {
    let mask : Array[Bool] = Array(capacity=all.len())
    for i in 0..<all.len() {
      mask.push(chains.contains(all.chain_ids[i].to_string()))
    }
    all.filter(mask)
  }

  let (rotations, translations) = biotite_pdb_assembly_transforms(block_lines)
  if rotations.length() == 0 {
    return selected
  }
  let box = pdb_get_unit_cell(content)
  let mut result = AtomArray::new()
  let mut first = true
  for i in 0..<rotations.length() {
    let r = rotations[i]
    let rotation = RotationMatrix3::new(
      m00=r[0],
      m01=r[1],
      m02=r[2],
      m10=r[3],
      m11=r[4],
      m12=r[5],
      m20=r[6],
      m21=r[7],
      m22=r[8],
    )
    let translation = match box {
      Some(b) => {
        let cart = b.fraction_to_coord(translations[i])
        Vector3::new(cart[0], cart[1], cart[2])
      }
      None =>
        Vector3::new(translations[i][0], translations[i][1], translations[i][2])
    }
    let piece = cif_rename_chains(
      selected.rotate(rotation).translate(translation),
      i,
    )
    if first {
      result = piece
      first = false
    } else {
      result = result.concatenate(piece)
    }
  }
  result
}

///|
/// Map chain ID to one-letter polymer sequence extracted from PDB text.
pub fn pdb_get_sequence(content : String) -> Map[String, String] {
  let result : Map[String, String] = Map([])
  let structure = parse_pdb(content)
  for seq in structure_to_sequences(structure) {
    result[seq.get_chain_id().to_string()] = seq.get_sequence()
  }
  result
}
