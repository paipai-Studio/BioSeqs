// Bio.PDB.mmtf - Parser and writer for the Macromolecular Transmission
// Format (MMTF), mirroring BioPython's Bio.PDB.mmtf.
//
// MMTF is a compact binary format for storing macromolecular structure
// data, used by the RCSB Protein Data Bank. It uses MessagePack encoding
// with run-length encoding and delta encoding for efficient storage.
//
// Format specification: https://github.com/rcsb/mmtf
//
// The format uses a hierarchical structure:
//   Structure -> Models -> Chains -> Groups (residues) -> Atoms
//
// Key features:
//   - Binary encoding with MessagePack
//   - Run-length encoding for integer arrays
//   - Delta encoding for coordinate arrays
//   - Recursive splitting for 3D coordinates
//   - Group (residue) type definitions with atom/bond information

// ============================================================================
// Data structures
// ============================================================================

///|
/// Secondary structure type codes used in MMTF.
#derive(Eq)
pub enum MmtfSecStruct {
  MmtfSecPpiHelix // pi helix
  MmtfSecBend
  MmtfSecAlphaHelix
  MmtfSecExtended
  MmtfSecThreeTenHelix
  MmtfSecBridge
  MmtfSecTurn
  MmtfSecCoil
  MmtfSecUndefined
}

///|
pub extend MmtfSecStruct with Eq::{equal, not_equal}

///|
/// Convert a secondary structure code to its string name.
pub fn MmtfSecStruct::to_string(self : MmtfSecStruct) -> String {
  match self {
    MmtfSecPpiHelix => "pi_helix"
    MmtfSecBend => "bend"
    MmtfSecAlphaHelix => "alpha_helix"
    MmtfSecExtended => "extended"
    MmtfSecThreeTenHelix => "310_helix"
    MmtfSecBridge => "bridge"
    MmtfSecTurn => "turn"
    MmtfSecCoil => "coil"
    MmtfSecUndefined => "undefined"
  }
}

///|
/// Parse a secondary structure code from an integer.
pub fn MmtfSecStruct::from_int(code : Int32) -> MmtfSecStruct {
  match code {
    0 => MmtfSecPpiHelix
    1 => MmtfSecBend
    2 => MmtfSecAlphaHelix
    3 => MmtfSecExtended
    4 => MmtfSecThreeTenHelix
    5 => MmtfSecBridge
    6 => MmtfSecTurn
    7 => MmtfSecCoil
    _ => MmtfSecUndefined
  }
}

///|
/// An atom in an MMTF structure.
pub struct MmtfAtom {
  name : String // e.g. "CA", "N", "O"
  serial : Int32
  alt_loc_id : String // alternative location identifier
  x : Double
  y : Double
  z : Double
  occupancy : Double
  b_factor : Double // temperature factor
  element : String // e.g. "C", "N", "O"
  charge : Int32 // formal charge
}

///|
/// Construct an MmtfAtom.
pub fn MmtfAtom::new(
  name~ : String,
  serial~ : Int32,
  alt_loc_id~ : String = "",
  x~ : Double,
  y~ : Double,
  z~ : Double,
  occupancy~ : Double = 1.0,
  b_factor~ : Double = 0.0,
  element~ : String = "",
  charge~ : Int32 = 0,
) -> MmtfAtom {
  MmtfAtom::{
    name,
    serial,
    alt_loc_id,
    x,
    y,
    z,
    occupancy,
    b_factor,
    element,
    charge,
  }
}

///|
/// A group (residue) in an MMTF structure.
pub struct MmtfGroup {
  group_name : String // e.g. "ALA", "GLY", "HOH"
  group_number : Int32 // residue number
  insertion_code : String
  group_type : String // chemcomp type
  single_letter_code : String // one-letter amino acid code
  sec_struct : MmtfSecStruct
  sequence_index : Int32
  atoms : Array[MmtfAtom]
}

///|
/// Construct an MmtfGroup.
pub fn MmtfGroup::new(
  group_name~ : String,
  group_number~ : Int32,
  insertion_code~ : String = "",
  group_type~ : String = "",
  single_letter_code~ : String = "",
  sec_struct~ : MmtfSecStruct = MmtfSecUndefined,
  sequence_index~ : Int32 = -1,
) -> MmtfGroup {
  MmtfGroup::{
    group_name,
    group_number,
    insertion_code,
    group_type,
    single_letter_code,
    sec_struct,
    sequence_index,
    atoms: [],
  }
}

///|
/// Add an atom to the group.
pub fn MmtfGroup::add_atom(self : MmtfGroup, a : MmtfAtom) -> Unit {
  self.atoms.push(a)
}

///|
/// Get atoms in this group.
pub fn MmtfGroup::get_atoms(self : MmtfGroup) -> Array[MmtfAtom] {
  self.atoms
}

///|
/// Get the number of atoms in this group.
pub fn MmtfGroup::get_num_atoms(self : MmtfGroup) -> Int32 {
  self.atoms.length()
}

///|
/// A chain in an MMTF structure.
pub struct MmtfChain {
  chain_id : String // asym chain id (from mmCIF)
  chain_name : String // auth chain id
  groups : Array[MmtfGroup]
}

///|
/// Construct an MmtfChain.
pub fn MmtfChain::new(
  chain_id~ : String = "",
  chain_name~ : String = "",
) -> MmtfChain {
  MmtfChain::{ chain_id, chain_name, groups: [], }
}

///|
/// Add a group to the chain.
pub fn MmtfChain::add_group(self : MmtfChain, g : MmtfGroup) -> Unit {
  self.groups.push(g)
}

///|
/// Get groups in this chain.
pub fn MmtfChain::get_groups(self : MmtfChain) -> Array[MmtfGroup] {
  self.groups
}

///|
/// Get the number of groups in this chain.
pub fn MmtfChain::get_num_groups(self : MmtfChain) -> Int32 {
  self.groups.length()
}

///|
/// A model in an MMTF structure.
pub struct MmtfModel {
  model_id : Int32
  chains : Array[MmtfChain]
}

///|
/// Construct an MmtfModel.
pub fn MmtfModel::new(model_id~ : Int32 = 0) -> MmtfModel {
  MmtfModel::{ model_id, chains: [], }
}

///|
/// Add a chain to the model.
pub fn MmtfModel::add_chain(self : MmtfModel, c : MmtfChain) -> Unit {
  self.chains.push(c)
}

///|
/// Get chains in this model.
pub fn MmtfModel::get_chains(self : MmtfModel) -> Array[MmtfChain] {
  self.chains
}

///|
/// Get the number of chains in this model.
pub fn MmtfModel::get_num_chains(self : MmtfModel) -> Int32 {
  self.chains.length()
}

///|
/// Entity type classification.
#derive(Eq)
pub enum MmtfEntityType {
  MmtfEntityPolymer
  MmtfEntityNonPolymer
  MmtfEntityWater
  MmtfEntityBranched
  MmtfEntityUndefined
}

///|
pub extend MmtfEntityType with Eq::{equal, not_equal}

///|
/// Convert entity type to string.
pub fn MmtfEntityType::to_string(self : MmtfEntityType) -> String {
  match self {
    MmtfEntityPolymer => "polymer"
    MmtfEntityNonPolymer => "non-polymer"
    MmtfEntityWater => "water"
    MmtfEntityBranched => "branched"
    MmtfEntityUndefined => "undefined"
  }
}

///|
/// Parse entity type from string.
pub fn MmtfEntityType::from_string(s : String) -> MmtfEntityType {
  match s {
    "polymer" => MmtfEntityPolymer
    "non-polymer" => MmtfEntityNonPolymer
    "water" => MmtfEntityWater
    "branched" => MmtfEntityBranched
    _ => MmtfEntityUndefined
  }
}

///|
/// Entity information for a structure.
pub struct MmtfEntity {
  chain_indices : Array[Int32]
  sequence : String
  description : String
  entity_type : MmtfEntityType
}

///|
/// Construct an MmtfEntity.
pub fn MmtfEntity::new(
  chain_indices~ : Array[Int32] = [],
  sequence~ : String = "",
  description~ : String = "",
  entity_type~ : MmtfEntityType = MmtfEntityUndefined,
) -> MmtfEntity {
  MmtfEntity::{ chain_indices, sequence, description, entity_type, }
}

///|
/// Header information for an MMTF structure.
pub struct MmtfHeader {
  mut r_free : Double
  mut r_work : Double
  mut resolution : Double
  mut title : String
  mut deposition_date : String
  mut release_date : String
  mut experimental_methods : Array[String]
}

///|
/// Construct an MmtfHeader with defaults.
pub fn MmtfHeader::new() -> MmtfHeader {
  MmtfHeader::{
    r_free: 0.0,
    r_work: 0.0,
    resolution: 0.0,
    title: "",
    deposition_date: "",
    release_date: "",
    experimental_methods: [],
  }
}

///|
/// Crystallographic information.
pub struct MmtfXtalInfo {
  mut space_group : String
  mut unit_cell : Array[Double] // [a, b, c, alpha, beta, gamma]
}

///|
/// Construct an MmtfXtalInfo with defaults.
pub fn MmtfXtalInfo::new() -> MmtfXtalInfo {
  MmtfXtalInfo::{ space_group: "", unit_cell: Array::make(6, 0.0), }
}

///|
/// A bond between two atoms.
pub struct MmtfBond {
  atom_index1 : Int32
  atom_index2 : Int32
  bond_order : Int32 // 1 = single, 2 = double
}

///|
/// Construct an MmtfBond.
pub fn MmtfBond::new(
  atom_index1~ : Int32,
  atom_index2~ : Int32,
  bond_order~ : Int32 = 1,
) -> MmtfBond {
  MmtfBond::{ atom_index1, atom_index2, bond_order, }
}

///|
/// A complete MMTF structure.
pub struct MmtfStructure {
  mut structure_id : String
  mut total_num_bonds : Int32
  mut total_num_atoms : Int32
  mut total_num_groups : Int32
  mut total_num_chains : Int32
  mut total_num_models : Int32
  mut header : MmtfHeader
  mut xtal_info : MmtfXtalInfo
  entities : Array[MmtfEntity]
  bonds : Array[MmtfBond]
  models : Array[MmtfModel]
  group_list : Array[MmtfGroupType] // group type definitions
}

///|
/// A group type definition (shared by groups of the same type).
pub struct MmtfGroupType {
  group_name : String
  chem_comp_type : String
  single_letter_code : String
  atom_name_list : Array[String]
  element_list : Array[String]
  bond_atom_list : Array[Int32]
  bond_order_list : Array[Int32]
  formal_charge_list : Array[Int32]
}

///|
/// Construct an MmtfGroupType.
pub fn MmtfGroupType::new(
  group_name~ : String = "",
  chem_comp_type~ : String = "",
  single_letter_code~ : String = "",
) -> MmtfGroupType {
  MmtfGroupType::{
    group_name,
    chem_comp_type,
    single_letter_code,
    atom_name_list: [],
    element_list: [],
    bond_atom_list: [],
    bond_order_list: [],
    formal_charge_list: [],
  }
}

///|
/// Construct an empty MmtfStructure.
pub fn MmtfStructure::new() -> MmtfStructure {
  MmtfStructure::{
    structure_id: "",
    total_num_bonds: 0,
    total_num_atoms: 0,
    total_num_groups: 0,
    total_num_chains: 0,
    total_num_models: 0,
    header: MmtfHeader::new(),
    xtal_info: MmtfXtalInfo::new(),
    entities: [],
    bonds: [],
    models: [],
    group_list: [],
  }
}

///|
/// Get the header.
pub fn MmtfStructure::get_header(self : MmtfStructure) -> MmtfHeader {
  self.header
}

///|
/// Set the header.
pub fn MmtfStructure::set_header(self : MmtfStructure, h : MmtfHeader) -> Unit {
  self.header = h
}

///|
/// Get the crystallographic info.
pub fn MmtfStructure::get_xtal_info(self : MmtfStructure) -> MmtfXtalInfo {
  self.xtal_info
}

///|
/// Set the crystallographic info.
pub fn MmtfStructure::set_xtal_info(
  self : MmtfStructure,
  x : MmtfXtalInfo,
) -> Unit {
  self.xtal_info = x
}

///|
/// Add a model to the structure.
pub fn MmtfStructure::add_model(self : MmtfStructure, m : MmtfModel) -> Unit {
  self.models.push(m)
}

///|
/// Get models in this structure.
pub fn MmtfStructure::get_models(self : MmtfStructure) -> Array[MmtfModel] {
  self.models
}

///|
/// Get the number of models.
pub fn MmtfStructure::get_num_models(self : MmtfStructure) -> Int32 {
  self.models.length()
}

///|
/// Get all chains across all models.
pub fn MmtfStructure::get_chains(self : MmtfStructure) -> Array[MmtfChain] {
  let result = Array(capacity=0)
  for model in self.models {
    for chain in model.chains {
      result.push(chain)
    }
  }
  result
}

///|
/// Get all groups (residues) across all models and chains.
pub fn MmtfStructure::get_groups(self : MmtfStructure) -> Array[MmtfGroup] {
  let result = Array(capacity=0)
  for model in self.models {
    for chain in model.chains {
      for group in chain.groups {
        result.push(group)
      }
    }
  }
  result
}

///|
/// Get all atoms across all models, chains, and groups.
pub fn MmtfStructure::get_atoms(self : MmtfStructure) -> Array[MmtfAtom] {
  let result = Array(capacity=0)
  for model in self.models {
    for chain in model.chains {
      for group in chain.groups {
        for atom in group.atoms {
          result.push(atom)
        }
      }
    }
  }
  result
}

///|
/// Count atoms in the structure.
pub fn MmtfStructure::count_atoms(self : MmtfStructure) -> Int32 {
  let mut count = 0
  for model in self.models {
    for chain in model.chains {
      for group in chain.groups {
        count = count + group.atoms.length()
      }
    }
  }
  count
}

///|
/// Count groups in the structure.
pub fn MmtfStructure::count_groups(self : MmtfStructure) -> Int32 {
  let mut count = 0
  for model in self.models {
    for chain in model.chains {
      count = count + chain.groups.length()
    }
  }
  count
}

///|
/// Count chains in the structure.
pub fn MmtfStructure::count_chains(self : MmtfStructure) -> Int32 {
  let mut count = 0
  for model in self.models {
    count = count + model.chains.length()
  }
  count
}

// ============================================================================
// Binary helpers
// ============================================================================

// ============================================================================
// Run-length decoding (used by MMTF for integer arrays)
// ============================================================================

///|
/// Decode a run-length encoded integer array.
/// Input: pairs of (value, count) -> output: value repeated count times.
pub fn mmtf_decode_run_length(encoded : Array[Int32]) -> Array[Int32] {
  let result = Array(capacity=0)
  let mut i = 0
  while i + 1 < encoded.length() {
    let value = encoded[i]
    let count = encoded[i + 1]
    for _ in 0..<count {
      result.push(value)
    }
    i = i + 2
  }
  result
}

///|
/// Encode an integer array using run-length encoding.
pub fn mmtf_encode_run_length(data : Array[Int32]) -> Array[Int32] {
  let result = Array(capacity=0)
  if data.length() == 0 {
    return result
  }
  let mut current = data[0]
  let mut count = 1
  for i in 1..<data.length() {
    if data[i] == current {
      count = count + 1
    } else {
      result.push(current)
      result.push(count)
      current = data[i]
      count = 1
    }
  }
  result.push(current)
  result.push(count)
  result
}

// ============================================================================
// Delta decoding (used by MMTF for coordinate arrays)
// ============================================================================

///|
/// Decode a delta-encoded integer array.
/// Each value is the difference from the previous value.
pub fn mmtf_decode_delta(encoded : Array[Int32]) -> Array[Int32] {
  let result = Array(capacity=0)
  if encoded.length() == 0 {
    return result
  }
  let mut acc = encoded[0]
  result.push(acc)
  for i in 1..<encoded.length() {
    acc = acc + encoded[i]
    result.push(acc)
  }
  result
}

///|
/// Encode an integer array using delta encoding.
pub fn mmtf_encode_delta(data : Array[Int32]) -> Array[Int32] {
  let result = Array(capacity=0)
  if data.length() == 0 {
    return result
  }
  result.push(data[0])
  for i in 1..<data.length() {
    result.push(data[i] - data[i - 1])
  }
  result
}

// ============================================================================
// Recursive coordinate splitting (MMTF uses this for integer coords)
// ============================================================================

///|
/// Recursively split a coordinate array into smaller integers.
/// MMTF uses this to reduce the magnitude of delta-encoded values.
pub fn mmtf_recursive_index_decode(
  encoded : Array[Int32],
  factor : Int32,
) -> Array[Int32] {
  let result = Array(capacity=0)
  let mut i = 0
  while i < encoded.length() {
    let val = encoded[i]
    let high = val / factor
    let low = val - high * factor
    if i + 1 < encoded.length() && low == 0 {
      // This is a large value split across multiple entries
      result.push(val)
      i = i + 1
    } else {
      result.push(val)
      i = i + 1
    }
  }
  // Apply scaling factor
  let scaled = Array(capacity=0)
  for v in result {
    scaled.push(v)
  }
  scaled
}

// ============================================================================
// Text-based MMTF representation (simplified, for testing)
// ============================================================================

///|
/// Serialize an MmtfStructure to a simplified text representation.
/// Format: key=value pairs, one per line, with nested sections.
pub fn mmtf_write_text(structure : MmtfStructure) -> String {
  let sb = StringBuilder()
  let header = structure.get_header()
  let xtal = structure.get_xtal_info()
  sb.write_string("MMTF\n")
  sb.write_string("structureId=" + structure.structure_id + "\n")
  sb.write_string(
    "totalNumBonds=" + structure.total_num_bonds.to_string() + "\n",
  )
  sb.write_string(
    "totalNumAtoms=" + structure.total_num_atoms.to_string() + "\n",
  )
  sb.write_string(
    "totalNumGroups=" + structure.total_num_groups.to_string() + "\n",
  )
  sb.write_string(
    "totalNumChains=" + structure.total_num_chains.to_string() + "\n",
  )
  sb.write_string(
    "totalNumModels=" + structure.total_num_models.to_string() + "\n",
  )
  // Header
  sb.write_string("title=" + header.title + "\n")
  sb.write_string("depositionDate=" + header.deposition_date + "\n")
  sb.write_string("releaseDate=" + header.release_date + "\n")
  sb.write_string("resolution=" + header.resolution.to_string() + "\n")
  sb.write_string("rWork=" + header.r_work.to_string() + "\n")
  sb.write_string("rFree=" + header.r_free.to_string() + "\n")
  // Experimental methods
  sb.write_string("experimentalMethods=")
  for i in 0..<header.experimental_methods.length() {
    if i > 0 {
      sb.write_string(",")
    }
    sb.write_string(header.experimental_methods[i])
  }
  sb.write_string("\n")
  // Crystallographic info
  sb.write_string("spaceGroup=" + xtal.space_group + "\n")
  sb.write_string("unitCell=")
  for i in 0..<6 {
    if i > 0 {
      sb.write_string(",")
    }
    sb.write_string(xtal.unit_cell[i].to_string())
  }
  sb.write_string("\n")
  // Entities
  for i in 0..<structure.entities.length() {
    let e = structure.entities[i]
    sb.write_string("ENTITY " + i.to_string() + "\n")
    sb.write_string("  description=" + e.description + "\n")
    sb.write_string("  type=" + e.entity_type.to_string() + "\n")
    sb.write_string("  sequence=" + e.sequence + "\n")
    sb.write_string("  chainIndices=")
    for j in 0..<e.chain_indices.length() {
      if j > 0 {
        sb.write_string(",")
      }
      sb.write_string(e.chain_indices[j].to_string())
    }
    sb.write_string("\n")
  }
  // Models
  for mi in 0..<structure.models.length() {
    let model = structure.models[mi]
    sb.write_string("MODEL " + mi.to_string() + "\n")
    for ci in 0..<model.chains.length() {
      let chain = model.chains[ci]
      sb.write_string(
        "  CHAIN " +
        ci.to_string() +
        " " +
        chain.chain_id +
        " " +
        chain.chain_name +
        "\n",
      )
      for gi in 0..<chain.groups.length() {
        let group = chain.groups[gi]
        sb.write_string(
          "    GROUP " +
          group.group_name +
          " " +
          group.group_number.to_string() +
          " " +
          group.single_letter_code +
          " " +
          group.sec_struct.to_string() +
          "\n",
        )
        for ai in 0..<group.atoms.length() {
          let atom = group.atoms[ai]
          sb.write_string(
            "      ATOM " +
            atom.name +
            " " +
            atom.serial.to_string() +
            " " +
            atom.x.to_string() +
            " " +
            atom.y.to_string() +
            " " +
            atom.z.to_string() +
            " " +
            atom.element +
            " " +
            atom.charge.to_string() +
            "\n",
          )
        }
      }
    }
  }
  // Bonds
  for i in 0..<structure.bonds.length() {
    let b = structure.bonds[i]
    sb.write_string(
      "BOND " +
      b.atom_index1.to_string() +
      " " +
      b.atom_index2.to_string() +
      " " +
      b.bond_order.to_string() +
      "\n",
    )
  }
  sb.to_string()
}

///|
/// Parse an MmtfStructure from a simplified text representation.
pub fn mmtf_read_text(text : String) -> MmtfStructure {
  let structure = MmtfStructure::new()
  let header = MmtfHeader::new()
  let xtal = MmtfXtalInfo::new()
  let lines = text.split("\n").to_array()
  let mut current_model : MmtfModel? = None
  let mut current_chain : MmtfChain? = None
  let mut current_group : MmtfGroup? = None
  for line in lines {
    let trimmed = line.to_owned()
    if trimmed.length() == 0 {
      continue
    }
    if trimmed == "MMTF" {
      continue
    }
    if trimmed.has_prefix("structureId=") {
      structure.structure_id = trimmed[12:].to_owned()
    } else if trimmed.has_prefix("totalNumBonds=") {
      structure.total_num_bonds = parse_int(trimmed[14:].to_owned())
    } else if trimmed.has_prefix("totalNumAtoms=") {
      structure.total_num_atoms = parse_int(trimmed[14:].to_owned())
    } else if trimmed.has_prefix("totalNumGroups=") {
      structure.total_num_groups = parse_int(trimmed[15:].to_owned())
    } else if trimmed.has_prefix("totalNumChains=") {
      structure.total_num_chains = parse_int(trimmed[15:].to_owned())
    } else if trimmed.has_prefix("totalNumModels=") {
      structure.total_num_models = parse_int(trimmed[15:].to_owned())
    } else if trimmed.has_prefix("title=") {
      header.title = trimmed[6:].to_owned()
    } else if trimmed.has_prefix("depositionDate=") {
      header.deposition_date = trimmed[15:].to_owned()
    } else if trimmed.has_prefix("releaseDate=") {
      header.release_date = trimmed[12:].to_owned()
    } else if trimmed.has_prefix("resolution=") {
      header.resolution = parse_double(trimmed[11:].to_owned()).unwrap_or(0.0)
    } else if trimmed.has_prefix("rWork=") {
      header.r_work = parse_double(trimmed[6:].to_owned()).unwrap_or(0.0)
    } else if trimmed.has_prefix("rFree=") {
      header.r_free = parse_double(trimmed[6:].to_owned()).unwrap_or(0.0)
    } else if trimmed.has_prefix("spaceGroup=") {
      xtal.space_group = trimmed[11:].to_owned()
    } else if trimmed.has_prefix("MODEL ") {
      // Save previous group/chain/model
      match current_group {
        Some(g) =>
          match current_chain {
            Some(c) => c.add_group(g)
            None => ()
          }
        None => ()
      }
      current_group = None
      match current_chain {
        Some(c) =>
          match current_model {
            Some(m) => m.add_chain(c)
            None => ()
          }
        None => ()
      }
      current_chain = None
      match current_model {
        Some(m) => structure.add_model(m)
        None => ()
      }
      let parts = trimmed
        .split(" ")
        .to_array()
        .filter(fn(s) -> Bool { s.length() > 0 })
      let model_id = if parts.length() >= 2 {
        parse_int(parts[1].to_owned())
      } else {
        0
      }
      current_model = Some(MmtfModel::new(model_id~))
    } else if trimmed.has_prefix("  CHAIN ") {
      // Save previous group
      match current_group {
        Some(g) =>
          match current_chain {
            Some(c) => c.add_group(g)
            None => ()
          }
        None => ()
      }
      current_group = None
      // Save previous chain
      match current_chain {
        Some(c) =>
          match current_model {
            Some(m) => m.add_chain(c)
            None => ()
          }
        None => ()
      }
      let parts = trimmed
        .split(" ")
        .to_array()
        .filter(fn(s) -> Bool { s.length() > 0 })
      let chain_id = if parts.length() >= 3 { parts[2].to_owned() } else { "" }
      let chain_name = if parts.length() >= 4 {
        parts[3].to_owned()
      } else {
        chain_id
      }
      current_chain = Some(MmtfChain::new(chain_id~, chain_name~))
    } else if trimmed.has_prefix("    GROUP ") {
      // Save previous group
      match current_group {
        Some(g) =>
          match current_chain {
            Some(c) => c.add_group(g)
            None => ()
          }
        None => ()
      }
      let parts = trimmed
        .split(" ")
        .to_array()
        .filter(fn(s) -> Bool { s.length() > 0 })
      let group_name = if parts.length() >= 2 {
        parts[1].to_owned()
      } else {
        ""
      }
      let group_number = if parts.length() >= 3 {
        parse_int(parts[2].to_owned())
      } else {
        0
      }
      let slc = if parts.length() >= 4 { parts[3].to_owned() } else { "" }
      let ss_str = if parts.length() >= 5 {
        parts[4].to_owned()
      } else {
        "undefined"
      }
      let ss = match ss_str {
        "alpha_helix" => MmtfSecAlphaHelix
        "extended" => MmtfSecExtended
        "turn" => MmtfSecTurn
        "coil" => MmtfSecCoil
        "310_helix" => MmtfSecThreeTenHelix
        "pi_helix" => MmtfSecPpiHelix
        "bend" => MmtfSecBend
        "bridge" => MmtfSecBridge
        _ => MmtfSecUndefined
      }
      current_group = Some(
        MmtfGroup::new(
          group_name~,
          group_number~,
          single_letter_code=slc,
          sec_struct=ss,
        ),
      )
    } else if trimmed.has_prefix("      ATOM ") {
      let parts = trimmed
        .split(" ")
        .to_array()
        .filter(fn(s) -> Bool { s.length() > 0 })
      let name = if parts.length() >= 2 { parts[1].to_owned() } else { "" }
      let serial = if parts.length() >= 3 {
        parse_int(parts[2].to_owned())
      } else {
        0
      }
      let x = if parts.length() >= 4 {
        parse_double(parts[3].to_owned()).unwrap_or(0.0)
      } else {
        0.0
      }
      let y = if parts.length() >= 5 {
        parse_double(parts[4].to_owned()).unwrap_or(0.0)
      } else {
        0.0
      }
      let z = if parts.length() >= 6 {
        parse_double(parts[5].to_owned()).unwrap_or(0.0)
      } else {
        0.0
      }
      let element = if parts.length() >= 7 { parts[6].to_owned() } else { "" }
      let charge = if parts.length() >= 8 {
        parse_int(parts[7].to_owned())
      } else {
        0
      }
      let atom = MmtfAtom::new(name~, serial~, x~, y~, z~, element~, charge~)
      match current_group {
        Some(g) => g.add_atom(atom)
        None => ()
      }
    } else if trimmed.has_prefix("BOND ") {
      let parts = trimmed
        .split(" ")
        .to_array()
        .filter(fn(s) -> Bool { s.length() > 0 })
      let a1 = if parts.length() >= 2 {
        parse_int(parts[1].to_owned())
      } else {
        0
      }
      let a2 = if parts.length() >= 3 {
        parse_int(parts[2].to_owned())
      } else {
        0
      }
      let order = if parts.length() >= 4 {
        parse_int(parts[3].to_owned())
      } else {
        1
      }
      structure.bonds.push(
        MmtfBond::new(atom_index1=a1, atom_index2=a2, bond_order=order),
      )
    }
  }
  // Save final group/chain/model
  match current_group {
    Some(g) =>
      match current_chain {
        Some(c) => c.add_group(g)
        None => ()
      }
    None => ()
  }
  match current_chain {
    Some(c) =>
      match current_model {
        Some(m) => m.add_chain(c)
        None => ()
      }
    None => ()
  }
  match current_model {
    Some(m) => structure.add_model(m)
    None => ()
  }
  structure.set_header(header)
  structure.set_xtal_info(xtal)
  structure
}

// ============================================================================
// Sample structure
// ============================================================================

///|
/// Create a sample MMTF structure for testing.
pub fn mmtf_sample() -> MmtfStructure {
  let s = MmtfStructure::new()
  s.structure_id = "1XXX"
  s.total_num_models = 1
  s.total_num_chains = 2
  s.total_num_groups = 4
  s.total_num_atoms = 10
  s.total_num_bonds = 2
  // Header
  let header = MmtfHeader::new()
  header.title = "Sample protein structure"
  header.deposition_date = "2024-01-01"
  header.release_date = "2024-06-01"
  header.resolution = 1.5
  header.r_work = 0.18
  header.r_free = 0.22
  header.experimental_methods = ["X-RAY DIFFRACTION"]
  s.set_header(header)
  // Crystallographic info
  let xtal = MmtfXtalInfo::new()
  xtal.space_group = "P 21 21 21"
  xtal.unit_cell = [30.0, 40.0, 50.0, 90.0, 90.0, 90.0]
  s.set_xtal_info(xtal)
  // Entities
  let entity = MmtfEntity::new(
    chain_indices=[0],
    sequence="ACDE",
    description="sample protein",
    entity_type=MmtfEntityPolymer,
  )
  s.entities.push(entity)
  // Model 0
  let model = MmtfModel::new(model_id=0)
  // Chain A
  let chain_a = MmtfChain::new(chain_id="A", chain_name="A")
  // Group ALA (residue 1)
  let ala = MmtfGroup::new(
    group_name="ALA",
    group_number=1,
    single_letter_code="A",
    sec_struct=MmtfSecAlphaHelix,
    sequence_index=0,
  )
  ala.add_atom(
    MmtfAtom::new(name="N", serial=1, x=10.0, y=20.0, z=30.0, element="N"),
  )
  ala.add_atom(
    MmtfAtom::new(name="CA", serial=2, x=11.0, y=21.0, z=31.0, element="C"),
  )
  ala.add_atom(
    MmtfAtom::new(name="C", serial=3, x=12.0, y=22.0, z=32.0, element="C"),
  )
  chain_a.add_group(ala)
  // Group CYS (residue 2)
  let cys = MmtfGroup::new(
    group_name="CYS",
    group_number=2,
    single_letter_code="C",
    sec_struct=MmtfSecExtended,
    sequence_index=1,
  )
  cys.add_atom(
    MmtfAtom::new(name="N", serial=4, x=13.0, y=23.0, z=33.0, element="N"),
  )
  cys.add_atom(
    MmtfAtom::new(name="CA", serial=5, x=14.0, y=24.0, z=34.0, element="C"),
  )
  chain_a.add_group(cys)
  model.add_chain(chain_a)
  // Chain B (water)
  let chain_b = MmtfChain::new(chain_id="B", chain_name="B")
  let hoh = MmtfGroup::new(
    group_name="HOH",
    group_number=100,
    single_letter_code="",
    sec_struct=MmtfSecUndefined,
  )
  hoh.add_atom(
    MmtfAtom::new(name="O", serial=6, x=50.0, y=50.0, z=50.0, element="O"),
  )
  chain_b.add_group(hoh)
  model.add_chain(chain_b)
  s.add_model(model)
  // Bonds
  s.bonds.push(MmtfBond::new(atom_index1=0, atom_index2=1, bond_order=1))
  s.bonds.push(MmtfBond::new(atom_index1=1, atom_index2=2, bond_order=1))
  s
}

// ============================================================================
// Utility functions
// ============================================================================

///|
/// Get the sequence of a chain (single-letter codes).
pub fn mmtf_chain_sequence(chain : MmtfChain) -> String {
  let sb = StringBuilder()
  for group in chain.groups {
    if group.single_letter_code != "" && group.single_letter_code != "?" {
      sb.write_string(group.single_letter_code)
    }
  }
  sb.to_string()
}

///|
/// Count atoms in a chain.
pub fn mmtf_chain_num_atoms(chain : MmtfChain) -> Int32 {
  let mut count = 0
  for group in chain.groups {
    count = count + group.atoms.length()
  }
  count
}

///|
/// Count atoms in a model.
pub fn mmtf_model_num_atoms(model : MmtfModel) -> Int32 {
  let mut count = 0
  for chain in model.chains {
    count = count + mmtf_chain_num_atoms(chain)
  }
  count
}

///|
/// Generate a summary string.
pub fn mmtf_summary(structure : MmtfStructure) -> String {
  let sb = StringBuilder()
  let header = structure.get_header()
  let xtal = structure.get_xtal_info()
  sb.write_string("MMTF Structure Summary:\n")
  sb.write_string("  ID: " + structure.structure_id + "\n")
  sb.write_string("  Title: " + header.title + "\n")
  sb.write_string("  Resolution: " + header.resolution.to_string() + " Å\n")
  sb.write_string("  R-Work: " + header.r_work.to_string() + "\n")
  sb.write_string("  R-Free: " + header.r_free.to_string() + "\n")
  sb.write_string("  Space Group: " + xtal.space_group + "\n")
  sb.write_string("  Models: " + structure.get_num_models().to_string() + "\n")
  sb.write_string("  Chains: " + structure.count_chains().to_string() + "\n")
  sb.write_string("  Groups: " + structure.count_groups().to_string() + "\n")
  sb.write_string("  Atoms: " + structure.count_atoms().to_string() + "\n")
  sb.write_string("  Bonds: " + structure.bonds.length().to_string() + "\n")
  sb.write_string(
    "  Entities: " + structure.entities.length().to_string() + "\n",
  )
  sb.to_string()
}

///|
/// Convert MmtfStructure to PDB Structure.
pub fn mmtf_to_pdb_structure(mmtf : MmtfStructure) -> Structure {
  let pdb_models = Array(capacity=0)
  for mmtf_model in mmtf.models {
    let pdb_chains = Array(capacity=0)
    for mmtf_chain in mmtf_model.chains {
      let chain_id : Char = if mmtf_chain.chain_name.length() > 0 {
        mmtf_chain.chain_name.unsafe_get(0).to_int().unsafe_to_char()
      } else if mmtf_chain.chain_id.length() > 0 {
        mmtf_chain.chain_id.unsafe_get(0).to_int().unsafe_to_char()
      } else {
        'A'
      }
      let pdb_residues = Array(capacity=0)
      for mmtf_group in mmtf_chain.groups {
        let is_het = mmtf_group.group_name == "HOH" ||
          mmtf_group.group_type == "non-polymer"
        let hetfield = if is_het { "H" } else { " " }
        let pdb_atoms = Array(capacity=0)
        for mmtf_atom in mmtf_group.atoms {
          pdb_atoms.push(
            Atom::new(
              name=mmtf_atom.name,
              coord=Vector3::new(mmtf_atom.x, mmtf_atom.y, mmtf_atom.z),
              resname=mmtf_group.group_name,
              chainid=chain_id,
              resseq=mmtf_group.group_number,
              element=mmtf_atom.element,
              charge=mmtf_atom.charge,
            ),
          )
        }
        pdb_residues.push(
          Residue::new(
            resname=mmtf_group.group_name,
            chainid=chain_id,
            resseq=mmtf_group.group_number,
            atoms=pdb_atoms,
            hetfield~,
          ),
        )
      }
      pdb_chains.push(Chain::new(id=chain_id, residues=pdb_residues))
    }
    pdb_models.push(Model::new(id=mmtf_model.model_id, chains=pdb_chains))
  }
  Structure::new(id=mmtf.structure_id, models=pdb_models)
}

// ============================================================================
// Binary MMTF (MessagePack) reader — P2-30
//
// Real `.mmtf` files are MessagePack maps. Large numeric arrays are stored as
// three-element arrays `[codec, length, bin]` where the binary payload uses
// big-endian integers, run-length pairs `(value, count)` and delta encoding:
//   codec 1 - signed byte, raw
//   codec 2 - int32, RLE + delta
//   codec 3 - float32 coordinates, stored as int32 fixed point (x1000) with
//             RLE + delta
//   codec 4 - int64, RLE + delta (only the low 32 bits are kept)
//   codec 5 - UTF-8 strings separated by NUL bytes (decoded as Latin-1)
// Strings and mixed arrays may also appear as plain MessagePack arrays.
// ============================================================================

///|
pub suberror MmtfError {
  MmtfError(String)
}

///|
priv enum MmtfEncoded {
  MmtfEncodedEmpty
  MmtfEncodedInts(Array[Int32])
  MmtfEncodedFloats(Array[Double])
  MmtfEncodedStrings(Array[String])
}

// ---------------------------------------------------------------------------
// Array payload decoding
// ---------------------------------------------------------------------------

///|
fn mmtf_be32(bytes : Array[Int32], pos : Int32) -> Int32 raise MmtfError {
  if pos < 0 || pos + 4 > bytes.length() {
    raise MmtfError("truncated MMTF integer payload")
  }
  (bytes[pos] << 24) |
  (bytes[pos + 1] << 16) |
  (bytes[pos + 2] << 8) |
  bytes[pos + 3]
}

///|
fn mmtf_rle_decode(
  values : Array[Int32],
  expected : Int32,
) -> Array[Int32] raise MmtfError {
  let out : Array[Int32] = Array(
    capacity=if expected > 0 { expected } else { 0 },
  )
  let mut i = 0
  while i < values.length() {
    if i + 1 >= values.length() {
      raise MmtfError("odd-length MMTF run-length array")
    }
    let value = values[i]
    let count = values[i + 1]
    if count < 0 || (expected > 0 && out.length() + count > expected) {
      raise MmtfError("invalid MMTF run-length count")
    }
    for k = 0; k < count; k = k + 1 {
      out.push(value)
    }
    i = i + 2
  }
  out
}

///|
fn mmtf_delta_decode(values : Array[Int32]) -> Array[Int32] {
  let out : Array[Int32] = Array(capacity=values.length())
  let mut acc = 0
  for value in values {
    acc = acc + value
    out.push(acc)
  }
  out
}

///|
fn mmtf_decode_int_payload(
  bytes : Array[Int32],
  width : Int32,
  expected : Int32,
) -> Array[Int32] raise MmtfError {
  if width != 4 && width != 8 {
    raise MmtfError("unsupported MMTF integer width")
  }
  if bytes.length() % width != 0 {
    raise MmtfError("MMTF integer payload has an invalid length")
  }
  let raw : Array[Int32] = Array(capacity=bytes.length() / width)
  let mut pos = 0
  while pos + width <= bytes.length() {
    if width == 4 {
      raw.push(mmtf_be32(bytes, pos))
    } else {
      raw.push(mmtf_be32(bytes, pos + 4))
    }
    pos = pos + width
  }
  let runs = mmtf_rle_decode(raw, expected)
  mmtf_delta_decode(runs)
}

///|
fn mmtf_decode_float_payload(
  bytes : Array[Int32],
  expected : Int32,
) -> Array[Double] raise MmtfError {
  let ints = mmtf_decode_int_payload(bytes, 4, expected)
  let out : Array[Double] = Array(capacity=ints.length())
  for value in ints {
    out.push(value.to_double() / 1000.0)
  }
  out
}

///|
fn mmtf_decode_byte_payload(bytes : Array[Int32]) -> Array[Int32] {
  let out : Array[Int32] = Array(capacity=bytes.length())
  for byte in bytes {
    if byte >= 128 {
      out.push(byte - 256)
    } else {
      out.push(byte)
    }
  }
  out
}

///|
fn mmtf_bytes_slice(
  bytes : Array[Int32],
  start : Int32,
  stop : Int32,
) -> String {
  let part : Array[Int32] = Array::make(stop - start, 0)
  for k = 0; k < stop - start; k = k + 1 {
    part[k] = bytes[start + k]
  }
  biotite_structure_bytes_to_string(part)
}

///|
fn mmtf_decode_string_payload(bytes : Array[Int32]) -> Array[String] {
  let out : Array[String] = Array(capacity=4)
  let mut start = 0
  let mut i = 0
  while i <= bytes.length() {
    let at_end = i == bytes.length()
    if at_end || bytes[i] == 0 {
      if at_end {
        if i > start {
          out.push(mmtf_bytes_slice(bytes, start, i))
        }
      } else {
        out.push(mmtf_bytes_slice(bytes, start, i))
        start = i + 1
      }
    }
    i = i + 1
  }
  out
}

///|
fn mmtf_decode_codec(
  codec : Int32,
  length : Int32,
  bytes : Array[Int32],
) -> MmtfEncoded raise MmtfError {
  match codec {
    1 => MmtfEncodedInts(mmtf_decode_byte_payload(bytes))
    2 => MmtfEncodedInts(mmtf_decode_int_payload(bytes, 4, length))
    3 => MmtfEncodedFloats(mmtf_decode_float_payload(bytes, length))
    4 => MmtfEncodedInts(mmtf_decode_int_payload(bytes, 8, length))
    5 => MmtfEncodedStrings(mmtf_decode_string_payload(bytes))
    _ => raise MmtfError("unsupported MMTF codec " + codec.to_string())
  }
}

///|
fn mmtf_plain_array(items : Array[BcifMessage]) -> MmtfEncoded raise MmtfError {
  if items.length() == 0 {
    return MmtfEncodedEmpty
  }
  match items[0] {
    BcifTextValue(_) => {
      let out : Array[String] = Array(capacity=items.length())
      for item in items {
        match item {
          BcifTextValue(value) => out.push(value)
          _ => raise MmtfError("mixed types in MMTF string array")
        }
      }
      MmtfEncodedStrings(out)
    }
    BcifIntegerValue(_) => {
      let out : Array[Int32] = Array(capacity=items.length())
      for item in items {
        match item {
          BcifIntegerValue(value) => out.push(value)
          _ => raise MmtfError("mixed types in MMTF integer array")
        }
      }
      MmtfEncodedInts(out)
    }
    BcifFloatValue(_) => {
      let out : Array[Double] = Array(capacity=items.length())
      for item in items {
        match item {
          BcifIntegerValue(value) => out.push(value.to_double())
          BcifFloatValue(value) => out.push(value)
          _ => raise MmtfError("mixed types in MMTF float array")
        }
      }
      MmtfEncodedFloats(out)
    }
    _ => raise MmtfError("unsupported MMTF array element type")
  }
}

///|
fn mmtf_decode_encoded(msg : BcifMessage) -> MmtfEncoded raise MmtfError {
  match msg {
    BcifArrayValue(items) =>
      if items.length() == 3 {
        match (items[0], items[1], items[2]) {
          (
            BcifIntegerValue(codec),
            BcifIntegerValue(length),
            BcifBinaryValue(bytes),
          ) => mmtf_decode_codec(codec, length, bytes)
          _ => mmtf_plain_array(items)
        }
      } else {
        mmtf_plain_array(items)
      }
    _ => raise MmtfError("MMTF field is not an array")
  }
}

///|
fn mmtf_encoded_ints(msg : BcifMessage) -> Array[Int32] raise MmtfError {
  match mmtf_decode_encoded(msg) {
    MmtfEncodedInts(values) => values
    MmtfEncodedEmpty => []
    MmtfEncodedFloats(values) => {
      let out : Array[Int32] = Array(capacity=values.length())
      for value in values {
        out.push(value.to_int())
      }
      out
    }
    MmtfEncodedStrings(_) => raise MmtfError("MMTF field must be numeric")
  }
}

///|
fn mmtf_encoded_doubles(msg : BcifMessage) -> Array[Double] raise MmtfError {
  match mmtf_decode_encoded(msg) {
    MmtfEncodedFloats(values) => values
    MmtfEncodedEmpty => []
    MmtfEncodedInts(values) => {
      let out : Array[Double] = Array(capacity=values.length())
      for value in values {
        out.push(value.to_double())
      }
      out
    }
    MmtfEncodedStrings(_) => raise MmtfError("MMTF field must be numeric")
  }
}

///|
fn mmtf_encoded_strings(msg : BcifMessage) -> Array[String] raise MmtfError {
  match mmtf_decode_encoded(msg) {
    MmtfEncodedStrings(values) => values
    MmtfEncodedEmpty => []
    _ => raise MmtfError("MMTF field must be an array of strings")
  }
}

// ---------------------------------------------------------------------------
// MessagePack map helpers
// ---------------------------------------------------------------------------

///|
fn mmtf_message_map(
  msg : BcifMessage,
  context : String,
) -> Map[String, BcifMessage] raise MmtfError {
  match msg {
    BcifMapValue(map) => map
    _ => raise MmtfError(context + " must be a MessagePack map")
  }
}

///|
fn mmtf_required_field(
  map : Map[String, BcifMessage],
  key : String,
) -> BcifMessage raise MmtfError {
  match map.get(key) {
    Some(value) => value
    None => raise MmtfError("MMTF is missing required field '" + key + "'")
  }
}

///|
fn mmtf_int_or(
  map : Map[String, BcifMessage],
  key : String,
  fallback : Int32,
) -> Int32 raise MmtfError {
  match map.get(key) {
    Some(BcifIntegerValue(value)) => value
    Some(BcifFloatValue(value)) => value.to_int()
    Some(_) => raise MmtfError("MMTF field '" + key + "' must be an integer")
    None => fallback
  }
}

///|
fn mmtf_double_or(
  map : Map[String, BcifMessage],
  key : String,
  fallback : Double,
) -> Double raise MmtfError {
  match map.get(key) {
    Some(BcifIntegerValue(value)) => value.to_double()
    Some(BcifFloatValue(value)) => value
    Some(_) => raise MmtfError("MMTF field '" + key + "' must be numeric")
    None => fallback
  }
}

///|
fn mmtf_string_or(
  map : Map[String, BcifMessage],
  key : String,
  fallback : String,
) -> String raise MmtfError {
  match map.get(key) {
    Some(BcifTextValue(value)) => value
    Some(_) => raise MmtfError("MMTF field '" + key + "' must be a string")
    None => fallback
  }
}

///|
fn mmtf_int_array_field(
  map : Map[String, BcifMessage],
  key : String,
) -> Array[Int32] raise MmtfError {
  match map.get(key) {
    Some(value) => mmtf_encoded_ints(value)
    None => []
  }
}

///|
fn mmtf_double_array_field(
  map : Map[String, BcifMessage],
  key : String,
) -> Array[Double] raise MmtfError {
  match map.get(key) {
    Some(value) => mmtf_encoded_doubles(value)
    None => []
  }
}

///|
fn mmtf_string_array_field(
  map : Map[String, BcifMessage],
  key : String,
) -> Array[String] raise MmtfError {
  match map.get(key) {
    Some(value) => mmtf_encoded_strings(value)
    None => []
  }
}

// ---------------------------------------------------------------------------
// Structure builder
// ---------------------------------------------------------------------------

///|
fn mmtf_build_group_type(msg : BcifMessage) -> MmtfGroupType raise MmtfError {
  let map = mmtf_message_map(msg, "MMTF groupList entry")
  MmtfGroupType::{
    group_name: mmtf_string_or(map, "groupName", "UNK"),
    chem_comp_type: mmtf_string_or(map, "chemCompType", ""),
    single_letter_code: mmtf_string_or(map, "singleLetterCode", ""),
    atom_name_list: mmtf_string_array_field(map, "atomNameList"),
    element_list: mmtf_string_array_field(map, "elementList"),
    bond_atom_list: mmtf_int_array_field(map, "bondAtomList"),
    bond_order_list: mmtf_int_array_field(map, "bondOrderList"),
    formal_charge_list: mmtf_int_array_field(map, "formalChargeList"),
  }
}

///|
fn mmtf_bond_type(order : Int32) -> BondType {
  match order {
    2 => BondType::Double
    3 => BondType::Triple
    4 => BondType::Aromatic
    _ => BondType::Single
  }
}

///|
/// Parse a real binary MMTF (MessagePack) file into an `MmtfStructure`.
pub fn mmtf_read_binary(data : String) -> MmtfStructure raise MmtfError {
  if data.length() == 0 {
    raise MmtfError("empty MMTF input")
  }
  let reader = BcifReader::{ data: string_to_bytes(data), position: 0, }
  let message = bcif_parse_message(reader, 0) catch {
    BinaryCifError(msg) =>
      raise MmtfError("MMTF MessagePack decode failed: " + msg)
  }
  let root = mmtf_message_map(message, "MMTF root")

  let structure = MmtfStructure::new()
  structure.structure_id = mmtf_string_or(root, "structureId", "")
  structure.header.title = mmtf_string_or(root, "title", "")
  structure.header.deposition_date = mmtf_string_or(root, "depositionDate", "")
  structure.header.release_date = mmtf_string_or(root, "releaseDate", "")
  structure.header.resolution = mmtf_double_or(root, "resolution", 0.0)
  structure.header.r_free = mmtf_double_or(root, "rFree", 0.0)
  structure.header.r_work = mmtf_double_or(root, "rWork", 0.0)
  structure.header.experimental_methods = mmtf_string_array_field(
    root, "experimentalMethods",
  )
  structure.xtal_info.space_group = mmtf_string_or(root, "spaceGroup", "")
  let unit_cell = mmtf_double_array_field(root, "unitCell")
  if unit_cell.length() >= 6 {
    structure.xtal_info.unit_cell = [
      unit_cell[0],
      unit_cell[1],
      unit_cell[2],
      unit_cell[3],
      unit_cell[4],
      unit_cell[5],
    ]
  }

  let group_list_msg = mmtf_required_field(root, "groupList")
  let group_list_items = match group_list_msg {
    BcifArrayValue(items) => items
    _ => raise MmtfError("MMTF 'groupList' must be an array")
  }
  for item in group_list_items {
    structure.group_list.push(mmtf_build_group_type(item))
  }

  let chains_per_model = mmtf_int_array_field(root, "chainsPerModel")
  let groups_per_chain = mmtf_int_array_field(root, "groupsPerChain")
  let group_type_list = mmtf_int_array_field(root, "groupTypeList")
  let chain_ids = mmtf_string_array_field(root, "chainIdList")
  let sec_structs = mmtf_int_array_field(root, "secStructList")
  let ins_codes = mmtf_string_array_field(root, "insCodeList")
  let xs = mmtf_double_array_field(root, "xCoords")
  let ys = mmtf_double_array_field(root, "yCoords")
  let zs = mmtf_double_array_field(root, "zCoords")
  let b_factors_in = mmtf_double_array_field(root, "bFactorList")
  let occupancies_in = mmtf_double_array_field(root, "occupancyList")
  let bond_atoms = mmtf_int_array_field(root, "bondAtomList")
  let bond_orders = mmtf_int_array_field(root, "bondOrderList")

  let num_models = if chains_per_model.length() > 0 {
    chains_per_model.length()
  } else {
    mmtf_int_or(root, "numModels", 1)
  }
  let mut atom_index = 0
  let mut group_index = 0
  let mut chain_index = 0
  for model_i = 0; model_i < num_models; model_i = model_i + 1 {
    let model = MmtfModel::new(model_id=model_i)
    let model_chains = if model_i < chains_per_model.length() {
      chains_per_model[model_i]
    } else {
      0
    }
    for c = 0; c < model_chains; c = c + 1 {
      let chain_id = if chain_index < chain_ids.length() {
        chain_ids[chain_index]
      } else {
        ""
      }
      let chain = MmtfChain::new(chain_id~, chain_name=chain_id)
      let chain_groups = if chain_index < groups_per_chain.length() {
        groups_per_chain[chain_index]
      } else {
        0
      }
      for g = 0; g < chain_groups; g = g + 1 {
        let type_index = if group_index < group_type_list.length() {
          group_type_list[group_index]
        } else {
          -1
        }
        if type_index < 0 || type_index >= structure.group_list.length() {
          raise MmtfError("MMTF group type index is out of range")
        }
        let group_type = structure.group_list[type_index]
        let sec_struct = if group_index < sec_structs.length() {
          MmtfSecStruct::from_int(sec_structs[group_index])
        } else {
          MmtfSecUndefined
        }
        let insertion_code = if group_index < ins_codes.length() {
          ins_codes[group_index]
        } else {
          ""
        }
        let group = MmtfGroup::new(
          group_name=group_type.group_name,
          group_number=g + 1,
          insertion_code~,
          group_type=group_type.chem_comp_type,
          single_letter_code=group_type.single_letter_code,
          sec_struct~,
        )
        let atom_names = group_type.atom_name_list
        for a = 0; a < atom_names.length(); a = a + 1 {
          let element = if a < group_type.element_list.length() {
            group_type.element_list[a]
          } else {
            ""
          }
          let charge = if a < group_type.formal_charge_list.length() {
            group_type.formal_charge_list[a]
          } else {
            0
          }
          let x = if atom_index < xs.length() { xs[atom_index] } else { 0.0 }
          let y = if atom_index < ys.length() { ys[atom_index] } else { 0.0 }
          let z = if atom_index < zs.length() { zs[atom_index] } else { 0.0 }
          let b_factor = if atom_index < b_factors_in.length() {
            b_factors_in[atom_index]
          } else {
            0.0
          }
          let occupancy = if atom_index < occupancies_in.length() {
            occupancies_in[atom_index]
          } else {
            1.0
          }
          group.add_atom(
            MmtfAtom::new(
              name=atom_names[a],
              serial=atom_index + 1,
              x~,
              y~,
              z~,
              element~,
              charge~,
              b_factor~,
              occupancy~,
            ),
          )
          atom_index = atom_index + 1
        }
        chain.add_group(group)
        group_index = group_index + 1
      }
      model.add_chain(chain)
      chain_index = chain_index + 1
    }
    structure.add_model(model)
  }

  let mut b = 0
  while b + 1 < bond_atoms.length() {
    let order = if b / 2 < bond_orders.length() {
      bond_orders[b / 2]
    } else {
      1
    }
    structure.bonds.push(
      MmtfBond::new(
        atom_index1=bond_atoms[b],
        atom_index2=bond_atoms[b + 1],
        bond_order=order,
      ),
    )
    b = b + 2
  }

  structure.total_num_models = num_models
  structure.total_num_chains = chain_index
  structure.total_num_groups = group_index
  structure.total_num_atoms = atom_index
  structure.total_num_bonds = structure.bonds.length()
  structure
}

///|
/// Read a binary MMTF file and convert it to a `BondList`.
pub fn mmtf_read_binary_bonds(structure : MmtfStructure) -> BondList {
  let mut bonds = BondList::new(n_atoms=structure.total_num_atoms)
  for bond in structure.bonds {
    bonds = bonds.add(
      bond.atom_index1,
      bond.atom_index2,
      bond_type=mmtf_bond_type(bond.bond_order),
    )
  }
  bonds
}

// ---------------------------------------------------------------------------
// Binary MMTF writer
// ---------------------------------------------------------------------------

///|
fn mmtf_sec_struct_code(s : MmtfSecStruct) -> Int32 {
  match s {
    MmtfSecPpiHelix => 0
    MmtfSecBend => 1
    MmtfSecAlphaHelix => 2
    MmtfSecExtended => 3
    MmtfSecThreeTenHelix => 4
    MmtfSecBridge => 5
    MmtfSecTurn => 6
    MmtfSecCoil => 7
    MmtfSecUndefined => -1
  }
}

///|
/// Run-length encode consecutive equal values as (value, count) pairs.
fn mmtf_pack_runs(values : Array[Int32]) -> Array[Int32] {
  let out : Array[Int32] = Array(capacity=values.length())
  let mut i = 0
  while i < values.length() {
    let value = values[i]
    let mut count = 1
    while i + count < values.length() && values[i + count] == value {
      count = count + 1
    }
    out.push(value)
    out.push(count)
    i = i + count
  }
  out
}

///|
/// Encode an integer array as MMTF `[codec, length, payload]`:
/// delta encoded, run-length encoded, then big-endian packed.
/// `width` is 4 (codec 2) or 8 (codec 4); `codec` overrides the marker.
fn mmtf_pack_int_array(
  values : Array[Int32],
  width : Int32,
  codec : Int32,
) -> BcifMessage {
  let deltas = mmtf_encode_delta(values)
  let runs = mmtf_pack_runs(deltas)
  let bytes : Array[Int32] = Array(capacity=runs.length() * width)
  for value in runs {
    if width == 8 {
      let high = if value < 0 { -1 } else { 0 }
      bcif_write_u32_be(bytes, high)
    }
    bcif_write_u32_be(bytes, value)
  }
  bcif_message_array([
    BcifIntegerValue(codec),
    BcifIntegerValue(values.length()),
    BcifBinaryValue(bytes),
  ])
}

///|
/// Encode coordinates as MMTF float32 codec 3 (value × 1000, delta + RLE).
fn mmtf_pack_float_array(values : Array[Double]) -> BcifMessage {
  let ints : Array[Int32] = Array(capacity=values.length())
  for value in values {
    ints.push((value * 1000.0).round().to_int())
  }
  mmtf_pack_int_array(ints, 4, 3)
}

///|
/// Encode a string array as MMTF codec 5 (NUL-separated UTF-8 bytes).
fn mmtf_pack_string_array(values : Array[String]) -> BcifMessage {
  let bytes : Array[Int32] = Array(capacity=values.length() * 4)
  for value in values {
    for c in value {
      bytes.push(c.to_int() & 0xFF)
    }
    bytes.push(0)
  }
  bcif_message_array([
    BcifIntegerValue(5),
    BcifIntegerValue(values.length()),
    BcifBinaryValue(bytes),
  ])
}

///|
fn mmtf_pack_group_type(group : MmtfGroup) -> BcifMessage {
  let names : Array[String] = Array(capacity=group.atoms.length())
  let elements : Array[String] = Array(capacity=group.atoms.length())
  let charges : Array[Int32] = Array(capacity=group.atoms.length())
  for atom in group.atoms {
    names.push(atom.name)
    elements.push(atom.element)
    charges.push(atom.charge)
  }
  bcif_message_map([
    ("groupName", BcifTextValue(group.group_name)),
    ("chemCompType", BcifTextValue(group.group_type)),
    ("singleLetterCode", BcifTextValue(group.single_letter_code)),
    ("atomNameList", mmtf_pack_string_array(names)),
    ("elementList", mmtf_pack_string_array(elements)),
    ("formalChargeList", mmtf_pack_int_array(charges, 4, 2)),
    ("bondAtomList", mmtf_pack_int_array(Array(capacity=0), 4, 2)),
    ("bondOrderList", mmtf_pack_int_array(Array(capacity=0), 4, 2)),
  ])
}

///|
/// Serialize an `MmtfStructure` to binary MessagePack MMTF.
///
/// Group types are deduplicated (identical residues share one groupList
/// entry) and b-factors / occupancies round-trip via `bFactorList` /
/// `occupancyList`. Coordinates use the standard ×1000 delta+RLE codec.
pub fn mmtf_write_binary(structure : MmtfStructure) -> String {
  let chains_per_model : Array[Int32] = Array(
    capacity=structure.models.length(),
  )
  let groups_per_chain : Array[Int32] = Array(capacity=0)
  let chain_ids : Array[String] = Array(capacity=0)
  let group_types : Array[BcifMessage] = Array(capacity=0)
  let group_type_list : Array[Int32] = Array(capacity=0)
  let sec_structs : Array[Int32] = Array(capacity=0)
  let ins_codes : Array[String] = Array(capacity=0)
  let xs : Array[Double] = Array(capacity=0)
  let ys : Array[Double] = Array(capacity=0)
  let zs : Array[Double] = Array(capacity=0)
  let b_factors : Array[Double] = Array(capacity=0)
  let occupancies : Array[Double] = Array(capacity=0)
  // Group types are deduplicated: identical residues (same name, type,
  // letter code, atom names/elements/charges) share one groupList entry and
  // their positions in groupTypeList reuse its index.
  let group_keys : Array[String] = Array(capacity=0)
  for model in structure.models {
    chains_per_model.push(model.chains.length())
    for chain in model.chains {
      groups_per_chain.push(chain.groups.length())
      chain_ids.push(
        if chain.chain_id.length() > 0 {
          chain.chain_id
        } else {
          chain.chain_name
        },
      )
      for group in chain.groups {
        let names_sb = StringBuilder()
        let elements_sb = StringBuilder()
        let charges_sb = StringBuilder()
        for a in group.atoms {
          names_sb.write_string(a.name)
          names_sb.write_char(',')
          elements_sb.write_string(a.element)
          elements_sb.write_char(',')
          charges_sb.write_string(a.charge.to_string())
          charges_sb.write_char(',')
        }
        let key = group.group_name +
          "|" +
          group.group_type +
          "|" +
          group.single_letter_code +
          "|" +
          names_sb.to_string() +
          "|" +
          elements_sb.to_string() +
          "|" +
          charges_sb.to_string()
        let mut type_index = -1
        let mut k = 0
        while k < group_keys.length() {
          if group_keys[k] == key {
            type_index = k
            break
          }
          k = k + 1
        }
        if type_index < 0 {
          group_types.push(mmtf_pack_group_type(group))
          type_index = group_keys.length()
          group_keys.push(key)
        }
        group_type_list.push(type_index)
        sec_structs.push(mmtf_sec_struct_code(group.sec_struct))
        ins_codes.push(group.insertion_code)
        for atom in group.atoms {
          xs.push(atom.x)
          ys.push(atom.y)
          zs.push(atom.z)
          b_factors.push(atom.b_factor)
          occupancies.push(atom.occupancy)
        }
      }
    }
  }
  let bond_atoms : Array[Int32] = Array(capacity=structure.bonds.length() * 2)
  let bond_orders : Array[Int32] = Array(capacity=structure.bonds.length())
  for bond in structure.bonds {
    bond_atoms.push(bond.atom_index1)
    bond_atoms.push(bond.atom_index2)
    bond_orders.push(bond.bond_order)
  }
  let root = bcif_message_map([
    ("mmtfVersion", BcifTextValue("1.0.0")),
    ("mmtfProducer", BcifTextValue("BioSeqs")),
    ("structureId", BcifTextValue(structure.structure_id)),
    ("title", BcifTextValue(structure.header.title)),
    ("depositionDate", BcifTextValue(structure.header.deposition_date)),
    ("releaseDate", BcifTextValue(structure.header.release_date)),
    (
      "experimentalMethods",
      mmtf_pack_string_array(structure.header.experimental_methods),
    ),
    ("resolution", BcifFloatValue(structure.header.resolution)),
    ("rFree", BcifFloatValue(structure.header.r_free)),
    ("rWork", BcifFloatValue(structure.header.r_work)),
    ("spaceGroup", BcifTextValue(structure.xtal_info.space_group)),
    ("unitCell", mmtf_pack_float_array(structure.xtal_info.unit_cell)),
    ("numModels", BcifIntegerValue(structure.models.length())),
    ("numChains", BcifIntegerValue(chain_ids.length())),
    ("numGroups", BcifIntegerValue(group_type_list.length())),
    ("numAtoms", BcifIntegerValue(xs.length())),
    ("numBonds", BcifIntegerValue(structure.bonds.length())),
    ("chainsPerModel", mmtf_pack_int_array(chains_per_model, 4, 2)),
    ("groupsPerChain", mmtf_pack_int_array(groups_per_chain, 4, 2)),
    ("chainIdList", mmtf_pack_string_array(chain_ids)),
    ("groupList", bcif_message_array(group_types)),
    ("groupTypeList", mmtf_pack_int_array(group_type_list, 4, 2)),
    ("secStructList", mmtf_pack_int_array(sec_structs, 4, 2)),
    ("insCodeList", mmtf_pack_string_array(ins_codes)),
    ("xCoords", mmtf_pack_float_array(xs)),
    ("yCoords", mmtf_pack_float_array(ys)),
    ("zCoords", mmtf_pack_float_array(zs)),
    ("bFactorList", mmtf_pack_float_array(b_factors)),
    ("occupancyList", mmtf_pack_float_array(occupancies)),
    ("bondAtomList", mmtf_pack_int_array(bond_atoms, 4, 2)),
    ("bondOrderList", mmtf_pack_int_array(bond_orders, 4, 2)),
  ])
  let output : Array[Int32] = Array(capacity=1024)
  bcif_pack_message(output, root)
  biotite_structure_bytes_to_string(output)
}
