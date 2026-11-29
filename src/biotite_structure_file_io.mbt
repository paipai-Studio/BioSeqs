///|
fn biotite_structure_bytes_to_string(data : Array[Int32]) -> String {
  let buf : FixedArray[UInt16] = FixedArray::make(data.length(), 0)
  for i = 0; i < data.length(); i = i + 1 {
    buf[i] = (data[i] & 0xFF).to_uint16()
  }
  unsafe_from_uint16_fixedarray(buf)
}

///|
fn biotite_structure_is_digits(text : StringView) -> Bool {
  let value = text.trim()
  if value.length() == 0 {
    return false
  }
  for i = 0; i < value.length(); i = i + 1 {
    let c = value.unsafe_get(i).unsafe_to_char()
    if c.to_int() < 48 || c.to_int() > 57 {
      return false
    }
  }
  true
}

///|
pub fn biotite_detect_structure_format(content : String) -> String {
  if content.contains("V2000") ||
    content.contains("V3000") ||
    content.contains("$$$$") {
    return "sdf"
  }
  if content.contains("TORSDOF") ||
    content.contains("\nROOT") ||
    content.has_prefix("ROOT") {
    return "pdbqt"
  }
  let lines = content.split("\n").to_array()
  let mut first : StringView = ""
  let mut second : StringView = ""
  let mut third : StringView = ""
  for line in lines {
    let trimmed = line.trim()
    if trimmed.length() == 0 {
      continue
    }
    if first.length() == 0 {
      first = trimmed
    } else if second.length() == 0 {
      second = trimmed
    } else if third.length() == 0 {
      third = trimmed
      break
    }
  }
  if first.has_prefix("data_") {
    return "cif"
  }
  if biotite_structure_is_digits(second) && third.length() >= 40 {
    return "gro"
  }
  if first.has_prefix("ATOM") ||
    first.has_prefix("HETATM") ||
    first.has_prefix("HEADER") ||
    first.has_prefix("CRYST1") ||
    first.has_prefix("TITLE") ||
    first.has_prefix("REMARK") ||
    first.has_prefix("MODEL") ||
    first.has_prefix("COMPND") {
    return "pdb"
  }
  "pdb"
}

///|
pub fn load_structure_auto(
  content : String,
) -> AtomArray raise StructureIOError {
  let format = biotite_detect_structure_format(content)
  load_structure(content, format~)
}

///|
pub struct BiotiteFile {
  format : String
  mut content : String
}

///|
pub type TextFile = BiotiteFile

///|
pub fn BiotiteFile::from_text(format : String, content : String) -> BiotiteFile {
  { format, content, }
}

///|
pub fn BiotiteFile::from_bytes(
  format : String,
  data : Array[Int32],
) -> BiotiteFile {
  { format, content: biotite_structure_bytes_to_string(data), }
}

///|
pub fn BiotiteFile::format(self : BiotiteFile) -> String {
  self.format
}

///|
pub fn BiotiteFile::content(self : BiotiteFile) -> String {
  self.content
}

///|
pub fn BiotiteFile::to_text(self : BiotiteFile) -> String {
  self.content
}

///|
pub fn BiotiteFile::to_bytes(self : BiotiteFile) -> Array[Int32] {
  string_to_bytes(self.content)
}

///|
pub fn BiotiteFile::get_structure(
  self : BiotiteFile,
) -> AtomArray raise StructureIOError {
  load_structure(self.content, format=self.format)
}

///|
pub fn BiotiteFile::set_structure(
  self : BiotiteFile,
  array : AtomArray,
) -> Unit raise StructureIOError {
  self.content = save_structure(array, format=self.format)
}

///|
pub struct PDBFile {
  mut text : String
}

///|
pub fn PDBFile::from_text(content : String) -> PDBFile {
  { text: content, }
}

///|
pub fn PDBFile::to_text(self : PDBFile) -> String {
  self.text
}

///|
pub fn PDBFile::get_model_count(self : PDBFile) -> Int32 {
  pdb_get_model_count(self.text)
}

///|
pub fn PDBFile::get_structure(
  self : PDBFile,
  model~ : Int32 = 0,
) -> AtomArray raise StructureIOError {
  let structure = parse_pdb(self.text)
  if model < 0 || model >= structure.get_num_models() {
    raise StructureIOError("model index out of range")
  }
  AtomArray::from_structure(structure, model_index=model)
}

///|
pub fn PDBFile::get_sequence(self : PDBFile) -> Map[String, String] {
  pdb_get_sequence(self.text)
}

///|
pub fn PDBFile::get_unit_cell(self : PDBFile) -> BiotiteBox? {
  pdb_get_unit_cell(self.text)
}

///|
pub fn PDBFile::list_assemblies(self : PDBFile) -> Array[String] {
  pdb_list_assemblies(self.text)
}

///|
pub fn PDBFile::get_assembly(
  self : PDBFile,
  assembly_id~ : String = "",
  model~ : Int32 = 0,
) -> AtomArray raise StructureIOError {
  pdb_get_assembly(self.text, assembly_id~, model~)
}

///|
pub fn PDBFile::set_structure(self : PDBFile, array : AtomArray) -> Unit {
  self.text = array.to_pdb_string()
}

///|
pub struct CIFFile {
  mut text : String
}

///|
pub type PDBxFile = CIFFile

///|
pub fn CIFFile::from_text(content : String) -> CIFFile {
  { text: content, }
}

///|
pub fn CIFFile::to_text(self : CIFFile) -> String {
  self.text
}

///|
pub fn CIFFile::get_block(self : CIFFile) -> MmcifDataBlock {
  parse_mmcif(self.text)
}

///|
pub fn CIFFile::get_structure(self : CIFFile, model~ : Int32 = 0) -> AtomArray {
  ignore(model)
  AtomArray::from_mmcif(self.text)
}

///|
pub fn CIFFile::set_structure(self : CIFFile, array : AtomArray) -> Unit {
  self.text = array.to_mmcif()
}

///|
pub struct BinaryCIFFile {
  data : Array[Int32]
  file : BinaryCifFile
}

///|
pub fn BinaryCIFFile::from_bytes(
  data : Array[Int32],
) -> BinaryCIFFile raise StructureIOError {
  let file = binary_cif_parse(data) catch {
    BinaryCifError(message) => raise StructureIOError(message)
  }
  { data, file, }
}

///|
pub fn BinaryCIFFile::get_structure(
  self : BinaryCIFFile,
) -> AtomArray raise StructureIOError {
  let structure = binary_cif_to_structure(self.file) catch {
    BinaryCifError(message) => raise StructureIOError(message)
  }
  AtomArray::from_structure(structure)
}

///|
pub fn BinaryCIFFile::to_bytes(self : BinaryCIFFile) -> Array[Int32] {
  self.data.copy()
}

///|
pub fn BinaryCIFFile::num_blocks(self : BinaryCIFFile) -> Int32 {
  self.file.data_blocks.length()
}

///|
pub struct GROFile {
  mut frame : GroFrame
}

///|
pub fn GROFile::from_text(content : String) -> GROFile {
  { frame: gro_parse(content), }
}

///|
fn biotite_gro_write(frame : GroFrame) -> String {
  let sb = StringBuilder()
  sb.write_string("BioSeqs GRO\n")
  sb.write_string(pad_left(frame.atoms.length().to_string(), 5, ' '))
  sb.write_char('\n')
  for atom in frame.atoms {
    sb.write_string(pad_left(atom.res_id.to_string(), 5, ' '))
    sb.write_string(pad_right(atom.res_name, 5, ' '))
    sb.write_string(pad_left(atom.atom_name, 5, ' '))
    sb.write_string(pad_left(atom.atom_id.to_string(), 5, ' '))
    sb.write_string(format_float(atom.x, 8, 3))
    sb.write_string(format_float(atom.y, 8, 3))
    sb.write_string(format_float(atom.z, 8, 3))
    sb.write_char('\n')
  }
  if frame.box.length() >= 3 {
    for row in frame.box {
      for value in row {
        sb.write_string(format_float(value, 10, 5))
      }
    }
    sb.write_char('\n')
  }
  sb.to_string()
}

///|
pub fn GROFile::get_structure(self : GROFile) -> AtomArray {
  AtomArray::from_atoms(
    {
      let atoms : Array[Atom] = Array(capacity=self.frame.atoms.length())
      for a in self.frame.atoms {
        atoms.push(
          Atom::new(
            name=a.atom_name,
            coord=Vector3::new(a.x * 10.0, a.y * 10.0, a.z * 10.0),
            resname=a.res_name,
            chainid='A',
            resseq=a.res_id,
            element=biotite_io_element_from_atom_name(a.atom_name, a.res_name),
          ),
        )
      }
      atoms
    },
  )
}

///|
pub fn GROFile::set_structure(
  self : GROFile,
  array : AtomArray,
  box~ : Array[Array[Double]]? = None,
) -> Unit {
  let atoms : Array[GroAtom] = Array(capacity=array.len())
  for i = 0; i < array.len(); i = i + 1 {
    let coord = array.get_coord(i)
    atoms.push(GroAtom::{
      res_id: array.res_ids[i],
      res_name: array.res_names[i],
      atom_name: array.names[i],
      atom_id: i + 1,
      x: coord.x / 10.0,
      y: coord.y / 10.0,
      z: coord.z / 10.0,
    })
  }
  let box_value = match box {
    Some(value) => value
    None => []
  }
  self.frame = GroFrame::{ atoms, box: box_value, }
}

///|
pub fn GROFile::to_text(self : GROFile) -> String {
  biotite_gro_write(self.frame)
}

///|
pub struct MOLFile {
  mut molecule : SdfMolecule
}

///|
pub fn MOLFile::from_text(content : String) -> MOLFile raise StructureIOError {
  let molecules = chem_parse_sdf(content)
  if molecules.length() == 0 {
    raise StructureIOError("MOL content contains no molecule")
  }
  { molecule: molecules[0], }
}

///|
pub fn MOLFile::get_molecule(self : MOLFile) -> SdfMolecule {
  self.molecule
}

///|
pub fn MOLFile::get_structure(self : MOLFile) -> AtomArray {
  AtomArray::from_chain(sdf_to_chain(self.molecule))
}

///|
pub fn MOLFile::set_structure(
  self : MOLFile,
  array : AtomArray,
  name~ : String = "MOL",
) -> Unit raise StructureIOError {
  let chains = array.to_chains()
  if chains.length() == 0 {
    raise StructureIOError("cannot write an empty structure as MOL")
  }
  self.molecule = chain_to_sdf(chains[0], name)
}

///|
pub fn MOLFile::to_text(self : MOLFile) -> String {
  let text = sdf_to_string(self.molecule)
  if text.has_suffix("$$$$\n") {
    text[0:text.length() - 5].to_owned()
  } else {
    text
  }
}

///|
pub struct SDFile {
  molecules : Array[SdfMolecule]
}

///|
pub fn SDFile::from_text(content : String) -> SDFile {
  { molecules: chem_parse_sdf(content), }
}

///|
pub fn SDFile::len(self : SDFile) -> Int32 {
  self.molecules.length()
}

///|
pub fn SDFile::get_molecules(self : SDFile) -> Array[SdfMolecule] {
  self.molecules
}

///|
pub fn SDFile::get_structure(
  self : SDFile,
  index~ : Int32 = 0,
) -> AtomArray raise StructureIOError {
  if index < 0 || index >= self.molecules.length() {
    raise StructureIOError("SDF record index out of range")
  }
  AtomArray::from_chain(sdf_to_chain(self.molecules[index]))
}

///|
pub fn SDFile::set_structure(
  self : SDFile,
  array : AtomArray,
  name~ : String = "MOL",
) -> Unit raise StructureIOError {
  let chains = array.to_chains()
  if chains.length() == 0 {
    raise StructureIOError("cannot write an empty structure as SDF")
  }
  self.molecules.clear()
  self.molecules.push(chain_to_sdf(chains[0], name))
}

///|
pub fn SDFile::to_text(self : SDFile) -> String {
  let sb = StringBuilder()
  for molecule in self.molecules {
    sb.write_string(sdf_to_string(molecule))
  }
  sb.to_string()
}

///|
pub struct PDBQTFile {
  mut text : String
}

///|
pub fn PDBQTFile::from_text(content : String) -> PDBQTFile {
  { text: content, }
}

///|
pub fn PDBQTFile::get_structure(self : PDBQTFile) -> AtomArray {
  AtomArray::from_pdbqt_text(self.text)
}

///|
fn biotite_pdbqt_write(array : AtomArray) -> String {
  let sb = StringBuilder()
  for i = 0; i < array.len(); i = i + 1 {
    let coord = array.get_coord(i)
    let atom_type = pdbqt_atom_type(array.elements[i], false)
    sb.write_string("ATOM  ")
    sb.write_string(pad_left((i + 1).to_string(), 5, ' '))
    sb.write_char(' ')
    sb.write_string(pad_right(array.names[i], 4, ' '))
    sb.write_char(' ')
    sb.write_string(pad_right(array.res_names[i], 3, ' '))
    sb.write_char(' ')
    sb.write_char(array.chain_ids[i])
    sb.write_string(pad_left(array.res_ids[i].to_string(), 4, ' '))
    sb.write_string("    ")
    sb.write_string(format_float(coord.x, 8, 3))
    sb.write_string(format_float(coord.y, 8, 3))
    sb.write_string(format_float(coord.z, 8, 3))
    sb.write_string(format_float(array.occupancies[i], 6, 2))
    sb.write_string(format_float(array.b_factors[i], 6, 2))
    sb.write_string("    ")
    sb.write_string(format_float(0.0, 6, 3))
    sb.write_char(' ')
    sb.write_string(atom_type)
    sb.write_char('\n')
  }
  sb.to_string()
}

///|
pub fn PDBQTFile::set_structure(self : PDBQTFile, array : AtomArray) -> Unit {
  self.text = biotite_pdbqt_write(array)
}

///|
pub fn PDBQTFile::to_text(self : PDBQTFile) -> String {
  self.text
}

///|
pub struct PQRFile {
  mut text : String
}

///|
pub fn PQRFile::from_text(content : String) -> PQRFile raise StructureIOError {
  ignore(
    pqr_parse(content) catch {
      PqrError(message) => raise StructureIOError(message)
    },
  )
  { text: content, }
}

///|
pub fn PQRFile::get_structure(
  self : PQRFile,
) -> AtomArray raise StructureIOError {
  AtomArray::from_pqr_text(self.text)
}

///|
pub fn PQRFile::set_structure(self : PQRFile, array : AtomArray) -> Unit {
  let atoms : Array[PqrAtom] = Array(capacity=array.len())
  for i = 0; i < array.len(); i = i + 1 {
    let coord = array.get_coord(i)
    atoms.push(PqrAtom::{
      serial: i + 1,
      name: array.names[i],
      resname: array.res_names[i],
      chain: array.chain_ids[i].to_string(),
      resid: array.res_ids[i],
      x: coord.x,
      y: coord.y,
      z: coord.z,
      charge: 0.0,
      radius: 1.5,
    })
  }
  self.text = pqr_write(PqrStructure::new(atoms))
}

///|
pub fn PQRFile::to_text(self : PQRFile) -> String {
  self.text
}
