///|
/// Biotite-style unified I/O entry points.
///
/// MoonBit has no general filesystem API in this module, so the functions
/// operate on in-memory text (or binary represented as `String`) instead of
/// file paths. The `format` argument selects the parser/writer explicitly.

///|
/// Error raised by the unified structure I/O layer.
pub suberror StructureIOError {
  StructureIOError(String)
}

///|
/// Lowercase and trim a format identifier.
fn biotite_io_normalize_format(format : String) -> String {
  format.trim().to_lower().to_owned()
}

///|
/// Infer an element symbol from an atom name and residue name.
/// Amino-acid and nucleotide atom names are interpreted as C/N/O/S/H,
/// while ligand atom names may keep two-letter elements such as CL or ZN.
fn biotite_io_element_from_atom_name(
  atom_name : String,
  res_name : String,
) -> String {
  let name = atom_name.trim()
  if name.length() == 0 {
    return ""
  }
  let mut start = 0
  while start < name.length() &&
        name[start].to_int() >= 48 &&
        name[start].to_int() <= 57 {
    start = start + 1
  }
  if start >= name.length() {
    return ""
  }
  let first = match name.get_char(start) {
    Some(c) => c.to_string().to_upper()
    None => return ""
  }
  let is_polymer = ccd_is_amino_acid(res_name) || ccd_is_nucleotide(res_name)
  if is_polymer {
    return first
  }
  if start + 1 < name.length() {
    match name.get_char(start + 1) {
      Some(c2) => {
        let two = first + c2.to_string().to_upper()
        match two {
          "CL"
          | "BR"
          | "NA"
          | "MG"
          | "ZN"
          | "FE"
          | "CA"
          | "MN"
          | "CU"
          | "NI"
          | "CO"
          | "CD"
          | "HG"
          | "LI"
          | "SE" => two
          _ => first
        }
      }
      None => first
    }
  } else {
    first
  }
}

///|
/// Map an AutoDock/PDBQT atom type to an element symbol.
fn biotite_io_element_from_pdbqt_type(atom_type : String) -> String {
  match atom_type.trim().to_upper() {
    "A" | "C" => "C"
    "N" | "NA" => "N"
    "O" | "OA" | "OS" => "O"
    "S" | "SA" => "S"
    "H" | "HD" | "HS" => "H"
    "P" => "P"
    "F" => "F"
    "CL" => "CL"
    "BR" => "BR"
    "I" => "I"
    "MG" => "MG"
    "ZN" => "ZN"
    "FE" => "FE"
    "CA" => "CA"
    "MN" => "MN"
    "CU" => "CU"
    other => other.to_owned()
  }
}

///|
/// Parse PDBQT text into an AtomArray.
pub fn AtomArray::from_pdbqt_text(content : String) -> AtomArray {
  let records = pdbqt_parse(content)
  let atoms : Array[Atom] = Array(capacity=records.length())
  let charges : Array[Double] = Array(capacity=records.length())
  let atom_types : Array[String] = Array(capacity=records.length())
  for r in records {
    let chainid = match r.chain.get_char(0) {
      Some(c) => c
      None => 'A'
    }
    charges.push(r.partial_charge)
    atom_types.push(r.atom_type)
    atoms.push(
      Atom::new(
        name=r.atom_name,
        coord=Vector3::new(r.x, r.y, r.z),
        resname=r.res_name,
        chainid~,
        resseq=r.res_id,
        element=biotite_io_element_from_pdbqt_type(r.atom_type),
      ),
    )
  }
  let array = AtomArray::from_atoms(atoms)
  array.set_annotation_float("charge", charges)
  array.set_annotation_str("atom_type", atom_types)
  array
}

///|
/// Parse GRO text into an AtomArray (coordinates converted from nm to Å).
pub fn AtomArray::from_gro_text(content : String) -> AtomArray {
  let frame = gro_parse(content)
  let atoms : Array[Atom] = Array(capacity=frame.atoms.length())
  for a in frame.atoms {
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
  AtomArray::from_atoms(atoms)
}

///|
/// Parse PQR text into an AtomArray.
pub fn AtomArray::from_pqr_text(
  content : String,
) -> AtomArray raise StructureIOError {
  let structure = pqr_parse(content) catch {
    PqrError(msg) => raise StructureIOError(msg)
  }
  let atoms : Array[Atom] = Array(capacity=structure.atoms.length())
  let charges : Array[Double] = Array(capacity=structure.atoms.length())
  let radii : Array[Double] = Array(capacity=structure.atoms.length())
  for a in structure.atoms {
    let chainid = match a.chain.get_char(0) {
      Some(c) => c
      None => 'A'
    }
    charges.push(a.charge)
    radii.push(a.radius)
    atoms.push(
      Atom::new(
        name=a.name,
        coord=Vector3::new(a.x, a.y, a.z),
        resname=a.resname,
        chainid~,
        resseq=a.resid,
        element=biotite_io_element_from_atom_name(a.name, a.resname),
      ),
    )
  }
  let array = AtomArray::from_atoms(atoms)
  array.set_annotation_float("charge", charges)
  array.set_annotation_float("radius", radii)
  array
}

///|
/// Convert a parsed PDB `Structure` to a multi-model `AtomArrayStack`.
fn biotite_io_structure_to_stack(
  structure : Structure,
) -> AtomArrayStack raise StructureIOError {
  let models = structure.get_models()
  if models.length() == 0 {
    raise StructureIOError("PDB structure contains no models")
  }
  let first = AtomArray::from_atoms(models[0].get_atoms())
  let mut stack = AtomArrayStack::from_atom_array(first)
  let expected = first.len()
  for mi in 1..<models.length() {
    let model_atoms = models[mi].get_atoms()
    if model_atoms.length() != expected {
      raise StructureIOError(
        "model \{mi} has \{model_atoms.length()} atoms, expected \{expected}",
      )
    }
    let coords : Array[Vector3] = Array(capacity=model_atoms.length())
    for a in model_atoms {
      coords.push(a.get_coord())
    }
    stack = stack.append_model(coords)
  }
  stack
}

///|
/// Load one structure from text.
///
/// Supported formats:
/// `pdb`, `cif`/`mmcif`/`pdbx`, `bcif`, `pdbqt`, `gro`, `mol2`, `sdf`,
/// `pqr`.
pub fn load_structure(
  content : String,
  format~ : String,
) -> AtomArray raise StructureIOError {
  let fmt = biotite_io_normalize_format(format)
  match fmt {
    "pdb" => {
      let structure = parse_pdb(content)
      AtomArray::from_structure(structure)
    }
    "cif" | "mmcif" | "pdbx" => AtomArray::from_mmcif(content)
    "bcif" | "binary-cif" | "binary_cif" => {
      let structure = binary_cif_parse_structure(string_to_bytes(content)) catch {
        BinaryCifError(msg) => raise StructureIOError(msg)
      }
      AtomArray::from_structure(structure)
    }
    "pdbqt" => AtomArray::from_pdbqt_text(content)
    "gro" => AtomArray::from_gro_text(content)
    "mol2" => {
      let molecules = parse_mol2(content)
      if molecules.length() == 0 {
        raise StructureIOError("MOL2 content contains no molecule")
      }
      AtomArray::from_chain(mol2_to_chain(molecules[0]))
    }
    "sdf" | "sd" => {
      let molecules = chem_parse_sdf(content)
      if molecules.length() == 0 {
        raise StructureIOError("SDF content contains no molecule")
      }
      AtomArray::from_chain(sdf_to_chain(molecules[0]))
    }
    "mol" => MOLFile::from_text(content).get_structure()
    "pqr" => AtomArray::from_pqr_text(content)
    "npz" => {
      let array = npz_load_atom_array(content) catch {
        NpzError(msg) => raise StructureIOError(msg)
      }
      array
    }
    "mmtf" => {
      let structure = mmtf_read_binary(content) catch {
        MmtfError(msg) => raise StructureIOError(msg)
      }
      let pdb = mmtf_to_pdb_structure(structure)
      let mut bonds = BondList::new(n_atoms=pdb.get_atoms().length())
      for bond in structure.bonds {
        bonds = bonds.add(
          bond.atom_index1,
          bond.atom_index2,
          bond_type=mmtf_bond_type(bond.bond_order),
        )
      }
      let bonded = pdb.set_bonds(bonds)
      AtomArray::from_structure(bonded)
    }
    _ => raise StructureIOError("Unsupported structure format: \{format}")
  }
}

///|
/// Load a multi-model structure from text.
///
/// PDB MODEL records are expanded into distinct stack models. Other formats
/// currently produce a single-model stack.
pub fn load_structure_stack(
  content : String,
  format~ : String,
) -> AtomArrayStack raise StructureIOError {
  let fmt = biotite_io_normalize_format(format)
  match fmt {
    "pdb" => biotite_io_structure_to_stack(parse_pdb(content))
    _ => AtomArrayStack::from_atom_array(load_structure(content, format=fmt))
  }
}

///|
/// Save an AtomArray as text.
///
/// Supported formats: `pdb`, `cif`/`mmcif`/`pdbx`, `mol2`, `sdf`, `pqr`.
pub fn save_structure(
  array : AtomArray,
  format~ : String,
) -> String raise StructureIOError {
  let fmt = biotite_io_normalize_format(format)
  match fmt {
    "pdb" => array.to_pdb_string()
    "cif" | "mmcif" | "pdbx" => array.to_mmcif()
    "mol2" => {
      let chains = array.to_chains()
      if chains.length() == 0 {
        raise StructureIOError("cannot write an empty structure as MOL2")
      }
      mol2_to_string(chain_to_mol2(chains[0], "MOL"))
    }
    "mol" => {
      let chains = array.to_chains()
      if chains.length() == 0 {
        raise StructureIOError("cannot write an empty structure as MOL")
      }
      let sdf = sdf_to_string(chain_to_sdf(chains[0], "MOL"))
      MOLFile::from_text(sdf).to_text()
    }
    "sdf" | "sd" => {
      let chains = array.to_chains()
      if chains.length() == 0 {
        raise StructureIOError("cannot write an empty structure as SDF")
      }
      sdf_to_string(chain_to_sdf(chains[0], "MOL"))
    }
    "pqr" => {
      let atoms : Array[PqrAtom] = Array(capacity=array.len())
      for i in 0..<array.len() {
        let c = array.coords[i]
        atoms.push(PqrAtom::{
          serial: i + 1,
          name: array.names[i],
          resname: array.res_names[i],
          chain: array.chain_ids[i].to_string(),
          resid: array.res_ids[i],
          x: c.x,
          y: c.y,
          z: c.z,
          charge: 0.0,
          radius: 1.5,
        })
      }
      pqr_write(PqrStructure::new(atoms))
    }
    "npz" =>
      npz_save_atom_array(array) catch {
        NpzError(msg) => raise StructureIOError(msg)
      }
    _ => raise StructureIOError("Unsupported structure format: \{format}")
  }
}

///|
/// Load exactly one sequence record from text.
pub fn load_sequence(
  content : String,
  format~ : String,
) -> SeqRecord raise SeqIOError {
  seqio_read(content, format)
}

///|
/// Load all sequence records from text.
pub fn load_sequences(
  content : String,
  format~ : String,
) -> Array[SeqRecord] raise SeqIOError {
  seqio_parse(content, format)
}

///|
/// Write one sequence record to text.
pub fn save_sequence(
  record : SeqRecord,
  format~ : String,
) -> String raise SeqIOError {
  seqio_write([record], format)
}

///|
/// Write multiple sequence records to text.
pub fn save_sequences(
  records : Array[SeqRecord],
  format~ : String,
) -> String raise SeqIOError {
  seqio_write(records, format)
}
