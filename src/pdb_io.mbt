///|
/// PDB format parser and writer for protein structures.

///|
/// Parse a PDB file content into a Structure.
pub fn parse_pdb(content : String) -> Structure {
  let lines = content.split("\n").to_array()
  let models = Array(capacity=0)
  let mut current_model_chains = Array(capacity=0)
  let mut current_chain_residues = Array(capacity=0)
  let mut current_residue_atoms = Array(capacity=0)
  let mut current_resname = ""
  let mut current_chainid = ' '
  let mut current_resseq = 1
  let mut current_hetfield = " "
  let conect_pairs : Array[(Int32, Int32)] = Array(capacity=0)
  let serial_to_index : Map[Int32, Int32] = Map([])
  let mut first_model_atoms = 0
  let mut first_model_open = true

  for line in lines {
    let n = line.length()
    if n < 6 {
      continue
    }

    let record_type = line[0:6]
    if record_type[0:6] == "CONECT" {
      for pair in pdb_conect_pairs(line) {
        conect_pairs.push(pair)
      }
      continue
    }
    if record_type[0:4] != "ATOM" &&
      record_type[0:6] != "HETATM" &&
      record_type[0:5] != "MODEL" &&
      record_type[0:3] != "TER" &&
      record_type[0:6] != "ENDMDL" {
      continue
    }

    if record_type == "MODEL" {
      if current_residue_atoms.length() > 0 {
        let r = Residue::new(
          resname=current_resname,
          chainid=current_chainid,
          resseq=current_resseq,
          atoms=current_residue_atoms,
          hetfield=current_hetfield,
        )
        current_chain_residues.push(r)
        current_residue_atoms = Array(capacity=0)
      }
      if current_chain_residues.length() > 0 {
        let c = Chain::new(id=current_chainid, residues=current_chain_residues)
        current_model_chains.push(c)
        current_chain_residues = Array(capacity=0)
      }
      if current_model_chains.length() > 0 {
        let m = Model::new(id=models.length() + 1, chains=current_model_chains)
        models.push(m)
        current_model_chains = Array(capacity=0)
      }
    } else if record_type[0:4] == "ATOM" || record_type == "HETATM" {
      if first_model_open {
        if n >= 11 {
          let serial = pdb_parse_int_fast(line[6:11])
          if serial > 0 && serial_to_index.get(serial) == None {
            serial_to_index.set(serial, first_model_atoms)
          }
        }
        first_model_atoms = first_model_atoms + 1
      }
      let atom = parse_atom_line(line, record_type == "HETATM")

      if current_residue_atoms.length() > 0 &&
        (atom.chainid != current_chainid || atom.resseq != current_resseq) {
        let r = Residue::new(
          resname=current_resname,
          chainid=current_chainid,
          resseq=current_resseq,
          atoms=current_residue_atoms,
          hetfield=current_hetfield,
        )
        current_chain_residues.push(r)
        current_residue_atoms = Array(capacity=0)

        if atom.chainid != current_chainid {
          let c = Chain::new(
            id=current_chainid,
            residues=current_chain_residues,
          )
          current_model_chains.push(c)
          current_chain_residues = Array(capacity=0)
        }
      }

      current_resname = atom.resname
      current_chainid = atom.chainid
      current_resseq = atom.resseq
      current_hetfield = if record_type == "HETATM" { "H" } else { " " }
      current_residue_atoms.push(atom)
    } else if record_type == "TER" {
      if current_residue_atoms.length() > 0 {
        let r = Residue::new(
          resname=current_resname,
          chainid=current_chainid,
          resseq=current_resseq,
          atoms=current_residue_atoms,
          hetfield=current_hetfield,
        )
        current_chain_residues.push(r)
        current_residue_atoms = Array(capacity=0)
      }
      if current_chain_residues.length() > 0 {
        let c = Chain::new(id=current_chainid, residues=current_chain_residues)
        current_model_chains.push(c)
        current_chain_residues = Array(capacity=0)
      }
    } else if record_type == "ENDMDL" {
      if current_residue_atoms.length() > 0 {
        let r = Residue::new(
          resname=current_resname,
          chainid=current_chainid,
          resseq=current_resseq,
          atoms=current_residue_atoms,
          hetfield=current_hetfield,
        )
        current_chain_residues.push(r)
        current_residue_atoms = Array(capacity=0)
      }
      if current_chain_residues.length() > 0 {
        let c = Chain::new(id=current_chainid, residues=current_chain_residues)
        current_model_chains.push(c)
        current_chain_residues = Array(capacity=0)
      }
      if current_model_chains.length() > 0 {
        let m = Model::new(id=models.length() + 1, chains=current_model_chains)
        models.push(m)
        current_model_chains = Array(capacity=0)
      }
      first_model_open = false
    }
  }

  if current_residue_atoms.length() > 0 {
    let r = Residue::new(
      resname=current_resname,
      chainid=current_chainid,
      resseq=current_resseq,
      atoms=current_residue_atoms,
      hetfield=current_hetfield,
    )
    current_chain_residues.push(r)
  }
  if current_chain_residues.length() > 0 {
    let c = Chain::new(id=current_chainid, residues=current_chain_residues)
    current_model_chains.push(c)
  }
  if current_model_chains.length() > 0 {
    let m = Model::new(id=models.length() + 1, chains=current_model_chains)
    models.push(m)
  }

  let bonds = pdb_build_conect_bonds(
    conect_pairs, serial_to_index, first_model_atoms,
  )
  Structure::new(id="", models~, bonds~)
}

///|
/// Parse the neighbor serials of one CONECT record.
///
/// A CONECT record holds one central atom serial (columns 7-11) followed by
/// up to four bonded atom serials (columns 12-31).
fn pdb_conect_pairs(line : StringView) -> Array[(Int32, Int32)] {
  let out : Array[(Int32, Int32)] = Array(capacity=4)
  let n = line.length()
  if n < 11 {
    return out
  }
  let center = pdb_parse_int_fast(line[6:11])
  if center <= 0 {
    return out
  }
  let mut start = 11
  while start < 31 && start + 5 <= n {
    let neighbor = pdb_parse_int_fast(line[start:start + 5])
    if neighbor > 0 {
      out.push((center, neighbor))
    }
    start = start + 5
  }
  out
}

///|
/// Build a `BondList` from CONECT serial pairs.
///
/// Serials are translated through `serial_to_index`, which maps the serials of
/// the first model onto flat atom indices. Each unordered pair's bond order is
/// the number of times it appears (1 = single, 2 = double, 3+ = triple).
/// Files that list a bond from both endpoints use the larger direction count.
fn pdb_build_conect_bonds(
  pairs : Array[(Int32, Int32)],
  serial_to_index : Map[Int32, Int32],
  n_atoms : Int32,
) -> BondList {
  let forward : Map[String, Int32] = Map([])
  let backward : Map[String, Int32] = Map([])
  let keys : Map[String, (Int32, Int32)] = Map([])
  let order : Array[String] = Array(capacity=0)
  for pair in pairs {
    match (serial_to_index.get(pair.0), serial_to_index.get(pair.1)) {
      (Some(i), Some(j)) =>
        if i != j {
          let (low, high) = if i < j { (i, j) } else { (j, i) }
          let key = low.to_string() + ":" + high.to_string()
          if !keys.contains(key) {
            keys[key] = (low, high)
            order.push(key)
          }
          if i < j {
            forward[key] = forward.get(key).unwrap_or(0) + 1
          } else {
            backward[key] = backward.get(key).unwrap_or(0) + 1
          }
        }
      _ => ()
    }
  }
  let bonds : Array[Bond] = Array(capacity=order.length())
  for key in order {
    let (low, high) = keys.get(key).unwrap()
    let forward_count = forward.get(key).unwrap_or(0)
    let backward_count = backward.get(key).unwrap_or(0)
    let count = if forward_count > backward_count {
      forward_count
    } else {
      backward_count
    }
    let bond_type = if count >= 3 {
      BondType::Triple
    } else if count == 2 {
      BondType::Double
    } else {
      BondType::Single
    }
    bonds.push(Bond::new(atom1=low, atom2=high, bond_type~))
  }
  BondList::from_bonds(n_atoms~, bonds~)
}

///|
/// Parse an ATOM or HETATM line into an Atom.
fn parse_atom_line(line : StringView, _is_hetatm : Bool) -> Atom {
  let n = line.length()

  let name = if n >= 16 { pdb_trim_string(line[12:16]) } else { "" }
  let resname = if n >= 20 { pdb_trim_string(line[17:20]) } else { "UNK" }
  let chainid = if n > 21 { line.get_char(21).unwrap_or(' ') } else { ' ' }
  let resseq = if n >= 26 { pdb_parse_int_fast(line[22:26]) } else { 1 }

  let x = if n >= 38 { pdb_parse_double_fast(line[30:38]) } else { 0.0 }
  let y = if n >= 46 { pdb_parse_double_fast(line[38:46]) } else { 0.0 }
  let z = if n >= 54 { pdb_parse_double_fast(line[46:54]) } else { 0.0 }

  let occupancy = if n >= 60 { pdb_parse_double_fast(line[54:60]) } else { 1.0 }
  let bfactor = if n >= 66 { pdb_parse_double_fast(line[60:66]) } else { 0.0 }

  let element = if n >= 78 { pdb_trim_string(line[76:78]) } else { "" }

  Atom::new(
    name~,
    coord=Vector3::new(x, y, z),
    resname~,
    chainid~,
    resseq~,
    occupancy~,
    bfactor~,
    element~,
    charge=0,
  )
}

///|
/// Trim whitespace from both ends of a string view and return String.
fn pdb_trim_string(s : StringView) -> String {
  let n = s.length()
  if n == 0 {
    return ""
  }

  let mut start = 0
  while start < n {
    let c = s.unsafe_get(start).to_int()
    if c != 32 && c != 9 && c != 10 && c != 13 {
      break
    }
    start = start + 1
  }

  if start >= n {
    return ""
  }

  let mut end = n - 1
  while end >= start {
    let c = s.unsafe_get(end).to_int()
    if c != 32 && c != 9 && c != 10 && c != 13 {
      break
    }
    end = end - 1
  }

  s[start:end + 1].to_owned()
}

///|
/// Fast integer parser for PDB format (no error checking).
pub fn pdb_parse_int_fast(s : StringView) -> Int32 {
  let n = s.length()
  if n == 0 {
    return 0
  }

  let mut result = 0
  let zero = '0'.to_int()
  let mut i = 0
  let mut is_negative = false

  if s.unsafe_get(0).to_int() == 45 {
    is_negative = true
    i = 1
  }

  while i < n {
    let c = s.unsafe_get(i).to_int()
    if c >= zero && c <= zero + 9 {
      result = result * 10 + (c - zero)
    }
    i = i + 1
  }

  if is_negative {
    -result
  } else {
    result
  }
}

///|
/// Fast double parser for PDB format (no error checking).
pub fn pdb_parse_double_fast(s : StringView) -> Double {
  let n = s.length()
  if n == 0 {
    return 0.0
  }

  let mut result = 0.0
  let mut decimal = 0.0
  let mut decimal_places = 0
  let mut is_negative = false
  let zero = '0'.to_int()
  let mut i = 0

  // skip leading blanks before the sign check — PDB numeric columns are
  // right-aligned, so a negative value is written as "  -0.581" and the
  // minus sign sits after the blanks; a sign check at index 0 only would
  // swallow it and flip the coordinate sign
  while i < n && s.unsafe_get(i).to_int() == 32 {
    i = i + 1
  }
  if i < n && s.unsafe_get(i).to_int() == 45 {
    is_negative = true
    i = i + 1
  }

  while i < n {
    let c = s.unsafe_get(i).to_int()
    if c == 46 {
      i = i + 1
      while i < n {
        let dc = s.unsafe_get(i).to_int()
        if dc >= zero && dc <= zero + 9 {
          decimal = decimal * 10.0 + (dc - zero).to_double()
          decimal_places = decimal_places + 1
        }
        i = i + 1
      }
      break
    }
    if c >= zero && c <= zero + 9 {
      result = result * 10.0 + (c - zero).to_double()
    }
    i = i + 1
  }

  while decimal_places > 0 {
    decimal = decimal / 10.0
    decimal_places = decimal_places - 1
  }

  let final_result = result + decimal
  if is_negative {
    -final_result
  } else {
    final_result
  }
}

///|
/// Write a Structure to PDB format string.
pub fn write_pdb(structure : Structure) -> String {
  let buf = StringBuilder()

  let mut model_idx = 0
  let mut serial = 0
  for model in structure.models {
    model_idx = model_idx + 1
    buf.write_string("MODEL     ")
    buf.write_string(model_idx.to_string())
    buf.write_char('\n')

    for chain in model.chains {
      for residue in chain.residues {
        for atom in residue.atoms {
          serial = serial + 1
          buf.write_string(
            write_atom_line(atom, residue.hetfield == "H", serial),
          )
          buf.write_char('\n')
        }
        buf.write_string("TER\n")
      }
    }

    buf.write_string("ENDMDL\n")
  }

  if structure.bonds.len() > 0 {
    buf.write_string(pdb_conect_text(structure.bonds))
  }

  buf.write_string("END\n")
  buf.to_string()
}

///|
/// Serialize a `BondList` as CONECT records.
///
/// Atom indices are written as 1-based serials, matching the first model.
/// Bond order follows the CONECT convention: a pair appears once for a single
/// bond, twice for a double bond, three times for a triple bond. Each record
/// lists at most four partners to stay within the PDB column layout.
fn pdb_conect_text(bonds : BondList) -> String {
  let buf = StringBuilder()
  let all = bonds.get_bonds()
  for atom = 0; atom < bonds.n_atoms; atom = atom + 1 {
    let tier1 : Array[Int32] = Array(capacity=0)
    let tier2 : Array[Int32] = Array(capacity=0)
    let tier3 : Array[Int32] = Array(capacity=0)
    for bond in all {
      let neighbor = if bond.atom1 == atom {
        bond.atom2
      } else if bond.atom2 == atom {
        bond.atom1
      } else {
        -1
      }
      if neighbor >= 0 {
        tier1.push(neighbor)
        match bond.bond_type {
          BondType::Double => tier2.push(neighbor)
          BondType::Triple => {
            tier2.push(neighbor)
            tier3.push(neighbor)
          }
          _ => ()
        }
      }
    }
    for tier in [tier1, tier2, tier3] {
      let mut start = 0
      while start < tier.length() {
        buf.write_string("CONECT")
        buf.write_string(pad_left((atom + 1).to_string(), 5, ' '))
        let stop = if start + 4 < tier.length() {
          start + 4
        } else {
          tier.length()
        }
        let mut k = start
        while k < stop {
          buf.write_string(pad_left((tier[k] + 1).to_string(), 5, ' '))
          k = k + 1
        }
        buf.write_char('\n')
        start = start + 4
      }
    }
  }
  buf.to_string()
}

///|
/// Write an atom to a PDB ATOM or HETATM line.
fn write_atom_line(atom : Atom, is_hetatm : Bool, serial : Int32) -> String {
  let buf = StringBuilder()

  buf.write_string(if is_hetatm { "HETATM" } else { "ATOM  " })

  let serial_str = pad_left(serial.to_string(), 5, ' ')
  buf.write_string(serial_str)
  buf.write_char(' ')

  let resseq_str = pad_left(atom.resseq.to_string(), 4, ' ')

  let name_str = pad_right(atom.name, 4, ' ')
  buf.write_string(name_str)

  // 标准 PDB 列布局: 17 altloc / 18-20 resname / 21 空 / 22 chainid /
  // 23-26 resseq / 27 icode / 28-30 空 / 31-38 x
  buf.write_char(' ')

  let resname_str = pad_right(atom.resname, 3, ' ')
  buf.write_string(resname_str)

  buf.write_char(' ')

  buf.write_char(atom.chainid)

  buf.write_string(resseq_str)

  buf.write_char(' ')
  buf.write_string("   ")

  let x_str = format_double(atom.coord.x, 8, 3)
  buf.write_string(x_str)

  let y_str = format_double(atom.coord.y, 8, 3)
  buf.write_string(y_str)

  let z_str = format_double(atom.coord.z, 8, 3)
  buf.write_string(z_str)

  let occ_str = format_double(atom.occupancy, 6, 2)
  buf.write_string(occ_str)

  let bfactor_str = format_double(atom.bfactor, 6, 2)
  buf.write_string(bfactor_str)

  buf.write_string("          ")

  let elem_str = pad_right(atom.element, 2, ' ')
  buf.write_string(elem_str)

  buf.write_string("  ")

  buf.to_string()
}

///|
/// Pad string to the left.
fn pad_left(s : String, width : Int32, pad_char : Char) -> String {
  let n = s.length()
  if n >= width {
    s
  } else {
    pad_char.to_string().repeat(width - n) + s
  }
}

///|
/// Pad string to the right.
fn pad_right(s : String, width : Int32, pad_char : Char) -> String {
  let n = s.length()
  if n >= width {
    s
  } else {
    s + pad_char.to_string().repeat(width - n)
  }
}

///|
/// Format a double with specified width and precision.
fn format_double(value : Double, width : Int32, precision : Int32) -> String {
  let s = value.to_string()
  let parts = s.split(".").to_array()
  let int_part = if parts.length() > 0 { parts[0].to_owned() } else { "0" }
  let frac_part = if parts.length() > 1 { parts[1].to_owned() } else { "" }

  let mut padded_frac = frac_part
  if padded_frac.length() < precision {
    padded_frac = padded_frac + "0".repeat(precision - padded_frac.length())
  } else if padded_frac.length() > precision {
    padded_frac = padded_frac[0:precision].to_owned()
  }

  let result = int_part + "." + padded_frac
  pad_left(result, width, ' ')
}
