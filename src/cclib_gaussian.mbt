///|
/// cclib Gaussian log parser (`cclib.parser.gaussianparser` alignment,
/// teaching port).
///
/// Trigger lines and block layouts follow the official parser:
/// - `SCF Done:` — SCF energy in hartree, converted to eV (official
///   `append_scfenergy` uses the same conversion).
/// - `Standard orientation:` — geometry block: skip 4 header lines, then
///   one atom per line `Center Atomic Type X Y Z` until the closing
///   dashes line; coordinates are Angstrom.
/// - `Mulliken charges:` / `Mulliken charges and spin densities:` — atom
///   lines `index symbol charge [spin]` until `Sum of Mulliken`.
/// - `Frequencies --` / `IR Inten    --` — value lists (multiple blocks
///   of up to 3 modes; all values accumulate in order).
/// - `Molecular Orbital Energies` — value block until a blank line;
///   hartree converted to eV.
/// - `Zero-point correction=` — hartree (stored as `zpve`, the official
///   thermochemistry line).
///
/// Teaching port: parses the exact token layouts above from a full log
/// text; incomplete logs simply yield fewer attributes (official parsers
/// also skip absent sections).

///|
/// Parse a Gaussian log (teaching port). Returns the populated ccData, or
/// `None` if the text is not a Gaussian log (no `SCF Done` / orientation
/// sections).
pub fn cclib_gaussian_parse(log : String) -> CclibData? {
  let lines = log.split("\n").to_array()
  let data = cclib_data_new()
  let atomnos : Array[Int32] = []
  let coords : Array[Array[Array[Double]]] = []
  let scf : Array[Double] = []
  let freqs : Array[Double] = []
  let irs : Array[Double] = []
  let moe : Array[Double] = []
  let charges : Array[Double] = []
  let mut zpve : Double? = None
  let mut i = 0
  let n = lines.length()
  while i < n {
    let t = lines[i].trim().to_owned()
    // SCF Done
    if t.has_prefix("SCF Done") {
      let eq = cclib_sub_index(t, "=")
      if eq >= 0 {
        let toks = cclib_tokens(t[eq + 1:].to_owned())
        for tok in toks {
          match cclib_parse_double(tok) {
            Some(v) => {
              scf.push(v * cclib_hartree_ev())
              break
            }
            None => continue
          }
        }
      }
      i += 1
      continue
    }
    // Standard orientation block
    if t.has_prefix("Standard orientation:") {
      // skip the 4 header lines (title + columns + dashes)
      i += 5
      let geom : Array[Array[Double]] = []
      let nos : Array[Int32] = []
      let mut closed = false
      while i < n {
        let al = lines[i].trim().to_owned()
        if al.has_prefix("-----") {
          i += 1
          closed = true
          break
        }
        let toks = cclib_tokens(al)
        // Center Atomic Type X Y Z
        if toks.length() >= 6 {
          match cclib_parse_int(toks[1]) {
            Some(z) => {
              let xyz : Array[Double] = []
              let mut ok = true
              for k in 3..<6 {
                match cclib_parse_double(toks[k]) {
                  Some(v) => xyz.push(v)
                  None => {
                    ok = false
                    break
                  }
                }
              }
              if ok {
                nos.push(z)
                geom.push(xyz)
              }
            }
            None => ()
          }
        }
        i += 1
      }
      if closed && nos.length() > 0 {
        for v in nos {
          atomnos.push(v)
        }
        coords.push(geom)
      }
      continue
    }
    // Mulliken charges
    if t.has_prefix("Mulliken charges:") ||
      t.has_prefix("Mulliken charges and spin densities") {
      // skip the two header lines (symbol + label rows)
      i += 2
      let q : Array[Double] = []
      while i < n {
        let al = lines[i].trim().to_owned()
        if al.has_prefix("Sum") || al.length() == 0 {
          break
        }
        let toks = cclib_tokens(al)
        // index symbol charge [spin]
        if toks.length() >= 3 {
          match cclib_parse_int(toks[0]) {
            Some(_) =>
              match cclib_parse_double(toks[2]) {
                Some(v) => q.push(v)
                None => break
              }
            None => break
          }
        }
        i += 1
      }
      if q.length() > 0 {
        for v in q {
          charges.push(v)
        }
      }
      continue
    }
    // Frequencies / IR intensities
    if t.has_prefix("Frequencies --") {
      for v in cclib_numbers(t) {
        freqs.push(v)
      }
      i += 1
      continue
    }
    if t.has_prefix("IR Inten") {
      for v in cclib_numbers(t) {
        irs.push(v)
      }
      i += 1
      continue
    }
    // MO energies block (values in order until a blank line)
    if t.has_prefix("Molecular Orbital Energies") {
      i += 1
      while i < n {
        let al = lines[i].trim().to_owned()
        if al.length() == 0 {
          break
        }
        if al.has_prefix("-----") {
          i += 1
          continue
        }
        for v in cclib_numbers(al) {
          moe.push(v * cclib_hartree_ev())
        }
        i += 1
      }
      continue
    }
    // Zero-point correction (thermochemistry block)
    if t.has_prefix("Zero-point correction=") {
      let eq = cclib_sub_index(t, "=")
      if eq >= 0 {
        let toks = cclib_tokens(t[eq + 1:].to_owned())
        for tok in toks {
          match cclib_parse_double(tok) {
            Some(v) => {
              zpve = Some(v)
              break
            }
            None => continue
          }
        }
      }
      i += 1
      continue
    }
    i += 1
  }
  if scf.length() == 0 && coords.length() == 0 {
    return None
  }
  cclib_data_set_attributes(
    data,
    atomnos~,
    atomcoords=coords,
    scfenergies=scf,
    vibfreqs=freqs,
    vibirs=irs,
    moenergies=moe,
    charges~,
  )
  data.zpve = zpve
  Some(data)
}
