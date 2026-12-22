///|
/// cclib ORCA and psi4 log parsers (`cclib.parser.orcaparser`,
/// `cclib.parser.psi4parser` alignment, teaching ports).
///
/// ORCA triggers (official parser):
/// - `FINAL SINGLE POINT ENERGY` — hartree, converted to eV.
/// - `CARTESIAN COORDINATES (ANGSTROEM)` — skip the 2 header lines, then
///   atom lines `symbol x y z` until a blank line.
/// - `MULLIKEN POPULATIONS` — teaching-level simplified layout: atom
///   lines `index symbol population [spin]` until a blank line; charges =
///   atomic number - population (ORCA prints populations, cclib's
///   `charges` attribute stores charges).
///
/// psi4 triggers (teaching port of the common psi4 output text; the
/// official parser additionally handles several historical layouts):
/// - `:: Total energy` or `Final Energy:` — hartree, converted to eV.
/// - `Geometry (in Angstrom), charge =` — block of `symbol x y z` lines
///   until the `--` marker line; also captures the charge.
/// - `Mulliken Charges: (a.u.)` — atom lines until a blank line.

///|
/// Parse an ORCA log (teaching port). Returns the populated ccData, or
/// `None` if no ORCA trigger lines are found.
pub fn cclib_orca_parse(log : String) -> CclibData? {
  let lines = log.split("\n").to_array()
  let data = cclib_data_new()
  let atomnos : Array[Int32] = []
  let coords : Array[Array[Array[Double]]] = []
  let scf : Array[Double] = []
  let charges : Array[Double] = []
  let mut i = 0
  let n = lines.length()
  while i < n {
    let t = lines[i].trim().to_owned()
    if t.has_prefix("FINAL SINGLE POINT ENERGY") {
      let toks = cclib_tokens(t)
      let mut last : Double? = None
      for tok in toks {
        match cclib_parse_double(tok) {
          Some(v) => last = Some(v)
          None => continue
        }
      }
      match last {
        Some(v) => scf.push(v * cclib_hartree_ev())
        None => ()
      }
      i += 1
      continue
    }
    if t.has_prefix("CARTESIAN COORDINATES (ANGSTROEM)") {
      i += 2 // header + column names
      let geom : Array[Array[Double]] = []
      let nos : Array[Int32] = []
      while i < n {
        let al = lines[i].trim().to_owned()
        if al.length() == 0 {
          break
        }
        let toks = cclib_tokens(al)
        if toks.length() >= 4 {
          match cclib_atomic_number(toks[0]) {
            Some(z) => {
              let xyz : Array[Double] = []
              let mut ok = true
              for k in 1..<4 {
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
            None => break
          }
        }
        i += 1
      }
      if nos.length() > 0 {
        for v in nos {
          atomnos.push(v)
        }
        coords.push(geom)
      }
      continue
    }
    if t.has_prefix("MULLIKEN POPULATIONS") {
      i += 1
      let q : Array[Double] = []
      while i < n {
        let al = lines[i].trim().to_owned()
        if al.length() == 0 {
          break
        }
        if al.has_prefix("-----") {
          i += 1
          continue
        }
        let toks = cclib_tokens(al)
        // teaching layout: index symbol population [spin]
        if toks.length() >= 3 {
          match cclib_parse_int(toks[0]) {
            Some(_) =>
              match cclib_atomic_number(toks[1]) {
                Some(z) =>
                  match cclib_parse_double(toks[2]) {
                    Some(pop) => q.push(z.to_double() - pop)
                    None => break
                  }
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
    charges~,
  )
  Some(data)
}

///|
/// Parse a psi4 output text (teaching port). Returns the populated
/// ccData, or `None` if no psi4 trigger lines are found.
pub fn cclib_psi4_parse(log : String) -> CclibData? {
  let lines = log.split("\n").to_array()
  let data = cclib_data_new()
  let atomnos : Array[Int32] = []
  let coords : Array[Array[Array[Double]]] = []
  let scf : Array[Double] = []
  let charges : Array[Double] = []
  let mut i = 0
  let n = lines.length()
  while i < n {
    let t = lines[i].trim().to_owned()
    let is_total = t.has_prefix(":: Total energy")
    let is_final = t.has_prefix("Final Energy:")
    if is_total || is_final {
      let sep = if is_total {
        cclib_sub_index(t, "=")
      } else {
        cclib_sub_index(t, ":")
      }
      if sep >= 0 {
        let toks = cclib_tokens(t[sep + 1:].to_owned())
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
    if t.has_prefix("Geometry (in Angstrom") {
      // header: "Geometry (in Angstrom), charge =  0, multiplicity =  1"
      let eq1 = cclib_sub_index(t, "charge =")
      if eq1 >= 0 {
        let toks = cclib_tokens(t[eq1 + 8:].to_owned())
        if toks.length() > 0 {
          match cclib_parse_int(toks[0]) {
            Some(c) => data.charge = c
            None => ()
          }
        }
      }
      i += 2 // header + dashes
      let geom : Array[Array[Double]] = []
      let nos : Array[Int32] = []
      while i < n {
        let al = lines[i].trim().to_owned()
        if al.has_prefix("--") || al.length() == 0 {
          break
        }
        let toks = cclib_tokens(al)
        if toks.length() >= 4 {
          match cclib_atomic_number(toks[0]) {
            Some(z) => {
              let xyz : Array[Double] = []
              let mut ok = true
              for k in 1..<4 {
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
            None => break
          }
        }
        i += 1
      }
      if nos.length() > 0 {
        for v in nos {
          atomnos.push(v)
        }
        coords.push(geom)
      }
      continue
    }
    if t.has_prefix("Mulliken Charges: (a.u.") {
      i += 1
      let q : Array[Double] = []
      while i < n {
        let al = lines[i].trim().to_owned()
        if al.length() == 0 || al.has_prefix("-----") {
          break
        }
        let toks = cclib_tokens(al)
        if toks.length() >= 2 {
          match cclib_atomic_number(toks[0]) {
            Some(_) =>
              match cclib_parse_double(toks[1]) {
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
    charges~,
  )
  Some(data)
}
