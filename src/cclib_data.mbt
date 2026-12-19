///|
/// cclib data model (`cclib.parser.data.ccData` alignment, teaching
/// port).
///
/// The official ccData is an attribute container with a small set of
/// typed arrays populated by the log parsers (`atomcoords` in Angstrom,
/// `scfenergies` in eV, `moenergies` in eV, `vibfreqs` in cm^-1,
/// `vibirs` in km/mol, `charges` dimensionless). `natom` is derived from
/// `atomnos` on every `set_attributes` call. The teaching port keeps the
/// same units and the derived-`natom` semantics; unknown attributes are
/// simply absent (no Python `__getattr__` machinery).

///|
/// cclib data container (official `ccData`, teaching port).
pub struct CclibData {
  /// Derived from atomnos length by `cclib_data_set_attributes`.
  mut natom : Int32
  /// Nuclear charges per atom.
  mut atomnos : Array[Int32]
  /// Geometries in Angstrom: geoms x atoms x 3.
  mut atomcoords : Array[Array[Array[Double]]]
  /// Total charge (default 0).
  mut charge : Int32
  /// Spin multiplicity (default 1).
  multiplicity : Int32
  /// SCF energies in eV, one per converged job step.
  mut scfenergies : Array[Double]
  /// Harmonic frequencies in cm^-1.
  mut vibfreqs : Array[Double]
  /// IR intensities in km/mol.
  mut vibirs : Array[Double]
  /// Molecular orbital energies in eV (alpha orbitals, ascending).
  mut moenergies : Array[Double]
  /// Mulliken charges per atom (dimensionless).
  mut charges : Array[Double]
  /// Zero-point vibrational energy in hartree (parsed from the log).
  mut zpve : Double?
  /// Number of molecular orbitals.
  nmo : Int32
  /// Number of basis functions.
  nbasis : Int32
}

///|
/// Construct an empty ccData (all attributes unset, charge 0,
/// multiplicity 1, natom 0 — official defaults).
pub fn cclib_data_new() -> CclibData {
  {
    natom: 0,
    atomnos: [],
    atomcoords: [],
    charge: 0,
    multiplicity: 1,
    scfenergies: [],
    vibfreqs: [],
    vibirs: [],
    moenergies: [],
    charges: [],
    zpve: None,
    nmo: 0,
    nbasis: 0,
  }
}

///|
/// Set attributes in bulk and re-derive `natom` from `atomnos` (official
/// `ccData.set_attributes` semantics: `natom` is always updated when
/// `atomnos` is present). `set_charge` overrides the total charge.
pub fn cclib_data_set_attributes(
  data : CclibData,
  atomnos~ : Array[Int32] = [],
  atomcoords~ : Array[Array[Array[Double]]] = [],
  scfenergies~ : Array[Double] = [],
  vibfreqs~ : Array[Double] = [],
  vibirs~ : Array[Double] = [],
  moenergies~ : Array[Double] = [],
  charges~ : Array[Double] = [],
  set_charge~ : Int32? = None,
) -> Unit {
  if atomnos.length() > 0 {
    data.atomnos = atomnos
    data.natom = atomnos.length()
  }
  if atomcoords.length() > 0 {
    data.atomcoords = atomcoords
  }
  if scfenergies.length() > 0 {
    data.scfenergies = scfenergies
  }
  if vibfreqs.length() > 0 {
    data.vibfreqs = vibfreqs
  }
  if vibirs.length() > 0 {
    data.vibirs = vibirs
  }
  if moenergies.length() > 0 {
    data.moenergies = moenergies
  }
  if charges.length() > 0 {
    data.charges = charges
  }
  match set_charge {
    Some(c) => data.charge = c
    None => ()
  }
}

///|
/// Element symbols for nuclear charges 1..36 (official
/// `PeriodicTable.element` mapping, subset for the teaching port; larger
/// charges return None).
pub fn cclib_symbol(z : Int32) -> String? {
  let table = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si",
    "P", "S", "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni",
    "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr",
  ]
  if z >= 1 && z <= 36 {
    Some(table[z - 1])
  } else {
    None
  }
}

///|
/// Nuclear charge for an element symbol (inverse of `cclib_symbol`;
/// case-sensitive as in the official PeriodicTable). Returns None for
/// unknown symbols.
pub fn cclib_atomic_number(sym : String) -> Int32? {
  let table = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si",
    "P", "S", "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni",
    "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr",
  ]
  for i in 0..<table.length() {
    if table[i] == sym {
      return Some(i + 1)
    }
  }
  None
}

///|
/// Double parse (teaching port of Python `float()` for the numeric fields
/// found in QM logs: optional sign, decimal point, exponent).
fn cclib_parse_double(s : String) -> Double? {
  let t = s.trim().to_owned()
  let n = t.length()
  if n == 0 {
    return None
  }
  let mut i = 0
  let mut sign = 1.0
  let first = t.unsafe_get(0).to_int()
  if first == 45 {
    sign = -1.0
    i = 1
  } else if first == 43 {
    i = 1
  }
  let mut mantissa = 0.0
  let mut seen_digit = false
  let mut seen_dot = false
  let mut frac_scale = 0.1
  while i < n {
    let c = t.unsafe_get(i).to_int()
    if c >= 48 && c <= 57 {
      let d = (c - 48).to_double()
      if seen_dot {
        mantissa += d * frac_scale
        frac_scale = frac_scale / 10.0
      } else {
        mantissa = mantissa * 10.0 + d
      }
      seen_digit = true
      i += 1
    } else if c == 46 && !seen_dot {
      seen_dot = true
      i += 1
    } else if (c == 101 || c == 69) && seen_digit {
      // exponent: e/E followed by optional sign and digits
      i += 1
      let mut esign = 1.0
      if i < n {
        let ec = t.unsafe_get(i).to_int()
        if ec == 45 {
          esign = -1.0
          i += 1
        } else if ec == 43 {
          i += 1
        }
      }
      let mut eval = 0
      let mut edigit = false
      while i < n {
        let c2 = t.unsafe_get(i).to_int()
        if c2 >= 48 && c2 <= 57 {
          eval = eval * 10 + (c2 - 48)
          edigit = true
          i += 1
        } else {
          break
        }
      }
      if !edigit {
        return None
      }
      let factor = @math.pow(10.0, esign * eval.to_double())
      return Some(sign * mantissa * factor)
    } else {
      return None
    }
  }
  if seen_digit {
    Some(sign * mantissa)
  } else {
    None
  }
}

///|
/// Integer parse (teaching port; optional sign plus decimal digits — the
/// atom indices are nonnegative, psi4 charge/multiplicity may be negative).
fn cclib_parse_int(s : String) -> Int32? {
  let t = s.trim().to_owned()
  let n = t.length()
  if n == 0 {
    return None
  }
  let mut i = 0
  let mut sign = 1
  let first = t.unsafe_get(0).to_int()
  if first == 45 {
    sign = -1
    i = 1
  } else if first == 43 {
    i = 1
  }
  if i >= n {
    return None
  }
  let mut value = 0
  while i < n {
    let c = t.unsafe_get(i).to_int()
    if c >= 48 && c <= 57 {
      value = value * 10 + (c - 48)
    } else {
      return None
    }
    i += 1
  }
  Some(sign * value)
}

///|
/// Split a line on whitespace and commas (teaching port of Python
/// `line.split()`; QM logs use commas as separators in header lines).
fn cclib_tokens(s : String) -> Array[String] {
  let out : Array[String] = []
  let n = s.length()
  let mut i = 0
  while i < n {
    // skip whitespace and commas
    while i < n {
      let c = s.unsafe_get(i).to_int()
      if c == 32 || c == 9 || c == 10 || c == 13 || c == 44 {
        i += 1
      } else {
        break
      }
    }
    if i >= n {
      break
    }
    let start = i
    while i < n {
      let c = s.unsafe_get(i).to_int()
      if c == 32 || c == 9 || c == 10 || c == 13 || c == 44 {
        break
      }
      i += 1
    }
    out.push(s[start:i].to_owned())
  }
  out
}

///|
/// First index of `needle` in `s` (-1 when absent; teaching helper since
/// this MoonBit core has no String::index_of).
fn cclib_sub_index(s : String, needle : String) -> Int32 {
  let n = s.length()
  let m = needle.length()
  if m == 0 {
    return 0
  }
  if m > n {
    return -1
  }
  for i in 0..<(n - m + 1) {
    let mut ok = true
    for j in 0..<m {
      if s.unsafe_get(i + j) != needle.unsafe_get(j) {
        ok = false
        break
      }
    }
    if ok {
      return i
    }
  }
  -1
}

///|
/// All numeric tokens of a line (teaching helper for value-list lines
/// like `Frequencies --`).
fn cclib_numbers(s : String) -> Array[Double] {
  let out : Array[Double] = []
  for tok in cclib_tokens(s) {
    match cclib_parse_double(tok) {
      Some(v) => out.push(v)
      None => continue
    }
  }
  out
}

///|
/// Hartree → eV (official `convertor` constant, CODATA 2018).
fn cclib_hartree_ev() -> Double {
  27.211386245988
}

///|
/// Angstrom → bohr (official `convertor("Angstrom", "bohr")`).
fn cclib_angstrom_bohr() -> Double {
  1.8897261246257702
}

///|
/// cm^-1 → hartree (1 hartree = 219474.6313632 cm^-1, CODATA 2018).
fn cclib_cm1_hartree() -> Double {
  1.0 / 219474.6313632
}
