///|
/// ASE Atoms alignment (`ase.Atoms`, teaching port).
///
/// Official semantics (ASE 3.x doc-level alignment): `Atoms` is the
/// central container holding positions (Angstrom), chemical symbols,
/// atomic numbers, an optional unit cell and periodic flags, plus
/// momenta for MD. The teaching port keeps the same observable data
/// layer: positions/symbols/numbers/masses/cell/pbc and the basic
/// accessors (`get_positions`, `get_potential_energy` through a
/// calculator, distances). ASE also carries velocities/masses in units
/// where m = u; the teaching port stores masses in amu and momenta in
/// ASE's internal convention (amu * Angstrom / ASE-time-unit) — for the
/// teaching MD the port works directly in velocities instead, matching
/// the observable trajectory behavior rather than ASE's internal time
/// unit.

///|
/// Atomic masses in amu for Z 1..20 (shared with the cclib teaching
/// table; larger elements require explicit masses).
fn ase_mass(z : Int32) -> Double {
  let table = [
    1.00794, 4.002602, 6.941, 9.012182, 10.811, 12.0107, 14.0067, 15.9994, 18.9984032,
    20.1797, 22.98976928, 24.305, 26.98153868, 28.0855, 30.973762, 32.065, 35.453,
    39.948, 39.0983, 40.078,
  ]
  if z >= 1 && z <= 20 {
    table[z - 1]
  } else {
    0.0
  }
}

///|
/// Atomic numbers for common symbols (teaching subset Z 1..20, inverse of
/// the ASE chemical_symbols list prefix).
pub fn ase_atomic_number(sym : String) -> Int32? {
  let table = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si",
    "P", "S", "Cl", "Ar", "K", "Ca",
  ]
  for i in 0..<table.length() {
    if table[i] == sym {
      return Some(i + 1)
    }
  }
  None
}

///|
/// Atoms container (official `ase.Atoms` data layer, teaching port).
pub(all) struct AseAtoms {
  /// positions in Angstrom: n x 3
  mut positions : Array[Array[Double]]
  /// chemical symbols per atom
  symbols : Array[String]
  /// atomic numbers per atom
  numbers : Array[Int32]
  /// atomic masses in amu per atom
  masses : Array[Double]
  /// unit cell vectors 3 x 3 (empty when not periodic)
  cell : Array[Array[Double]]
  /// periodic flags per axis
  pbc : Array[Bool]
}

///|
/// Build Atoms from symbols + positions; masses derive from atomic
/// numbers (official `Atoms(symbols=..., positions=...)` semantics).
/// Returns None when a symbol is unknown or the shapes disagree.
pub fn ase_atoms_new(
  symbols : Array[String],
  positions : Array[Array[Double]],
  cell~ : Array[Array[Double]] = [],
  pbc~ : Array[Bool] = [],
) -> AseAtoms? {
  let n = symbols.length()
  if n == 0 || positions.length() != n {
    return None
  }
  for row in positions {
    if row.length() != 3 {
      return None
    }
  }
  let numbers : Array[Int32] = []
  for s in symbols {
    match ase_atomic_number(s) {
      Some(z) => numbers.push(z)
      None => return None
    }
  }
  let masses = []
  for z in numbers {
    masses.push(ase_mass(z))
  }
  // normalized cell: either empty or 3 x 3
  let c : Array[Array[Double]] = []
  if cell.length() > 0 {
    if cell.length() != 3 {
      return None
    }
    for row in cell {
      if row.length() != 3 {
        return None
      }
      c.push(row.copy())
    }
  }
  let flags = Array::make(3, false)
  if pbc.length() == 3 {
    for i in 0..<3 {
      flags[i] = pbc[i]
    }
  }
  let pos = []
  for row in positions {
    pos.push(row.copy())
  }
  Some({
    positions: pos,
    symbols: symbols.copy(),
    numbers,
    masses,
    cell: c,
    pbc: flags,
  })
}

///|
/// Number of atoms (official `len(atoms)`).
pub fn ase_atoms_len(atoms : AseAtoms) -> Int32 {
  atoms.positions.length()
}

///|
/// Positions copy (official `get_positions`).
pub fn ase_atoms_get_positions(atoms : AseAtoms) -> Array[Array[Double]] {
  let out = []
  for row in atoms.positions {
    out.push(row.copy())
  }
  out
}

///|
/// Center-of-mass position (official `get_center_of_mass`, mass-weighted
/// mean over the atoms).
pub fn ase_atoms_get_center_of_mass(atoms : AseAtoms) -> Array[Double] {
  let mut total = 0.0
  let out = [0.0, 0.0, 0.0]
  for i in 0..<ase_atoms_len(atoms) {
    let m = atoms.masses[i]
    total += m
    for k in 0..<3 {
      out[k] += m * atoms.positions[i][k]
    }
  }
  if total > 0.0 {
    for k in 0..<3 {
      out[k] = out[k] / total
    }
  }
  out
}

///|
/// Minimum interatomic distance (teaching helper over
/// `atoms.get_all_distances` semantics): returns (distance, i, j) for the
/// closest pair, or None for fewer than two atoms.
pub fn ase_atoms_min_distance(atoms : AseAtoms) -> (Double, Int32, Int32)? {
  let n = ase_atoms_len(atoms)
  if n < 2 {
    return None
  }
  let mut best = 1.0e300
  let mut bi = -1
  let mut bj = -1
  for i in 0..<n {
    for j in (i + 1)..<n {
      let dx = atoms.positions[i][0] - atoms.positions[j][0]
      let dy = atoms.positions[i][1] - atoms.positions[j][1]
      let dz = atoms.positions[i][2] - atoms.positions[j][2]
      let d = @math.pow(dx * dx + dy * dy + dz * dz, 0.5)
      if d < best {
        best = d
        bi = i
        bj = j
      }
    }
  }
  Some((best, bi, bj))
}

///|
/// Total mass (official `get_total_mass` in amu).
pub fn ase_atoms_get_total_mass(atoms : AseAtoms) -> Double {
  let mut s = 0.0
  for m in atoms.masses {
    s += m
  }
  s
}
