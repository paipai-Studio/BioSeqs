///|
/// cclib thermochemistry and output writing (teaching ports).
///
/// Thermochemistry: the official cclib stores `zpve` (zero-point
/// vibrational energy, parsed by the Gaussian parser) but does not compute
/// thermochemical corrections itself; the teaching port adds the standard
/// ideal-gas ZPE calculation from the parsed harmonic frequencies
/// (`ZPE = 1/2 * sum_i h c nu_i`, converted cm^-1 -> hartree) —
/// documented as a teaching-level helper consistent with the official
/// `convertor` constants.
///
/// Writing: the official `ccWrite` (cclib.io.writexyz) emits a plain XYZ
/// file: an atom-count line, a comment line, then `symbol x y z` rows with
/// Angstrom coordinates (default 4 decimal places). Element symbols
/// missing from the teaching port's 36-element table yield None.

///|
/// Zero-point vibrational energy in hartree from harmonic frequencies in
/// cm^-1 (teaching helper: ZPE = 1/2 * sum nu_i converted via
/// 1 cm^-1 = 1/219474.6313632 hartree).
pub fn cclib_thermo_zero_point_energy(vibfreqs : Array[Double]) -> Double? {
  if vibfreqs.length() == 0 {
    return None
  }
  let mut sum = 0.0
  for nu in vibfreqs {
    sum += nu
  }
  Some(0.5 * sum * cclib_cm1_hartree())
}

///|
/// Total energy at 0 K in eV: lowest SCF energy plus ZPE (teaching
/// helper; the official cclib has no combined accessor). Returns None
/// when either piece is missing.
pub fn cclib_thermo_total_energy_0k(data : CclibData) -> Double? {
  if data.scfenergies.length() == 0 {
    return None
  }
  let scf = data.scfenergies[0]
  let zpe = match data.zpve {
    Some(z) => z * cclib_hartree_ev()
    None =>
      match cclib_thermo_zero_point_energy(data.vibfreqs) {
        Some(z) => z * cclib_hartree_ev()
        None => return None
      }
  }
  Some(scf + zpe)
}

///|
/// Plain XYZ text for one geometry (official `cclib.io.writexyz`
/// alignment): atom-count line, comment line, then
/// `symbol x y z` with 4 decimal places. Returns None for an empty
/// geometry or a charge outside the symbol table.
pub fn cclib_write_xyz(
  data : CclibData,
  geom_index~ : Int32 = -1,
  comment~ : String = "",
) -> String? {
  let n = data.natom
  if n == 0 || data.atomcoords.length() == 0 {
    return None
  }
  let gi = if geom_index < 0 {
    data.atomcoords.length() + geom_index
  } else {
    geom_index
  }
  if gi < 0 || gi >= data.atomcoords.length() {
    return None
  }
  let geom = data.atomcoords[gi]
  if geom.length() != n {
    return None
  }
  let mut out = n.to_string() + "\n" + comment + "\n"
  for i in 0..<n {
    match cclib_symbol(data.atomnos[i]) {
      Some(s) =>
        out = out +
          s +
          " " +
          xyz_num(geom[i][0]) +
          " " +
          xyz_num(geom[i][1]) +
          " " +
          xyz_num(geom[i][2]) +
          "\n"
      None => return None
    }
  }
  Some(out)
}

///|
fn xyz_num(v : Double) -> String {
  // fixed 4-decimal formatting, teaching level
  let scaled = v * 10000.0
  let delta = if scaled >= 0.0 { 0.5 } else { -0.5 }
  let rounded = scaled + delta
  let int_part = rounded.to_int()
  let frac = int_part % 10000
  let whole = int_part / 10000
  let frac_abs = if frac < 0 { -frac } else { frac }
  let sign = if whole == 0 && int_part < 0 { "-" } else { "" }
  sign + whole.to_string() + "." + pad4(frac_abs)
}

///|
fn pad4(v : Int32) -> String {
  let d1 = v % 10
  let d2 = v / 10 % 10
  let d3 = v / 100 % 10
  let d4 = v / 1000 % 10
  d4.to_string() + d3.to_string() + d2.to_string() + d1.to_string()
}
