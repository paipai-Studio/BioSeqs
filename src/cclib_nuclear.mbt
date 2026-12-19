///|
/// cclib nuclear properties (`cclib.method.nuclear` alignment,
/// source-aligned).
///
/// Official semantics (cclib master `method/nuclear.py`):
/// - `stoichiometry`: Hill system — carbon first, hydrogen second, the
///   remaining elements alphabetically; counts > 1 are appended as plain
///   numbers; a nonzero charge appends `(±n)`.
/// - `repulsion_energy`: coordinates converted Angstrom → bohr, then
///   `sum_{i<j} z_i z_j / d(i, j)` in hartree, returned converted to eV.
/// - `center_of_mass`: mass-weighted coordinate mean in Angstrom; masses
///   are the most abundant isotope masses unless given.
/// - `moment_of_inertia_tensor`: the standard symmetric tensor around the
///   center of mass (amu·Å² or amu·bohr²).
/// - `principal_moments_of_inertia`: eigenvalues sorted smallest to
///   largest with their axes; `g_cm_2` unit converts amu·bohr².
/// - `rotational_constants`: `B = rotghz / I` with
///   `rotghz = xthz * bohr2ang^2 / (2 * xfamu * 1e9)` where `xthz` is the
///   hartree-hertz relationship (6.579683920502e15), `bohr2ang`
///   0.529177210903 and `xfamu` 1822.888486209 (1 / electron mass in u);
///   GHz by default, converted to cm^-1 via `1e9 * 0.01 / c`.
///
/// Teaching port: most-abundant-isotope masses are tabulated for Z 1..20
/// only (larger atoms require explicit `atommasses`); the 3x3 eigen
/// decomposition uses a Jacobi sweep (numpy `eigh` equivalent for
/// symmetric matrices).

///|
/// Most abundant isotope masses for Z 1..20 (official
/// `get_isotopic_masses` via the periodictable package; Z > 20 returns
/// None in the teaching port).
fn cclib_isotope_mass(z : Int32) -> Double? {
  let table = [
    1.00782503223, // H
     4.00260325413, // He
     7.01600455, // Li
     9.0121822, // Be
     11.00930536, // B
     12.0, // C
     14.00307400443, // N
     15.99491461957, // O
     18.99840322173, // F
     19.9924401762, // Ne (20Ne, most abundant)
     22.9897692820, // Na
     23.985041697, // Mg
     26.98153853, // Al
     27.97692653465, // Si
     30.97376199842, // P
     31.9720711744, // S
     34.968852682, // Cl
     39.9623831237, // Ar
     38.9637064864, // K
     39.962590863, // Ca
  ]
  if z >= 1 && z <= 20 {
    Some(table[z - 1])
  } else {
    None
  }
}

///|
/// Stoichiometry in the Hill system (official `Nuclear.stoichiometry`).
pub fn cclib_nuclear_stoichiometry(data : CclibData) -> String? {
  if data.atomnos.length() == 0 {
    return None
  }
  let symbols : Array[String] = []
  for z in data.atomnos {
    match cclib_symbol(z) {
      Some(s) => symbols.push(s)
      None => return None
    }
  }
  let counts : Map[String, Int32] = Map([], capacity=4)
  for s in symbols {
    match counts.get(s) {
      Some(c) => counts[s] = c + 1
      None => counts[s] = 1
    }
  }
  let mut out = ""
  let elcount = fn(el : String, c : Int32) -> String {
    if c > 1 {
      el + c.to_string()
    } else {
      el
    }
  }
  match counts.get("C") {
    Some(c) => {
      out = out + elcount("C", c)
      let _ = counts.remove("C")
      match counts.get("H") {
        Some(h) => {
          out = out + elcount("H", h)
          let _ = counts.remove("H")
        }
        None => ()
      }
    }
    None => ()
  }
  // remaining elements alphabetically
  let rest : Array[String] = []
  for k, _v in counts {
    rest.push(k)
  }
  rest.sort()
  for s in rest {
    match counts.get(s) {
      Some(c) => out = out + elcount(s, c)
      None => ()
    }
  }
  if data.charge != 0 {
    let magnitude = if data.charge > 0 { data.charge } else { -data.charge }
    let sign = if data.charge > 0 { "+" } else { "-" }
    out = out + "(" + sign + magnitude.to_string() + ")"
  }
  Some(out)
}

///|
/// Nuclear repulsion energy in eV (official `Nuclear.repulsion_energy`):
/// coordinates in the last geometry by default.
pub fn cclib_nuclear_repulsion_energy(
  data : CclibData,
  atomcoords_index~ : Int32 = -1,
) -> Double? {
  let n = data.natom
  if n < 2 || data.atomcoords.length() == 0 {
    return None
  }
  let gi = if atomcoords_index < 0 {
    data.atomcoords.length() + atomcoords_index
  } else {
    atomcoords_index
  }
  if gi < 0 || gi >= data.atomcoords.length() {
    return None
  }
  let geom = data.atomcoords[gi]
  let b = cclib_angstrom_bohr()
  let mut nre = 0.0
  for i in 0..<n {
    for j in (i + 1)..<n {
      let dx = (geom[i][0] - geom[j][0]) * b
      let dy = (geom[i][1] - geom[j][1]) * b
      let dz = (geom[i][2] - geom[j][2]) * b
      let d = @math.pow(dx * dx + dy * dy + dz * dz, 0.5)
      nre += data.atomnos[i].to_double() * data.atomnos[j].to_double() / d
    }
  }
  Some(nre * cclib_hartree_ev())
}

///|
/// Masses for each atom: explicit `atommasses` first, else the most
/// abundant isotope (official `_get_masses` semantics). Returns None when
/// an atom has no available mass (Z > 20 and no explicit masses).
pub fn cclib_nuclear_masses(
  data : CclibData,
  atommasses~ : Array[Double] = [],
) -> Array[Double]? {
  if atommasses.length() > 0 {
    if atommasses.length() != data.natom {
      return None
    }
    return Some(atommasses)
  }
  let out : Array[Double] = []
  for z in data.atomnos {
    match cclib_isotope_mass(z) {
      Some(m) => out.push(m)
      None => return None
    }
  }
  Some(out)
}

///|
/// Center of mass in Angstrom (official `Nuclear.center_of_mass`).
pub fn cclib_nuclear_center_of_mass(
  data : CclibData,
  atomcoords_index~ : Int32 = -1,
  atommasses~ : Array[Double] = [],
) -> Array[Double]? {
  let n = data.natom
  if n == 0 || data.atomcoords.length() == 0 {
    return None
  }
  let gi = if atomcoords_index < 0 {
    data.atomcoords.length() + atomcoords_index
  } else {
    atomcoords_index
  }
  if gi < 0 || gi >= data.atomcoords.length() {
    return None
  }
  let masses = match cclib_nuclear_masses(data, atommasses~) {
    Some(m) => m
    None => return None
  }
  let geom = data.atomcoords[gi]
  let mut total = 0.0
  let out = [0.0, 0.0, 0.0]
  for i in 0..<n {
    total += masses[i]
    for k in 0..<3 {
      out[k] += masses[i] * geom[i][k]
    }
  }
  if total <= 0.0 {
    return None
  }
  for k in 0..<3 {
    out[k] = out[k] / total
  }
  Some(out)
}

///|
/// Moment of inertia tensor in amu·Å² around the center of mass
/// (official `Nuclear.moment_of_inertia_tensor`, `amu_angstrom_2` units).
pub fn cclib_nuclear_moment_of_inertia(
  data : CclibData,
  atomcoords_index~ : Int32 = -1,
  atommasses~ : Array[Double] = [],
) -> Array[Array[Double]]? {
  let n = data.natom
  if n == 0 || data.atomcoords.length() == 0 {
    return None
  }
  let gi = if atomcoords_index < 0 {
    data.atomcoords.length() + atomcoords_index
  } else {
    atomcoords_index
  }
  if gi < 0 || gi >= data.atomcoords.length() {
    return None
  }
  let masses = match cclib_nuclear_masses(data, atommasses~) {
    Some(m) => m
    None => return None
  }
  let com = match
    cclib_nuclear_center_of_mass(data, atomcoords_index~, atommasses~) {
    Some(c) => c
    None => return None
  }
  let geom = data.atomcoords[gi]
  let t = sq_mat(3, 3, 0.0)
  for i in 0..<n {
    let x = geom[i][0] - com[0]
    let y = geom[i][1] - com[1]
    let z = geom[i][2] - com[2]
    let m = masses[i]
    t[0][0] += m * (y * y + z * z)
    t[1][1] += m * (x * x + z * z)
    t[2][2] += m * (x * x + y * y)
    t[0][1] -= m * x * y
    t[0][2] -= m * x * z
    t[1][2] -= m * y * z
  }
  t[1][0] = t[0][1]
  t[2][0] = t[0][2]
  t[2][1] = t[1][2]
  Some(t)
}

///|
/// Jacobi eigen decomposition of a symmetric 3x3 matrix (teaching port of
/// numpy.linalg.eigh): returns (eigenvalues, eigenvectors as columns).
fn cclib_jacobi_3x3(
  m : Array[Array[Double]],
) -> (Array[Double], Array[Array[Double]])? {
  let a = sq_mat(3, 3, 0.0)
  for i in 0..<3 {
    for j in 0..<3 {
      a[i][j] = m[i][j]
    }
  }
  let v = sq_mat(3, 3, 0.0)
  for i in 0..<3 {
    v[i][i] = 1.0
  }
  for _sweep in 0..<100 {
    // largest off-diagonal
    let mut off = 0.0
    for i in 0..<3 {
      for j in (i + 1)..<3 {
        let o = a[i][j] * a[i][j]
        if o > off {
          off = o
        }
      }
    }
    if off < 1.0e-24 {
      break
    }
    for p in 0..<3 {
      for q in (p + 1)..<3 {
        if a[p][q].abs() < 1.0e-18 {
          continue
        }
        let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q])
        let t = if theta >= 0.0 {
          1.0 / (theta + @math.pow(theta * theta + 1.0, 0.5))
        } else {
          1.0 / (theta - @math.pow(theta * theta + 1.0, 0.5))
        }
        let c = 1.0 / @math.pow(t * t + 1.0, 0.5)
        let s = t * c
        for k in 0..<3 {
          let akp = a[k][p]
          let akq = a[k][q]
          a[k][p] = c * akp - s * akq
          a[k][q] = s * akp + c * akq
        }
        for k in 0..<3 {
          let apk = a[p][k]
          let aqk = a[q][k]
          a[p][k] = c * apk - s * aqk
          a[q][k] = s * apk + c * aqk
        }
        for k in 0..<3 {
          let vkp = v[k][p]
          let vkq = v[k][q]
          v[k][p] = c * vkp - s * vkq
          v[k][q] = s * vkp + c * vkq
        }
      }
    }
  }
  let vals : Array[(Double, Int32)] = []
  for i in 0..<3 {
    vals.push((a[i][i], i))
  }
  for x in 1..<3 {
    let key = vals[x]
    let mut pos = x - 1
    while pos >= 0 {
      let (pd, pj) = vals[pos]
      if pd < key.0 || (pd == key.0 && pj < key.1) {
        break
      }
      vals[pos + 1] = vals[pos]
      pos -= 1
    }
    vals[pos + 1] = key
  }
  let sorted_vals = []
  let sorted_vecs = sq_mat(3, 3, 0.0)
  for r in 0..<3 {
    let (d, idx) = vals[r]
    sorted_vals.push(d)
    for k in 0..<3 {
      sorted_vecs[k][r] = v[k][idx]
    }
  }
  Some((sorted_vals, sorted_vecs))
}

///|
/// Principal moments of inertia sorted smallest to largest, with the
/// principal axes as columns. Units: `amu_bohr_2`, `amu_angstrom_2` (the
/// tensor's native units) or `g_cm_2` (official conversion factor).
pub fn cclib_nuclear_principal_moments(
  data : CclibData,
  units~ : String = "amu_bohr_2",
  atomcoords_index~ : Int32 = -1,
  atommasses~ : Array[Double] = [],
) -> (Array[Double], Array[Array[Double]])? {
  if units != "amu_bohr_2" && units != "amu_angstrom_2" && units != "g_cm_2" {
    return None
  }
  let t = match
    cclib_nuclear_moment_of_inertia(data, atomcoords_index~, atommasses~) {
    Some(v) => v
    None => return None
  }
  let (vals, vecs) = match cclib_jacobi_3x3(t) {
    Some(v) => v
    None => return None
  }
  if units == "g_cm_2" {
    // amu -> g: 1.66053906660e-24 g; bohr -> cm: 5.29177210903e-9 cm
    let conv = 1.66053906660e-24 * 5.29177210903e-9 * 5.29177210903e-9
    let out = []
    for v in vals {
      out.push(v * conv)
    }
    Some((out, vecs))
  } else {
    Some((vals, vecs))
  }
}

///|
/// Rotational constants (official `Nuclear.rotational_constants`):
/// largest to smallest, in GHz (default) or cm^-1.
pub fn cclib_nuclear_rotational_constants(
  data : CclibData,
  units~ : String = "ghz",
  atomcoords_index~ : Int32 = -1,
  atommasses~ : Array[Double] = [],
) -> Array[Double]? {
  if units != "ghz" && units != "invcm" {
    return None
  }
  let (moments, _axes) = match
    cclib_nuclear_principal_moments(
      data,
      units="amu_angstrom_2",
      atomcoords_index~,
      atommasses~,
    ) {
    Some(v) => v
    None => return None
  }
  // rotghz = xthz * bohr2ang^2 / (2 * xfamu * 1e9)  [GHz * amu * Å^2]
  let xthz = 6.579683920502e15
  let bohr2ang = 0.529177210903
  let xfamu = 1822.888486209
  let rotghz = xthz * bohr2ang * bohr2ang / (2.0 * xfamu * 1.0e9)
  let conv = if units == "ghz" {
    rotghz
  } else {
    // GHz -> cm^-1: 1e9 * 0.01 / c
    rotghz * (1.0e9 * 0.01 / 29979245800.0)
  }
  let out = []
  for v in moments {
    if v <= 0.0 {
      return None
    }
    out.push(conv / v)
  }
  Some(out)
}
