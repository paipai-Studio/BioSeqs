///|
/// ASE calculators alignment (`ase.calculators`, teaching port).
///
/// Official semantics (ASE 3.x doc-level alignment): a `Calculator`
/// attaches to `Atoms` and provides the potential energy and the force
/// array (n x 3, eV/Angstrom, negative energy gradient). The teaching
/// port implements the two classic pair potentials from
/// `ase.calculators`:
///
/// - LennardJones (`ase.calculators.lj.LennardJones`):
///   `E = 4 eps [(sigma/r)^12 - (sigma/r)^6]`, force magnitude
///   `24 eps [2 (sigma/r)^12 - (sigma/r)^6] / r` along the pair axis;
///   the official default `rc=None` uses `3 sigma` (smooth-cutoff
///   shifting is implemented by the official calculator; the teaching
///   port truncates at `rc` and documents the difference).
/// - Morse (`ase.calculators.morse.MorsePotential`):
///   `E = D_e [(1 - exp(-a (r - r0)))^2 - 1]`, force along the pair axis
///   `2 a D_e [exp(-2a(r-r0)) - exp(-a(r-r0))]`; the official default
///   `D_e=5 eV, alpha=1.36 A^-1, r0=1.27 A, rho0=?` — the teaching port
///   exposes the same parameter names (`D_e`, `alpha`, `r0`) and a
///   cutoff.

///|
/// The energy/force result container (official Calculator results):
/// energy in eV and forces n x 3 in eV/Angstrom.
pub(all) struct AseResult {
  energy : Double
  forces : Array[Array[Double]]
}

///|
/// Lennard-Jones energy and forces (official `LennardJones` teaching
/// port, truncated at `rc`; epsilon/sigma per atom pair via a single
/// global parameter as in the official default). Returns None when the
/// atoms object is empty.
pub fn ase_lennard_jones(
  atoms : AseAtoms,
  epsilon~ : Double = 1.0,
  sigma~ : Double = 1.0,
  rc~ : Double = 3.0,
) -> AseResult? {
  let n = ase_atoms_len(atoms)
  if n == 0 {
    return None
  }
  let mut energy = 0.0
  let forces = sq_mat(n, 3, 0.0)
  for i in 0..<n {
    for j in (i + 1)..<n {
      let dx = atoms.positions[i][0] - atoms.positions[j][0]
      let dy = atoms.positions[i][1] - atoms.positions[j][1]
      let dz = atoms.positions[i][2] - atoms.positions[j][2]
      let r2 = dx * dx + dy * dy + dz * dz
      let r = @math.pow(r2, 0.5)
      if r < 1.0e-9 || r >= rc {
        continue
      }
      let sr6 = @math.pow(sigma / r, 6.0)
      let sr12 = sr6 * sr6
      // pair energy
      let e = 4.0 * epsilon * (sr12 - sr6)
      energy += e
      // force magnitude along the pair axis: 24 eps (2 sr12 - sr6) / r
      let fmag = 24.0 * epsilon * (2.0 * sr12 - sr6) / r
      // unit vector i - j
      let ux = dx / r
      let uy = dy / r
      let uz = dz / r
      // force on i is +fmag * u (repulsive when r < sigma * 2^(1/6))
      forces[i][0] += fmag * ux
      forces[i][1] += fmag * uy
      forces[i][2] += fmag * uz
      forces[j][0] -= fmag * ux
      forces[j][1] -= fmag * uy
      forces[j][2] -= fmag * uz
    }
  }
  Some({ energy, forces, })
}

///|
/// Morse potential energy and forces (official `MorsePotential` teaching
/// port, parameters `D_e`/`alpha`/`r0` with the official defaults; the
/// label is spelled `d_e` because MoonBit labels are lowercase).
pub fn ase_morse(
  atoms : AseAtoms,
  d_e~ : Double = 5.0,
  alpha~ : Double = 1.36,
  r0~ : Double = 1.27,
  rc~ : Double = 6.0,
) -> AseResult? {
  let n = ase_atoms_len(atoms)
  if n == 0 {
    return None
  }
  let mut energy = 0.0
  let forces = sq_mat(n, 3, 0.0)
  for i in 0..<n {
    for j in (i + 1)..<n {
      let dx = atoms.positions[i][0] - atoms.positions[j][0]
      let dy = atoms.positions[i][1] - atoms.positions[j][1]
      let dz = atoms.positions[i][2] - atoms.positions[j][2]
      let r = @math.pow(dx * dx + dy * dy + dz * dz, 0.5)
      if r < 1.0e-9 || r >= rc {
        continue
      }
      let dr = alpha * (r - r0)
      let em = @math.exp(-dr)
      // E = De [(1 - exp(-a(r - r0)))^2 - 1]
      let e = d_e * ((1.0 - em) * (1.0 - em) - 1.0)
      energy += e
      // force magnitude on i along (i - j): the standard Morse force
      // F(r) = 2 a De (exp(-2a(r-r0)) - exp(-a(r-r0))) (attractive < 0 at
      // r > r0)
      let fmag = 2.0 * alpha * d_e * (em * em - em)
      let ux = dx / r
      let uy = dy / r
      let uz = dz / r
      forces[i][0] += fmag * ux
      forces[i][1] += fmag * uy
      forces[i][2] += fmag * uz
      forces[j][0] -= fmag * ux
      forces[j][1] -= fmag * uy
      forces[j][2] -= fmag * uz
    }
  }
  Some({ energy, forces, })
}

///|
/// Total energy of a single pair by the Lennard-Jones potential
/// (teaching helper for hand-verified anchors).
pub fn ase_lj_pair_energy(
  r : Double,
  epsilon~ : Double = 1.0,
  sigma~ : Double = 1.0,
) -> Double? {
  if r <= 0.0 {
    return None
  }
  let sr6 = @math.pow(sigma / r, 6.0)
  Some(4.0 * epsilon * (sr6 * sr6 - sr6))
}
