// ase_md.mbt - ASE MD alignment (`ase.md`, teaching port).
//
// Official semantics verified against upstream source on 2026-12-21
// (gitlab.com/ase/ase master, ase/md/*.py):
//
// - md.py `MolecularDynamics`: dt, momenta default to zeros, run(steps)
//   loop, get_time() = nsteps * dt.
// - verlet.py `VelocityVerlet.step`: half-step kick `p += 0.5*dt*f`,
//   drift `x += dt*p/m`, force re-evaluation, second half-step kick.
// - langevin.py `Langevin.step` (Bussi–Parrinello propagator, Eq. 23):
//   precomputed c1 = dt/2 - dt^2*fr/8, c2 = dt*fr/2 - dt^2*fr^2/8,
//   c3 = sqrt(dt)*sigma/2 - dt^1.5*fr*sigma/8, c5 = dt^1.5*sigma/(2*sqrt 3),
//   c4 = fr/2*c5 with sigma = sqrt(2*kB*T*fr/m); two half-step velocity
//   updates `v += c1*f/m - c2*v + rnd_vel`, full position step
//   `x += dt*v + rnd_pos` with rnd_pos = c5*eta, rnd_vel = c3*xi - c4*eta;
//   fixcm=True subtracts the COM parts and rescales by sqrt(n/(n-1))
//   (officially deprecated since 3.28.0 but still the default, semantics
//   kept verbatim).
// - nvtberendsen.py `NVTBerendsen.step`: Berendsen velocity rescaling
//   scl = sqrt(1 + (T/Tnow - 1)*dt/taut) clamped to [0.9, 1.1], then one
//   velocity-Verlet step with the COM momentum removed (fixcm default).
// - velocitydistribution.py: `thermalize_momenta` (momenta = xi *
//   sqrt(m*kB*T), optional exact rescale via `force_temperature`),
//   `force_temperature` (momenta *= sqrt(T_target/T_now), 0 K origin
//   guard), `Stationary` (subtract COM velocity v0 = sum(p)/sum(m),
//   optional temperature restoration). MaxwellBoltzmannDistribution is
//   deprecated upstream in favour of thermalize_momenta and is not ported;
//   ZeroRotation (moments of inertia) is out of scope.
//
// Unit convention: momenta in amu*Angstrom/(teaching time unit), forces in
// eV/Angstrom (as produced by `ase_lennard_jones`/`ase_morse`), kB in eV/K
// as in the official `units.kB`, so `dt` and `friction` live in teaching
// time units — the step formulas are unit-independent and match the
// official structure exactly.

///|
/// Boltzmann constant in eV/K (official `ase.units.kB`).
pub fn ase_md_kB() -> Double {
  0.00008617333262
}

///|
/// Molecular-dynamics state (official `MolecularDynamics` data layer over
/// the teaching `AseAtoms`: positions mutated in place, momenta carried
/// beside the atoms since the teaching container has no momenta slot).
pub(all) struct AseMdState {
  atoms : AseAtoms
  momenta : Array[Array[Double]]
  dt : Double
  mut nsteps : Int32
}

///|
/// New MD state (official `MolecularDynamics.__init__`: missing momenta
/// become zeros; an empty atoms object is rejected).
pub fn ase_md_state_new(
  atoms : AseAtoms,
  dt : Double,
  momenta~ : Array[Array[Double]] = [],
) -> AseMdState? {
  let n = ase_atoms_len(atoms)
  if n == 0 {
    return None
  }
  let p : Array[Array[Double]] = Array(capacity=n)
  if momenta.length() == n {
    for row in momenta {
      if row.length() != 3 {
        return None
      }
      p.push(row.copy())
    }
  } else {
    for _i = 0; _i < n; _i = _i + 1 {
      p.push(Array::make(3, 0.0))
    }
  }
  Some({ atoms, momenta: p, dt, nsteps: 0, })
}

///|
/// Force callback type alias used by every integrator (the teaching
/// equivalent of `atoms.get_forces(md=True)`).
pub type AseMdForces = (AseAtoms) -> Array[Array[Double]]

///|
/// Kinetic energy in eV (official `Atoms.get_kinetic_energy`:
/// 0.5 * sum p^2 / m over all components).
pub fn ase_md_kinetic_energy(
  momenta : Array[Array[Double]],
  masses : Array[Double],
) -> Double {
  let mut ekin = 0.0
  let n = if momenta.length() < masses.length() {
    momenta.length()
  } else {
    masses.length()
  }
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      ekin += momenta[i][j] * momenta[i][j] / masses[i]
    }
  }
  0.5 * ekin
}

///|
/// Instantaneous temperature in K (official `Atoms.get_temperature`:
/// T = 2 E_kin / (3 N kB)).
pub fn ase_md_temperature(
  momenta : Array[Array[Double]],
  masses : Array[Double],
) -> Double {
  let dof = (3 * masses.length()).to_double()
  2.0 * ase_md_kinetic_energy(momenta, masses) / (dof * ase_md_kB())
}

///|
/// Force the temperature to an exact value (official `force_temperature`):
/// momenta *= sqrt(T_target / T_now); scaling up from a exactly-zero-K
/// system is rejected (official RuntimeError -> None).
pub fn ase_md_force_temperature(
  momenta : Array[Array[Double]],
  masses : Array[Double],
  temperature_K : Double,
) -> Array[Array[Double]]? {
  let t_now = ase_md_temperature(momenta, masses)
  if t_now < 1.0e-12 && temperature_K > 0.0 {
    return None
  }
  let scale = if temperature_K > 0.0 { temperature_K / t_now } else { 0.0 }
  let s = @math.pow(scale, 0.5)
  for row in momenta {
    for j = 0; j < 3; j = j + 1 {
      row[j] *= s
    }
  }
  Some(momenta)
}

///|
/// Uniform draw for the teaching MD RNG: xorshift32 state advance plus a
/// splitmix32 finalizer (the Box-Muller pair in `ase_md_normal` needs two
/// independent uniforms; a raw affine stream would correlate them and skew
/// the Langevin thermostat, same pitfall the scanpy datasets port hit).
fn ase_md_next(state : UInt32) -> (UInt32, Double) {
  let mut x = state
  x = x ^ (x << 13)
  x = x ^ (x >> 17)
  x = x ^ (x << 5)
  let mut z = x + 0x9e3779b9
  z = z ^ (z >> 16)
  z = z * 0x21f0aaad
  z = z ^ (z >> 15)
  z = z * 0x735a2d97
  z = z ^ (z >> 15)
  (x, z.to_double() / 4294967296.0)
}

///|
/// Standard-normal draw (Box-Muller over two independent mixer-uniforms).
fn ase_md_normal(state : UInt32) -> (UInt32, Double) {
  let (s1, u1) = ase_md_next(state)
  let u1c = if u1 <= 0.0 { 0.5 } else { u1 }
  let (s2, u2) = ase_md_next(s1)
  let z = (-2.0 * @math.ln(u1c)).sqrt() * @math.cos(6.283185307179586 * u2)
  (s2, z)
}

///|
/// Maxwell-Boltzmann momenta draw (official `thermalize_momenta` +
/// `_maxwellboltzmanndistribution`: momenta = xi * sqrt(m * kB * T), xi ~
/// N(0,1) per component). Deterministic under a fixed `seed`. With
/// `exact_temperature=true` the momenta are afterwards rescaled to exactly
/// 3/2 N kB T (official `force_temperature` post-step).
pub fn ase_md_thermalize_momenta(
  atoms : AseAtoms,
  temperature_K : Double,
  exact_temperature~ : Bool = false,
  seed~ : Int32 = 0,
) -> Array[Array[Double]]? {
  let n = ase_atoms_len(atoms)
  if n == 0 {
    return None
  }
  let temp = ase_md_kB() * temperature_K
  let momenta : Array[Array[Double]] = Array(capacity=n)
  let mut rng = seed.reinterpret_as_uint() | 1
  for i = 0; i < n; i = i + 1 {
    let row = Array::make(3, 0.0)
    let std = @math.pow(atoms.masses[i] * temp, 0.5)
    for j = 0; j < 3; j = j + 1 {
      let (s, xi) = ase_md_normal(rng)
      rng = s
      row[j] = xi * std
    }
    momenta.push(row)
  }
  if exact_temperature {
    match ase_md_force_temperature(momenta, atoms.masses, temperature_K) {
      Some(p) => Some(p)
      None => None
    }
  } else {
    Some(momenta)
  }
}

///|
/// Stationary (official `ase.md.velocitydistribution.Stationary`):
/// subtract the center-of-mass *velocity* v0 = sum(p)/sum(m) from every
/// atom (`p -= v0*m`, a constant velocity — not momentum — correction);
/// with `preserve_temperature=true` the momenta are then rescaled back to
/// the pre-correction temperature.
pub fn ase_md_stationary(
  momenta : Array[Array[Double]],
  masses : Array[Double],
  preserve_temperature~ : Bool = true,
) -> Array[Array[Double]]? {
  let n = if momenta.length() < masses.length() {
    momenta.length()
  } else {
    masses.length()
  }
  if n == 0 {
    return None
  }
  let temp0 = ase_md_temperature(momenta, masses)
  let mut mtot = 0.0
  let v0 = Array::make(3, 0.0)
  for i = 0; i < n; i = i + 1 {
    mtot += masses[i]
    for j = 0; j < 3; j = j + 1 {
      v0[j] += momenta[i][j]
    }
  }
  for j = 0; j < 3; j = j + 1 {
    v0[j] /= mtot
  }
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      momenta[i][j] -= v0[j] * masses[i]
    }
  }
  if preserve_temperature {
    match ase_md_force_temperature(momenta, masses, temp0) {
      Some(p) => Some(p)
      None => None
    }
  } else {
    Some(momenta)
  }
}

///|
/// One velocity-Verlet step (official `VelocityVerlet.step`): half-step
/// kick, full drift, force re-evaluation, second half-step kick; the
/// updated forces are returned and `nsteps` advances.
pub fn ase_md_velocity_verlet_step(
  state : AseMdState,
  forces : AseMdForces,
) -> Array[Array[Double]] {
  let n = ase_atoms_len(state.atoms)
  let f0 = forces(state.atoms)
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      state.momenta[i][j] += 0.5 * state.dt * f0[i][j]
      state.atoms.positions[i][j] += state.dt *
        state.momenta[i][j] /
        state.atoms.masses[i]
    }
  }
  let f1 = forces(state.atoms)
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      state.momenta[i][j] += 0.5 * state.dt * f1[i][j]
    }
  }
  state.nsteps += 1
  f1
}

///|
/// Run `steps` velocity-Verlet steps (official `MolecularDynamics.run`).
pub fn ase_md_velocity_verlet_run(
  state : AseMdState,
  steps : Int32,
  forces : AseMdForces,
) -> Unit {
  for _s = 0; _s < steps; _s = _s + 1 {
    ignore(ase_md_velocity_verlet_step(state, forces))
  }
}

///|
/// Simulation time (official `MolecularDynamics.get_time`).
pub fn ase_md_get_time(state : AseMdState) -> Double {
  state.nsteps.to_double() * state.dt
}

///|
/// Langevin thermostat configuration (official `Langevin` ctor state).
/// `friction` is in inverse teaching time units; `fixcm=true` keeps the
/// official (deprecated) center-of-mass correction verbatim.
pub(all) struct AseMdLangevin {
  temperature_K : Double
  friction : Double
  fixcm : Bool
  mut rng_state : UInt32
}

///|
/// New Langevin config (official default rng = numpy.random is replaced by
/// the deterministic teaching generator, seeded from `seed`).
pub fn ase_md_langevin_new(
  temperature_K : Double,
  friction : Double,
  fixcm~ : Bool = true,
  seed~ : Int32 = 0,
) -> AseMdLangevin {
  { temperature_K, friction, fixcm, rng_state: seed.reinterpret_as_uint() | 1, }
}

///|
/// One Langevin step (official `Langevin.step`, Bussi–Parrinello Eq. 23
/// propagator with the c1..c5 coefficients from `updatevars`): the random
/// position/momentum increments rnd_pos = c5*eta and rnd_vel = c3*xi -
/// c4*eta are shared by both half-steps, exactly as upstream.
pub fn ase_md_langevin_step(
  state : AseMdState,
  lgv : AseMdLangevin,
  forces : AseMdForces,
) -> Array[Array[Double]] {
  let n = ase_atoms_len(state.atoms)
  let dt = state.dt
  let temp = ase_md_kB() * lgv.temperature_K
  let fr = lgv.friction
  // official updatevars(): sigma = sqrt(2*T*fr/m) per atom
  let sigma = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    sigma[i] = @math.pow(2.0 * temp * fr / state.atoms.masses[i], 0.5)
  }
  let c1 = dt / 2.0 - dt * dt * fr / 8.0
  let c2 = dt * fr / 2.0 - dt * dt * fr * fr / 8.0
  let dt32 = @math.pow(dt, 1.5)
  let c3 = Array::make(n, 0.0)
  let c5 = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    c3[i] = @math.pow(dt, 0.5) * sigma[i] / 2.0 - dt32 * fr * sigma[i] / 8.0
    c5[i] = dt32 * sigma[i] / (2.0 * @math.pow(3.0, 0.5))
  }
  // draw xi and eta for all atoms (official draws (n, 3) standard normals)
  let xi : Array[Array[Double]] = Array(capacity=n)
  let eta : Array[Array[Double]] = Array(capacity=n)
  for _i = 0; _i < n; _i = _i + 1 {
    let rx = Array::make(3, 0.0)
    let re = Array::make(3, 0.0)
    for j = 0; j < 3; j = j + 1 {
      let (s1, a) = ase_md_normal(lgv.rng_state)
      lgv.rng_state = s1
      let (s2, b) = ase_md_normal(lgv.rng_state)
      lgv.rng_state = s2
      rx[j] = a
      re[j] = b
    }
    xi.push(rx)
    eta.push(re)
  }
  let rnd_pos : Array[Array[Double]] = Array(capacity=n)
  let rnd_vel : Array[Array[Double]] = Array(capacity=n)
  for i = 0; i < n; i = i + 1 {
    let rp = Array::make(3, 0.0)
    let rv = Array::make(3, 0.0)
    for j = 0; j < 3; j = j + 1 {
      rp[j] = c5[i] * eta[i][j]
      rv[j] = c3[i] * xi[i][j] - fr / 2.0 * c5[i] * eta[i][j]
    }
    rnd_pos.push(rp)
    rnd_vel.push(rv)
  }
  if lgv.fixcm && n > 1 {
    // official fixcom correction: subtract the COM parts and rescale by
    // sqrt(n/(n-1)) so the temperature perturbation is compensated
    let factor = @math.pow(n.to_double() / (n.to_double() - 1.0), 0.5)
    for j = 0; j < 3; j = j + 1 {
      let mut sp = 0.0
      let mut sv = 0.0
      let mut msum = 0.0
      for i = 0; i < n; i = i + 1 {
        sp += rnd_pos[i][j]
        sv += rnd_vel[i][j] * state.atoms.masses[i]
        msum += state.atoms.masses[i]
      }
      sp /= n.to_double()
      sv /= msum * n.to_double()
      for i = 0; i < n; i = i + 1 {
        rnd_pos[i][j] = (rnd_pos[i][j] - sp) * factor
        rnd_vel[i][j] = (rnd_vel[i][j] - sv) * factor
      }
    }
  }
  let f0 = forces(state.atoms)
  // first half-step in the velocity
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      let v = state.momenta[i][j] / state.atoms.masses[i]
      let vnew = v +
        c1 * f0[i][j] / state.atoms.masses[i] -
        c2 * v +
        rnd_vel[i][j]
      state.momenta[i][j] = vnew * state.atoms.masses[i]
    }
  }
  // full step in positions: x += dt*v + rnd_pos (x_old saved for the
  // official post-drift velocity recomputation)
  let x_old : Array[Array[Double]] = Array(capacity=n)
  for i = 0; i < n; i = i + 1 {
    x_old.push(state.atoms.positions[i].copy())
  }
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      let v = state.momenta[i][j] / state.atoms.masses[i]
      state.atoms.positions[i][j] += dt * v + rnd_pos[i][j]
    }
  }
  // recalc velocities after the position step (official:
  // v = (x_new - x_old - rnd_pos) / dt — identical without RATTLE
  // constraints but kept for structural fidelity)
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      state.momenta[i][j] = (
          state.atoms.positions[i][j] - x_old[i][j] - rnd_pos[i][j]
        ) /
        dt *
        state.atoms.masses[i]
    }
  }
  let f1 = forces(state.atoms)
  // second half-step in the velocity
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      let v = state.momenta[i][j] / state.atoms.masses[i]
      let vnew = v +
        c1 * f1[i][j] / state.atoms.masses[i] -
        c2 * v +
        rnd_vel[i][j]
      state.momenta[i][j] = vnew * state.atoms.masses[i]
    }
  }
  state.nsteps += 1
  f1
}

///|
/// One Berendsen NVT step (official `NVTBerendsen.step`): velocity
/// rescaling toward the target temperature, then one velocity-Verlet step
/// with the COM momentum removed (fixcm default true).
pub fn ase_md_nvt_berendsen_step(
  state : AseMdState,
  temperature_K : Double,
  taut : Double,
  forces : AseMdForces,
  fixcm~ : Bool = true,
) -> Array[Array[Double]] {
  let n = ase_atoms_len(state.atoms)
  // official scale_velocities(): scl = sqrt(1 + (T/Tnow - 1)*dt/taut),
  // clamped to [0.9, 1.1]
  let t_now = ase_md_temperature(state.momenta, state.atoms.masses)
  let tautscl = state.dt / taut
  let mut scl = @math.pow(1.0 + (temperature_K / t_now - 1.0) * tautscl, 0.5)
  if scl > 1.1 {
    scl = 1.1
  }
  if scl < 0.9 {
    scl = 0.9
  }
  // official order: scale_velocities() runs before the force evaluation
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      state.momenta[i][j] *= scl
    }
  }
  let f0 = forces(state.atoms)
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      state.momenta[i][j] += 0.5 * state.dt * f0[i][j]
    }
  }
  if fixcm {
    // official: psum = p.sum(axis=0) / len(p) subtracted from every atom
    let psum = Array::make(3, 0.0)
    for i = 0; i < n; i = i + 1 {
      for j = 0; j < 3; j = j + 1 {
        psum[j] += state.momenta[i][j]
      }
    }
    for j = 0; j < 3; j = j + 1 {
      psum[j] /= n.to_double()
    }
    for i = 0; i < n; i = i + 1 {
      for j = 0; j < 3; j = j + 1 {
        state.momenta[i][j] -= psum[j]
      }
    }
  }
  // drift
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      state.atoms.positions[i][j] += state.dt *
        state.momenta[i][j] /
        state.atoms.masses[i]
    }
  }
  let f1 = forces(state.atoms)
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      state.momenta[i][j] += 0.5 * state.dt * f1[i][j]
    }
  }
  state.nsteps += 1
  f1
}
