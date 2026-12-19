///|
/// ASE optimizers alignment (`ase.optimize`, teaching port).
///
/// Official semantics (ASE 3.x doc-level alignment over a scalar energy
/// function with analytic gradients, using an objective f(x) over an n
/// vector — the teaching port optimizes a general objective so the same
/// optimizer body serves both molecular geometry relaxation and tests):
///
/// - `BFGS`: inverse-Hessian approximation H updates by the standard
///   rank-2 formula `H += s s^T / (s·y) - H y y^T H / (y·H y)` with
///   step `d = -H f`; convergence `fmax < fmax_tol` (official default
///   `fmax=0.02 eV/A`, `maxstep=0.2` per component).
/// - `FIRE` (Bitzek et al. 2006 PRL; official `ase.optimize.fire.FIRE`
///   defaults: `dt=0.1`, `maxstep=0.2`, `vmax=0.1`, `Nmin=5`, `Nmax=10`,
///   `finc=1.1`, `fdec=0.5`, `astart=0.1`, `fa=0.99`, `fexp=0.99`):
///   velocity-Verlet steps with power-based time-step growth and a
///   velocity aligned to the force direction once the power has been
///   positive for Nmin steps.
/// - L-BFGS is not repeated here (the repository already carries
///   `omm_minimize_lbfgs` and a full `swfdr_lbfgs.mbt` L-BFGS-B).

///|
/// FIRE optimizer (official defaults, teaching port). `grad(x)` returns
/// the gradient; the update is a damped molecular-dynamics-like walk in
/// the parameter vector with step caps. Returns the optimized x, or None
/// when it fails to converge within `max_iter`.
pub fn ase_fire(
  x0 : Array[Double],
  grad : (Array[Double]) -> Array[Double],
  dt~ : Double = 0.1,
  maxstep~ : Double = 0.2,
  vmax~ : Double = 0.1,
  n_min~ : Int32 = 5,
  finc~ : Double = 1.1,
  fexp~ : Double = 0.99,
  astart~ : Double = 0.1,
  fa~ : Double = 0.99,
  fmax_tol~ : Double = 0.02,
  max_iter~ : Int32 = 1000,
) -> Array[Double]? {
  let n = x0.length()
  if n == 0 {
    return None
  }
  let x = []
  for v in x0 {
    x.push(v)
  }
  let v = Array::make(n, 0.0)
  let mut dt_c = dt
  let mut a = astart
  let mut n_pos = 0
  for _it in 0..<max_iter {
    let f = grad(x)
    // fmax criterion: max |component|
    let mut fmax = 0.0
    for c in f {
      let ac = c.abs()
      if ac > fmax {
        fmax = ac
      }
    }
    if fmax < fmax_tol {
      return Some(x)
    }
    // power P = F . v with the force F = -grad
    let mut power = 0.0
    let mut fmaxg = 0.0
    let mut fnorm2 = 0.0
    for i in 0..<n {
      power += -f[i] * v[i]
      let ac = f[i].abs()
      if ac > fmaxg {
        fmaxg = ac
      }
      fnorm2 += f[i] * f[i]
    }
    let fnorm = @math.pow(fnorm2, 0.5)
    // scale dt with the gradient magnitude (official FIRE works on real
    // MD units; the teaching port normalizes the step scale by |f|)
    let scale = if fmaxg > 0.0 { dt_c / fmaxg } else { dt_c }
    // velocity update toward the force direction (-grad)
    for i in 0..<n {
      v[i] = v[i] * (1.0 - a) - a * f[i] * scale
    }
    // speed cap on |v| (official caps the vector norm, not components)
    let mut sp2 = 0.0
    for i in 0..<n {
      sp2 += v[i] * v[i]
    }
    let sp = @math.pow(sp2, 0.5)
    if sp > vmax {
      for i in 0..<n {
        v[i] = v[i] * vmax / sp
      }
    }
    if power >= 0.0 {
      // positive power: v aligned to the force after Nmin consecutive
      // steps
      n_pos += 1
      if n_pos > n_min {
        // project v onto the force direction preserving |v| (official
        // `v = |v| F / |F|`)
        let mut vnorm2 = 0.0
        for i in 0..<n {
          vnorm2 += v[i] * v[i]
        }
        let vnorm = @math.pow(vnorm2, 0.5)
        if fnorm > 0.0 {
          for i in 0..<n {
            v[i] = -vnorm * f[i] / fnorm
          }
        }
        dt_c = if dt_c * finc < vmax { dt_c * finc } else { vmax }
        a = a * fa
      }
    } else {
      // negative power: reset velocities, shrink the time step
      n_pos = 0
      for i in 0..<n {
        v[i] = 0.0
      }
      dt_c = dt_c * fexp
      a = astart
    }
    // position update with per-component step cap
    for i in 0..<n {
      let mut step = v[i] * dt_c
      if step > maxstep {
        step = maxstep
      } else if step < -maxstep {
        step = -maxstep
      }
      x[i] += step
    }
  }
  None
}

///|
/// BFGS optimizer (official `ase.optimize.bfgs.BFGS` semantics, teaching
/// port over dense vectors): rank-2 inverse-Hessian update with the
/// official per-component `maxstep=0.2` cap. Returns the optimized x, or
/// None when it fails to converge within `max_iter`.
pub fn ase_bfgs(
  x0 : Array[Double],
  grad : (Array[Double]) -> Array[Double],
  fmax_tol~ : Double = 0.02,
  maxstep~ : Double = 0.2,
  max_iter~ : Int32 = 200,
) -> Array[Double]? {
  let n = x0.length()
  if n == 0 {
    return None
  }
  let x = []
  for v in x0 {
    x.push(v)
  }
  let mut f = grad(x)
  // inverse Hessian starts at the identity
  let h = sq_mat(n, n, 0.0)
  for i in 0..<n {
    h[i][i] = 1.0
  }
  for _it in 0..<max_iter {
    let mut fmax = 0.0
    for c in f {
      let ac = c.abs()
      if ac > fmax {
        fmax = ac
      }
    }
    if fmax < fmax_tol {
      return Some(x)
    }
    // step d = -H f
    let d = Array::make(n, 0.0)
    for i in 0..<n {
      let mut s = 0.0
      for j in 0..<n {
        s += h[i][j] * f[j]
      }
      d[i] = -s
    }
    // per-component cap (official maxstep)
    let mut dmax = 0.0
    for c in d {
      let ac = c.abs()
      if ac > dmax {
        dmax = ac
      }
    }
    if dmax > maxstep {
      let sc = maxstep / dmax
      for i in 0..<n {
        d[i] = d[i] * sc
      }
    }
    // line search along d until the energy decreases (simple backtrack on
    // the gradient norm, official uses scipy line search; teaching level
    // uses a fixed-ratio backtracking with the gradient norm as proxy)
    let g0 = @math.pow(sq_mean2(f, f), 0.5)
    let mut alpha = 1.0
    let x_new = []
    for i in 0..<n {
      x_new.push(x[i] + alpha * d[i])
    }
    let f_new = grad(x_new)
    let mut g1 = @math.pow(sq_mean2(f_new, f_new), 0.5)
    let mut tries = 0
    while g1 > g0 && tries < 20 {
      alpha = alpha * 0.5
      for i in 0..<n {
        x_new[i] = x[i] + alpha * d[i]
      }
      let f2 = grad(x_new)
      g1 = @math.pow(sq_mean2(f2, f2), 0.5)
      tries += 1
    }
    let y = []
    for i in 0..<n {
      y.push(f_new[i] - f[i])
      x[i] = x_new[i]
    }
    let s = []
    for i in 0..<n {
      s.push(alpha * d[i])
    }
    // BFGS update: H += s s^T/(s·y) - H y y^T H/(y·H y)
    let mut sy = 0.0
    for i in 0..<n {
      sy += s[i] * y[i]
    }
    if sy.abs() < 1.0e-14 {
      // curvature breakdown: reset to the identity (documented teaching
      // fallback)
      for i in 0..<n {
        for j in 0..<n {
          h[i][j] = if i == j { 1.0 } else { 0.0 }
        }
      }
      f = f_new
      continue
    }
    let hy = Array::make(n, 0.0)
    let mut yhy = 0.0
    for i in 0..<n {
      let mut acc = 0.0
      for j in 0..<n {
        acc += h[i][j] * y[j]
      }
      hy[i] = acc
      yhy += y[i] * acc
    }
    if yhy.abs() < 1.0e-14 {
      for i in 0..<n {
        for j in 0..<n {
          h[i][j] = if i == j { 1.0 } else { 0.0 }
        }
      }
      f = f_new
      continue
    }
    for i in 0..<n {
      for j in 0..<n {
        h[i][j] += s[i] * s[j] / sy - hy[i] * hy[j] / yhy
      }
    }
    f = f_new
  }
  None
}
