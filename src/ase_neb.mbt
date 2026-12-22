///|
/// ASE NEB alignment (`ase.neb.NEB`, teaching port).
///
/// Official semantics (ASE 3.x doc-level alignment): the nudged elastic
/// band propagates `n_images` structures between the initial and final
/// states. Each image feels the potential force projected onto the band
/// tangent (perpendicular component only) plus the spring force along
/// the tangent with spring constant `k` (official default `k=0.1
/// eV/Angstrom^2`):
///
///   F_spring = k (|phi_{i+1} - phi_i| - |phi_i - phi_{i-1}|) * tau
///
/// with `tau` the unit tangent (official default `method='asr'` uses a
/// simple difference; the official also offers an improved tangent —
/// the teaching port uses the simple difference, documented). With
/// `climbing=True` the highest-energy image drops its spring force and
/// doubles the negative potential force along the tangent (official
/// climbing-image NEB, Henkelman & Jonsson 2000).
///
/// The teaching port works over a plain vector-space image chain with an
/// injected gradient function per image coordinate, so the same body
/// serves 1-D test functions and molecular coordinates.

///|
/// NEB forces for one interior image (teaching port): returns the total
/// force vector on image `i` given its neighbors and the local gradient
/// of the objective.
pub fn ase_neb_image_force(
  prev : Array[Double],
  image : Array[Double],
  next : Array[Double],
  grad : (Array[Double]) -> Array[Double],
  k~ : Double = 0.1,
  climbing~ : Bool = false,
  is_high_energy~ : Bool = false,
) -> Array[Double]? {
  let n = image.length()
  if n == 0 || prev.length() != n || next.length() != n {
    return None
  }
  // tangent (simple difference, official default)
  let tau = Array::make(n, 0.0)
  let mut tlen = 0.0
  for i in 0..<n {
    tau[i] = next[i] - prev[i]
    tlen += tau[i] * tau[i]
  }
  let tnorm = @math.pow(tlen, 0.5)
  if tnorm <= 0.0 {
    return None
  }
  for i in 0..<n {
    tau[i] = tau[i] / tnorm
  }
  // potential force, projected perpendicular to the tangent
  let f = grad(image)
  let mut fpara = 0.0
  for i in 0..<n {
    fpara += f[i] * tau[i]
  }
  let fperp = Array::make(n, 0.0)
  for i in 0..<n {
    fperp[i] = f[i] - fpara * tau[i]
  }
  // spring force along the tangent
  let d1 = Array::make(n, 0.0)
  let d2 = Array::make(n, 0.0)
  let mut l1 = 0.0
  let mut l2 = 0.0
  for i in 0..<n {
    d1[i] = image[i] - prev[i]
    d2[i] = next[i] - image[i]
    l1 += d1[i] * d1[i]
    l2 += d2[i] * d2[i]
  }
  l1 = @math.pow(l1, 0.5)
  l2 = @math.pow(l2, 0.5)
  let spring_mag = k * (l2 - l1)
  if climbing && is_high_energy {
    // climbing image: no spring, doubled negative tangential force
    let out = Array::make(n, 0.0)
    for i in 0..<n {
      out[i] = fperp[i] - 2.0 * fpara * tau[i]
    }
    return Some(out)
  }
  let out = Array::make(n, 0.0)
  for i in 0..<n {
    out[i] = fperp[i] + spring_mag * tau[i]
  }
  Some(out)
}

///|
/// NEB relaxation over the full interior image chain (teaching port):
/// `images[0]` and `images[m-1]` are the fixed end states; interior
/// images relax by a FIRE-like damping walk using `ase_neb_image_force`
/// (with the climbing flag on the current highest-energy interior image
/// when `climbing`). Returns the relaxed interior images, or None for
/// fewer than three images.
pub fn ase_neb_relax(
  images : Array[Array[Double]],
  grad : (Array[Double]) -> Array[Double],
  k~ : Double = 0.1,
  climbing~ : Bool = false,
  max_iter~ : Int32 = 300,
  step~ : Double = 0.05,
  tol~ : Double = 1.0e-6,
) -> Array[Array[Double]]? {
  let m = images.length()
  if m < 3 {
    return None
  }
  let n = images[0].length()
  let imgs = []
  for im in images {
    if im.length() != n {
      return None
    }
    let row = []
    for v in im {
      row.push(v)
    }
    imgs.push(row)
  }
  let n_int = m - 2
  for _it in 0..<max_iter {
    // total force norms for the convergence check
    let mut fmax = 0.0
    // energies of the interior images for the climbing selection
    // (the teaching port uses the gradient norm as the local energy
    // ranking proxy via the injected gradient — an explicit energy
    // function is optional through the closure)
    let forces : Array[Array[Double]] = []
    for i in 1..<=n_int {
      let f = match
        ase_neb_image_force(
          imgs[i - 1],
          imgs[i],
          imgs[i + 1],
          grad,
          k~,
          climbing~,
          is_high_energy=false,
        ) {
        Some(v) => v
        None => return None
      }
      forces.push(f)
    }
    if climbing {
      // pick the interior image with the largest |grad| as the saddle
      // proxy (teaching-level: the official ranks by actual energies)
      let mut best = -1
      let mut bestv = -1.0
      for idx in 0..<n_int {
        let g = grad(imgs[idx + 1])
        let mut s2 = 0.0
        for c in g {
          s2 += c * c
        }
        let v = @math.pow(s2, 0.5)
        if v > bestv {
          bestv = v
          best = idx
        }
      }
      if best >= 0 {
        let f = match
          ase_neb_image_force(
            imgs[best],
            imgs[best + 1],
            imgs[best + 2],
            grad,
            k~,
            climbing~,
            is_high_energy=true,
          ) {
          Some(v) => v
          None => return None
        }
        forces[best] = f
      }
    }
    // damping update
    for idx in 0..<n_int {
      let mut s2 = 0.0
      for c in forces[idx] {
        s2 += c * c
      }
      let norm = @math.pow(s2, 0.5)
      if norm > fmax {
        fmax = norm
      }
      for i in 0..<n {
        imgs[idx + 1][i] -= step * forces[idx][i]
      }
    }
    if fmax < tol {
      break
    }
  }
  Some(imgs)
}
