///|
/// Tests for the ASE teaching port (hand-computed anchors).

///|
test "ase_atoms_water_hand" {
  match
    @src.ase_atoms_new(["O", "H", "H"], [
      [0.0, 0.0, 0.0],
      [0.757, 0.586, 0.0],
      [-0.757, 0.586, 0.0],
    ]) {
    Some(atoms) => {
      assert_true(@src.ase_atoms_len(atoms) == 3)
      // total mass = 15.9994 + 2 * 1.00794
      assert_true(
        (@src.ase_atoms_get_total_mass(atoms) - 18.01528).abs() < 1.0e-4,
      )
      // COM: x cancels by symmetry; y = 2*1.00794*0.586 / 18.01528
      let com = @src.ase_atoms_get_center_of_mass(atoms)
      let ey = 2.0 * 1.00794 * 0.586 / 18.01528
      assert_true((com[0] - 0.0).abs() < 1.0e-9)
      assert_true((com[1] - ey).abs() < 1.0e-9)
      assert_true(com[2].abs() < 1.0e-9)
      // min distance O-H
      match @src.ase_atoms_min_distance(atoms) {
        Some((d, _i, _j)) => {
          // O-H bond: sqrt(0.757^2 + 0.586^2) = 0.9575...
          let eb = @math.pow(0.757 * 0.757 + 0.586 * 0.586, 0.5)
          assert_true((d - eb).abs() < 1.0e-9)
        }
        None => assert_true(false)
      }
    }
    None => assert_true(false)
  }
  // unknown symbol rejected
  match @src.ase_atoms_new(["Xx"], [[0.0, 0.0, 0.0]]) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

///|
test "ase_lennard_jones_hand" {
  // pair at r = sigma: E = 4 [(1)^12 - (1)^6] = 0
  match @src.ase_lj_pair_energy(1.0) {
    Some(e) => assert_true(e.abs() < 1.0e-12)
    None => assert_true(false)
  }
  // pair at r = 1.1: (1/1.1)^6 = 0.564474, E = 4 (0.564474^2 - 0.564474)
  match @src.ase_lj_pair_energy(1.1) {
    Some(e) => {
      let sr6 = @math.pow(1.0 / 1.1, 6.0)
      assert_true((e - 4.0 * (sr6 * sr6 - sr6)).abs() < 1.0e-12)
    }
    None => assert_true(false)
  }
  // two atoms at r = 1.5: E = 4[(2/3)^12 - (2/3)^6] = -0.32036
  match @src.ase_atoms_new(["Ar", "Ar"], [[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]]) {
    Some(atoms) =>
      match @src.ase_lennard_jones(atoms) {
        Some(r) => {
          let sr6 = @math.pow(1.0 / 1.5, 6.0)
          let expect = 4.0 * (sr6 * sr6 - sr6)
          assert_true((r.energy - expect).abs() < 1.0e-12)
          // forces: F0_x = 24(2 sr12 - sr6)(x0-x1)/r^2; attractive side
          // (r > r_min) so the value flips sign against the radial
          // magnitude and points toward atom 1
          let fx = 24.0 * (2.0 * sr6 * sr6 - sr6) * (0.0 - 1.5) / (1.5 * 1.5)
          assert_true((r.forces[0][0] - fx).abs() < 1.0e-12)
          assert_true((r.forces[1][0] + fx).abs() < 1.0e-12)
          assert_true(r.forces[0][1].abs() < 1.0e-12)
        }
        None => assert_true(false)
      }
    None => assert_true(false)
  }
}

///|
test "ase_morse_minimum_at_r0" {
  // the Morse minimum sits exactly at r0 = 1.27 (E = -D_e per pair)
  match @src.ase_atoms_new(["H", "H"], [[0.0, 0.0, 0.0], [1.27, 0.0, 0.0]]) {
    Some(atoms) =>
      match @src.ase_morse(atoms, d_e=5.0, alpha=1.36, r0=1.27) {
        Some(r) => {
          assert_true((r.energy - -5.0).abs() < 1.0e-9)
          // at the minimum the force vanishes
          assert_true(r.forces[0][0].abs() < 1.0e-9)
        }
        None => assert_true(false)
      }
    None => assert_true(false)
  }
}

///|
test "ase_bfgs_and_fire_quadratic" {
  // f = |x|^2 / 2, grad = x: both optimizers converge to 0
  let grad = fn(x : Array[Double]) -> Array[Double] {
    let out = []
    for v in x {
      out.push(v)
    }
    out
  }
  match @src.ase_bfgs([3.0, -2.0], grad, fmax_tol=0.01) {
    Some(x) => {
      assert_true((x[0] - 0.0).abs() < 0.01)
      assert_true((x[1] - 0.0).abs() < 0.01)
    }
    None => assert_true(false)
  }
  match @src.ase_fire([3.0, -2.0], grad, fmax_tol=0.05, max_iter=2000) {
    Some(x) => {
      assert_true((x[0] - 0.0).abs() < 0.05)
      assert_true((x[1] - 0.0).abs() < 0.05)
    }
    None => assert_true(false)
  }
}

///|
test "ase_neb_image_force_hand" {
  // three collinear images at 0, 1, 2 along x; gradient g = (0, 0) there
  // (flat potential): the spring force must vanish since |d2| == |d1|
  let prev = [0.0]
  let img = [1.0]
  let next = [2.0]
  let grad = fn(_x : Array[Double]) -> Array[Double] { [0.0] }
  match @src.ase_neb_image_force(prev, img, next, grad, k=0.1) {
    Some(f) => assert_true(f[0].abs() < 1.0e-12)
    None => assert_true(false)
  }
  // shifted middle image at 1.5: l2 = 0.5 < l1 = 1.5 -> spring force
  // pulls forward: k (l2 - l1) tau = 0.1 (0.5 - 1.5) * 1 = -0.1
  let img2 = [1.5]
  match @src.ase_neb_image_force(prev, img2, next, grad, k=0.1) {
    Some(f) => assert_true((f[0] - -0.1).abs() < 1.0e-9)
    None => assert_true(false)
  }
}

///|
test "ase_neb_relax_double_well" {
  // 1-D double well V(x) = (x^2 - 1)^2 / 4 with V'(x) = x^3 - x;
  // images from -1 to 1 must place the middle near the saddle at 0
  let grad = fn(x : Array[Double]) -> Array[Double] {
    let v = x[0]
    [v * v * v - v]
  }
  match
    @src.ase_neb_relax(
      [[-1.0], [-0.5], [0.5], [1.0]],
      grad,
      k=0.5,
      climbing=true,
      max_iter=500,
      step=0.02,
    ) {
    Some(imgs) => {
      // the climbing middle image sits near the saddle x = 0
      let mid = imgs[1][0]
      assert_true(mid.abs() < 0.5)
      // the endpoints stay fixed
      assert_true((imgs[0][0] - -1.0).abs() < 1.0e-12)
      assert_true((imgs[imgs.length() - 1][0] - 1.0).abs() < 1.0e-12)
    }
    None => assert_true(false)
  }
}
