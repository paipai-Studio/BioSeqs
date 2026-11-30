///|
test "detect_molecules_water" {
  // Two water molecules far apart
  let atoms : Array[@src.Atom] = [
    @src.Atom::new(
      name="O",
      coord=@src.Vector3::new(0.0, 0.0, 0.0),
      resname="HOH",
      element="O",
    ),
    @src.Atom::new(
      name="H1",
      coord=@src.Vector3::new(0.9, 0.0, 0.0),
      resname="HOH",
      element="H",
    ),
    @src.Atom::new(
      name="H2",
      coord=@src.Vector3::new(0.0, 0.9, 0.0),
      resname="HOH",
      element="H",
    ),
    @src.Atom::new(
      name="O",
      coord=@src.Vector3::new(20.0, 20.0, 20.0),
      resname="HOH",
      element="O",
    ),
    @src.Atom::new(
      name="H1",
      coord=@src.Vector3::new(20.9, 20.0, 20.0),
      resname="HOH",
      element="H",
    ),
    @src.Atom::new(
      name="H2",
      coord=@src.Vector3::new(20.0, 20.9, 20.0),
      resname="HOH",
      element="H",
    ),
  ]
  let mols = @src.detect_molecules(atoms)
  assert_eq(mols.length(), 2)
  // Largest molecule first
  assert_true(mols[0].n_atoms >= 3)
}

///|
test "detect_molecules_single_bonded" {
  // Two bonded carbons
  let atoms : Array[@src.Atom] = [
    @src.Atom::new(
      name="C1",
      coord=@src.Vector3::new(0.0, 0.0, 0.0),
      resname="LIG",
      element="C",
    ),
    @src.Atom::new(
      name="C2",
      coord=@src.Vector3::new(1.5, 0.0, 0.0),
      resname="LIG",
      element="C",
    ),
  ]
  let mols = @src.detect_molecules(atoms)
  assert_eq(mols.length(), 1)
  assert_eq(mols[0].n_atoms, 2)
}

///|
test "rdf_basic" {
  // Simple cubic lattice of atoms
  let atoms : Array[@src.Atom] = Array(capacity=27)
  for i = 0; i < 3; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      for k = 0; k < 3; k = k + 1 {
        atoms.push(
          @src.Atom::new(
            name="C",
            coord=@src.Vector3::new(
              i.to_double() * 3.0,
              j.to_double() * 3.0,
              k.to_double() * 3.0,
            ),
            resname="C",
            element="C",
          ),
        )
      }
    }
  }
  let result = @src.compute_rdf(atoms, r_max=10.0, n_bins=50)
  assert_eq(result.n_bins, 50)
  assert_eq(result.r.length(), 50)
  assert_eq(result.g_r.length(), 50)
  // First bin should be 0 (no atoms at r≈0.1)
  assert_true(result.g_r[0] == 0.0)
  // Some bin should have non-zero g(r) (at r≈3.0 Å)
  let mut found_nonzero = false
  for b = 0; b < 50; b = b + 1 {
    if result.g_r[b] > 0.0 {
      found_nonzero = true
    }
  }
  assert_true(found_nonzero)
}

///|
test "rdf_cell_list_matches_bruteforce" {
  let coords : Array[Array[Double]] = [
    [0.0, 0.0, 0.0],
    [1.0, 0.5, 0.0],
    [2.5, 1.0, 0.5],
    [4.0, 0.0, 1.0],
    [5.5, 2.0, 0.0],
    [7.0, 1.0, 2.0],
    [0.0, 4.0, 0.0],
    [3.0, 4.0, 1.0],
    [6.0, 4.5, 0.5],
    [2.0, 6.0, 2.0],
  ]
  let atoms : Array[@src.Atom] = Array(capacity=coords.length())
  for c in coords {
    atoms.push(
      @src.Atom::new(
        name="C",
        coord=@src.Vector3::new(c[0], c[1], c[2]),
        resname="C",
        element="C",
      ),
    )
  }
  let r_max = 8.0
  let n_bins = 16
  let result = @src.compute_rdf(atoms, r_max~, n_bins~)
  let dr = r_max / n_bins.to_double()
  let counts : Array[Int32] = Array::make(n_bins, 0)
  let n = atoms.length()
  for i = 0; i < n; i = i + 1 {
    for j = i + 1; j < n; j = j + 1 {
      let dist = atoms[i].coord.distance(atoms[j].coord)
      if dist < r_max {
        let bin_idx = (dist / dr).to_int()
        if bin_idx >= 0 && bin_idx < n_bins {
          counts[bin_idx] = counts[bin_idx] + 2
        }
      }
    }
  }
  let mut min_x = coords[0][0]
  let mut max_x = coords[0][0]
  let mut min_y = coords[0][1]
  let mut max_y = coords[0][1]
  let mut min_z = coords[0][2]
  let mut max_z = coords[0][2]
  for c in coords {
    if c[0] < min_x {
      min_x = c[0]
    }
    if c[0] > max_x {
      max_x = c[0]
    }
    if c[1] < min_y {
      min_y = c[1]
    }
    if c[1] > max_y {
      max_y = c[1]
    }
    if c[2] < min_z {
      min_z = c[2]
    }
    if c[2] > max_z {
      max_z = c[2]
    }
  }
  let volume = (max_x - min_x + 2.0) *
    (max_y - min_y + 2.0) *
    (max_z - min_z + 2.0)
  let density = n.to_double() / volume
  for b = 0; b < n_bins; b = b + 1 {
    let r = (b.to_double() + 0.5) * dr
    let shell_vol = 4.0 * 3.141592653589793 * r * r * dr
    let expected = density * shell_vol * n.to_double()
    let want = if expected > 0.0 {
      counts[b].to_double() / expected
    } else {
      0.0
    }
    assert_true(@moonbit.assert_num_close(result.g_r[b], want, 1.0e-12))
  }
}

///|
test "residue_atom_density_matches_direct_scan" {
  let coords : Array[@src.Vector3] = [
    @src.Vector3::new(0.0, 0.0, 0.0),
    @src.Vector3::new(1.0, 0.0, 0.0),
    @src.Vector3::new(0.0, 1.0, 0.0),
    @src.Vector3::new(2.0, 2.0, 0.0),
    @src.Vector3::new(5.0, 0.0, 0.0),
    @src.Vector3::new(9.0, 9.0, 9.0),
  ]
  let centers : Array[@src.Vector3] = [
    @src.Vector3::new(0.0, 0.0, 0.0),
    @src.Vector3::new(2.0, 2.0, 0.0),
    @src.Vector3::new(4.0, 0.0, 0.0),
  ]
  let radius = 4.0
  let fast = @src.residue_atom_density(centers, coords, radius~)
  for i = 0; i < centers.length(); i = i + 1 {
    let slow = @src.local_atom_density(centers[i], coords, radius)
    assert_true(@moonbit.assert_num_close(fast[i].1, slow, 1.0e-12))
  }
  let zero = @src.residue_atom_density(centers, coords, radius=0.0)
  for i = 0; i < zero.length(); i = i + 1 {
    assert_eq(zero[i].1, 0.0)
  }
}

///|
test "rdf_pbc_cells_match_bruteforce" {
  let coords : Array[Array[Double]] = [
    [0.0, 0.0, 0.0],
    [1.0, 0.5, 0.0],
    [2.5, 1.0, 0.5],
    [4.0, 0.0, 1.0],
    [5.5, 2.0, 0.0],
    [7.0, 1.0, 2.0],
    [9.0, 4.0, 0.0],
    [3.0, 8.0, 1.0],
    [6.0, 9.5, 0.5],
    [2.0, 6.0, 9.0],
  ]
  let atoms : Array[@src.Atom] = Array(capacity=coords.length())
  for c in coords {
    atoms.push(
      @src.Atom::new(
        name="C",
        coord=@src.Vector3::new(c[0], c[1], c[2]),
        resname="C",
        element="C",
      ),
    )
  }
  let box : Array[Double] = [10.0, 10.0, 10.0]
  let r_max = 8.0
  let n_bins = 16
  let result = @src.compute_rdf(atoms, r_max~, n_bins~, box_size=Some(box))
  let dr = r_max / n_bins.to_double()
  let counts : Array[Int32] = Array::make(n_bins, 0)
  let n = atoms.length()
  for i = 0; i < n; i = i + 1 {
    for j = i + 1; j < n; j = j + 1 {
      let dx = atoms[i].coord.x - atoms[j].coord.x
      let dy = atoms[i].coord.y - atoms[j].coord.y
      let dz = atoms[i].coord.z - atoms[j].coord.z
      let mx = dx - box[0] * (dx / box[0]).round()
      let my = dy - box[1] * (dy / box[1]).round()
      let mz = dz - box[2] * (dz / box[2]).round()
      let dist = (mx * mx + my * my + mz * mz).sqrt()
      if dist < r_max {
        let bin_idx = (dist / dr).to_int()
        if bin_idx >= 0 && bin_idx < n_bins {
          counts[bin_idx] = counts[bin_idx] + 2
        }
      }
    }
  }
  let volume = box[0] * box[1] * box[2]
  let density = n.to_double() / volume
  for b = 0; b < n_bins; b = b + 1 {
    let r = (b.to_double() + 0.5) * dr
    let shell_vol = 4.0 * 3.141592653589793 * r * r * dr
    let expected = density * shell_vol * n.to_double()
    let want = if expected > 0.0 {
      counts[b].to_double() / expected
    } else {
      0.0
    }
    assert_true(@moonbit.assert_num_close(result.g_r[b], want, 1.0e-12))
  }
}

///|
test "estimated_voronoi_volumes_batch" {
  let coords : Array[@src.Vector3] = [
    @src.Vector3::new(0.0, 0.0, 0.0),
    @src.Vector3::new(1.0, 0.0, 0.0),
    @src.Vector3::new(0.0, 1.0, 0.0),
    @src.Vector3::new(2.0, 2.0, 0.0),
    @src.Vector3::new(5.0, 0.0, 0.0),
    @src.Vector3::new(9.0, 9.0, 9.0),
  ]
  let batch = @src.estimated_voronoi_volumes(coords)
  assert_eq(batch.length(), coords.length())
  for i = 0; i < coords.length(); i = i + 1 {
    let single = @src.estimated_voronoi_volume(i, coords)
    assert_true(@moonbit.assert_num_close(batch[i], single, 1.0e-12))
  }
  let empty : Array[@src.Vector3] = []
  assert_eq(@src.estimated_voronoi_volumes(empty).length(), 0)
}
