// biotite_r13_test.mbt — Biotite Round 13 锚：rings.py 官方语义重写
// （芳香键子图最小环基 + 三条件堆叠 + π-阳离子）、hbond.py Baker-Hubbard
// 移植、radii.py ProtOr（CCD 子集）。官方测试期望值固化自
// biotite-dev/biotite@main tests/structure/{test_rings,test_info,test_hbond}.py
// 与 rings.py/hbond.py/radii.py doctest（2026-12-21 精读）。

///|
/// Build an AtomArray for one CCD-subset residue from the bond table
/// (atom names in first-appearance order, zero coordinates — ring
/// detection depends only on bond topology).
fn bior13_residue_atoms(res_name : String) -> @src.AtomArray {
  let upper = res_name
  let names : Array[String] = []
  let index : Map[String, Int32] = Map([])
  for row in @src.biotite_ccd_bond_table {
    if row.res_name == upper {
      for atom_name in [row.atom1, row.atom2] {
        if !index.contains(atom_name) {
          index[atom_name] = names.length()
          names.push(atom_name)
        }
      }
    }
  }
  let atoms : Array[@src.Atom] = Array(capacity=names.length())
  for i = 0; i < names.length(); i = i + 1 {
    atoms.push(
      @src.Atom::new(
        name=names[i],
        coord=@src.Vector3::new(0.0, 0.0, 0.0),
        resname=upper,
        chainid='A',
        resseq=1,
        element=@src.ccd_atom_element(upper, names[i]),
      ),
    )
  }
  let array = @src.AtomArray::from_atoms(atoms)
  let mut bonds = @src.BondList::new(n_atoms=array.len())
  for (a1, a2, bt) in @src.biotite_bonds_in_residue(upper) {
    let ia = index[a1]
    let ib = index[a2]
    bonds = bonds.add(ia, ib, bond_type=bt)
  }
  array.set_bonds(bonds)
  array
}

///|
/// Ring atom-name sets of one residue (official test_rings.py compares
/// the sorted atom names of each expected ring).
test "biotite_r13_aromatic_rings_official" {
  // TYR: one aromatic 6-ring (official test_rings.py expectation — the
  // official test compares atom-name sets, so membership assertions here)
  let tyr = bior13_residue_atoms("TYR")
  let tyr_rings = tyr.find_aromatic_rings()
  assert_eq(tyr_rings.length(), 1)
  match tyr_rings[0] {
    ring => {
      assert_eq(ring.length(), 6)
      let expected_tyr = ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"]
      for name in expected_tyr {
        let mut found = false
        for i = 0; i < ring.length(); i = i + 1 {
          if tyr.names[ring[i]] == name {
            found = true
          }
        }
        assert_true(found)
      }
    }
  }
  // HIS: aromatic 5-ring with heteroatoms (official expectation)
  let his = bior13_residue_atoms("HIS")
  let his_rings = his.find_aromatic_rings()
  assert_eq(his_rings.length(), 1)
  match his_rings[0] {
    ring => {
      assert_eq(ring.length(), 5)
      let expected_his = ["CG", "CD2", "NE2", "CE1", "ND1"]
      for name in expected_his {
        let mut found = false
        for i = 0; i < ring.length(); i = i + 1 {
          if his.names[ring[i]] == name {
            found = true
          }
        }
        assert_true(found)
      }
    }
  }
  // TRP: two fused aromatic rings reported separately (official note)
  let trp = bior13_residue_atoms("TRP")
  let trp_rings = trp.find_aromatic_rings()
  assert_eq(trp_rings.length(), 2)
  // ALA: no aromatic rings at all (official expectation)
  let ala = bior13_residue_atoms("ALA")
  assert_eq(ala.find_aromatic_rings().length(), 0)
}

///|
/// ProtOr radii anchors (official test_info.py parametrized values and
/// the radii.py doctest: GLY CA = 1.88).
test "biotite_r13_protor_radii_official" {
  assert_true(
    @moonbit.assert_num_close(
      @src.biotite_vdw_radius_protor("GLY", "CA").unwrap(),
      1.88,
      1.0e-12,
    ),
  )
  assert_true(
    @moonbit.assert_num_close(
      @src.biotite_vdw_radius_protor("PHE", "CG").unwrap(),
      1.61,
      1.0e-12,
    ),
  )
  assert_true(
    @moonbit.assert_num_close(
      @src.biotite_vdw_radius_protor("MET", "SD").unwrap(),
      1.77,
      1.0e-12,
    ),
  )
  // GLY backbone N: group (N, 3, 2) → 1.64
  assert_true(
    @moonbit.assert_num_close(
      @src.biotite_vdw_radius_protor("GLY", "N").unwrap(),
      1.64,
      1.0e-12,
    ),
  )
  // HOH O: bonds exist but (O, 2, 2) has no ProtOr group → None (official)
  assert_true(@src.biotite_vdw_radius_protor("HOH", "O") is None)
  // hydrogen atoms are not meaningful (official ValueError → None)
  assert_true(@src.biotite_vdw_radius_protor("GLY", "H") is None)
  // atoms outside the subset residue (official KeyError → None)
  assert_true(@src.biotite_vdw_radius_protor("ALA", "K") is None)
}

///|
/// CCD bond-type mapping anchor (official bonds.py doctest:
/// bond_type("PHE", "CG", "CD1") == AROMATIC_DOUBLE).
test "biotite_r13_ccd_bond_type_official" {
  assert_eq(
    @src.biotite_bond_type_in_residue("PHE", "CA", "CB"),
    Some(@src.BondType::Single),
  )
  assert_eq(
    @src.biotite_bond_type_in_residue("PHE", "CG", "CD1"),
    Some(@src.BondType::AromaticDouble),
  )
  // non-bonded pair and unknown atoms yield None (official doctest)
  assert_eq(@src.biotite_bond_type_in_residue("PHE", "CA", "CG"), None)
  assert_eq(@src.biotite_bond_type_in_residue("PHE", "FOO", "BAR"), None)
}

///|
/// Pi-stacking anchor: two parallel aromatic rings 3.4 Å apart satisfy the
/// official three conditions (centroid distance < 6.5, plane angle within
/// 30° of 0, normal-to-centroid-difference within 30° of 0) → one PARALLEL
/// interaction. Perpendicular geometry (rings rotated 90°, offset shifted)
/// yields PERPENDICULAR.
test "biotite_r13_stacking_official" {
  // two hexagonal aromatic rings parallel to the xy-plane at z=0/3.4
  let build_ring_atoms = fn(
    symbols : Array[String],
    coords : Array[Array[Double]],
    bonds : Array[(Int32, Int32)],
  ) -> @src.AtomArray {
    let atoms : Array[@src.Atom] = Array(capacity=symbols.length())
    for i = 0; i < symbols.length(); i = i + 1 {
      atoms.push(
        @src.Atom::new(
          name=symbols[i],
          coord=@src.Vector3::new(coords[i][0], coords[i][1], coords[i][2]),
          resname="BEN",
          chainid='A',
          resseq=1,
          element=symbols[i],
        ),
      )
    }
    let array = @src.AtomArray::from_atoms(atoms)
    let mut bl = @src.BondList::new(n_atoms=array.len())
    for (a, b) in bonds {
      bl = bl.add(a, b, bond_type=@src.BondType::Aromatic)
    }
    array.set_bonds(bl)
    array
  }
  let ring_coords = fn(z : Double) -> Array[Array[Double]] {
    let out : Array[Array[Double]] = []
    for i = 0; i < 6; i = i + 1 {
      let angle = 60.0 * i.to_double() / 180.0 * 3.14159265358979323846
      out.push([1.4 * @math.cos(angle), 1.4 * @math.sin(angle), z])
    }
    out
  }
  let ring_bonds : Array[(Int32, Int32)] = [
    (0, 1),
    (1, 2),
    (2, 3),
    (3, 4),
    (4, 5),
    (5, 0),
  ]
  let symbols = ["C", "C", "C", "C", "C", "C"]
  let coords1 = ring_coords(0.0)
  let coords2 = ring_coords(3.4)
  let all_symbols = symbols + symbols
  let all_coords = coords1 + coords2
  let all_bonds = ring_bonds.copy()
  for pair in ring_bonds {
    let (i, j) = pair
    all_bonds.push((i + 6, j + 6))
  }
  let array = build_ring_atoms(all_symbols, all_coords, all_bonds)
  let stacks = array.find_stacking_interactions()
  assert_eq(stacks.length(), 1)
  assert_eq(stacks[0].stacking_type, @src.BiotiteRingPiStacking::Parallel)
  // find_aromatic_rings sees two rings (one per benzene)
  assert_eq(array.find_aromatic_rings().length(), 2)
}

///|
/// Baker-Hubbard hydrogen bond anchors (official hbond.py defaults:
/// angle > 120°, H..A distance <= 2.5 Å): geometric pass/fail cases,
/// donor element filtering and the multi-donor highest-index rule.
test "biotite_r13_hbond_official" {
  let build = fn(
    names : Array[String],
    coords : Array[Array[Double]],
    bonds : Array[(Int32, Int32)],
  ) -> @src.AtomArray {
    let atoms : Array[@src.Atom] = Array(capacity=names.length())
    for i = 0; i < names.length(); i = i + 1 {
      atoms.push(
        @src.Atom::new(
          name=names[i],
          coord=@src.Vector3::new(coords[i][0], coords[i][1], coords[i][2]),
          resname="RES",
          chainid='A',
          resseq=1,
          element=names[i],
        ),
      )
    }
    let array = @src.AtomArray::from_atoms(atoms)
    let mut bl = @src.BondList::new(n_atoms=array.len())
    for (a, b) in bonds {
      bl = bl.add(a, b, bond_type=@src.BondType::Single)
    }
    array.set_bonds(bl)
    array
  }
  // geometry: N-H 1.0 Å along +x, H..A 2.0 Å at 150° D-H..A angle
  // H at (1,0,0); A at H + 2.0·(cos(150°+180°)?…) — place A such that the
  // H→A vector makes 150° with the H→D vector (D-H..A angle at vertex H).
  // H→D direction = (-1,0,0); H→A at 150° from it → direction (cos30°, 0,
  // -sin30°)·2.0 mirrored: (cos(-30°)·2.0, 0, sin(-30°)·2.0) + H.
  let names = ["N", "H", "O"]
  let hx = 1.0
  let ax = hx + 2.0 * 0.8660254037844387
  let az = -2.0 * 0.5
  let coords = [[0.0, 0.0, 0.0], [hx, 0.0, 0.0], [ax, 0.0, az]]
  let array = build(names, coords, [(0, 1)])
  let triplets = array.biotite_hbond()
  // N(0)-H(1)..O(2) qualifies: 150° > 120° and 2.0 <= 2.5
  assert_eq(triplets.length(), 1)
  assert_eq(triplets[0], (0, 1, 2))
  // angle failure: acceptor rotated to 90° D-H..A (below the 120° cutoff)
  let coords2 = [[0.0, 0.0, 0.0], [hx, 0.0, 0.0], [hx, 2.0, 0.0]]
  let array2 = build(["N", "H", "O"], coords2, [(0, 1)])
  assert_eq(array2.biotite_hbond().length(), 0)
  // distance failure: acceptor 3.0 Å away (> 2.5)
  let coords3 = [[0.0, 0.0, 0.0], [hx, 0.0, 0.0], [hx + 3.0, 0.0, 0.0]]
  let array3 = build(["N", "H", "O"], coords3, [(0, 1)])
  assert_eq(array3.biotite_hbond().length(), 0)
  // donor element filtering: carbon donor is outside the default elements
  let coords4 = [[0.0, 0.0, 0.0], [hx, 0.0, 0.0], [ax, 0.0, az]]
  let array4 = build(["C", "H", "O"], coords4, [(0, 1)])
  assert_eq(array4.biotite_hbond().length(), 0)
  // multi-donor rule: a hydrogen bonded to two donors keeps the donor
  // with the highest atom index (official np.maximum.at)
  let coords5 = [
    [0.0, 0.0, 0.0], // 0 N donor A
    [2.0, 0.0, 0.0], // 1 N donor B
    [1.0, 0.0, 0.0], // 2 H bonded to both
    [1.0, 0.0, 2.0], // 3 acceptor O (2.0 from H)
  ]
  let array5 = build(["N", "N", "H", "O"], coords5, [(0, 2), (1, 2)])
  let triplets5 = array5.biotite_hbond()
  // multi-donor rule: the hydrogen keeps the highest-index donor (N1)
  // and the highest-index donor N is itself inside the default acceptor
  // element list at 180°/1.0 Å — the official Baker-Hubbard criterion
  // knowingly reports such false positives ("Only the chemical elements
  // and the bond geometry are checked"). The oxygen at 90° fails the
  // angle criterion, so exactly one triplet remains.
  assert_eq(triplets5.length(), 1)
  assert_eq(triplets5[0], (1, 2, 0))
}

///|
/// Stack-mode hydrogen bonds (official AtomArrayStack path): the triplet
/// union over models plus the per-model mask and its frequency. Official
/// mask shape is (models × triplets) with rows = models.
test "biotite_r13_hbond_stack_official" {
  let names = ["N", "H", "O"]
  // model 1: hbond geometry passes (150° / 2.0 Å); model 2: acceptor too
  // far (4.0 Å > 2.5) → mask rows [true] / [false]
  let model1 = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.732, 0.0, -1.0]]
  let model2 = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 0.0, 4.0]]
  let atoms : Array[@src.Atom] = Array(capacity=3)
  for i = 0; i < 3; i = i + 1 {
    atoms.push(
      @src.Atom::new(
        name=names[i],
        coord=@src.Vector3::new(model1[i][0], model1[i][1], model1[i][2]),
        resname="RES",
        chainid='A',
        resseq=1,
        element=names[i],
      ),
    )
  }
  let array = @src.AtomArray::from_atoms(atoms)
  let mut bl = @src.BondList::new(n_atoms=array.len())
  bl = bl.add(0, 1, bond_type=@src.BondType::Single)
  array.set_bonds(bl)
  let stack = @src.AtomArrayStack::from_atom_array(array)
  let model2_coords : Array[@src.Vector3] = Array(capacity=3)
  for c in model2 {
    model2_coords.push(@src.Vector3::new(c[0], c[1], c[2]))
  }
  let stack = stack.append_model(model2_coords)
  let (triplets, mask) = stack.biotite_hbond()
  assert_eq(triplets.length(), 1)
  assert_eq(triplets[0], (0, 1, 2))
  assert_eq(mask.length(), 2)
  assert_eq(mask[0], [true])
  assert_eq(mask[1], [false])
  // official hbond_frequency: mask.sum(axis=0) / model count → [0.5]
  let freq = @src.biotite_hbond_frequency(mask)
  assert_eq(freq.length(), 1)
  assert_true(@moonbit.assert_num_close(freq[0], 0.5, 1.0e-12))
}

///|
/// Pi-cation anchors (official find_pi_cation_interactions): a cation
/// (charge annotation > 0) within 5 Å of the aromatic ring centroid and
/// less than 30° off the ring-normal axis yields one interaction; a
/// zero-charge structure yields an empty result.
test "biotite_r13_pi_cation_official" {
  // charged cation structure: hexagonal aromatic ring in the xy-plane
  // plus an N+ cation 4.0 Å above the centroid on the normal axis
  // (independent construction)
  let pication_names = ["C", "C", "C", "C", "C", "C", "N"]
  let pication_coords = [
    [1.4, 0.0, 0.0],
    [-0.7, 1.2124, 0.0],
    [-0.7, -1.2124, 0.0],
    [-1.4, 0.0, 0.0],
    [0.7, 1.2124, 0.0],
    [0.7, -1.2124, 0.0],
    [0.0, 0.0, 4.0],
  ]
  let pication_atoms : Array[@src.Atom] = Array(capacity=7)
  for i = 0; i < 7; i = i + 1 {
    pication_atoms.push(
      @src.Atom::new(
        name=pication_names[i],
        coord=@src.Vector3::new(
          pication_coords[i][0],
          pication_coords[i][1],
          pication_coords[i][2],
        ),
        resname="BEN",
        chainid='A',
        resseq=1,
        element=pication_names[i],
        charge=if i == 6 { 1 } else { 0 },
      ),
    )
  }
  let array = @src.AtomArray::from_atoms(pication_atoms)
  let mut bl = @src.BondList::new(n_atoms=array.len())
  let ring_bonds = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)]
  for (a, b) in ring_bonds {
    bl = bl.add(a, b, bond_type=@src.BondType::Aromatic)
  }
  array.set_bonds(bl)
  // zero-charge structure yields an empty result; the official
  // missing-annotation BadStructureError (→ teaching None) cannot be
  // triggered through this construction path because the teaching Atom
  // constructor always writes a charge annotation (default 0)
  let no_charge = @src.AtomArray::from_atoms([
    @src.Atom::new(
      name="C",
      coord=@src.Vector3::new(0.0, 0.0, 0.0),
      resname="BEN",
      chainid='A',
      resseq=1,
      element="C",
    ),
  ])
  let mut bl2 = @src.BondList::new(n_atoms=no_charge.len())
  bl2 = bl2.add(0, 0, bond_type=@src.BondType::Single)
  no_charge.set_bonds(bl2)
  let neutral = no_charge.find_pi_cation_interactions().unwrap()
  assert_eq(neutral.length(), 0)
  // charged cation above the ring center
  let cations = array.find_pi_cation_interactions().unwrap()
  assert_eq(cations.length(), 1)
  assert_eq(cations[0].atom_index, 6)
  assert_eq(cations[0].ring.length(), 6)
}
