///|
/// Tests for the cclib teaching port (hand-computed anchors).
/// Sample log fragments follow the official trigger-line layouts.

///|
let cclib_gaussian_sample : String = "Gaussian, Inc. Gaussian 16\nSCF Done: E(RHF) =  -76.0107465\n" +
  "Standard orientation:\n" +
  "---------------------------------------------------------------------\n" +
  "Center     Atomic      Atomic             Coordinates (Angstroms)\n" +
  "Number     Number      Type              X           Y           Z\n" +
  "---------------------------------------------------------------------\n" +
  "     1          8           0        0.000000    0.000000    0.000000\n" +
  "     2          1           0        0.000000    0.000000    0.900000\n" +
  "     3          1           0        0.900000    0.000000    0.000000\n" +
  "---------------------------------------------------------------------\n" +
  " Mulliken charges:\n" +
  "               1\n" +
  "  --------------------------------\n" +
  "     1    O   -0.550000\n" +
  "     2    H    0.275000\n" +
  "     3    H    0.275000\n" +
  " Sum of Mulliken charges =   0.00000\n" +
  " Frequencies --    3656.94                 3788.07\n" +
  " IR Inten    --     62.82                    10.05\n" +
  " Molecular Orbital Energies\n" +
  " --------------------------\n" +
  "    -19.04039 -0.99824 -0.56020\n" +
  "\n" +
  " Zero-point correction=                           0.023148\n"

///|
test "cclib_gaussian_parse_scf_and_geometry" {
  match @src.cclib_gaussian_parse(cclib_gaussian_sample) {
    Some(d) => {
      // SCF in hartree -76.0107465 -> eV via 27.211386245988
      let expect = -76.0107465 * 27.211386245988
      assert_true(d.scfenergies.length() == 1)
      assert_true((d.scfenergies[0] - expect).abs() < 1.0e-6)
      assert_true(d.natom == 3)
      assert_true(d.atomnos[0] == 8 && d.atomnos[1] == 1 && d.atomnos[2] == 1)
      assert_true(d.atomcoords.length() == 1)
      assert_true((d.atomcoords[0][2][0] - 0.9).abs() < 1.0e-9)
      assert_true((d.atomcoords[0][1][2] - 0.9).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
}

///|
test "cclib_gaussian_parse_charges_freqs_moe_zpve" {
  match @src.cclib_gaussian_parse(cclib_gaussian_sample) {
    Some(d) => {
      assert_true(d.charges.length() == 3)
      assert_true((d.charges[0] - -0.55).abs() < 1.0e-9)
      assert_true(d.vibfreqs.length() == 2)
      assert_true((d.vibfreqs[0] - 3656.94).abs() < 1.0e-9)
      assert_true(d.vibirs.length() == 2)
      assert_true((d.vibirs[1] - 10.05).abs() < 1.0e-9)
      // MO energies hartree -> eV, in order
      assert_true(d.moenergies.length() == 3)
      assert_true(
        (d.moenergies[0] - -19.04039 * 27.211386245988).abs() < 1.0e-6,
      )
      match d.zpve {
        Some(z) => assert_true((z - 0.023148).abs() < 1.0e-9)
        None => assert_true(false)
      }
    }
    None => assert_true(false)
  }
}

///|
let cclib_orca_sample : String = "ORCA v5\nFINAL SINGLE POINT ENERGY      -76.010746512\n" +
  "CARTESIAN COORDINATES (ANGSTROEM)\n" +
  "------------------------------------\n" +
  "C      0.000000    0.000000    0.000000\n" +
  "H      1.089000    0.000000    0.000000\n" +
  "\n" +
  "MULLIKEN POPULATIONS\n" +
  "----------------------------------------\n" +
  "  0 C   5.000000   0.000000\n" +
  "  1 H   0.800000   0.000000\n" +
  "\n"

///|
test "cclib_orca_parse_hand" {
  match @src.cclib_orca_parse(cclib_orca_sample) {
    Some(d) => {
      let expect = -76.010746512 * 27.211386245988
      assert_true(d.scfenergies.length() == 1)
      assert_true((d.scfenergies[0] - expect).abs() < 1.0e-6)
      assert_true(d.natom == 2)
      assert_true(d.atomnos[0] == 6 && d.atomnos[1] == 1)
      // charges = Z - population: C 6-5=1, H 1-0.8=0.2
      assert_true(d.charges.length() == 2)
      assert_true((d.charges[0] - 1.0).abs() < 1.0e-9)
      assert_true((d.charges[1] - 0.2).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
}

///|
let cclib_psi4_sample : String = "psi4 output\n:: Total energy = -76.0107465\n" +
  "\n  Geometry (in Angstrom), charge =  -1, multiplicity =  1:\n" +
  "  --------------------------\n" +
  "   O   0.0000000   0.0000000   0.0000000\n" +
  "   H   0.0000000   0.7570000   0.5860000\n" +
  "  --------------------------\n" +
  "  Mulliken Charges: (a.u.)\n" +
  "   O      -0.5\n" +
  "\n"

///|
test "cclib_psi4_parse_hand" {
  match @src.cclib_psi4_parse(cclib_psi4_sample) {
    Some(d) => {
      let expect = -76.0107465 * 27.211386245988
      assert_true((d.scfenergies[0] - expect).abs() < 1.0e-6)
      assert_true(d.charge == -1)
      assert_true(d.natom == 2)
      assert_true((d.atomcoords[0][1][1] - 0.757).abs() < 1.0e-9)
      assert_true(d.charges.length() == 1)
      assert_true((d.charges[0] - -0.5).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
}

///|
test "cclib_nuclear_stoichiometry_hill" {
  let d = @src.cclib_data_new()
  // C H H H O -> Hill system "CH3O"
  @src.cclib_data_set_attributes(d, atomnos=[6, 1, 1, 1, 8])
  match @src.cclib_nuclear_stoichiometry(d) {
    Some(s) => assert_true(s == "CH3O")
    None => assert_true(false)
  }
  @src.cclib_data_set_attributes(d, set_charge=Some(-1))
  match @src.cclib_nuclear_stoichiometry(d) {
    Some(s) => assert_true(s == "CH3O(-1)")
    None => assert_true(false)
  }
  // no carbon: alphabetical order (charge reset to 0)
  @src.cclib_data_set_attributes(d, atomnos=[8, 1, 1], set_charge=Some(0))
  match @src.cclib_nuclear_stoichiometry(d) {
    Some(s) => assert_true(s == "H2O")
    None => assert_true(false)
  }
}

///|
test "cclib_nuclear_repulsion_energy_water_hand" {
  let d = @src.cclib_data_new()
  let geom : Array[Array[Double]] = [
    [0.0, 0.0, 0.0],
    [0.0, 0.0, 0.9],
    [0.9, 0.0, 0.0],
  ]
  @src.cclib_data_set_attributes(d, atomnos=[8, 1, 1], atomcoords=[geom])
  match @src.cclib_nuclear_repulsion_energy(d) {
    Some(nre) => {
      // in bohr: d(OH)=0.9*1.8897261246 = 1.7007535 (twice);
      // d(HH)=0.9*sqrt(2)*1.8897261246 = 2.4050763
      // nre = 2*(8/1.7007535) + 1/2.4050763 = 9.408386 + 0.415818 hartree
      // -> eV: 9.824204 * 27.211386245988 = 267.3548
      let b = 0.9 * 1.8897261246257702
      let nre_h = 2.0 * (8.0 / b) +
        1.0 / (0.9 * 1.4142135623730951 * 1.8897261246257702)
      let expect = nre_h * 27.211386245988
      assert_true((nre - expect).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
}

///|
test "cclib_nuclear_center_of_mass_hand" {
  let d = @src.cclib_data_new()
  let geom : Array[Array[Double]] = [
    [0.0, 0.0, 0.0],
    [0.9, 0.0, 0.0],
    [0.0, 0.9, 0.0],
  ]
  @src.cclib_data_set_attributes(d, atomnos=[8, 1, 1], atomcoords=[geom])
  match @src.cclib_nuclear_center_of_mass(d) {
    Some(com) => {
      // masses O=15.99491461957, H=1.00782503223; total ~ 18.01056468403
      // com_x = 1.00782503223*0.9/total; com_y likewise
      let tot = 15.99491461957 + 2.0 * 1.00782503223
      let ex = 1.00782503223 * 0.9 / tot
      assert_true((com[0] - ex).abs() < 1.0e-9)
      assert_true((com[1] - ex).abs() < 1.0e-9)
      assert_true(com[2].abs() < 1.0e-12)
    }
    None => assert_true(false)
  }
}

///|
test "cclib_nuclear_moments_and_rotational_hand" {
  let d = @src.cclib_data_new()
  let geom : Array[Array[Double]] = [
    [0.0, 0.0, 0.0],
    [0.9, 0.0, 0.0],
    [0.0, 0.9, 0.0],
  ]
  @src.cclib_data_set_attributes(d, atomnos=[8, 1, 1], atomcoords=[geom])
  match @src.cclib_nuclear_principal_moments(d, units="amu_angstrom_2") {
    Some((moments, _axes)) => {
      // sorted ascending; the largest moment is Izz = sum m (x^2 + y^2)
      // about the COM (computed analytically below)
      let mO = 15.99491461957
      let mH = 1.00782503223
      let tot = mO + 2.0 * mH
      let cx = mH * 0.9 / tot
      // O at (-cx,-cx) relative; H1 at (0.9-cx, -cx); H2 at (-cx, 0.9-cx)
      let izz = mO * (cx * cx + cx * cx) +
        mH * ((0.9 - cx) * (0.9 - cx) + cx * cx) +
        mH * (cx * cx + (0.9 - cx) * (0.9 - cx))
      assert_true((moments[2] - izz).abs() < 1.0e-9)
      assert_true(moments[0] <= moments[1] && moments[1] <= moments[2])
    }
    None => assert_true(false)
  }
  match @src.cclib_nuclear_rotational_constants(d, units="ghz") {
    Some(b) => {
      // B = rotghz / I with rotghz = 6.579683920502e15 * bohr2ang^2 /
      // (2 * 1822.888486209 * 1e9) ~ 505.444 GHz amu A^2
      let rotghz = 6.579683920502e15 *
        0.529177210903 *
        0.529177210903 /
        (2.0 * 1822.888486209 * 1.0e9)
      match @src.cclib_nuclear_principal_moments(d, units="amu_angstrom_2") {
        Some((moments, _ax)) => {
          // constants ordered largest to smallest = smallest I first
          assert_true((b[0] - rotghz / moments[0]).abs() < 1.0e-6)
          assert_true(b[0] >= b[1] && b[1] >= b[2])
        }
        None => assert_true(false)
      }
    }
    None => assert_true(false)
  }
}

///|
test "cclib_thermo_zpe_and_total_hand" {
  match @src.cclib_thermo_zero_point_energy([1000.0, 2000.0]) {
    Some(z) => {
      // ZPE = 0.5 * 3000 cm^-1 / 219474.6313632 hartree
      let expect = 0.5 * 3000.0 / 219474.6313632
      assert_true((z - expect).abs() < 1.0e-15)
    }
    None => assert_true(false)
  }
  match @src.cclib_gaussian_parse(cclib_gaussian_sample) {
    Some(d) =>
      match @src.cclib_thermo_total_energy_0k(d) {
        Some(t) => {
          // scf(eV) + zpve(hartree -> eV)
          let expect = -76.0107465 * 27.211386245988 +
            0.023148 * 27.211386245988
          assert_true((t - expect).abs() < 1.0e-6)
        }
        None => assert_true(false)
      }
    None => assert_true(false)
  }
}

///|
test "cclib_write_xyz_hand" {
  let d = @src.cclib_data_new()
  let geom : Array[Array[Double]] = [[0.0, 0.0, 0.0], [0.9, 0.0, 0.0]]
  @src.cclib_data_set_attributes(d, atomnos=[8, 1], atomcoords=[geom])
  match @src.cclib_write_xyz(d, comment="water fragment") {
    Some(text) => {
      let lines = text.split("\n").to_array()
      assert_true(lines[0] == "2")
      assert_true(lines[1] == "water fragment")
      // 0.9 -> "0.9000"
      assert_true(lines[2].has_prefix("O 0.0000 0.0000 0.0000"))
      assert_true(lines[3].has_prefix("H 0.9000 0.0000 0.0000"))
    }
    None => assert_true(false)
  }
}
