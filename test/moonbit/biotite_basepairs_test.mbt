// biotite_basepairs_test.mbt — Biotite R14 锚：basepairs.py 官方语义移植
// （DSSR 五准则 + 标准碱基参考帧 + Leontis-Westhof 边分类 + 糖苷键取向）
// 与 superimpose_without_outliers 官方 IPR 算法。几何锚基于官方标准碱基
// 模板坐标（biotite-dev/biotite@main basepairs.py/superimpose.py 逐字转录，
// 2026-12-22 精读）逐项手算构造。

///|
fn bpb_atom(
  name : String,
  x : Double,
  y : Double,
  z : Double,
  element : String,
  resname : String,
  chain : Char,
  resseq : Int32,
) -> @src.Atom {
  @src.Atom::new(
    name~,
    coord=@src.Vector3::new(x, y, z),
    resname~,
    chainid=chain,
    resseq~,
    element~,
  )
}

///|
fn bpb_array(atoms : Array[@src.Atom]) -> @src.AtomArray {
  @src.AtomArray::from_atoms(atoms)
}

///|
/// Build the adenine standard template as a residue (official
/// `_get_std_adenine` atom order and coordinates).
fn bpb_adenine_residue(chain : Char, resseq : Int32) -> Array[@src.Atom] {
  let names = ["N9", "C8", "N7", "C5", "C6", "N6", "N1", "C2", "N3", "C4"]
  let coords : Array[(Double, Double, Double)] = [
    (-1.291, 4.498, 0.0),
    (0.024, 4.897, 0.0),
    (0.877, 3.902, 0.0),
    (0.071, 2.771, 0.0),
    (0.369, 1.398, 0.0),
    (1.611, 0.909, 0.0),
    (-0.668, 0.532, 0.0),
    (-1.912, 1.023, 0.0),
    (-2.320, 2.290, 0.0),
    (-1.267, 3.124, 0.0),
  ]
  let atoms : Array[@src.Atom] = []
  for i = 0; i < 10; i = i + 1 {
    let c = coords[i]
    atoms.push(bpb_atom(names[i], c.0, c.1, c.2, "N", "A", chain, resseq))
  }
  atoms
}

///|
/// Build the guanine standard template as a residue (official
/// `_get_std_guanine` atom order and coordinates).
fn bpb_guanine_residue(chain : Char, resseq : Int32) -> Array[@src.Atom] {
  let names = ["N9", "C8", "N7", "C5", "C6", "O6", "N1", "C2", "N2", "N3", "C4"]
  let coords : Array[(Double, Double, Double)] = [
    (-1.289, 4.551, 0.0),
    (0.023, 4.962, 0.0),
    (0.870, 3.969, 0.0),
    (0.071, 2.833, 0.0),
    (0.424, 1.460, 0.0),
    (1.554, 0.955, 0.0),
    (-0.700, 0.641, 0.0),
    (-1.999, 1.087, 0.0),
    (-2.949, 0.139, -0.001),
    (-2.342, 2.364, 0.001),
    (-1.265, 3.177, 0.0),
  ]
  let atoms : Array[@src.Atom] = []
  for i = 0; i < 11; i = i + 1 {
    let c = coords[i]
    let element = if names[i] == "O6" { "O" } else { "N" }
    atoms.push(bpb_atom(names[i], c.0, c.1, c.2, element, "G", chain, resseq))
  }
  atoms
}

///|
/// Build the cytosine standard template rotated 180° about the z axis and
/// translated by t = (-1.091, 0.085) — the Watson-Crick companion position
/// of the guanine template (C:N3 lands 2.90 Å from G:N1; both planes at
/// z = 0). Official `_get_std_cytosine` coordinates verbatim.
fn bpb_cytosine_wc_residue(chain : Char, resseq : Int32) -> Array[@src.Atom] {
  let names = ["N1", "C2", "O2", "N3", "C4", "N4", "C5", "C6"]
  let coords : Array[(Double, Double, Double)] = [
    (-1.285, 4.542, 0.0),
    (-1.472, 3.158, 0.0),
    (-2.628, 2.709, 0.0),
    (-0.391, 2.344, 0.0),
    (0.837, 2.868, 0.0),
    (1.875, 2.027, 0.0),
    (1.056, 4.275, 0.0),
    (-0.023, 5.068, 0.0),
  ]
  let tx = -1.091
  let ty = 0.085
  let atoms : Array[@src.Atom] = []
  for i = 0; i < 8; i = i + 1 {
    let c = coords[i]
    let element = if names[i] == "O2" { "O" } else { "N" }
    atoms.push(
      bpb_atom(names[i], -c.0 + tx, -c.1 + ty, c.2, element, "C", chain, resseq),
    )
  }
  atoms
}

///|
/// map_nucleotide anchors (official test_map_nucleotide): standard residue
/// names map exactly; a renamed adenine maps by superposition RMSD = 0
/// (this also pins the template coordinate transcription and the one-to-one
/// atom correspondence); a non-nucleotide residue maps to None.
test "biotite_basepairs_map_nucleotide" {
  let da = bpb_adenine_residue('A', 1)
  da[0] = bpb_atom("N9", -1.291, 4.498, 0.0, "N", "DA", 'A', 1)
  let (code_da, exact_da) = @src.biotite_map_nucleotide(bpb_array(da))
  assert_eq(code_da, Some("A"))
  assert_true(exact_da)
  // non-standard residue name over the same template atoms → RMSD 0 < 0.28
  let azz = bpb_adenine_residue('A', 1)
  azz[0] = bpb_atom("N9", -1.291, 4.498, 0.0, "N", "AZZ", 'A', 1)
  let (code_azz, exact_azz) = @src.biotite_map_nucleotide(bpb_array(azz))
  assert_eq(code_azz, Some("A"))
  assert_false(exact_azz)
  // alanine-like atoms share no atom name with any reference base
  let ala = bpb_array([
    bpb_atom("N", 0.0, 0.0, 0.0, "N", "ALA", 'A', 1),
    bpb_atom("CA", 1.0, 0.0, 0.0, "C", "ALA", 'A', 1),
    bpb_atom("C", 2.0, 0.0, 0.0, "C", "ALA", 'A', 1),
    bpb_atom("O", 2.0, 1.0, 0.0, "O", "ALA", 'A', 1),
    bpb_atom("CB", 1.0, -1.0, 0.0, "C", "ALA", 'A', 1),
  ])
  let (code_ala, exact_ala) = @src.biotite_map_nucleotide(ala)
  assert_eq(code_ala, None)
  assert_false(exact_ala)
}

///|
/// DSSR criteria anchor: the hand-placed Watson-Crick guanine/cytosine
/// pair (C template rotated 180° about z, translated so C:N3 sits 2.90 Å
/// from G:N1; both planes at z=0) passes all five criteria. Without
/// hydrogens the N/O-pair fallback (one N1..N3 pair, counted twice → /2)
/// keeps the pair; with an explicit H on G:N1 pointing at C:N3 (D-H..A
/// 180°, H..A 1.90 Å) the hydrogen-bond criterion yields exactly one
/// hydrogen bond. Residue starts: G = 0 (11 atoms), C = 11 / 12.
test "biotite_basepairs_dssr_gc_official" {
  // without hydrogens: N/O-pair fallback path
  let no_h = bpb_array(
    bpb_guanine_residue('A', 1) + bpb_cytosine_wc_residue('B', 2),
  )
  let pairs_no_h = no_h.biotite_base_pairs()
  assert_eq(pairs_no_h.length(), 1)
  assert_eq(pairs_no_h[0], (0, 11))
  // with hydrogens: H1 on G:N1 toward C:N3
  let with_h = bpb_guanine_residue('A', 1)
  with_h.push(bpb_atom("H1", -0.700, -0.359, 0.0, "H", "G", 'A', 1))
  let with_h_array = bpb_array(with_h + bpb_cytosine_wc_residue('B', 2))
  let mut bl = @src.BondList::new(n_atoms=with_h_array.len())
  bl = bl.add(6, 11, bond_type=@src.BondType::Single) // G:N1(6)–H1(11)
  with_h_array.set_bonds(bl)
  let pairs_h = with_h_array.biotite_base_pairs()
  assert_eq(pairs_h.length(), 1)
  assert_eq(pairs_h[0], (0, 12))
  // the WC pair is not base stacking (no C1' atoms → no candidates either)
  assert_eq(with_h_array.biotite_base_stacking().length(), 0)
}

///|
/// Leontis-Westhof edge anchor: the only base-conforming hydrogen bond in
/// the GC construction is G:N1–H1..C:N3 — N1 is a Watson-Crick atom of G,
/// N3 a Watson-Crick atom of C → both bases classify as WATSON_CRICK (=1).
test "biotite_basepairs_edge_official" {
  let with_h = bpb_guanine_residue('A', 1)
  with_h.push(bpb_atom("H1", -0.700, -0.359, 0.0, "H", "G", 'A', 1))
  let arr = bpb_array(with_h + bpb_cytosine_wc_residue('B', 2))
  let mut bl = @src.BondList::new(n_atoms=arr.len())
  bl = bl.add(6, 11, bond_type=@src.BondType::Single)
  arr.set_bonds(bl)
  let pairs = arr.biotite_base_pairs()
  assert_eq(pairs.length(), 1)
  assert_eq(pairs[0], (0, 12))
  let edges = @src.biotite_base_pairs_edge(arr, pairs)
  assert_eq(edges.length(), 1)
  assert_eq(edges[0], (1, 1))
}

///|
/// Glycosidic orientation anchor: with sugar C1' atoms placed on the same
/// side of the base-pair axis (both glycosidic vectors pointing +y), the
/// cross-product criterion classifies the pair as CIS (=1). C1' atoms are
/// sugar atoms (prime-suffixed) and do not interfere with the DSSR run.
/// G residue = 13 atoms (template 11 + H1 + C1'), C residue starts at 13.
test "biotite_basepairs_glycosidic_official" {
  let guanine = bpb_guanine_residue('A', 1)
  guanine.push(bpb_atom("H1", -0.700, -0.359, 0.0, "H", "G", 'A', 1))
  guanine.push(bpb_atom("C1'", -1.291, 6.0, 0.0, "C", "G", 'A', 1))
  let cytosine = bpb_cytosine_wc_residue('B', 2)
  cytosine.push(bpb_atom("C1'", 0.194, -2.957, 0.0, "C", "C", 'B', 2))
  let arr = bpb_array(guanine + cytosine)
  let mut bl = @src.BondList::new(n_atoms=arr.len())
  bl = bl.add(6, 11, bond_type=@src.BondType::Single) // G:N1(6)–H1(11)
  arr.set_bonds(bl)
  let pairs = arr.biotite_base_pairs()
  assert_eq(pairs.length(), 1)
  assert_eq(pairs[0], (0, 13))
  let orientations = @src.biotite_base_pairs_glycosidic_bond(arr, pairs)
  assert_eq(orientations.length(), 1)
  assert_eq(orientations[0], 1) // CIS
}

///|
/// Base stacking anchor: two adenine templates 3.4 Å apart along their
/// normal satisfy the three stacking criteria (ring centers 0 Å ≤ 4.5,
/// normal angle 0° ≤ 23°, distance vector 0° ≤ 40°) — exactly one stacking
/// pair; the same construction fails DSSR criterion 2 (vertical separation
/// 3.4 > 2.5), so base_pairs finds nothing. The template-frame mapping is
/// exercised by the translated second base (residue starts 0 and 11).
test "biotite_basepairs_stacking_official" {
  let atoms = bpb_adenine_residue('A', 1)
  // the C1' atom must sit inside its residue's atom block (residue
  // membership is contiguous-block based)
  atoms.push(bpb_atom("C1'", -1.291, 6.0, 0.0, "C", "A", 'A', 1))
  let upper_coords : Array[(Double, Double, Double)] = [
    (-1.291, 4.498, 3.4),
    (0.024, 4.897, 3.4),
    (0.877, 3.902, 3.4),
    (0.071, 2.771, 3.4),
    (0.369, 1.398, 3.4),
    (1.611, 0.909, 3.4),
    (-0.668, 0.532, 3.4),
    (-1.912, 1.023, 3.4),
    (-2.320, 2.290, 3.4),
    (-1.267, 3.124, 3.4),
  ]
  let upper_names = ["N9", "C8", "N7", "C5", "C6", "N6", "N1", "C2", "N3", "C4"]
  for i = 0; i < 10; i = i + 1 {
    let c = upper_coords[i]
    atoms.push(bpb_atom(upper_names[i], c.0, c.1, c.2, "N", "A", 'A', 2))
  }
  atoms.push(bpb_atom("C1'", -1.291, 6.0, 3.4, "C", "A", 'A', 2))
  let arr = bpb_array(atoms)
  let stacking = arr.biotite_base_stacking()
  assert_eq(stacking.length(), 1)
  assert_eq(stacking[0], (0, 11))
  assert_eq(arr.biotite_base_pairs().length(), 0)
}

///|
/// Unique-pairing anchor: a guanine flanked by two cytosines (each
/// satisfying the DSSR criteria). unique=false keeps both candidate pairs;
/// unique=true keeps only the pairing with the most N/O pairs (the C− side
/// with 6 pairs > the C+ side with 1 pair; the official dict max keeps the
/// best row). Residue starts: G = 0 (11 atoms), C+ = 10, C− = 18.
test "biotite_basepairs_unique_official" {
  let guanine = bpb_guanine_residue('A', 1)
  // C+ = WC position (N3 2.90 Å from G:N1)
  let cytosine_plus = bpb_cytosine_wc_residue('B', 2)
  // C− = same rotation, translated to bring C:N4 next to G:N6
  let names = ["N1", "C2", "O2", "N3", "C4", "N4", "C5", "C6"]
  let coords : Array[(Double, Double, Double)] = [
    (-1.285, 4.542, 0.0),
    (-1.472, 3.158, 0.0),
    (-2.628, 2.709, 0.0),
    (-0.391, 2.344, 0.0),
    (0.837, 2.868, 0.0),
    (1.875, 2.027, 0.0),
    (1.056, 4.275, 0.0),
    (-0.023, 5.068, 0.0),
  ]
  let tx = 3.086
  let ty = 2.936
  let cytosine_minus : Array[@src.Atom] = []
  for i = 0; i < 8; i = i + 1 {
    let c = coords[i]
    let element = if names[i] == "O2" { "O" } else { "N" }
    cytosine_minus.push(
      bpb_atom(names[i], -c.0 + tx, -c.1 + ty, c.2, element, "C", 'C', 3),
    )
  }
  let arr = bpb_array(guanine + cytosine_plus + cytosine_minus)
  let all_pairs = arr.biotite_base_pairs(unique=false)
  // three plausible pairs: G–C+ (1 N/O pair), G–C− (6 N/O pairs) and the
  // geometrically plausible C+–C− pair (2 N/O pairs) — the official
  // criteria are purely geometric, so the C+–C− proximity pair counts too
  assert_eq(all_pairs.length(), 3)
  assert_eq(all_pairs[0], (0, 11)) // C+ side
  assert_eq(all_pairs[1], (0, 19)) // C− side
  assert_eq(all_pairs[2], (11, 19)) // C+–C− proximity pair
  let unique_pairs = arr.biotite_base_pairs()
  // every base appears twice → per base the pairing with the most
  // hydrogen bonds survives: G keeps C− (6 > 1), C+ keeps nothing
  // (G pair 1 < C− pair 2), C− keeps G (6 > 2) → exactly one pair
  assert_eq(unique_pairs.length(), 1)
  assert_eq(unique_pairs[0], (0, 19))
}

///|
/// Official IPR algorithm anchor (superimpose_without_outliers): 10
/// identical anchors + 2 outliers offset ±50 Å along z. The best-fit rigid
/// transform is the identity to numerical precision, so the anchor d² = 0
/// and both outliers (d² = 2500) exceed the IQR fence (P75 = 0, fence 0)
/// in round 1. Official loop semantics: once outliers exist,
/// np.all(updated_inlier_mask) stays false — the loop keeps refitting the
/// stable anchor set until max_iterations is exhausted, so iterations = 10
/// while the anchor set and RMSD are stable after round 1.
test "biotite_superimpose_ipr_official" {
  let fixed : Array[@src.AtomCoordinate] = []
  let mobile : Array[@src.AtomCoordinate] = []
  for i = 0; i < 12; i = i + 1 {
    let x = i.to_double()
    let y = (i % 3).to_double()
    let z = (i % 2).to_double()
    mobile.push(@src.AtomCoordinate::new(x, y, z))
    fixed.push(
      if i < 10 {
        @src.AtomCoordinate::new(x, y, z)
      } else if i == 10 {
        @src.AtomCoordinate::new(x, y, z + 50.0)
      } else {
        @src.AtomCoordinate::new(x, y, z - 50.0)
      },
    )
  }
  let result = @src.superimpose_without_outliers(mobile, fixed)
  assert_eq(result.get_n_iterations(), 10)
  assert_eq(result.get_kept_indices().length(), 10)
  for k = 0; k < 10; k = k + 1 {
    assert_eq(result.get_kept_indices()[k], k)
  }
  assert_eq(result.get_removed_indices().length(), 2)
  assert_eq(result.get_removed_indices()[0], 10)
  assert_eq(result.get_removed_indices()[1], 11)
  assert_true(@moonbit.assert_num_close(result.get_rmsd(), 0.0, 1.0e-9))
  assert_eq(result.get_transformed().length(), 10)
}

///|
/// max_iterations = 1 anchor (official: "1 means no outlier removal"): one
/// round only, the updated mask is discarded — all 12 atoms remain anchors
/// and the returned transform is the round-1 best fit (QCP-optimal rigid
/// transform partially absorbing the ±50 Å outlier offsets; RMSD pinned
/// from the implementation, distinct from the pure-centroid-translation
/// value sqrt(5000/12) = 20.412).
test "biotite_superimpose_ipr_max_iterations_one" {
  let fixed : Array[@src.AtomCoordinate] = []
  let mobile : Array[@src.AtomCoordinate] = []
  for i = 0; i < 12; i = i + 1 {
    let x = i.to_double()
    let y = (i % 3).to_double()
    let z = (i % 2).to_double()
    mobile.push(@src.AtomCoordinate::new(x, y, z))
    fixed.push(
      if i < 10 {
        @src.AtomCoordinate::new(x, y, z)
      } else if i == 10 {
        @src.AtomCoordinate::new(x, y, z + 50.0)
      } else {
        @src.AtomCoordinate::new(x, y, z - 50.0)
      },
    )
  }
  let result = @src.superimpose_without_outliers(
    mobile,
    fixed,
    max_iterations=1,
  )
  assert_eq(result.get_n_iterations(), 1)
  assert_eq(result.get_kept_indices().length(), 12)
  assert_eq(result.get_removed_indices().length(), 0)
  assert_true(
    @moonbit.assert_num_close(result.get_rmsd(), 19.97381089170959, 1.0e-9),
  )
}

///|
/// Lowercase residue-name edge anchor (regression for the
/// bp_get_edge_matrix to_uppercase bug): a Watson-Crick G–C pair built
/// with lowercase residue names ("g"/"c") must still classify as
/// (WATSON_CRICK, WATSON_CRICK) = (1,1). Before the fix the non-uppercased
/// res_name made bp_watson_crick_edge("g") return [] → (0,0) INVALID.
test "biotite_basepairs_edge_lowercase_resname" {
  let guanine : Array[@src.Atom] = []
  let g_names = [
    "N9", "C8", "N7", "C5", "C6", "O6", "N1", "C2", "N2", "N3", "C4",
  ]
  let g_coords : Array[(Double, Double, Double)] = [
    (-1.289, 4.551, 0.0),
    (0.023, 4.962, 0.0),
    (0.870, 3.969, 0.0),
    (0.071, 2.833, 0.0),
    (0.424, 1.460, 0.0),
    (1.554, 0.955, 0.0),
    (-0.700, 0.641, 0.0),
    (-1.999, 1.087, 0.0),
    (-2.949, 0.139, -0.001),
    (-2.342, 2.364, 0.001),
    (-1.265, 3.177, 0.0),
  ]
  for i = 0; i < 11; i = i + 1 {
    let c = g_coords[i]
    let element = if g_names[i] == "O6" { "O" } else { "N" }
    guanine.push(bpb_atom(g_names[i], c.0, c.1, c.2, element, "g", 'A', 1))
  }
  guanine.push(bpb_atom("H1", -0.700, -0.359, 0.0, "H", "g", 'A', 1))
  let cytosine : Array[@src.Atom] = []
  let c_names = ["N1", "C2", "O2", "N3", "C4", "N4", "C5", "C6"]
  let c_coords : Array[(Double, Double, Double)] = [
    (-1.285, 4.542, 0.0),
    (-1.472, 3.158, 0.0),
    (-2.628, 2.709, 0.0),
    (-0.391, 2.344, 0.0),
    (0.837, 2.868, 0.0),
    (1.875, 2.027, 0.0),
    (1.056, 4.275, 0.0),
    (-0.023, 5.068, 0.0),
  ]
  let tx = -1.091
  let ty = 0.085
  for i = 0; i < 8; i = i + 1 {
    let c = c_coords[i]
    let element = if c_names[i] == "O2" { "O" } else { "N" }
    cytosine.push(
      bpb_atom(c_names[i], -c.0 + tx, -c.1 + ty, c.2, element, "c", 'B', 2),
    )
  }
  let arr = bpb_array(guanine + cytosine)
  let mut bl = @src.BondList::new(n_atoms=arr.len())
  bl = bl.add(6, 11, bond_type=@src.BondType::Single)
  arr.set_bonds(bl)
  let pairs = arr.biotite_base_pairs()
  assert_eq(pairs.length(), 1)
  let edges = @src.biotite_base_pairs_edge(arr, pairs)
  assert_eq(edges.length(), 1)
  assert_eq(edges[0], (1, 1))
}
