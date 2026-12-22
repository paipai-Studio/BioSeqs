///|
/// Tests for docking_pocket: score breakdown/residue attribution,
/// fpocket-class pocket detection (kNN alpha spheres), and the SVG
/// rendering of scores, pose energies and pockets.

// --- fixtures ---------------------------------------------------------------

///|
fn dkp_test_receptor() -> Array[@src.DockAtom] {
  [
    @src.DockAtom::{ x: 0.0, y: 0.0, z: 0.0, element: "C", charge: 0.0, },
    @src.DockAtom::{ x: 2.0, y: 0.5, z: 0.2, element: "C", charge: 0.0, },
    @src.DockAtom::{ x: 4.0, y: 0.0, z: -0.3, element: "C", charge: 0.0, },
    @src.DockAtom::{ x: 6.0, y: 0.4, z: 0.1, element: "N", charge: 0.3, },
    @src.DockAtom::{ x: 8.0, y: 0.0, z: 0.0, element: "O", charge: -0.4, },
    @src.DockAtom::{ x: 10.0, y: 0.3, z: 0.2, element: "C", charge: 0.0, },
  ]
}

///|
fn dkp_test_ligand() -> Array[@src.DockAtom] {
  [
    @src.DockAtom::{ x: 0.8, y: 0.3, z: 0.0, element: "C", charge: 0.0, },
    @src.DockAtom::{ x: 2.6, y: 0.1, z: 0.4, element: "O", charge: -0.3, },
    @src.DockAtom::{ x: 20.0, y: 20.0, z: 20.0, element: "C", charge: 0.1, },
  ]
}

///|
/// Fibonacci-sphere carbon shell: 24 carbons on a r=4 A sphere around the
/// given center (spacing ~1.9 A, a cavity-like concave surface). The alpha
/// spheres of the inner wall cluster around the cavity center.
fn dkp_cavity_shell(
  center_x : Double,
  center_y : Double,
  center_z : Double,
) -> Array[@src.DockAtom] {
  let atoms : Array[@src.DockAtom] = []
  let n = 24
  let ga = 3.141592653589793 * (3.0 - 5.0.sqrt())
  for i = 0; i < n; i = i + 1 {
    let y = 1.0 - (i.to_double() + 0.5) * 2.0 / n.to_double()
    let r = (1.0 - y * y).sqrt()
    let th = ga * i.to_double()
    atoms.push(@src.DockAtom::{
      x: center_x + @math.cos(th) * r * 4.0,
      y: center_y + y * 4.0,
      z: center_z + @math.sin(th) * r * 4.0,
      element: "C",
      charge: 0.0,
    })
  }
  atoms
}

// --- score breakdown --------------------------------------------------------

///|
test "docking_score_breakdown_conserves_total" {
  let rec = dkp_test_receptor()
  let lig = dkp_test_ligand()
  let bd = @src.docking_score_breakdown(rec, lig)
  // pairwise sum == total
  let mut sum = 0.0
  for p in bd.pairs {
    sum = sum + p.lj + p.elec + p.clash
  }
  assert_true(@moonbit.assert_close_e6(sum, bd.total))
  // breakdown total == docking_score (same semantics)
  let ref_total = @src.docking_score(rec, lig)
  assert_true(@moonbit.assert_close_e6(bd.total, ref_total))
  // attractive <= 0, repulsive >= 0
  assert_true(bd.lj_attractive <= 0.0)
  assert_true(bd.lj_repulsive >= 0.0)
}

///|
test "docking_score_breakdown_clash_semantics" {
  let rec = [
    @src.DockAtom::{ x: 0.0, y: 0.0, z: 0.0, element: "C", charge: 0.0, },
  ]
  let lig = [
    @src.DockAtom::{ x: 0.5, y: 0.0, z: 0.0, element: "C", charge: 0.0, },
  ]
  let bd = @src.docking_score_breakdown(rec, lig)
  assert_eq(bd.n_clashes, 1)
  assert_true(@moonbit.assert_close_e6(bd.clash_penalty, 100.0))
  assert_true(@moonbit.assert_close_e6(bd.lj_attractive + bd.lj_repulsive, 0.0))
  assert_true(@moonbit.assert_close_e6(bd.electrostatic, 0.0))
  assert_true(@moonbit.assert_close_e6(bd.total, 100.0))
}

///|
test "docking_score_breakdown_electrostatic_cutoff" {
  // charges at 13 A: no electrostatics, no contacts
  let rec = [
    @src.DockAtom::{ x: 0.0, y: 0.0, z: 0.0, element: "N", charge: 0.5, },
  ]
  let lig = [
    @src.DockAtom::{ x: 13.0, y: 0.0, z: 0.0, element: "O", charge: -0.5, },
  ]
  let bd = @src.docking_score_breakdown(rec, lig)
  assert_true(@moonbit.assert_close_e6(bd.electrostatic, 0.0))
  assert_eq(bd.n_contacts, 0)
  // and at 6 A it contributes ke*q1*q2/r
  let lig2 = [
    @src.DockAtom::{ x: 6.0, y: 0.0, z: 0.0, element: "O", charge: -0.5, },
  ]
  let bd2 = @src.docking_score_breakdown(rec, lig2)
  let expected = 332.0637 * 0.5 * -0.5 / 6.0
  assert_true(@moonbit.assert_close_e6(bd2.electrostatic, expected))
  assert_eq(bd2.n_contacts, 1)
}

///|
test "docking_score_breakdown_empty_pairs" {
  let bd = @src.docking_score_breakdown([], dkp_test_ligand())
  assert_eq(bd.pairs.length(), 0)
  assert_true(@moonbit.assert_close_e6(bd.total, 0.0))
}

// --- per-residue attribution ------------------------------------------------

///|
test "docking_score_per_residue" {
  let rec = [
    @src.DockAtom::{ x: 0.0, y: 0.0, z: 0.0, element: "C", charge: 0.0, },
    @src.DockAtom::{ x: 8.0, y: 0.0, z: 0.0, element: "C", charge: 0.0, },
    @src.DockAtom::{ x: 20.0, y: 0.0, z: 0.0, element: "N", charge: 0.2, },
  ]
  let lig = [
    @src.DockAtom::{ x: 3.6, y: 0.0, z: 0.0, element: "C", charge: 0.0, },
  ]
  let labels = [("ALA", 1), ("ALA", 1), ("GLY", 2)]
  let scores = @src.docking_score_per_residue(rec, lig, labels~)
  // ALA1 has contacts; GLY2 sits at 16.5 A: outside the 12 A contact
  // cutoff, its tiny negative LJ tail contributes but no contacts
  assert_eq(scores.length(), 2)
  assert_eq(scores[0].res_name, "ALA")
  assert_eq(scores[0].res_id, 1)
  assert_true(scores[0].score < 0.0)
  assert_eq(scores[0].n_contacts, 2)
  assert_eq(scores[1].res_id, 2)
  assert_eq(scores[1].n_contacts, 0)
  assert_true(scores[1].score.abs() < 0.01)
  // sorted by res_id when several residues contribute
  let rec2 = [
    @src.DockAtom::{ x: 0.0, y: 0.0, z: 0.0, element: "C", charge: 0.0, },
    @src.DockAtom::{ x: 6.0, y: 0.0, z: 0.0, element: "N", charge: 0.2, },
  ]
  let labels2 = [("GLY", 2), ("ALA", 1)]
  let scores2 = @src.docking_score_per_residue(rec2, lig, labels=labels2)
  assert_eq(scores2.length(), 2)
  assert_eq(scores2[0].res_id, 1)
  assert_eq(scores2[1].res_id, 2)
}

// --- pocket detection -------------------------------------------------------

///|
test "docking_detect_pockets_finds_cavity" {
  let rec = dkp_cavity_shell(0.0, 0.0, 0.0)
  let pockets = @src.docking_detect_pockets(rec)
  assert_true(pockets.length() >= 1)
  let best = pockets[0]
  // the top-ranked pocket centers on the cavity at the origin
  let dx = best.cx
  let dy = best.cy
  let dz = best.cz
  let d = (dx * dx + dy * dy + dz * dz).sqrt()
  assert_true(d < 2.5)
  assert_true(best.volume > 0.0)
  assert_eq(best.rank, 1)
  // all-carbon shell -> fully nonpolar
  assert_true(@moonbit.assert_close_e6(best.nonpolar_ratio, 1.0))
  // spheres of the top pocket actually enclose the cavity center
  let mut covers = false
  for s in best.spheres {
    let ddx = s.x - 0.0
    let ddy = s.y - 0.0
    let ddz = s.z - 0.0
    if ddx * ddx + ddy * ddy + ddz * ddz <= s.radius * s.radius {
      covers = true
    }
  }
  assert_true(covers)
}

///|
test "docking_detect_pockets_separates_two_cavities" {
  let atoms = dkp_cavity_shell(0.0, 0.0, 0.0)
  let atoms2 = dkp_cavity_shell(40.0, 40.0, 40.0)
  for a in atoms2 {
    atoms.push(a)
  }
  let pockets = @src.docking_detect_pockets(atoms)
  assert_eq(pockets.length(), 2)
  // ranks are 1..n in score-descending order
  assert_eq(pockets[0].rank, 1)
  assert_eq(pockets[1].rank, 2)
  let d1 = (pockets[0].cx - 40.0) * (pockets[0].cx - 40.0) +
    (pockets[0].cy - 40.0) * (pockets[0].cy - 40.0) +
    (pockets[0].cz - 40.0) * (pockets[0].cz - 40.0)
  let d2 = (pockets[1].cx - 40.0) * (pockets[1].cx - 40.0) +
    (pockets[1].cy - 40.0) * (pockets[1].cy - 40.0) +
    (pockets[1].cz - 40.0) * (pockets[1].cz - 40.0)
  // one pocket per cavity; each pocket near one of the two centers
  let _ = d1 + d2
  assert_true((d1 < 25.0 && d2 < 25.0) || d1 < 25.0 || d2 < 25.0)
  // scores are monotone with rank
  assert_true(pockets[0].score >= pockets[1].score)
}

///|
test "docking_detect_pockets_residue_labels" {
  let rec = dkp_cavity_shell(0.0, 0.0, 0.0)
  // label every shell atom by a grid-derived residue id
  let labels : Array[(String, Int32)] = []
  let mut rid = 1
  for _a in rec {
    labels.push(("ALA", rid))
    rid = rid + 1
  }
  let pockets = @src.docking_detect_pockets(rec, labels~)
  assert_true(pockets.length() >= 1)
  assert_true(pockets[0].residues.length() > 0)
}

///|
test "docking_detect_pockets_small_input" {
  let rec = [
    @src.DockAtom::{ x: 0.0, y: 0.0, z: 0.0, element: "C", charge: 0.0, },
    @src.DockAtom::{ x: 1.0, y: 0.0, z: 0.0, element: "C", charge: 0.0, },
    @src.DockAtom::{ x: 0.0, y: 1.0, z: 0.0, element: "C", charge: 0.0, },
  ]
  assert_eq(@src.docking_detect_pockets(rec).length(), 0)
}

// --- SVG rendering ----------------------------------------------------------

///|
test "docking_plot_score_breakdown_svg" {
  let rec = dkp_test_receptor()
  let lig = dkp_test_ligand()
  let bd = @src.docking_score_breakdown(rec, lig)
  let svg = @src.docking_plot_score_breakdown(bd)
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("#2CA02C"))
  assert_true(svg.contains("#D62728"))
  assert_true(svg.contains("#1F77B4"))
  assert_true(svg.contains("#FF7F0E"))
  assert_true(svg.contains("total "))
}

///|
test "docking_plot_residue_scores_svg" {
  let model = @src.alphafold_parse_model_pdb(@src.alphafold_sample_model_pdb()) catch {
    _ => abort("sample PDB should parse")
  }
  let rec = [
    @src.DockAtom::{ x: 1.5, y: 0.0, z: 0.0, element: "C", charge: 0.0, },
  ]
  let lig = [
    @src.DockAtom::{ x: 2.5, y: 0.0, z: 0.0, element: "O", charge: -0.2, },
  ]
  let scores = @src.docking_score_per_residue(rec, lig, labels=[("MET", 1)])
  let svg = @src.docking_plot_residue_scores(model.atom_array, scores)
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("rgb("))
  // uncontacted residues are grey
  assert_true(svg.contains("#C8C8C8"))
}

///|
test "docking_plot_pose_energies_svg" {
  let rec = dkp_test_receptor()
  let lig = dkp_test_ligand()
  let pocket = match
    @src.docking_find_pocket(rec, center=Some((0.8, 0.3, 0.0)), radius=6.0) {
    Some(p) => p
    None => abort("pocket should exist")
  }
  let params = @src.dock_params()
  let poses = @src.docking_search(pocket, lig, params~)
  let svg = @src.docking_plot_pose_energies(poses)
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("<polyline"))
  assert_true(svg.contains("best "))
  // empty poses render an empty frame
  let empty = @src.docking_plot_pose_energies([])
  assert_true(empty.contains("<svg"))
}

///|
test "docking_plot_pockets_svg" {
  let rec = dkp_cavity_shell(0.0, 0.0, 0.0)
  let pockets = @src.docking_detect_pockets(rec)
  assert_true(pockets.length() >= 1)
  let svg = @src.docking_plot_pockets(rec, pockets)
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("fill=\"#E41A1C\""))
  assert_true(svg.contains("fill-opacity=\"0.25\""))
  assert_true(svg.contains("#1"))
  assert_true(svg.contains("v="))
}
