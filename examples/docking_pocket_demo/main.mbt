///|
/// docking_pocket demo — 打分分解与可视化 + fpocket 类口袋检测.
///
/// 展示 docking.mbt (Vina-lite) 之上补齐的两块能力: 对接打分的
/// 逐对分解 / 逐残基归属与 SVG 可视化, 以及 kNN 近似 α 球的结合
/// 口袋检测 (体积/极性/残基归属/排序分). 数据不出本机.

///|
/// 球面采样的空腔型受体 (24 个碳, r=4A Fibonacci 壳, 即一个凹面空腔).
fn demo_receptor() -> Array[@src.DockAtom] {
  let atoms : Array[@src.DockAtom] = []
  let n = 24
  let ga = 3.141592653589793 * (3.0 - 5.0.sqrt())
  for i = 0; i < n; i = i + 1 {
    let y = 1.0 - (i.to_double() + 0.5) * 2.0 / n.to_double()
    let r = (1.0 - y * y).sqrt()
    let th = ga * i.to_double()
    atoms.push(@src.DockAtom::{
      x: @math.cos(th) * r * 4.0,
      y: y * 4.0,
      z: @math.sin(th) * r * 4.0,
      element: "C",
      charge: 0.0,
    })
  }
  atoms
}

///|
fn main raise {
  println("=== 1. Score breakdown (Vina-lite physics terms) ===")
  let rec = demo_receptor()
  let ligand : Array[@src.DockAtom] = [
    @src.DockAtom::{ x: 0.0, y: 0.0, z: 1.8, element: "C", charge: 0.0, },
    @src.DockAtom::{ x: 1.4, y: 0.0, z: 1.8, element: "O", charge: -0.3, },
    @src.DockAtom::{ x: -1.4, y: 0.0, z: 1.8, element: "N", charge: 0.3, },
  ]
  let bd = @src.docking_score_breakdown(rec, ligand)
  println(
    "total=\{bd.total} (LJ attr=\{bd.lj_attractive}, LJ rep=\{bd.lj_repulsive}, elec=\{bd.electrostatic}, clash=\{bd.clash_penalty})",
  )
  println(
    "pairwise terms: \{bd.pairs.length()}  contacts=\{bd.n_contacts}  clashes=\{bd.n_clashes}",
  )

  println("\n=== 2. Per-residue attribution (synthetic shell labels) ===")
  let labels : Array[(String, Int32)] = []
  for i = 0; i < rec.length(); i = i + 1 {
    labels.push(("ALA", i + 1))
  }
  let per = @src.docking_score_per_residue(rec, ligand, labels~)
  let mut shown = 0
  for s in per {
    if shown >= 3 {
      println("  ... (\{per.length()} residues total)")
      break
    }
    println(
      "  \{s.res_name}\{s.res_id}: score=\{s.score} contacts=\{s.n_contacts}",
    )
    shown = shown + 1
  }

  println("\n=== 3. fpocket-class pocket detection ===")
  let pockets = @src.docking_detect_pockets(rec, labels~)
  println("pockets=\{pockets.length()}")
  for p in pockets {
    println(
      "  #\{p.rank}: n_spheres=\{p.spheres.length()} volume=\{p.volume} A^3 nonpolar=\{p.nonpolar_ratio} score=\{p.score} residues=\{p.residues.length()}",
    )
  }

  println("\n=== 4. Rigid-body docking in the detected pocket ===")
  let pocket = match
    @src.docking_find_pocket(rec, center=Some((0.0, 0.0, 1.8)), radius=6.0) {
    Some(p) => p
    None => abort("pocket should exist")
  }
  let poses = @src.docking_search(pocket, ligand, params=@src.dock_params())
  println(@src.docking_summary_line(poses))

  println("\n=== 5. SVG rendering (sizes) ===")
  let svg_bd = @src.docking_plot_score_breakdown(bd)
  let svg_res = @src.docking_plot_residue_scores(
    @src.alphafold_parse_model_pdb(@src.alphafold_sample_model_pdb()).atom_array,
    per,
  )
  let svg_e = @src.docking_plot_pose_energies(poses)
  let svg_pk = @src.docking_plot_pockets(rec, pockets)
  println("score breakdown bar chart : \{svg_bd.length()} bytes")
  println("residue contribution map  : \{svg_res.length()} bytes")
  println("pose energy spectrum      : \{svg_e.length()} bytes")
  println("pocket overlay (alpha)    : \{svg_pk.length()} bytes")
}
