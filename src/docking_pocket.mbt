/// docking_pocket.mbt — 对接打分分解与可视化 + fpocket 类结合口袋检测.
///
/// 补齐 docking.mbt (Vina-lite) 缺失的两块:
///
/// 1. 打分分解与可视化: 将 LJ 12-6 + Coulomb + 硬冲突打分逐原子对
///    分解 (与 docking_score 完全同语义), 聚合为
///    吸引/排斥/静电/冲突四项与逐残基贡献, 并渲染 SVG
///    (打分项条形图 / 逐残基贡献发散着色 / 姿势能量谱).
/// 2. fpocket 类结合口袋检测: kNN 局部近似 Delaunay 的 α 球生成
///    (四面体外接球 + 空性判定), 距离 union-find 聚类成口袋,
///    体积/极性/残基归属/简化排序分表征, 口袋叠加 SVG.
///
/// 诚实声明 (与 fpocket / Vina 的差距):
/// - α 球: fpocket 用 Qhull 精确 Voronoi/Delaunay 对偶; 本实现以
///   每原子 kNN 四元组近似, 深口袋/极不规则表面可能漏球;
/// - 空性判定仅检查候选四原子的 kNN 并集邻域, 非 O(n²) 全局检查;
/// - 聚类为简单距离阈值 union-find, 无 fpocket 的贯穿性与多轮合并;
/// - 体积为 α 球并集格点计数近似; 排序分为 volume*(1+非极性比)
///   的启发式, 非 fpocket 的 SVM druggability score;
/// - 打分为物理势 (LJ/Coulomb/冲突) 分解, 非 Vina 经验项
///   (gauss/repulsion/hydrophobic/hbond);
/// - 筛查/教学级定位, 不作生产精度替代 (与 docking.mbt 同).

// ---------------------------------------------------------------------------
// 打分分解 (与 docking_score 同语义)
// ---------------------------------------------------------------------------

///|
/// 一个受体-配体原子对的能量贡献分解 (kcal/mol).
pub(all) struct DockPairContrib {
  /// 配体原子索引.
  lig_idx : Int32
  /// 受体原子索引.
  rec_idx : Int32
  /// 原子间距 (A).
  dist : Double
  /// LJ 12-6 项 (可为负).
  lj : Double
  /// Coulomb 项 (可为负).
  elec : Double
  /// 硬冲突项 (r < 0.65 sigma 时为 +100, 其余为 0).
  clash : Double
}

///|
/// 打分分解汇总 (kcal/mol, 越低越稳).
pub(all) struct DockScoreBreakdown {
  /// 总能量 (与 docking_score 数值一致).
  total : Double
  /// LJ 吸引部分 (负值).
  lj_attractive : Double
  /// LJ 排斥部分 (正值).
  lj_repulsive : Double
  /// Coulomb 项 (净符号视电荷).
  electrostatic : Double
  /// 硬冲突惩罚 (+100/对).
  clash_penalty : Double
  /// 硬冲突对数.
  n_clashes : Int32
  /// 12A 内接触对数 (不含冲突对).
  n_contacts : Int32
  /// 逐对贡献.
  pairs : Array[DockPairContrib]
}

///|
fn dkp_is_nonpolar(element : String) -> Bool {
  element == "C" || element == "S"
}

///|
/// 受体-配体相互作用能的逐对分解.
///
/// 与 docking_score 的语义逐对一致: r < 0.65*sigma 时计 +100 冲突且
/// 不再计 LJ 与静电; 否则 LJ 12-6 (组合规则) + Coulomb (12A 截断,
/// 仅当双方有电荷).
pub fn docking_score_breakdown(
  receptor : Array[DockAtom],
  ligand : Array[DockAtom],
) -> DockScoreBreakdown {
  let ke = 332.0637
  let pairs : Array[DockPairContrib] = []
  let mut total = 0.0
  let mut lj_attr = 0.0
  let mut lj_rep = 0.0
  let mut elec = 0.0
  let mut clash = 0.0
  let mut n_clash = 0
  let mut n_contact = 0
  for li = 0; li < ligand.length(); li = li + 1 {
    let la = ligand[li]
    let (ls, le) = dock_lj_params(la.element)
    for ri = 0; ri < receptor.length(); ri = ri + 1 {
      let ra = receptor[ri]
      let dx = la.x - ra.x
      let dy = la.y - ra.y
      let dz = la.z - ra.z
      let r2 = dx * dx + dy * dy + dz * dz
      if r2 == 0.0 {
        continue
      }
      let r = r2.sqrt()
      let (rs, re) = dock_lj_params(ra.element)
      let sigma = (ls + rs) / 2.0
      let eps = (le * re).sqrt()
      if r < 0.65 * sigma {
        pairs.push(DockPairContrib::{
          lig_idx: li,
          rec_idx: ri,
          dist: r,
          lj: 0.0,
          elec: 0.0,
          clash: 100.0,
        })
        total = total + 100.0
        clash = clash + 100.0
        n_clash = n_clash + 1
        continue
      }
      let sr = sigma / r
      let sr6 = sr * sr * sr * sr * sr * sr
      let sr12 = sr6 * sr6
      let e_lj = 4.0 * eps * (sr12 - sr6)
      let mut e_el = 0.0
      if r < 12.0 && (la.charge != 0.0 || ra.charge != 0.0) {
        e_el = ke * la.charge * ra.charge / r
      }
      pairs.push(DockPairContrib::{
        lig_idx: li,
        rec_idx: ri,
        dist: r,
        lj: e_lj,
        elec: e_el,
        clash: 0.0,
      })
      total = total + e_lj + e_el
      if e_lj < 0.0 {
        lj_attr = lj_attr + e_lj
      } else {
        lj_rep = lj_rep + e_lj
      }
      elec = elec + e_el
      if r < 12.0 {
        n_contact = n_contact + 1
      }
    }
  }
  {
    total,
    lj_attractive: lj_attr,
    lj_repulsive: lj_rep,
    electrostatic: elec,
    clash_penalty: clash,
    n_clashes: n_clash,
    n_contacts: n_contact,
    pairs,
  }
}

///|
/// 逐残基贡献记录.
pub(all) struct DockResidueScore {
  /// 残基名 (来自 labels).
  res_name : String
  /// 残基编号 (来自 labels).
  res_id : Int32
  /// 该残基与配体的净相互作用能 (kcal/mol).
  mut score : Double
  /// 接触原子数 (12A 内).
  mut n_contacts : Int32
}

///|
/// 打分的逐残基归属.
///
/// labels 与 receptor 平行, 给出每个受体原子的 (残基名, 残基编号);
/// 未接触 (12A 外且无贡献) 的残基不出现在结果中. 结果按残基编号升序,
/// 同编号按残基名字典序.
/// 打分的逐残基归属.
///
/// labels 与 receptor 平行, 给出每个受体原子的 (残基名, 残基编号);
/// 未接触 (12A 外且无贡献) 的残基不出现在结果中. 结果按残基编号升序,
/// 同编号按残基名字典序.
///
/// 已知限制: labels 无链 ID — 多链受体中不同链的同号残基会被聚合为
/// 同一结果 (plot 着色亦然); 多链场景请按链拆分 receptor/labels 分次调用.
pub fn docking_score_per_residue(
  receptor : Array[DockAtom],
  ligand : Array[DockAtom],
  labels~ : Array[(String, Int32)],
) -> Array[DockResidueScore] {
  let bd = docking_score_breakdown(receptor, ligand)
  let agg : Map[(String, Int32), DockResidueScore] = Map([])
  for p in bd.pairs {
    if p.rec_idx < 0 || p.rec_idx >= labels.length() {
      continue
    }
    if p.lj == 0.0 && p.elec == 0.0 && p.clash == 0.0 {
      continue
    }
    let key = labels[p.rec_idx]
    let contrib = p.lj + p.elec + p.clash
    let near = p.dist < 12.0 || p.clash > 0.0
    match agg.get(key) {
      Some(r) => {
        let _ = r
        r.score = r.score + contrib
        if near {
          r.n_contacts = r.n_contacts + 1
        }
      }
      None =>
        agg.set(key, DockResidueScore::{
          res_name: key.0,
          res_id: key.1,
          score: contrib,
          n_contacts: if near {
            1
          } else {
            0
          },
        })
    }
  }
  let out : Array[DockResidueScore] = []
  for _, r in agg {
    out.push(r)
  }
  out.sort_by(fn(a, b) {
    if a.res_id < b.res_id {
      -1
    } else if a.res_id > b.res_id {
      1
    } else if a.res_name < b.res_name {
      -1
    } else if a.res_name > b.res_name {
      1
    } else {
      0
    }
  })
  out
}

// ---------------------------------------------------------------------------
// 打分可视化 (SVG)
// ---------------------------------------------------------------------------

///|
fn dkp_svg_open(width : Int32, height : Int32) -> String {
  "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" +
  width.to_string() +
  "\" height=\"" +
  height.to_string() +
  "\">\n"
}

///|
fn dkp_fmt1(x : Double) -> String {
  // 对称舍入 (half away from zero): 此前 floor(v+0.5) 对负数偏向零
  let mag = if x < 0.0 {
    -@math.floor(-x * 10.0 + 0.5)
  } else {
    @math.floor(x * 10.0 + 0.5)
  }
  let scaled = mag.to_int().to_double() / 10.0
  let mut s = scaled.to_string()
  if s.contains(".") {
    let mut dot = -1
    let mut j = 0
    while j < s.length() {
      if s.unsafe_get(j).unsafe_to_char() == '.' {
        dot = j
      }
      j = j + 1
    }
    let frac = s.length() - dot - 1
    if frac == 0 {
      s = s + ".0"
    } else if frac > 1 {
      s = substring(s, 0, dot + 2)
    }
  } else {
    s = s + ".0"
  }
  s
}

///|
/// 打分分解条形图: 四项能量横条 (吸引绿/排斥红/静电蓝/冲突橙)
/// + 总能量文本. 条长按各项绝对值占总绝对值的比例.
pub fn docking_plot_score_breakdown(
  bd : DockScoreBreakdown,
  width~ : Int32 = 420,
  height~ : Int32 = 160,
) -> String {
  let sb = StringBuilder()
  sb.write_string(dkp_svg_open(width, height))
  let items : Array[(String, Double, String)] = [
    ("LJ attractive", bd.lj_attractive, "#2CA02C"),
    ("LJ repulsive", bd.lj_repulsive, "#D62728"),
    ("electrostatic", bd.electrostatic, "#1F77B4"),
    ("clash penalty", bd.clash_penalty, "#FF7F0E"),
  ]
  let mut max_abs = 1.0e-9
  for it in items {
    let (_, v, _) = it
    let a = if v < 0.0 { -v } else { v }
    if a > max_abs {
      max_abs = a
    }
  }
  let bar_max = (width.to_double() - 200.0) / 2.0
  for i = 0; i < 4; i = i + 1 {
    let (label, v, color) = items[i]
    let y = 20.0 + i.to_double() * 28.0
    sb.write_string(
      "<text x=\"10\" y=\"" +
      (y + 10.0).to_string() +
      "\" font-size=\"11\">" +
      label +
      "</text>\n",
    )
    let len = @math.floor(
      (if v < 0.0 { -v } else { v }) / max_abs * bar_max + 0.5,
    ).to_int()
    let x0 = width.to_double() - 190.0
    if v < 0.0 {
      sb.write_string(
        "<rect x=\"" +
        (x0 - len.to_double()).to_string() +
        "\" y=\"" +
        y.to_string() +
        "\" width=\"" +
        len.to_string() +
        "\" height=\"16\" fill=\"" +
        color +
        "\"/>\n",
      )
    } else {
      sb.write_string(
        "<rect x=\"" +
        x0.to_string() +
        "\" y=\"" +
        y.to_string() +
        "\" width=\"" +
        len.to_string() +
        "\" height=\"16\" fill=\"" +
        color +
        "\"/>\n",
      )
    }
    sb.write_string(
      "<text x=\"" +
      (x0 + bar_max + 8.0).to_string() +
      "\" y=\"" +
      (y + 10.0).to_string() +
      "\" font-size=\"10\">" +
      dkp_fmt1(v) +
      "</text>\n",
    )
  }
  sb.write_string(
    "<text x=\"10\" y=\"" +
    (height.to_double() - 8.0).to_string() +
    "\" font-size=\"12\">total " +
    dkp_fmt1(bd.total) +
    " kcal/mol  (" +
    bd.n_contacts.to_string() +
    " contacts, " +
    bd.n_clashes.to_string() +
    " clashes)</text>\n",
  )
  sb.write_string("</svg>\n")
  sb.to_string()
}

///|
/// 残基贡献发散色标: 负 (吸引) 蓝 -> 0 白 -> 正 (排斥) 红.
fn dkp_residue_color(v : Double, scale : Double) -> String {
  let t = if scale > 0.0 { v / scale } else { 0.0 }
  let u = if t < 0.0 { -t } else { t }
  let u = if u > 1.0 { 1.0 } else { u }
  let (r, g, b) = if t < 0.0 {
    (
      @math.floor(255.0 - (255.0 - 31.0) * u + 0.5).to_int(),
      @math.floor(255.0 - (255.0 - 119.0) * u + 0.5).to_int(),
      @math.floor(255.0 - (255.0 - 180.0) * u + 0.5).to_int(),
    )
  } else {
    (
      @math.floor(255.0 - (255.0 - 214.0) * u + 0.5).to_int(),
      @math.floor(255.0 - (255.0 - 39.0) * u + 0.5).to_int(),
      @math.floor(255.0 - (255.0 - 40.0) * u + 0.5).to_int(),
    )
  }
  "rgb(" + r.to_string() + "," + g.to_string() + "," + b.to_string() + ")"
}

///|
/// 逐残基贡献着色 SVG: 配体-受体接触残基的 CA x/y 投影按贡献着色
/// (蓝吸引 -> 白中性 -> 红排斥), 无贡献残基灰色, 附双色图例.
/// 残基打分 CA 投影 SVG (蓝吸引 → 白 → 红排斥 + 色条).
///
/// 已知限制: 着色按 res_id 查 score — 多链同号残基相互覆盖 (与
/// docking_score_per_residue 同源限制, 多链请按链拆分调用).
pub fn docking_plot_residue_scores(
  array : AtomArray,
  scores : Array[DockResidueScore],
  width~ : Int32 = 420,
  height~ : Int32 = 300,
) -> String {
  let sb = StringBuilder()
  sb.write_string(dkp_svg_open(width, height))
  let score_of : Map[Int32, Double] = Map([])
  let mut scale = 1.0e-9
  for s in scores {
    score_of.set(s.res_id, s.score)
    let a = if s.score < 0.0 { -s.score } else { s.score }
    if a > scale {
      scale = a
    }
  }
  // CA 踪迹包围盒
  let idx : Array[Int32] = []
  for i = 0; i < array.len(); i = i + 1 {
    if array.names[i] == "CA" {
      idx.push(i)
    }
  }
  if idx.length() == 0 {
    sb.write_string("</svg>\n")
    return sb.to_string()
  }
  let mut min_x = array.coords[idx[0]].x
  let mut max_x = min_x
  let mut min_y = array.coords[idx[0]].y
  let mut max_y = min_y
  for i in idx {
    let c = array.coords[i]
    if c.x < min_x {
      min_x = c.x
    }
    if c.x > max_x {
      max_x = c.x
    }
    if c.y < min_y {
      min_y = c.y
    }
    if c.y > max_y {
      max_y = c.y
    }
  }
  let span_x = max_x - min_x
  let span_y = max_y - min_y
  let sx = if span_x > 0.0 { (width.to_double() - 60.0) / span_x } else { 1.0 }
  let sy = if span_y > 0.0 { (height.to_double() - 20.0) / span_y } else { 1.0 }
  for i in idx {
    let c = array.coords[i]
    let cx = 20.0 + (c.x - min_x) * sx
    let cy = 20.0 + (c.y - min_y) * sy
    let rid = array.res_ids[i]
    let fill = match score_of.get(rid) {
      Some(v) => dkp_residue_color(v, scale)
      None => "#C8C8C8"
    }
    sb.write_string(
      "<circle cx=\"" +
      cx.to_string() +
      "\" cy=\"" +
      cy.to_string() +
      "\" r=\"3\" fill=\"" +
      fill +
      "\"/>\n",
    )
  }
  // 图例: 蓝白红三段色条
  let lx = width.to_double() - 30.0
  for k = 0; k < 12; k = k + 1 {
    let v = (k.to_double() - 5.5) / 5.5 * scale
    let y = 20.0 + k.to_double() * 12.0
    sb.write_string(
      "<rect x=\"" +
      lx.to_string() +
      "\" y=\"" +
      y.to_string() +
      "\" width=\"12\" height=\"12\" fill=\"" +
      dkp_residue_color(v, scale) +
      "\"/>\n",
    )
  }
  sb.write_string("</svg>\n")
  sb.to_string()
}

///|
/// top-k 姿势能量谱 SVG: 能量升序折线点图, 最低能量标注.
pub fn docking_plot_pose_energies(
  poses : Array[DockPose],
  width~ : Int32 = 420,
  height~ : Int32 = 200,
) -> String {
  let sb = StringBuilder()
  sb.write_string(dkp_svg_open(width, height))
  if poses.length() == 0 {
    sb.write_string("</svg>\n")
    return sb.to_string()
  }
  let mut e_min = poses[0].energy
  let mut e_max = e_min
  for p in poses {
    if p.energy < e_min {
      e_min = p.energy
    }
    if p.energy > e_max {
      e_max = p.energy
    }
  }
  let span = if e_max - e_min > 1.0e-9 { e_max - e_min } else { 1.0 }
  let n = poses.length()
  let x0 = 40.0
  let x1 = width.to_double() - 20.0
  let y0 = 20.0
  let y1 = height.to_double() - 30.0
  // 折线
  sb.write_string("<polyline fill=\"none\" stroke=\"#1F77B4\" points=\"")
  for i = 0; i < n; i = i + 1 {
    if i > 0 {
      sb.write_string(" ")
    }
    let x = x0 + (x1 - x0) * i.to_double() / (n - 1).to_double()
    let y = y0 + (y1 - y0) * (poses[i].energy - e_min) / span
    sb.write_string(x.to_string() + "," + y.to_string())
  }
  sb.write_string("\"/>\n")
  for i = 0; i < n; i = i + 1 {
    let x = x0 + (x1 - x0) * i.to_double() / (n - 1).to_double()
    let y = y0 + (y1 - y0) * (poses[i].energy - e_min) / span
    sb.write_string(
      "<circle cx=\"" +
      x.to_string() +
      "\" cy=\"" +
      y.to_string() +
      "\" r=\"2.5\" fill=\"#1F77B4\"/>\n",
    )
  }
  sb.write_string(
    "<text x=\"10\" y=\"" +
    (height.to_double() - 8.0).to_string() +
    "\" font-size=\"11\">best " +
    dkp_fmt1(e_min) +
    " kcal/mol  worst " +
    dkp_fmt1(e_max) +
    "  n=" +
    n.to_string() +
    "</text>\n",
  )
  sb.write_string("</svg>\n")
  sb.to_string()
}

// ---------------------------------------------------------------------------
// fpocket 类结合口袋检测 (kNN 近似 Delaunay α 球)
// ---------------------------------------------------------------------------

///|
/// 一个 α 球 (四面体外接球).
pub(all) struct AlphaSphere {
  x : Double
  y : Double
  z : Double
  /// 外接球半径 (A).
  radius : Double
  /// 四个顶点原子的受体索引.
  atom1 : Int32
  atom2 : Int32
  atom3 : Int32
  atom4 : Int32
  /// 非极性球 (四顶点均为 C/S).
  nonpolar : Bool
}

///|
/// 检测出的结合口袋.
pub(all) struct BindingPocket {
  /// 口袋中心 (小 α 球质心).
  cx : Double
  cy : Double
  cz : Double
  /// 组成口袋的 α 球.
  spheres : Array[AlphaSphere]
  /// α 球并集体积近似 (格点法, A^3).
  volume : Double
  /// 非极性 α 球占比 (0-1).
  nonpolar_ratio : Double
  /// 口袋构成残基 (α 球心 4A 邻域, labels 提供时).
  residues : Array[(String, Int32)]
  /// 简化排序分 = volume * (1 + nonpolar_ratio) (非 fpocket SVM).
  score : Double
  /// 按分降序排名 (1 起).
  mut rank : Int32
}

///|
/// 口袋检测参数.
pub(all) struct PocketParams {
  /// 每原子的近邻数 (四元组候选池).
  knn : Int32
  /// α 球最小半径 (A).
  min_alpha_radius : Double
  /// α 球最大半径 (A).
  max_alpha_radius : Double
  /// 空性判定容差 (球内原子距离须 >= r - tol).
  alpha_tolerance : Double
  /// α 球聚类距离阈值 (A).
  cluster_distance : Double
  /// 口袋最少 α 球数.
  min_spheres : Int32
  /// 体积格点步长 (A).
  grid : Double
}

///|
/// 默认参数 (对齐 fpocket 默认量级).
pub fn pocket_params() -> PocketParams {
  {
    knn: 8,
    min_alpha_radius: 1.2,
    max_alpha_radius: 7.0,
    alpha_tolerance: 0.3,
    cluster_distance: 5.0,
    min_spheres: 4,
    grid: 0.5,
  }
}

///|
/// 四点外接球: 解 2*(pj-p1).c = |pj|^2 - |p1|^2 (j=2,3,4) 的 3x3
/// 线性方程组; 共面 (行列式近 0) 时返回 None.
fn dkp_circumsphere(
  p1 : DockAtom,
  p2 : DockAtom,
  p3 : DockAtom,
  p4 : DockAtom,
) -> (Double, Double, Double, Double)? {
  // 平移到 p1 为原点再求解 (大坐标下绝对平方差的消去误差与 det 阈值
  // 同量级, 可能误判共面 — 相对量数值稳定)
  let q2 = Vector3::new(p2.x - p1.x, p2.y - p1.y, p2.z - p1.z)
  let q3 = Vector3::new(p3.x - p1.x, p3.y - p1.y, p3.z - p1.z)
  let q4 = Vector3::new(p4.x - p1.x, p4.y - p1.y, p4.z - p1.z)
  let a1 = 2.0 * q2.x
  let a2 = 2.0 * q2.y
  let a3 = 2.0 * q2.z
  let b1 = q2.x * q2.x + q2.y * q2.y + q2.z * q2.z
  let c1 = 2.0 * q3.x
  let c2 = 2.0 * q3.y
  let c3 = 2.0 * q3.z
  let d1 = q3.x * q3.x + q3.y * q3.y + q3.z * q3.z
  let e1 = 2.0 * q4.x
  let e2 = 2.0 * q4.y
  let e3 = 2.0 * q4.z
  let f1 = q4.x * q4.x + q4.y * q4.y + q4.z * q4.z
  // 3x3 行列式
  let det = a1 * (c2 * e3 - c3 * e2) -
    a2 * (c1 * e3 - c3 * e1) +
    a3 * (c1 * e2 - c2 * e1)
  if det.abs() < 1.0e-8 {
    return None
  }
  let cx = (
      b1 * (c2 * e3 - c3 * e2) -
      a2 * (d1 * e3 - c3 * f1) +
      a3 * (d1 * e2 - c2 * f1)
    ) /
    det
  let cy = (
      a1 * (d1 * e3 - c3 * f1) -
      b1 * (c1 * e3 - c3 * e1) +
      a3 * (c1 * f1 - d1 * e1)
    ) /
    det
  let cz = (
      a1 * (c2 * f1 - d1 * e2) -
      a2 * (c1 * f1 - d1 * e1) +
      b1 * (c1 * e2 - c2 * e1)
    ) /
    det
  // 平移坐标系下解出的 (cx,cy,cz) 为球心相对 p1 的位置:
  // 半径 = |c_rel| (数值稳定), 绝对球心 = p1 + c_rel
  let r = (cx * cx + cy * cy + cz * cz).sqrt()
  Some((p1.x + cx, p1.y + cy, p1.z + cz, r))
}

///|
/// 每原子 kNN 候选索引 (不含自身, 升序按距离, 平距按索引).
fn dkp_knn(atoms : Array[DockAtom], i : Int32, k : Int32) -> Array[Int32] {
  let a = atoms[i]
  let cands : Array[(Double, Int32)] = []
  for j = 0; j < atoms.length(); j = j + 1 {
    if j == i {
      continue
    }
    let b = atoms[j]
    let dx = a.x - b.x
    let dy = a.y - b.y
    let dz = a.z - b.z
    cands.push((dx * dx + dy * dy + dz * dz, j))
  }
  cands.sort_by(fn(x, y) {
    if x.0 < y.0 {
      -1
    } else if x.0 > y.0 {
      1
    } else if x.1 < y.1 {
      -1
    } else if x.1 > y.1 {
      1
    } else {
      0
    }
  })
  let out : Array[Int32] = []
  let lim = if k < cands.length() { k } else { cands.length() }
  for t = 0; t < lim; t = t + 1 {
    out.push(cands[t].1)
  }
  out
}

///|
/// 生成 α 球: 以每个原子为最小顶点锚, 其 kNN 池取三元组组成四面体,
/// 求外接球并做半径过滤与邻域空性判定 (kNN 近似 Delaunay, 非精确).
fn dkp_alpha_spheres(
  atoms : Array[DockAtom],
  knn_lists : Array[Array[Int32]],
  params : PocketParams,
) -> Array[AlphaSphere] {
  let n = atoms.length()
  let spheres : Array[AlphaSphere] = []
  let seen : Map[String, Bool] = Map([])
  for i = 0; i < n; i = i + 1 {
    let pool = knn_lists[i]
    let m = pool.length()
    if m < 3 {
      continue
    }
    for a = 0; a < m; a = a + 1 {
      let i2 = pool[a]
      if i2 <= i {
        continue
      }
      for b = a + 1; b < m; b = b + 1 {
        let i3 = pool[b]
        if i3 <= i {
          continue
        }
        for c = b + 1; c < m; c = c + 1 {
          let i4 = pool[c]
          if i4 <= i {
            continue
          }
          let sol = dkp_circumsphere(atoms[i], atoms[i2], atoms[i3], atoms[i4])
          let (cx, cy, cz, r) = match sol {
            Some(s) => s
            None => continue
          }
          if r < params.min_alpha_radius || r > params.max_alpha_radius {
            continue
          }
          // 去重键 (球心与半径 0.1A 网格)
          let kx = @math.floor(cx * 10.0).to_int()
          let ky = @math.floor(cy * 10.0).to_int()
          let kz = @math.floor(cz * 10.0).to_int()
          let kr = @math.floor(r * 10.0).to_int()
          let key = "\{kx},\{ky},\{kz},\{kr}"
          if seen.get(key) is Some(_) {
            continue
          }
          // 空性: 无任何受体原子深入球内 (r - tol)
          let mut empty = true
          let rmin = r - params.alpha_tolerance
          for j = 0; j < n; j = j + 1 {
            let ja = atoms[j]
            let dx = ja.x - cx
            let dy = ja.y - cy
            let dz = ja.z - cz
            let dist2 = dx * dx + dy * dy + dz * dz
            if dist2 < rmin * rmin {
              empty = false
              break
            }
          }
          if !empty {
            continue
          }
          seen.set(key, true)
          let nonpolar = dkp_is_nonpolar(atoms[i].element) &&
            dkp_is_nonpolar(atoms[i2].element) &&
            dkp_is_nonpolar(atoms[i3].element) &&
            dkp_is_nonpolar(atoms[i4].element)
          spheres.push(AlphaSphere::{
            x: cx,
            y: cy,
            z: cz,
            radius: r,
            atom1: i,
            atom2: i2,
            atom3: i3,
            atom4: i4,
            nonpolar,
          })
        }
      }
    }
  }
  spheres
}

///|
/// union-find 查找 (路径压缩).
fn dkp_find(parent : Array[Int32], x : Int32) -> Int32 {
  let mut root = x
  while parent[root] != root {
    root = parent[root]
  }
  let mut cur = x
  while parent[cur] != root {
    let nxt = parent[cur]
    parent[cur] = root
    cur = nxt
  }
  root
}

///|
/// 检测结合口袋 (fpocket 类).
///
/// 流程: kNN 池四元组 α 球生成 (外接球 + 空性 + 半径过滤) ->
/// 距离阈值 union-find 聚类 -> 每簇表征 (中心/体积/极性比/残基/
/// 排序分) -> 过滤 min_spheres -> score 降序排名.
///
/// labels 与 receptor 平行 (残基名, 残基编号); 传空数组则残基归属
/// 为空. 体积为 α 球并集格点计数 (确定性).
pub fn docking_detect_pockets(
  receptor : Array[DockAtom],
  labels~ : Array[(String, Int32)] = [],
  params~ : PocketParams = pocket_params(),
) -> Array[BindingPocket] {
  let n = receptor.length()
  if n < 4 {
    return []
  }
  let knn_lists : Array[Array[Int32]] = Array(capacity=n)
  for i = 0; i < n; i = i + 1 {
    knn_lists.push(dkp_knn(receptor, i, params.knn))
  }
  let spheres = dkp_alpha_spheres(receptor, knn_lists, params)
  // union-find 聚类
  let parent : Array[Int32] = Array(capacity=spheres.length())
  for i = 0; i < spheres.length(); i = i + 1 {
    parent.push(i)
  }
  let cd2 = params.cluster_distance * params.cluster_distance
  for i = 0; i < spheres.length(); i = i + 1 {
    for j = i + 1; j < spheres.length(); j = j + 1 {
      let dx = spheres[i].x - spheres[j].x
      let dy = spheres[i].y - spheres[j].y
      let dz = spheres[i].z - spheres[j].z
      if dx * dx + dy * dy + dz * dz < cd2 {
        let ri = dkp_find(parent, i)
        let rj = dkp_find(parent, j)
        if ri != rj {
          parent[ri] = rj
        }
      }
    }
  }
  // 分簇
  let clusters : Map[Int32, Array[AlphaSphere]] = Map([])
  for i = 0; i < spheres.length(); i = i + 1 {
    let r = dkp_find(parent, i)
    match clusters.get(r) {
      Some(arr) => arr.push(spheres[i])
      None => clusters.set(r, [spheres[i]])
    }
  }
  let pockets : Array[BindingPocket] = []
  for _, spheres in clusters {
    if spheres.length() < params.min_spheres {
      continue
    }
    // 中心: 质心
    let mut sx = 0.0
    let mut sy = 0.0
    let mut sz = 0.0
    let mut n_nonpolar = 0
    for s in spheres {
      sx = sx + s.x
      sy = sy + s.y
      sz = sz + s.z
      if s.nonpolar {
        n_nonpolar = n_nonpolar + 1
      }
    }
    let m = spheres.length().to_double()
    // 体积: α 球并集格点计数
    let mut lo_x = spheres[0].x
    let mut hi_x = lo_x
    let mut lo_y = spheres[0].y
    let mut hi_y = lo_y
    let mut lo_z = spheres[0].z
    let mut hi_z = lo_z
    for s in spheres {
      if s.x - s.radius < lo_x {
        lo_x = s.x - s.radius
      }
      if s.x + s.radius > hi_x {
        hi_x = s.x + s.radius
      }
      if s.y - s.radius < lo_y {
        lo_y = s.y - s.radius
      }
      if s.y + s.radius > hi_y {
        hi_y = s.y + s.radius
      }
      if s.z - s.radius < lo_z {
        lo_z = s.z - s.radius
      }
      if s.z + s.radius > hi_z {
        hi_z = s.z + s.radius
      }
    }
    let mut n_inside = 0
    let g = params.grid
    let mut gx = lo_x
    while gx <= hi_x {
      let mut gy = lo_y
      while gy <= hi_y {
        let mut gz = lo_z
        while gz <= hi_z {
          let mut inside = false
          for s in spheres {
            let dx = gx - s.x
            let dy = gy - s.y
            let dz = gz - s.z
            if dx * dx + dy * dy + dz * dz <= s.radius * s.radius {
              inside = true
              break
            }
          }
          if inside {
            n_inside = n_inside + 1
          }
          gz = gz + g
        }
        gy = gy + g
      }
      gx = gx + g
    }
    let cell = g * g * g
    let volume = n_inside.to_double() * cell
    let nonpolar_ratio = n_nonpolar.to_double() / m
    // 残基归属: α 球心 4A 邻域受体原子
    let residues : Array[(String, Int32)] = []
    if labels.length() > 0 {
      let seen_res : Map[(String, Int32), Bool] = Map([])
      for s in spheres {
        for j = 0; j < n; j = j + 1 {
          let ja = receptor[j]
          let dx = ja.x - s.x
          let dy = ja.y - s.y
          let dz = ja.z - s.z
          let dist2 = dx * dx + dy * dy + dz * dz
          let r2 = (s.radius + 4.0) * (s.radius + 4.0)
          if dist2 <= r2 && j < labels.length() {
            let key = labels[j]
            if seen_res.get(key) is None {
              seen_res.set(key, true)
              residues.push(key)
            }
          }
        }
      }
      residues.sort_by(fn(a, b) {
        if a.1 < b.1 {
          -1
        } else if a.1 > b.1 {
          1
        } else if a.0 < b.0 {
          -1
        } else if a.0 > b.0 {
          1
        } else {
          0
        }
      })
    }
    let score = volume * (1.0 + nonpolar_ratio)
    pockets.push(BindingPocket::{
      cx: sx / m,
      cy: sy / m,
      cz: sz / m,
      spheres,
      volume,
      nonpolar_ratio,
      residues,
      score,
      rank: 0,
    })
  }
  pockets.sort_by(fn(a, b) {
    if a.score > b.score {
      -1
    } else if a.score < b.score {
      1
    } else {
      0
    }
  })
  for i = 0; i < pockets.length(); i = i + 1 {
    pockets[i].rank = i + 1
  }
  pockets
}

// ---------------------------------------------------------------------------
// 口袋可视化 (SVG)
// ---------------------------------------------------------------------------

///|
/// 口袋叠加 SVG: 受体原子 x/y 投影灰点 + 各口袋 α 球按排名着色圆圈
/// (半径 = α 球半径), 附排名图例. 默认画前 6 个口袋.
pub fn docking_plot_pockets(
  receptor : Array[DockAtom],
  pockets : Array[BindingPocket],
  width~ : Int32 = 460,
  height~ : Int32 = 380,
  top~ : Int32 = 6,
) -> String {
  let sb = StringBuilder()
  sb.write_string(dkp_svg_open(width, height))
  if receptor.length() == 0 {
    sb.write_string("</svg>\n")
    return sb.to_string()
  }
  let mut min_x = receptor[0].x
  let mut max_x = min_x
  let mut min_y = receptor[0].y
  let mut max_y = min_y
  for a in receptor {
    if a.x < min_x {
      min_x = a.x
    }
    if a.x > max_x {
      max_x = a.x
    }
    if a.y < min_y {
      min_y = a.y
    }
    if a.y > max_y {
      max_y = a.y
    }
  }
  // 口袋 α 球也纳入包围盒
  let lim = if top < pockets.length() { top } else { pockets.length() }
  for pi = 0; pi < lim; pi = pi + 1 {
    for s in pockets[pi].spheres {
      if s.x - s.radius < min_x {
        min_x = s.x - s.radius
      }
      if s.x + s.radius > max_x {
        max_x = s.x + s.radius
      }
      if s.y - s.radius < min_y {
        min_y = s.y - s.radius
      }
      if s.y + s.radius > max_y {
        max_y = s.y + s.radius
      }
    }
  }
  let span_x = max_x - min_x
  let span_y = max_y - min_y
  let scale = if span_x > span_y {
    if span_x > 0.0 {
      (width.to_double() - 30.0) / span_x
    } else {
      1.0
    }
  } else if span_y > 0.0 {
    (height.to_double() - 30.0) / span_y
  } else {
    1.0
  }
  let px = fn(x : Double) -> String { (10.0 + (x - min_x) * scale).to_string() }
  let py = fn(y : Double) -> String { (10.0 + (y - min_y) * scale).to_string() }
  let colors : Array[String] = [
    "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#A65628",
  ]
  for a in receptor {
    sb.write_string(
      "<circle cx=\"" +
      px(a.x) +
      "\" cy=\"" +
      py(a.y) +
      "\" r=\"2\" fill=\"#B0B0B0\"/>\n",
    )
  }
  for pi = 0; pi < lim; pi = pi + 1 {
    let color = colors[pi % colors.length()]
    for s in pockets[pi].spheres {
      let r = s.radius * scale
      let r = if r < 1.5 { 1.5 } else { r }
      sb.write_string(
        "<circle cx=\"" +
        px(s.x) +
        "\" cy=\"" +
        py(s.y) +
        "\" r=\"" +
        r.to_string() +
        "\" fill=\"" +
        color +
        "\" fill-opacity=\"0.25\" stroke=\"" +
        color +
        "\"/>\n",
      )
    }
    let cx0 = 10.0 + (pockets[pi].cx - min_x) * scale
    let cy0 = 10.0 + (pockets[pi].cy - min_y) * scale
    sb.write_string(
      "<text x=\"" +
      cx0.to_string() +
      "\" y=\"" +
      cy0.to_string() +
      "\" font-size=\"11\">" +
      "#" +
      pockets[pi].rank.to_string() +
      "</text>\n",
    )
  }
  // 图例
  for pi = 0; pi < lim; pi = pi + 1 {
    let color = colors[pi % colors.length()]
    let y = 14.0 + pi.to_double() * 16.0
    sb.write_string(
      "<rect x=\"" +
      (width.to_double() - 60.0).to_string() +
      "\" y=\"" +
      y.to_string() +
      "\" width=\"10\" height=\"10\" fill=\"" +
      color +
      "\"/>\n<text x=\"" +
      (width.to_double() - 46.0).to_string() +
      "\" y=\"" +
      (y + 9.0).to_string() +
      "\" font-size=\"10\">#" +
      pockets[pi].rank.to_string() +
      " v=" +
      dkp_fmt1(pockets[pi].volume) +
      "</text>\n",
    )
  }
  sb.write_string("</svg>\n")
  sb.to_string()
}
