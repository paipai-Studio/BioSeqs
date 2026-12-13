/// flexibility_analysis.mbt — B-factor 之外的柔性分析: RMSF + PCA + 自由能景观.
///
/// 静态 B-factor 统计见 bfactor_analysis.mbt; 本模块从轨迹 (逐帧坐标,
/// 与 Universe/AtomArray/DCD 等轨迹栈解耦的 Array[Array[Vector3]] 表示)
/// 提取三类动力学柔性信息, 对标 MDAnalysis rms.RMSF / pca 与
/// FEL (free energy landscape) 分析惯例:
///
/// 1. RMSF 分析层: 逐帧真 Kabsch 对齐 (复用 quaternion_superimposer, 修复
///    mda_rmsf 简化版无旋转的偏差) → 逐原子 RMSF → 逐残基聚合 (CA 级/残基
///    分组) → 柔性段检测 (连续超阈值区段) → RMSF↔B-factor 交叉验证
///    (Pearson/Spearman) → RMSF 曲线 SVG (柔性段高亮);
/// 2. PCA 分析层: 逐帧质心平移 + 可选真 Kabsch 旋转对齐 → 3N 协方差
///    (linalg_jacobi 权威分解) → 特征值/方差比/投影轨迹 (FlxPcaResult)
///    + cosine content 收敛判据 (Hess 2002 语义) + 逐原子模式 mobility
///    |v|² → PC1-PC2 投影散点 SVG (时间渐变) + 模式 mobility profile SVG;
/// 3. 自由能景观: 两个集体变量 (默认 PC1/PC2 投影, 亦可为 Rg/端距等任意
///    逐帧标量) → 2D 直方图 → F = −kBT·ln(P/Pmax) (kBT 按 kBT/kcal/mol/
///    kJ/mol 单位换算, 可选 3×3 高斯平滑) → 局部极小 + 洪泛盆地
///    (ΔF ≤ barrier) → FEL SVG (热图 + marching squares 等值线 + 极小值
///    十字标注 + 色条).
///
/// AtomArray 层提供轨迹便捷管道: flex_ca_frames 逐帧 CA 提取 →
/// flex_rmsf_traj / flex_pca_traj / flex_fel_traj / flex_bfactor_corr.
///
/// 诚实声明 (与 MDAnalysis / bio3d / MD-TASK 等的差距):
/// - RMSF 对齐为单 pass fit-to-reference (第一帧), 未做 fit-to-mean 的
///   迭代自洽 (差异通常 <1%);
/// - PCA 3N 协方差 Jacobi 为 O((3N)³), 建议 ≤150 CA; 旋转对齐为逐帧
///   最小二乘 Kabsch, 未考虑 PBC 复像拆分 (unwrapping);
/// - cosine content 采用归一化内积形式 (Hess 2002), 阈值 0.5 为惯例
///   提示而非硬判据;
/// - FEL 为直方图 + 可选 3×3 平滑的粗粒化景观, 非 KDE/自适应网格;
///   盆地为 ΔF 阈值洪泛, 非 MEPT 分子峰值追踪;
///   等值线为教学级 marching squares (未采样格视为高值空洞);
/// - 柔性段检测为 mean+std 阈值连续区段, 非 DSSP/二级结构感知;
/// - 筛查/教学级定位, 不作生产精度替代 (与 mda_*/structure_search 同).

// ---------------------------------------------------------------------------
// 内部 helper (flx_ 前缀)
// ---------------------------------------------------------------------------

///|
/// Double 两位小数格式 (复用 structure_search 的 tms_fmt2 语义).
fn flx_fmt2(x : Double) -> String {
  tms_fmt2(x)
}

///|
/// Vector3 → QsPoint 转换.
fn flx_to_qs(pts : Array[Vector3]) -> Array[QsPoint] {
  let out : Array[QsPoint] = Array(capacity=pts.length())
  for p in pts {
    out.push(QsPoint::new(p.x, p.y, p.z))
  }
  out
}

///|
/// QsPoint → Vector3 转换.
fn flx_to_v3(pts : Array[QsPoint]) -> Array[Vector3] {
  let out : Array[Vector3] = Array(capacity=pts.length())
  for p in pts {
    out.push(Vector3::new(p.x, p.y, p.z))
  }
  out
}

///|
/// 逐帧质心平移对齐 (每帧平移到自身质心在原点).
fn flx_center_frames(frames : Array[Array[Vector3]]) -> Array[Array[Vector3]] {
  let out : Array[Array[Vector3]] = Array(capacity=frames.length())
  for fr in frames {
    let n = fr.length()
    if n == 0 {
      out.push(fr)
      continue
    }
    let mut sx = 0.0
    let mut sy = 0.0
    let mut sz = 0.0
    for p in fr {
      sx = sx + p.x
      sy = sy + p.y
      sz = sz + p.z
    }
    let cx = sx / n.to_double()
    let cy = sy / n.to_double()
    let cz = sz / n.to_double()
    let centered : Array[Vector3] = Array(capacity=n)
    for p in fr {
      centered.push(Vector3::new(p.x - cx, p.y - cy, p.z - cz))
    }
    out.push(centered)
  }
  out
}

///|
/// 逐帧刚体 Kabsch 对齐到参考 (mob → ref 坐标系), 返回对齐后的帧数组.
fn flx_kabsch_align(
  frames : Array[Array[Vector3]],
  ref_coords : Array[Vector3],
) -> Array[Array[Vector3]] {
  let ref_q = flx_to_qs(ref_coords)
  let out : Array[Array[Vector3]] = Array(capacity=frames.length())
  for fr in frames {
    let n = if fr.length() < ref_coords.length() {
      fr.length()
    } else {
      ref_coords.length()
    }
    if n == 0 {
      out.push(fr)
      continue
    }
    let mob_q : Array[QsPoint] = Array(capacity=n)
    let ref_sub : Array[QsPoint] = Array(capacity=n)
    let mut i = 0
    while i < n {
      mob_q.push(QsPoint::new(fr[i].x, fr[i].y, fr[i].z))
      ref_sub.push(ref_q[i])
      i = i + 1
    }
    let r = qs_superimpose(ref_sub, mob_q)
    let aligned_q = qs_apply_transform(mob_q, r.rotation, r.translation)
    let aligned = flx_to_v3(aligned_q)
    // 帧长超参考的部分原样保留
    if fr.length() > n {
      let full : Array[Vector3] = Array(capacity=fr.length())
      for p in aligned {
        full.push(p)
      }
      let mut k = n
      while k < fr.length() {
        full.push(fr[k])
        k = k + 1
      }
      out.push(full)
    } else {
      out.push(aligned)
    }
  }
  out
}

///|
/// 平均结构 (逐原子坐标平均).
fn flx_mean_structure(frames : Array[Array[Vector3]]) -> Array[Vector3] {
  let n_frames = frames.length()
  let mean : Array[Vector3] = Array(capacity=if n_frames > 0 {
    frames[0].length()
  } else {
    0
  })
  if n_frames == 0 {
    return mean
  }
  let n_atoms = frames[0].length()
  let mut i = 0
  while i < n_atoms {
    let mut sx = 0.0
    let mut sy = 0.0
    let mut sz = 0.0
    for fr in frames {
      if i < fr.length() {
        sx = sx + fr[i].x
        sy = sy + fr[i].y
        sz = sz + fr[i].z
      }
    }
    let nf = n_frames.to_double()
    mean.push(Vector3::new(sx / nf, sy / nf, sz / nf))
    i = i + 1
  }
  mean
}

///|
/// Pearson 相关系数 (r), 长度不等或方差为零返回 0.0.
fn flx_pearson(a : Array[Double], b : Array[Double]) -> Double {
  let n = if a.length() < b.length() { a.length() } else { b.length() }
  if n < 2 {
    return 0.0
  }
  let mut sa = 0.0
  let mut sb = 0.0
  let mut i = 0
  while i < n {
    sa = sa + a[i]
    sb = sb + b[i]
    i = i + 1
  }
  let ma = sa / n.to_double()
  let mb = sb / n.to_double()
  let mut cov = 0.0
  let mut va = 0.0
  let mut vb = 0.0
  i = 0
  while i < n {
    let da = a[i] - ma
    let db = b[i] - mb
    cov = cov + da * db
    va = va + da * da
    vb = vb + db * db
    i = i + 1
  }
  if va <= 0.0 || vb <= 0.0 {
    return 0.0
  }
  cov / (va * vb).sqrt()
}

///|
/// Spearman 秩相关系数 (平均秩处理并列).
fn flx_spearman(a : Array[Double], b : Array[Double]) -> Double {
  let n = if a.length() < b.length() { a.length() } else { b.length() }
  if n < 2 {
    return 0.0
  }
  // 平均秩
  fn avg_ranks(v : Array[Double]) -> Array[Double] {
    let order : Array[Int] = Array(capacity=n)
    let mut i = 0
    while i < n {
      order.push(i)
      i = i + 1
    }
    order.sort_by(fn(x, y) {
      if v[x] < v[y] {
        -1
      } else if v[x] > v[y] {
        1
      } else {
        0
      }
    })
    let ranks : Array[Double] = Array::make(n, 0.0)
    let mut i = 0
    while i < n {
      // 并列同值共享平均秩
      let mut j = i
      while j + 1 < n && v[order[j + 1]] == v[order[i]] {
        j = j + 1
      }
      let r = (i + j).to_double() / 2.0 + 1.0
      let mut k = i
      while k <= j {
        ranks[order[k]] = r
        k = k + 1
      }
      i = j + 1
    }
    ranks
  }
  let ra = avg_ranks(a)
  let rb = avg_ranks(b)
  flx_pearson(ra, rb)
}

///|
/// 回转半径 Rg (Å): sqrt(Σ|p−质心|²/n). 常用 FEL 集体变量.
pub fn flx_radius_of_gyration(coords : Array[Vector3]) -> Double {
  let n = coords.length()
  if n == 0 {
    return 0.0
  }
  let mut sx = 0.0
  let mut sy = 0.0
  let mut sz = 0.0
  for p in coords {
    sx = sx + p.x
    sy = sy + p.y
    sz = sz + p.z
  }
  let cx = sx / n.to_double()
  let cy = sy / n.to_double()
  let cz = sz / n.to_double()
  let mut sum = 0.0
  for p in coords {
    let dx = p.x - cx
    let dy = p.y - cy
    let dz = p.z - cz
    sum = sum + dx * dx + dy * dy + dz * dz
  }
  (sum / n.to_double()).sqrt()
}

// ---------------------------------------------------------------------------
// A. RMSF 分析层
// ---------------------------------------------------------------------------

///|
/// RMSF 分析结果.
pub(all) struct FlxRmsfResult {
  /// 逐原子 RMSF (Å).
  rmsf_per_atom : Array[Double]
  /// 逐帧 best-fit RMSD (Å, 相对参考).
  frame_rmsds : Array[Double]
  /// 对齐后的平均结构 (Å).
  mean_structure : Array[Vector3]
  /// 原子数.
  n_atoms : Int32
  /// 帧数.
  n_frames : Int32
}

///|
/// 逐帧刚体对齐的 RMSF: 每帧先真 Kabsch (旋转+平移) 对齐到 `ref` (默认
/// 第一帧), 再相对对齐帧的平均结构计算逐原子均方根涨落; 同时返回逐帧
/// best-fit RMSD. 修复 mda_rmsf 无旋转对齐的偏差.
pub fn flx_rmsf_aligned(
  frames : Array[Array[Vector3]],
  reference~ : Array[Vector3] = Array(capacity=0),
) -> FlxRmsfResult {
  let n_frames = frames.length()
  if n_frames == 0 || frames[0].length() == 0 {
    return FlxRmsfResult::{
      rmsf_per_atom: [],
      frame_rmsds: [],
      mean_structure: [],
      n_atoms: 0,
      n_frames: n_frames,
    }
  }
  // 帧长一致化: 帧间长度不一致会越界 — 截断到最短帧 (教学级契约, 混合
  // 长度轨迹语义由调用方负责)
  let mut min_len = frames[0].length()
  for fr in frames {
    if fr.length() < min_len {
      min_len = fr.length()
    }
  }
  if min_len == 0 {
    return FlxRmsfResult::{
      rmsf_per_atom: [],
      frame_rmsds: [],
      mean_structure: [],
      n_atoms: 0,
      n_frames: n_frames,
    }
  }
  let normalized : Array[Array[Vector3]] = Array(capacity=n_frames)
  for fr in frames {
    if fr.length() == min_len {
      normalized.push(fr)
    } else {
      let cut : Array[Vector3] = Array(capacity=min_len)
      let mut k = 0
      while k < min_len {
        cut.push(fr[k])
        k = k + 1
      }
      normalized.push(cut)
    }
  }
  let n_atoms = normalized[0].length()
  let ref_coords = if reference.length() == n_atoms {
    reference
  } else {
    normalized[0]
  }
  let aligned = flx_kabsch_align(normalized, ref_coords)
  // 逐帧 best-fit RMSD (对齐后相对参考)
  let rmsds : Array[Double] = Array(capacity=n_frames)
  for fr in aligned {
    let mut sum = 0.0
    let mut i = 0
    while i < n_atoms {
      let dx = fr[i].x - ref_coords[i].x
      let dy = fr[i].y - ref_coords[i].y
      let dz = fr[i].z - ref_coords[i].z
      sum = sum + dx * dx + dy * dy + dz * dz
      i = i + 1
    }
    rmsds.push((sum / n_atoms.to_double()).sqrt())
  }
  // 相对平均结构的 RMSF
  let mean = flx_mean_structure(aligned)
  let rmsf : Array[Double] = Array(capacity=n_atoms)
  let mut i = 0
  while i < n_atoms {
    let mut sum = 0.0
    for fr in aligned {
      let dx = fr[i].x - mean[i].x
      let dy = fr[i].y - mean[i].y
      let dz = fr[i].z - mean[i].z
      sum = sum + dx * dx + dy * dy + dz * dz
    }
    rmsf.push((sum / n_frames.to_double()).sqrt())
    i = i + 1
  }
  FlxRmsfResult::{
    rmsf_per_atom: rmsf,
    frame_rmsds: rmsds,
    mean_structure: mean,
    n_atoms,
    n_frames,
  }
}

///|
/// 逐残基聚合 RMSF: 每残基取其原子组的 RMSF 均值 (CA-only 轨迹时每残基
/// 恰好一个原子). `res_groups[k]` 为第 k 个残基的原子索引数组.
pub fn flx_rmsf_per_residue(
  rmsf_per_atom : Array[Double],
  res_groups : Array[Array[Int32]],
) -> Array[Double] {
  let out : Array[Double] = Array(capacity=res_groups.length())
  for g in res_groups {
    if g.length() == 0 {
      out.push(0.0)
      continue
    }
    let mut sum = 0.0
    for a in g {
      if a >= 0 && a < rmsf_per_atom.length() {
        sum = sum + rmsf_per_atom[a]
      }
    }
    out.push(sum / g.length().to_double())
  }
  out
}

///|
/// 一个高柔性区段 (连续超阈值残基).
pub(all) struct FlxFlexSegment {
  /// 起始残基编号.
  start_res : Int32
  /// 结束残基编号.
  end_res : Int32
  /// 区段内峰值 RMSF (Å).
  peak_rmsf : Double
  /// 残基数.
  length : Int32
  /// 起始/结束在输入数组中的下标 (多链 res_ids 重复时高亮定位用索引
  /// 而非 res_id 回查).
  start_idx : Int
  end_idx : Int
}

///|
/// 柔性段检测: RMSF 超过 `cutoff` 的连续残基区段 (cutoff 默认 mean+1·std).
/// 按残基顺序扫描, 单残基超阈值也计为一段.
pub fn flx_flexible_segments(
  res_ids : Array[Int32],
  rmsf_per_res : Array[Double],
  cutoff~ : Double = -1.0,
) -> Array[FlxFlexSegment] {
  let n = if res_ids.length() < rmsf_per_res.length() {
    res_ids.length()
  } else {
    rmsf_per_res.length()
  }
  if n == 0 {
    return []
  }
  // 默认阈值: mean + 1·std
  let thr = if cutoff >= 0.0 {
    cutoff
  } else {
    let mut s = 0.0
    let mut i = 0
    while i < n {
      s = s + rmsf_per_res[i]
      i = i + 1
    }
    let m = s / n.to_double()
    let mut v = 0.0
    i = 0
    while i < n {
      let d = rmsf_per_res[i] - m
      v = v + d * d
      i = i + 1
    }
    m + (v / n.to_double()).sqrt()
  }
  let segs : Array[FlxFlexSegment] = []
  let mut i = 0
  while i < n {
    if rmsf_per_res[i] > thr {
      let start = i
      let mut peak = rmsf_per_res[i]
      while i < n && rmsf_per_res[i] > thr {
        if rmsf_per_res[i] > peak {
          peak = rmsf_per_res[i]
        }
        i = i + 1
      }
      segs.push(
        FlxFlexSegment::{
          start_res: res_ids[start],
          end_res: res_ids[i - 1],
          peak_rmsf: peak,
          length: (i - start),
          start_idx: start,
          end_idx: i - 1,
        },
      )
    } else {
      i = i + 1
    }
  }
  segs
}

///|
/// RMSF ↔ B-factor 交叉验证: 返回 (Pearson r, Spearman ρ).
/// 正相关支持"实验 B 因子反映热柔性"的解读.
pub fn flx_bfactor_correlation(
  rmsf : Array[Double],
  bfactors : Array[Double],
) -> (Double, Double) {
  (flx_pearson(rmsf, bfactors), flx_spearman(rmsf, bfactors))
}

///|
/// RMSF 曲线 SVG: 逐残基 RMSF 折线 + 柔性段高亮带 + 阈值虚线.
pub fn flx_plot_rmsf(
  res_ids : Array[Int32],
  rmsf_per_res : Array[Double],
  segments~ : Array[FlxFlexSegment] = [],
  width~ : Int32 = 520,
  height~ : Int32 = 260,
) -> String {
  let sb = StringBuilder()
  sb.write_string(dkp_svg_open(width, height))
  let n = if res_ids.length() < rmsf_per_res.length() {
    res_ids.length()
  } else {
    rmsf_per_res.length()
  }
  sb.write_string(
    "<text x=\"8\" y=\"16\" font-size=\"11\">per-residue RMSF (n=" +
    n.to_string() +
    ")</text>\n",
  )
  if n == 0 {
    sb.write_string("</svg>\n")
    return sb.to_string()
  }
  let mut dmax = 0.0
  let mut dsum = 0.0
  let mut vi = 0
  while vi < n {
    let v = rmsf_per_res[vi]
    if v > dmax {
      dmax = v
    }
    dsum = dsum + v
    vi = vi + 1
  }
  let dmean = dsum / n.to_double()
  if dmax <= 0.0 {
    dmax = 1.0
  }
  let y_max = dmax * 1.2
  let ox = 46.0
  let oy = 26.0
  let plot_w = width.to_double() - ox - 16.0
  let plot_h = height.to_double() - oy - 40.0
  let step = plot_w / (n.to_double() - 1.0).max(1.0)
  // 柔性段高亮带 (优先用段内携带的数组下标 — 多链 res_ids 重复时
  // res_id 回查会错位; 旧调用方传入的手工段无索引时回退 res_id 匹配)
  for seg in segments {
    let mut i0 = seg.start_idx
    let mut i1 = seg.end_idx
    if i0 < 0 || i1 < 0 || i0 >= n || i1 >= n || i1 < i0 {
      let mut found0 = false
      let mut found1 = false
      let mut k = 0
      while k < n && (!found0 || !found1) {
        if !found0 && res_ids[k] == seg.start_res {
          i0 = k
          found0 = true
        }
        if !found1 && res_ids[k] == seg.end_res {
          i1 = k
          found1 = true
        }
        k = k + 1
      }
      if !found0 || !found1 || i1 < i0 {
        continue
      }
    }
    if i1 >= i0 {
      sb.write_string(
        "<rect x=\"" +
        dkp_fmt1(ox + i0.to_double() * step - step / 2.0) +
        "\" y=\"" +
        dkp_fmt1(oy) +
        "\" width=\"" +
        dkp_fmt1((i1 - i0 + 1).to_double() * step) +
        "\" height=\"" +
        dkp_fmt1(plot_h) +
        "\" fill=\"#FF7F00\" fill-opacity=\"0.15\"/>\n",
      )
    }
  }
  // RMSF 折线
  let mut points = ""
  let mut k = 0
  while k < n {
    if k > 0 {
      points = points + " "
    }
    let x = ox + k.to_double() * step
    let y = oy + (1.0 - rmsf_per_res[k] / y_max) * plot_h
    points = points + dkp_fmt1(x) + "," + dkp_fmt1(y)
    k = k + 1
  }
  sb.write_string(
    "<polyline points=\"" +
    points +
    "\" fill=\"none\" stroke=\"#2166AC\" stroke-width=\"1.4\"/>\n",
  )
  // 均值线
  let ym = oy + (1.0 - dmean / y_max) * plot_h
  sb.write_string(
    "<line x1=\"" +
    dkp_fmt1(ox) +
    "\" y1=\"" +
    dkp_fmt1(ym) +
    "\" x2=\"" +
    dkp_fmt1(ox + plot_w) +
    "\" y2=\"" +
    dkp_fmt1(ym) +
    "\" stroke=\"#888888\" stroke-dasharray=\"5 3\"/>\n" +
    "<text x=\"" +
    dkp_fmt1(ox + plot_w - 60.0) +
    "\" y=\"" +
    dkp_fmt1(ym - 3.0) +
    "\" font-size=\"9\" fill=\"#888888\">mean=" +
    flx_fmt2(dmean) +
    "</text>\n",
  )
  // 轴刻度: 残基编号 4 个
  let mut t = 0
  while t <= 3 {
    let idx = @math.floor(t.to_double() * (n - 1).to_double() / 3.0 + 0.5).to_int()
    if idx >= 0 && idx < n {
      sb.write_string(
        "<text x=\"" +
        dkp_fmt1(ox + idx.to_double() * step) +
        "\" y=\"" +
        dkp_fmt1(height.to_double() - 22.0) +
        "\" font-size=\"9\" text-anchor=\"middle\">" +
        res_ids[idx].to_string() +
        "</text>\n",
      )
    }
    t = t + 1
  }
  sb.write_string(
    "<text x=\"" +
    dkp_fmt1(ox + plot_w / 2.0) +
    "\" y=\"" +
    dkp_fmt1(height.to_double() - 6.0) +
    "\" font-size=\"9\" text-anchor=\"middle\">residue</text>\n" +
    "<text x=\"6\" y=\"" +
    dkp_fmt1(oy + 8.0) +
    "\" font-size=\"9\">Å</text>\n",
  )
  sb.write_string("</svg>\n")
  sb.to_string()
}

// ---------------------------------------------------------------------------
// B. PCA 分析层
// ---------------------------------------------------------------------------

///|
/// 轨迹 PCA 结果 (CA 级或任意原子级, 输入逐帧坐标).
pub(all) struct FlxPcaResult {
  /// 原子数.
  n_atoms : Int32
  /// 帧数.
  n_frames : Int32
  /// 特征值 (降序, Å²).
  eigenvalues : Array[Double]
  /// 各 PC 解释方差比例.
  variance_explained : Array[Double]
  /// 投影轨迹, shape (n_frames, n_modes).
  projections : Array[Array[Double]]
  /// 前 n_modes 模式的特征向量, shape (n_modes, n_atoms) — 每模式每原子
  /// 的 3D 分量 (mode_vectors[k][a] 为模式 k 在原子 a 的方向).
  mode_vectors : Array[Array[Vector3]]
  /// 对齐后的平均结构.
  mean_structure : Array[Vector3]
  /// 是否做了 Kabsch 旋转对齐 (false 时仅质心平移).
  rotated : Bool
}

///|
/// 轨迹 PCA: 逐帧质心平移 (+`rotate~` 时真 Kabsch 对齐到第一帧) →
/// 3N 协方差 (linalg_jacobi) → 降序特征分解 → 投影轨迹.
/// 3N×3N Jacobi 为 O((3N)³), 建议 ≤150 原子.
pub fn flx_pca(
  frames : Array[Array[Vector3]],
  n_modes~ : Int32 = 2,
  rotate~ : Bool = true,
) -> FlxPcaResult {
  let n_frames = frames.length()
  let empty = FlxPcaResult::{
    n_atoms: 0,
    n_frames: n_frames,
    eigenvalues: [],
    variance_explained: [],
    projections: [],
    mode_vectors: [],
    mean_structure: [],
    rotated: false,
  }
  if n_frames < 2 || frames[0].length() == 0 {
    return empty
  }
  // 帧长一致化: 帧间长度不一致会越界 — 截断到最短帧 (教学级契约)
  let mut min_len = frames[0].length()
  for fr in frames {
    if fr.length() < min_len {
      min_len = fr.length()
    }
  }
  let normalized : Array[Array[Vector3]] = Array(capacity=n_frames)
  for fr in frames {
    if fr.length() == min_len {
      normalized.push(fr)
    } else {
      let cut : Array[Vector3] = Array(capacity=min_len)
      let mut k = 0
      while k < min_len {
        cut.push(fr[k])
        k = k + 1
      }
      normalized.push(cut)
    }
  }
  let n_atoms = normalized[0].length()
  let dim = 3 * n_atoms
  // 对齐
  let aligned = if rotate {
    flx_kabsch_align(flx_center_frames(normalized), normalized[0])
  } else {
    flx_center_frames(normalized)
  }
  let mean = flx_mean_structure(aligned)
  // 协方差 (3N×3N, 样本 n_frames−1 归一 — 数值随特征值等比缩放, 不影响 PCA)
  let cov : Array[Array[Double]] = Array::make(dim.to_int(), [])
  let mut i = 0
  while i < dim {
    cov[i] = Array::make(dim.to_int(), 0.0)
    i = i + 1
  }
  for fr in aligned {
    let disp : Array[Double] = Array(capacity=dim)
    let mut a = 0
    while a < n_atoms {
      disp.push(fr[a].x - mean[a].x)
      disp.push(fr[a].y - mean[a].y)
      disp.push(fr[a].z - mean[a].z)
      a = a + 1
    }
    let mut p = 0
    while p < dim {
      let mut q = p
      while q < dim {
        let v = disp[p] * disp[q]
        cov[p][q] = cov[p][q] + v
        cov[q][p] = cov[q][p] + v
        q = q + 1
      }
      p = p + 1
    }
  }
  let nf = (n_frames - 1).to_double()
  let mut p = 0
  while p < dim {
    let mut q = p
    while q < dim {
      cov[p][q] = cov[p][q] / nf
      cov[q][p] = cov[q][p] / nf
      q = q + 1
    }
    p = p + 1
  }
  // Jacobi 每轮消去一个最大非对角元, dim 维需 O(dim²) 轮收敛 — 上限取 dim×30
  let max_iter = if dim * 30 > 200 { dim * 30 } else { 200 }
  let (eig_raw, vec_raw) = linalg_jacobi(cov, dim, max_iter)
  let (eigvals, eigvecs) = linalg_sort_eigen(eig_raw, vec_raw, dim)
  // 模式数截取 (非负特征值)
  let mut n_kept = 0
  let mut i = 0
  while i < dim && i < n_modes && eigvals[i] > 1.0e-12 {
    n_kept = n_kept + 1
    i = i + 1
  }
  if n_kept == 0 {
    return empty
  }
  // 方差比 (对非负特征值求和)
  let mut eig_sum = 0.0
  i = 0
  while i < dim {
    if eigvals[i] > 0.0 {
      eig_sum = eig_sum + eigvals[i]
    }
    i = i + 1
  }
  let ve : Array[Double] = Array(capacity=n_kept)
  let mut k = 0
  while k < n_kept {
    ve.push(
      if eig_sum > 0.0 {
        eigvals[k] / eig_sum
      } else {
        0.0
      },
    )
    k = k + 1
  }
  // 投影
  let projs : Array[Array[Double]] = Array(capacity=n_frames)
  for fr in aligned {
    let disp : Array[Double] = Array(capacity=dim)
    let mut a = 0
    while a < n_atoms {
      disp.push(fr[a].x - mean[a].x)
      disp.push(fr[a].y - mean[a].y)
      disp.push(fr[a].z - mean[a].z)
      a = a + 1
    }
    let row : Array[Double] = Array(capacity=n_kept)
    k = 0
    while k < n_kept {
      let mut s = 0.0
      let mut d = 0
      while d < dim {
        s = s + eigvecs[d][k] * disp[d]
        d = d + 1
      }
      row.push(s)
      k = k + 1
    }
    projs.push(row)
  }
  let kept_vals : Array[Double] = Array(capacity=n_kept)
  k = 0
  while k < n_kept {
    kept_vals.push(eigvals[k])
    k = k + 1
  }
  // 模式特征向量 (每模式每原子 3D 分量)
  let mode_vecs : Array[Array[Vector3]] = Array(capacity=n_kept)
  k = 0
  while k < n_kept {
    let mv : Array[Vector3] = Array(capacity=n_atoms)
    let mut a = 0
    while a < n_atoms {
      let d0 = 3 * a
      mv.push(Vector3::new(eigvecs[d0][k], eigvecs[d0 + 1][k], eigvecs[d0 + 2][k]))
      a = a + 1
    }
    mode_vecs.push(mv)
    k = k + 1
  }
  FlxPcaResult::{
    n_atoms,
    n_frames,
    eigenvalues: kept_vals,
    variance_explained: ve,
    projections: projs,
    mode_vectors: mode_vecs,
    mean_structure: mean,
    rotated: rotate,
  }
}

///|
/// cosine content (Hess 2002): 第 `mode` 个 PC 的投影与 cos(2πt/T) 的
/// 归一化内积 ∈ [0,1]. >0.5 提示该 PC 仍以扩散/欠采样行为为主,
/// 模拟未收敛; <0.2 提示该 PC 是稳定的统计主导模式.
pub fn flx_cosine_content(proj : Array[Double], mode~ : Int32 = 1) -> Double {
  let t_len = proj.length()
  if t_len < 4 || mode < 1 {
    return 0.0
  }
  let t_len_d = t_len.to_double()
  let mut num = 0.0
  let mut sum_x2 = 0.0
  let mut sum_c2 = 0.0
  let mut t = 0
  while t < t_len {
    let c = @math.cos(2.0 * @math.PI * mode.to_double() * t.to_double() / t_len_d)
    num = num + proj[t] * c
    sum_x2 = sum_x2 + proj[t] * proj[t]
    sum_c2 = sum_c2 + c * c
    t = t + 1
  }
  let denom = (sum_x2 * sum_c2).sqrt()
  if denom <= 0.0 {
    return 0.0
  }
  num.abs() / denom
}

///|
/// 逐原子模式 mobility: 模式 `mode` (1-based) 特征向量按原子的 |v|²
/// (无量纲方向分量; 乘以对应特征值即 Å² 标度的均方位移贡献).
pub fn FlxPcaResult::mode_mobility(
  self : FlxPcaResult,
  mode~ : Int32 = 1,
) -> Array[Double] {
  let k = mode - 1
  if k < 0 || k >= self.mode_vectors.length() {
    return []
  }
  let out : Array[Double] = Array(capacity=self.n_atoms)
  for v in self.mode_vectors[k] {
    out.push(v.x * v.x + v.y * v.y + v.z * v.z)
  }
  out
}

///|
/// PC1-PC2 投影散点 SVG: 帧按时间渐变着色 (蓝→红), 附方差比标注.
pub fn flx_plot_pca_scatter(
  pca : FlxPcaResult,
  width~ : Int32 = 420,
  height~ : Int32 = 380,
) -> String {
  let sb = StringBuilder()
  sb.write_string(dkp_svg_open(width, height))
  let n = pca.projections.length()
  let v1 = if pca.variance_explained.length() > 0 {
    pca.variance_explained[0]
  } else {
    0.0
  }
  let v2 = if pca.variance_explained.length() > 1 {
    pca.variance_explained[1]
  } else {
    0.0
  }
  sb.write_string(
    "<text x=\"8\" y=\"16\" font-size=\"11\">PCA projection (PC1 " +
    flx_fmt2(v1 * 100.0) +
    "% / PC2 " +
    flx_fmt2(v2 * 100.0) +
    "%, n=" +
    n.to_string() +
    ")</text>\n",
  )
  if n == 0 {
    sb.write_string("</svg>\n")
    return sb.to_string()
  }
  let mut x_min = 1.0e30
  let mut x_max = -1.0e30
  let mut y_min = 1.0e30
  let mut y_max = -1.0e30
  for row in pca.projections {
    if row.length() >= 2 {
      if row[0] < x_min {
        x_min = row[0]
      }
      if row[0] > x_max {
        x_max = row[0]
      }
      if row[1] < y_min {
        y_min = row[1]
      }
      if row[1] > y_max {
        y_max = row[1]
      }
    }
  }
  let span_x = if x_max - x_min < 1.0e-9 { 1.0 } else { x_max - x_min }
  let span_y = if y_max - y_min < 1.0e-9 { 1.0 } else { y_max - y_min }
  let ox = 46.0
  let oy = 26.0
  let plot_w = width.to_double() - ox - 20.0
  let plot_h = height.to_double() - oy - 44.0
  // 时间渐变着色: 蓝 #2166AC → 红 #B2182B
  let mut f = 0
  for row in pca.projections {
    if row.length() >= 2 {
      let u = f.to_double() / (n - 1).to_double().max(1.0)
      let c = tms_heat_color(u)
      let x = ox + (row[0] - x_min) / span_x * plot_w
      let y = oy + (1.0 - (row[1] - y_min) / span_y) * plot_h
      sb.write_string(
        "<circle cx=\"" +
        dkp_fmt1(x) +
        "\" cy=\"" +
        dkp_fmt1(y) +
        "\" r=\"2.6\" fill=\"" +
        c +
        "\" fill-opacity=\"0.8\"/>\n",
      )
    }
    f = f + 1
  }
  // 轴标注
  sb.write_string(
    "<text x=\"" +
    dkp_fmt1(ox + plot_w / 2.0) +
    "\" y=\"" +
    dkp_fmt1(height.to_double() - 6.0) +
    "\" font-size=\"9\" text-anchor=\"middle\">PC1</text>\n" +
    "<text x=\"10\" y=\"" +
    dkp_fmt1(oy + plot_h / 2.0) +
    "\" font-size=\"9\">PC2</text>\n" +
    "<line x1=\"" +
    dkp_fmt1(ox) +
    "\" y1=\"" +
    dkp_fmt1(oy + plot_h) +
    "\" x2=\"" +
    dkp_fmt1(ox + plot_w) +
    "\" y2=\"" +
    dkp_fmt1(oy + plot_h) +
    "\" stroke=\"#888888\"/>\n" +
    "<line x1=\"" +
    dkp_fmt1(ox) +
    "\" y1=\"" +
    dkp_fmt1(oy) +
    "\" x2=\"" +
    dkp_fmt1(ox) +
    "\" y2=\"" +
    dkp_fmt1(oy + plot_h) +
    "\" stroke=\"#888888\"/>\n",
  )
  sb.write_string("</svg>\n")
  sb.to_string()
}

// ---------------------------------------------------------------------------
// C. 自由能景观 (FEL)
// ---------------------------------------------------------------------------

///|
/// 自由能景观: 2D 直方图 → −kBT·ln(P/Pmax). 不可达格 (零采样) 由
/// `sampled` 掩码标记, `energy` 值无效.
pub(all) struct FlxFel {
  /// 每轴 bin 数.
  n_bins : Int32
  /// CV1 轴范围 (min, max).
  range1 : (Double, Double)
  /// CV2 轴范围 (min, max).
  range2 : (Double, Double)
  /// 自由能网格 (kBT 或指定单位; sampled=false 处无效), shape (bins, bins),
  /// 索引 [i][j], i 为 CV1 bin, j 为 CV2 bin.
  energy : Array[Array[Double]]
  /// 采样掩码 (与 energy 同 shape).
  sampled : Array[Array[Bool]]
  /// kBT 值 (按 energy_unit 换算).
  kbt : Double
  /// 能量单位名.
  energy_unit : String
  /// 有效采样格中最小自由能 (基态, 通常 0).
  min_energy : Double
  /// 输入帧数.
  n_frames : Int32
}

///|
/// 一个 FEL 局部极小 (盆地).
pub(all) struct FlxFelMinimum {
  /// CV1 bin 索引.
  bin1 : Int32
  /// CV2 bin 索引.
  bin2 : Int32
  /// CV1 值 (bin 中心).
  cv1 : Double
  /// CV2 值 (bin 中心).
  cv2 : Double
  /// 极小能量 (相对基态).
  energy : Double
  /// 盆地大小 (洪泛连通采样格数; barrier 阈值内).
  basin_size : Int32
}

///|
/// 自由能景观计算: 两个逐帧集体变量 → bins×bins 直方图 →
/// F = −kBT·ln(P/Pmax) (空格不可达) → 可选 3×3 高斯平滑.
/// `temperature` 仅在 kcal/mol / kJ/mol 单位下使用.
pub fn flx_fel(
  cv1 : Array[Double],
  cv2 : Array[Double],
  bins~ : Int32 = 30,
  temperature~ : Double = 300.0,
  energy_unit~ : String = "kcal/mol",
  smooth~ : Bool = false,
) -> FlxFel {
  // bins 上限 clamp: 网格内存为 bins² — 杜绝任何调用路径的内存放大
  // (web 端点已 clamp 2..=128, 库级兜底 2..=256)
  let bins = if bins < 2 {
    bins
  } else if bins > 256 {
    256
  } else {
    bins
  }
  let n = if cv1.length() < cv2.length() {
    cv1.length()
  } else {
    cv2.length()
  }
  let kbt = if energy_unit == "kBT" {
    1.0
  } else if energy_unit == "kJ/mol" {
    0.0083144621 * temperature
  } else {
    0.0019872041 * temperature
  }
  let empty = FlxFel::{
    // 形状不变量: n_bins == energy.length() 或 0 (empty) — 防止下游
    // flx_fel_minima/plot 以 bins 驱动循环索引空 grid 越界
    n_bins: 0,
    range1: (0.0, 1.0),
    range2: (0.0, 1.0),
    energy: [],
    sampled: [],
    kbt,
    energy_unit,
    min_energy: 0.0,
    n_frames: n,
  }
  if n == 0 || bins < 2 {
    return empty
  }
  let mut lo1 = 1.0e30
  let mut hi1 = -1.0e30
  let mut lo2 = 1.0e30
  let mut hi2 = -1.0e30
  let mut i = 0
  while i < n {
    if cv1[i] < lo1 {
      lo1 = cv1[i]
    }
    if cv1[i] > hi1 {
      hi1 = cv1[i]
    }
    if cv2[i] < lo2 {
      lo2 = cv2[i]
    }
    if cv2[i] > hi2 {
      hi2 = cv2[i]
    }
    i = i + 1
  }
  let span1 = if hi1 - lo1 < 1.0e-9 { 1.0 } else { hi1 - lo1 }
  let span2 = if hi2 - lo2 < 1.0e-9 { 1.0 } else { hi2 - lo2 }
  let w1 = span1 / bins.to_double()
  let w2 = span2 / bins.to_double()
  let nb = bins.to_int()
  let counts : Array[Array[Double]] = Array::make(nb, [])
  let sampled : Array[Array[Bool]] = Array::make(nb, [])
  i = 0
  while i < nb {
    counts[i] = Array::make(nb, 0.0)
    sampled[i] = Array::make(nb, false)
    i = i + 1
  }
  i = 0
  while i < n {
    let mut bi = ((cv1[i] - lo1) / w1).to_int()
    let mut bj = ((cv2[i] - lo2) / w2).to_int()
    if bi >= nb {
      bi = nb - 1
    }
    if bj >= nb {
      bj = nb - 1
    }
    if bi < 0 {
      bi = 0
    }
    if bj < 0 {
      bj = 0
    }
    counts[bi][bj] = counts[bi][bj] + 1.0
    i = i + 1
  }
  // 可选 3×3 高斯平滑 (仅采样格参与, 权重中心 4/邻 1)
  if smooth {
    let sm : Array[Array[Double]] = Array::make(nb, [])
    i = 0
    while i < nb {
      sm[i] = Array::make(nb, 0.0)
      i = i + 1
    }
    i = 0
    while i < nb {
      let mut j = 0
      while j < nb {
        let mut acc = 4.0 * counts[i][j]
        // 完整 3x3 邻域 (8 邻, 权重 1) — 此前漏掉 NE/SW 两对角且归一化
        // 系数错误 (除数 8 对 10c 应为 12)
        let offsets : Array[(Int, Int)] = [
          (-1, -1), (-1, 0), (-1, 1), (0, -1),
          (0, 1), (1, -1), (1, 0), (1, 1),
        ]
        for (a, b) in offsets {
          let ni = i + a
          let nj = j + b
          if ni >= 0 && ni < nb && nj >= 0 && nj < nb {
            acc = acc + counts[ni][nj]
          }
        }
        sm[i][j] = acc / 12.0
        j = j + 1
      }
      i = i + 1
    }
    i = 0
    while i < nb {
      let mut j = 0
      while j < nb {
        counts[i][j] = sm[i][j]
        j = j + 1
      }
      i = i + 1
    }
  }
  // 自由能
  let energy : Array[Array[Double]] = Array::make(nb, [])
  let mut total = 0.0
  let mut max_c = 0.0
  i = 0
  while i < nb {
    let mut j = 0
    while j < nb {
      total = total + counts[i][j]
      if counts[i][j] > max_c {
        max_c = counts[i][j]
      }
      j = j + 1
    }
    i = i + 1
  }
  let mut min_e = 0.0
  i = 0
  while i < nb {
    energy[i] = Array::make(nb, 0.0)
    let mut j = 0
    while j < nb {
      if counts[i][j] > 0.0 && total > 0.0 && max_c > 0.0 {
        let p = counts[i][j] / total
        let pmax = max_c / total
        let e = -kbt * @math.ln(p / pmax)
        energy[i][j] = e
        sampled[i][j] = true
        if e < min_e {
          min_e = e
        }
      }
      j = j + 1
    }
    i = i + 1
  }
  // 基态归零
  i = 0
  while i < nb {
    let mut j = 0
    while j < nb {
      if sampled[i][j] {
        energy[i][j] = energy[i][j] - min_e
      }
      j = j + 1
    }
    i = i + 1
  }
  FlxFel::{
    n_bins: bins,
    range1: (lo1, lo1 + span1),
    range2: (lo2, lo2 + span2),
    energy,
    sampled,
    kbt,
    energy_unit,
    min_energy: 0.0,
    n_frames: n,
  }
}

///|
/// FEL 局部极小与洪泛盆地: 仅采样格, 8 邻域比较 (越界不参与);
/// 极小按能量升序 BFS 洪泛, 扩展到 ΔF ≤ `barrier` (kBT) 的连通采样格,
/// 重叠归属能量更低者.
pub fn flx_fel_minima(
  fel : FlxFel,
  barrier~ : Double = 2.0,
) -> Array[FlxFelMinimum] {
  // 形状守卫: empty grid (n_bins=0 或 grid 与 n_bins 不一致) 直接返回
  if fel.n_bins <= 0 || fel.energy.length() != fel.n_bins.to_int() {
    return []
  }
  let nb = fel.n_bins.to_int()
  let minima : Array[FlxFelMinimum] = []
  let mut i = 0
  while i < nb {
    let mut j = 0
    while j < nb {
      if fel.sampled[i][j] {
        let mut is_min = true
        let di = [-1, 0, 1]
        let dj = [-1, 0, 1]
        for a in di {
          let mut b = 0
          while b < 3 {
            let d2 = dj[b]
            if !(a == 0 && d2 == 0) {
              let ni = i + a
              let nj = j + d2
              if ni >= 0 && ni < nb && nj >= 0 && nj < nb && fel.sampled[ni][nj] {
                if fel.energy[ni][nj] < fel.energy[i][j] {
                  is_min = false
                } else if fel.energy[ni][nj] == fel.energy[i][j] {
                  // 等值平台 tie-break: 字典序更小的邻格才是平台代表,
                  // 否则等值平台上每格都被判极小 (洪泛 basin_size 失真)
                  if ni < i || (ni == i && nj < j) {
                    is_min = false
                  }
                }
              }
            }
            b = b + 1
          }
        }
        if is_min {
          minima.push(
            FlxFelMinimum::{
              bin1: i,
              bin2: j,
              cv1: 0.0,
              cv2: 0.0,
              energy: fel.energy[i][j],
              basin_size: 0,
            },
          )
        }
      }
      j = j + 1
    }
    i = i + 1
  }
  // 极小按能量升序
  minima.sort_by(fn(a, b) {
    if a.energy < b.energy {
      -1
    } else if a.energy > b.energy {
      1
    } else {
      0
    }
  })
  // 洪泛盆地 (BFS, 按 ΔF 阈值) — 不可变字段, 最后一次性构造
  let owner : Array[Array[Int]] = Array::make(nb, [])
  let mut i2 = 0
  while i2 < nb {
    owner[i2] = Array::make(nb, -1)
    i2 = i2 + 1
  }
  let cv1_span = fel.range1.1 - fel.range1.0
  let cv2_span = fel.range2.1 - fel.range2.0
  let e0 = fel.n_bins.to_double()
  let out : Array[FlxFelMinimum] = []
  let mut m = 0
  for min in minima {
    let queue : Array[(Int, Int)] = [(min.bin1, min.bin2)]
    owner[min.bin1][min.bin2] = m
    let mut head = 0
    let mut size = 0
    while head < queue.length() {
      let (ci, cj) = queue[head]
      head = head + 1
      size = size + 1
      let di = [-1, 0, 1]
      let dj = [-1, 0, 1]
      for a in di {
        let mut b = 0
        while b < 3 {
          let d2 = dj[b]
          if !(a == 0 && d2 == 0) {
            let ni = ci + a
            let nj = cj + d2
            if ni >= 0 &&
              ni < nb &&
              nj >= 0 &&
              nj < nb &&
              owner[ni][nj] == -1 &&
              fel.sampled[ni][nj] &&
              fel.energy[ni][nj] - min.energy <= barrier {
              owner[ni][nj] = m
              queue.push((ni, nj))
            }
          }
          b = b + 1
        }
      }
    }
    out.push(
      FlxFelMinimum::{
        bin1: min.bin1,
        bin2: min.bin2,
        cv1: fel.range1.0 + (min.bin1.to_double() + 0.5) * cv1_span / e0,
        cv2: fel.range2.0 + (min.bin2.to_double() + 0.5) * cv2_span / e0,
        energy: min.energy,
        basin_size: size,
      },
    )
    m = m + 1
  }
  out
}

///|
/// marching squares 等值线段提取: 返回 (x1, y1, x2, y2) 数组, 坐标为
/// bin 索引空间 (格点坐标). 未采样格点视为 +inf (等值线绕开空洞).
fn flx_ms_segments(
  fel : FlxFel,
  level : Double,
) -> Array[(Double, Double, Double, Double)] {
  let nb = fel.n_bins.to_int()
  let val = fn(i : Int, j : Int) -> Double {
    if i >= 0 && i < nb && j >= 0 && j < nb && fel.sampled[i][j] {
      fel.energy[i][j]
    } else {
      1.0e30
    }
  }
  let segs : Array[(Double, Double, Double, Double)] = []
  let mut i = 0
  while i + 1 < nb {
    let mut j = 0
    while j + 1 < nb {
      // 四角: (i,j)=BL (i+1,j)=BR (i,j+1)=TL (i+1,j+1)=TR
      let vb = val(i, j)
      let vr = val(i + 1, j)
      let vt = val(i, j + 1)
      let vq = val(i + 1, j + 1)
      if vb >= 1.0e29 || vr >= 1.0e29 || vt >= 1.0e29 || vq >= 1.0e29 {
        // 含空洞角: 仅当相邻角均有效且跨越 level 时画边线段
        // (简化: 空洞 cell 不画, 等值线在空洞边缘断开 — 声明过)
        j = j + 1
        continue
      }
      let c = fn(b : Bool, r : Bool, t : Bool, q : Bool) -> Int {
        let mut acc = 0
        if b {
          acc = acc + 1
        }
        if r {
          acc = acc + 2
        }
        if t {
          acc = acc + 4
        }
        if q {
          acc = acc + 8
        }
        acc
      }
      let case = c(vb > level, vr > level, vt > level, vq > level)
      if case == 0 || case == 15 {
        j = j + 1
        continue
      }
      // 边交点 (线性插值)
      let bottom = fn() -> (Double, Double) {
        let t = (level - vb) / (vr - vb)
        (i.to_double() + t, j.to_double())
      }
      let right = fn() -> (Double, Double) {
        let t = (level - vr) / (vq - vr)
        (i.to_double() + 1.0, j.to_double() + t)
      }
      let top = fn() -> (Double, Double) {
        let t = (level - vt) / (vq - vt)
        (i.to_double() + t, j.to_double() + 1.0)
      }
      let left = fn() -> (Double, Double) {
        let t = (level - vb) / (vt - vb)
        (i.to_double(), j.to_double() + t)
      }
      // case 分支 (B=下, R=右, T=上, L=左)
      match case {
        1 => {
          let p1 = bottom()
          let p2 = left()
          segs.push((p1.0, p1.1, p2.0, p2.1))
        }
        2 => {
          let p1 = bottom()
          let p2 = right()
          segs.push((p1.0, p1.1, p2.0, p2.1))
        }
        3 => {
          let p1 = left()
          let p2 = right()
          segs.push((p1.0, p1.1, p2.0, p2.1))
        }
        4 => {
          let p1 = top()
          let p2 = left()
          segs.push((p1.0, p1.1, p2.0, p2.1))
        }
        5 => {
          // B+T 同为高 (左列) → 等值线竖切: bottom 边交点 → top 边交点
          // (编码 B=1,R=2,T=4,Q=8 下 case5/10 非鞍点; 对角鞍点是 6/9)
          let p1 = bottom()
          let p2 = top()
          segs.push((p1.0, p1.1, p2.0, p2.1))
        }
        6 => {
          // 对角鞍点 (R+T 高): 两条对角连接
          let p1 = top()
          let p2 = right()
          segs.push((p1.0, p1.1, p2.0, p2.1))
          let p3 = bottom()
          let p4 = left()
          segs.push((p3.0, p3.1, p4.0, p4.1))
        }
        7 => {
          // Q 唯一低 → 等值线围绕 Q: right 边 + top 边
          let p1 = right()
          let p2 = top()
          segs.push((p1.0, p1.1, p2.0, p2.1))
        }
        8 => {
          // Q 唯一高 → 围绕 Q (与 case7 同一条线)
          let p1 = top()
          let p2 = right()
          segs.push((p1.0, p1.1, p2.0, p2.1))
        }
        9 => {
          // 对角鞍点 (B+Q 高): 两条对角连接
          let p1 = top()
          let p2 = right()
          segs.push((p1.0, p1.1, p2.0, p2.1))
          let p3 = bottom()
          let p4 = left()
          segs.push((p3.0, p3.1, p4.0, p4.1))
        }
        10 => {
          // R+Q 同为高 (右列) → 等值线竖切: bottom 边交点 → top 边交点
          let p1 = bottom()
          let p2 = top()
          segs.push((p1.0, p1.1, p2.0, p2.1))
        }
        11 => {
          let p1 = top()
          let p2 = left()
          segs.push((p1.0, p1.1, p2.0, p2.1))
        }
        12 => {
          let p1 = left()
          let p2 = right()
          segs.push((p1.0, p1.1, p2.0, p2.1))
        }
        13 => {
          let p1 = bottom()
          let p2 = right()
          segs.push((p1.0, p1.1, p2.0, p2.1))
        }
        _ => {
          let p1 = bottom()
          let p2 = left()
          segs.push((p1.0, p1.1, p2.0, p2.1))
        }
      }
      j = j + 1
    }
    i = i + 1
  }
  segs
}

///|
/// FEL SVG: 热图 (蓝→白→红发散, 未采样灰) + 1 kBT 间隔 marching squares
/// 等值线 + 局部极小十字标注 + 色条.
pub fn flx_plot_fel(
  fel : FlxFel,
  minima~ : Array[FlxFelMinimum] = [],
  cv1_name~ : String = "CV1",
  cv2_name~ : String = "CV2",
  width~ : Int32 = 480,
  height~ : Int32 = 420,
) -> String {
  let sb = StringBuilder()
  sb.write_string(dkp_svg_open(width, height))
  let nb = fel.n_bins.to_int()
  sb.write_string(
    "<text x=\"8\" y=\"16\" font-size=\"11\">FEL (n=" +
    fel.n_frames.to_string() +
    ", " +
    fel.energy_unit +
    ")</text>\n",
  )
  if nb == 0 || fel.energy.length() == 0 {
    sb.write_string("</svg>\n")
    return sb.to_string()
  }
  // 能量最大值
  let mut emax = 0.0
  let mut i = 0
  while i < nb {
    let mut j = 0
    while j < nb {
      if fel.sampled[i][j] && fel.energy[i][j] > emax {
        emax = fel.energy[i][j]
      }
      j = j + 1
    }
    i = i + 1
  }
  if emax <= 0.0 {
    emax = 1.0
  }
  let ox = 46.0
  let oy = 26.0
  let cell_w = (width.to_double() - ox - 46.0) / nb.to_double()
  let cell_h = (height.to_double() - oy - 60.0) / nb.to_double()
  let cell = if cell_w < cell_h { cell_w } else { cell_h }
  // 热图
  i = 0
  while i < nb {
    let mut j = 0
    while j < nb {
      let color = if fel.sampled[i][j] {
        tms_heat_color(fel.energy[i][j] / emax)
      } else {
        "#DDDDDD"
      }
      sb.write_string(
        "<rect x=\"" +
        dkp_fmt1(ox + i.to_double() * cell) +
        "\" y=\"" +
        dkp_fmt1(oy + (nb - 1 - j).to_double() * cell) +
        "\" width=\"" +
        flx_fmt2(cell + 0.3) +
        "\" height=\"" +
        flx_fmt2(cell + 0.3) +
        "\" fill=\"" +
        color +
        "\"/>\n",
      )
      j = j + 1
    }
    i = i + 1
  }
  // 等值线 (1 kBT 间隔, 上限 12 条)
  let mut level = 1.0
  let mut n_lines = 0
  while level < emax && n_lines < 12 {
    let segs = flx_ms_segments(fel, level)
    for s in segs {
      let x1 = ox + s.0 * cell
      let y1 = oy + (nb.to_double() - 1.0 - s.1) * cell
      let x2 = ox + s.2 * cell
      let y2 = oy + (nb.to_double() - 1.0 - s.3) * cell
      sb.write_string(
        "<line x1=\"" +
        dkp_fmt1(x1) +
        "\" y1=\"" +
        dkp_fmt1(y1) +
        "\" x2=\"" +
        dkp_fmt1(x2) +
        "\" y2=\"" +
        dkp_fmt1(y2) +
        "\" stroke=\"#555555\" stroke-width=\"0.8\"/>\n",
      )
    }
    level = level + 1.0
    n_lines = n_lines + 1
  }
  // 极小值十字标注
  let mut m = 0
  for min in minima {
    let x = ox + (min.bin1.to_double() + 0.5) * cell
    let y = oy + (nb.to_double() - 1.0 - (min.bin2.to_double() + 0.5)) * cell
    sb.write_string(
      "<line x1=\"" +
      dkp_fmt1(x - 5.0) +
      "\" y1=\"" +
      dkp_fmt1(y) +
      "\" x2=\"" +
      dkp_fmt1(x + 5.0) +
      "\" y2=\"" +
      dkp_fmt1(y) +
      "\" stroke=\"#4DAF4A\" stroke-width=\"1.8\"/>\n" +
      "<line x1=\"" +
      dkp_fmt1(x) +
      "\" y1=\"" +
      dkp_fmt1(y - 5.0) +
      "\" x2=\"" +
      dkp_fmt1(x) +
      "\" y2=\"" +
      dkp_fmt1(y + 5.0) +
      "\" stroke=\"#4DAF4A\" stroke-width=\"1.8\"/>\n" +
      "<text x=\"" +
      dkp_fmt1(x + 7.0) +
      "\" y=\"" +
      dkp_fmt1(y + 4.0) +
      "\" font-size=\"9\" fill=\"#1B6B1B\">#" +
      (m + 1).to_string() +
      " " +
      dkp_fmt1(min.energy) +
      "</text>\n",
    )
    m = m + 1
  }
  // 色条
  let bar_x = ox
  let bar_y = height.to_double() - 40.0
  let bar_w = 150.0
  let mut t = 0
  while t < 40 {
    let frac = t.to_double() / 40.0
    sb.write_string(
      "<rect x=\"" +
      dkp_fmt1(bar_x + frac * bar_w) +
      "\" y=\"" +
      dkp_fmt1(bar_y) +
      "\" width=\"" +
      flx_fmt2(bar_w / 40.0 + 0.5) +
      "\" height=\"10\" fill=\"" +
      tms_heat_color(frac) +
      "\"/>\n",
    )
    t = t + 1
  }
  sb.write_string(
    "<text x=\"" +
    dkp_fmt1(bar_x) +
    "\" y=\"" +
    dkp_fmt1(bar_y + 22.0) +
    "\" font-size=\"9\">0</text>\n" +
    "<text x=\"" +
    dkp_fmt1(bar_x + bar_w - 18.0) +
    "\" y=\"" +
    dkp_fmt1(bar_y + 22.0) +
    "\" font-size=\"9\">" +
    dkp_fmt1(emax) +
    " " +
    fel.energy_unit +
    "</text>\n" +
    "<text x=\"" +
    dkp_fmt1(ox) +
    "\" y=\"" +
    dkp_fmt1(height.to_double() - 4.0) +
    "\" font-size=\"9\">" +
    cv1_name +
    " →</text>\n" +
    "<text x=\"4\" y=\"" +
    dkp_fmt1(oy + 10.0) +
    "\" font-size=\"9\">" +
    cv2_name +
    " ↑</text>\n",
  )
  sb.write_string("</svg>\n")
  sb.to_string()
}

// ---------------------------------------------------------------------------
// AtomArray 层便捷管道
// ---------------------------------------------------------------------------

///|
/// 逐帧提取 CA 坐标 (轨迹帧为 AtomArray 数组, 每帧各自 residue_starts 解析).
pub fn AtomArray::flex_ca_frames(frames : Array[AtomArray]) -> Array[Array[Vector3]] {
  let out : Array[Array[Vector3]] = Array(capacity=frames.length())
  for fr in frames {
    let cas = fr.filter_ca()
    let coords : Array[Vector3] = Array(capacity=cas.len())
    for c in cas.coords {
      coords.push(c)
    }
    out.push(coords)
  }
  out
}

///|
/// CA 级 RMSF 轨迹分析: 逐帧刚体对齐 + 逐残基 (CA) RMSF.
/// 返回 (FlxRmsfResult, res_ids) — res_ids 为参考帧 CA 对应残基编号.
pub fn AtomArray::flex_rmsf_traj(
  frames : Array[AtomArray],
  reference~ : AtomArray = AtomArray::new(),
) -> (FlxRmsfResult, Array[Int32]) {
  if frames.length() == 0 {
    return (
      FlxRmsfResult::{
        rmsf_per_atom: [],
        frame_rmsds: [],
        mean_structure: [],
        n_atoms: 0,
        n_frames: 0,
      },
      [],
    )
  }
  let ca = AtomArray::flex_ca_frames(frames)
  let ref_ca = if reference.len() > 0 {
    let c = reference.filter_ca()
    let coords : Array[Vector3] = Array(capacity=c.len())
    for v in c.coords {
      coords.push(v)
    }
    coords
  } else {
    Array(capacity=0)
  }
  let result = if ref_ca.length() > 0 {
    flx_rmsf_aligned(ca, reference=ref_ca)
  } else {
    flx_rmsf_aligned(ca)
  }
  // res_ids 从参考帧 (或第一帧) 取
  let src = if reference.len() > 0 { reference } else { frames[0] }
  let res_ids : Array[Int32] = []
  let starts = src.filter_ca().get_residue_starts()
  let src_ca = src.filter_ca()
  let mut i = 0
  while i < starts.length() {
    res_ids.push(src_ca.res_ids[starts[i]])
    i = i + 1
  }
  (result, res_ids)
}

///|
/// CA 级 PCA 轨迹分析.
pub fn AtomArray::flex_pca_traj(
  frames : Array[AtomArray],
  n_modes~ : Int32 = 2,
  rotate~ : Bool = true,
) -> FlxPcaResult {
  flx_pca(AtomArray::flex_ca_frames(frames), n_modes~, rotate~)
}

///|
/// CA 级 FEL 轨迹管道: PCA → PC1/PC2 投影为集体变量 → FEL.
/// `rotate~` 传递给 PCA 对齐; 其余参数传递给 flx_fel.
pub fn AtomArray::flex_fel_traj(
  frames : Array[AtomArray],
  bins~ : Int32 = 30,
  temperature~ : Double = 300.0,
  energy_unit~ : String = "kcal/mol",
  rotate~ : Bool = true,
) -> FlxFel {
  let pca = AtomArray::flex_pca_traj(frames, n_modes=2, rotate~)
  let cv1 : Array[Double] = []
  let cv2 : Array[Double] = []
  for row in pca.projections {
    cv1.push(if row.length() > 0 { row[0] } else { 0.0 })
    cv2.push(if row.length() > 1 { row[1] } else { 0.0 })
  }
  flx_fel(cv1, cv2, bins~, temperature~, energy_unit~)
}
