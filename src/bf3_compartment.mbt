/// bf3_compartment.mbt — Hi-C A/B compartment (第 17 项).
///
/// 数据栈: Cooler (cooler.mbt) 的 get/balance——contact map 渲染见
/// bf3_contactmap.mbt (第 18 项). 本模块补齐 3D 基因组学标配下游:
/// compartment 主成分 (A/B 区室).
///
/// 流程 (Lieberman-Aiden 2009 / cooler eigenvector 教学级对照):
///   1. balanced~: 行向量乘 ICE 权重 (Cooler::balance)
///   2. bin 接触向量 v_i (exclude_diagonal~ 默认对角置 0 — compartment
///      计算惯例); 全零行 (低覆盖) 的 bin 相关无定义 → compartment 0
///   3. 行间 Pearson 相关矩阵 R (对称, 非零行对角 1)
///   4. 幂迭代取主成分 PC1 (教学级: 非 Lapack eigh, 相关矩阵近正定假设;
///      不达 tol 按迭代上限返回 converged=false)
///   5. 符号校正: gc_track~ (每 bin GC 密度) 提供且与 PC1 负相关时翻转
///      (A 区室惯例 = 高 GC/基因密度); 不提供保持幂迭代符号
///   6. 注释: PC1>0 → A(+1), <0 → B(-1); 连续同号合并为 blocks
///
/// 诚实声明: 幂迭代非子空间迭代, 第二特征值接近 1 时收敛慢 (max_iter
/// 上限); 区室符号依赖外部信号校正, 教学级启发式.

// ---------------------------------------------------------------------------
// 数值核
// ---------------------------------------------------------------------------

///|
/// Newton 迭代平方根 (math 包无 sqrt 的自持实现, x<0 → 0).
fn bf3_cmp_sqrt(x : Double) -> Double {
  if x <= 0.0 {
    return 0.0
  }
  let mut r = if x >= 1.0 { x } else { 1.0 }
  let mut i = 0
  while i < 60 {
    let nr = (r + x / r) / 2.0
    if (nr - r).abs() < 1.0e-15 {
      return nr
    }
    r = nr
    i = i + 1
  }
  r
}

///|
/// Pearson 相关系数. 任一向量方差为 0 (含全零) → 0.0 (无定义安全回退).
fn bf3_cmp_pearson(x : Array[Double], y : Array[Double]) -> Double {
  let n = x.length()
  if n == 0 || y.length() != n {
    return 0.0
  }
  let mut sx = 0.0
  let mut sy = 0.0
  for i = 0; i < n; i = i + 1 {
    sx = sx + x[i]
    sy = sy + y[i]
  }
  let mx = sx / n.to_double()
  let my = sy / n.to_double()
  let mut cov = 0.0
  let mut vx = 0.0
  let mut vy = 0.0
  for i = 0; i < n; i = i + 1 {
    let dx = x[i] - mx
    let dy = y[i] - my
    cov = cov + dx * dy
    vx = vx + dx * dx
    vy = vy + dy * dy
  }
  if vx <= 0.0 || vy <= 0.0 {
    return 0.0
  }
  cov / bf3_cmp_sqrt(vx * vy)
}

// ---------------------------------------------------------------------------
// compartment 计算
// ---------------------------------------------------------------------------

///|
/// A/B compartment 结果.
pub(all) struct Bf3Compartment {
  /// 染色体名.
  chrom : String
  /// bin 大小 (bp).
  bin_size : Int32
  /// 局部 bin 区段起点 (相对染色体).
  start_bin : Int32
  /// 每 bin PC1 值 (低覆盖 bin 为 0).
  pc1 : Array[Double]
  /// 每 bin 区室: +1=A, -1=B, 0=无数据 (低覆盖).
  compartments : Array[Int32]
  /// 连续同号块 (start_bin, end_bin_excl, comp).
  blocks : Array[(Int32, Int32, Int32)]
  /// 幂迭代是否收敛到 tol.
  converged : Bool
  /// 实际迭代轮数.
  iterations : Int32
}

///|
/// 单染色体 bin 区段的 A/B compartment 计算.
///   - balanced~: 计数乘 ICE 权重 (Cooler::balance)
///   - exclude_diagonal~: 对角置 0 (compartment 惯例, 默认开)
///   - gc_track~: 每局部 bin 的 GC 密度信号 — 与 PC1 负相关时翻转符号
///     (A 区室惯例 = 高 GC); 长度不匹配时忽略
///   - max_iter~/tol~: 幂迭代上限与收敛阈值
/// 未注册 chrom 或空 bin 区段 → CoolerError.
pub fn bf3_compartment(
  cooler : Cooler,
  chrom : String,
  start_bin~ : Int32 = 0,
  end_bin~ : Int32 = -1,
  balanced~ : Bool = true,
  exclude_diagonal~ : Bool = true,
  gc_track~ : Array[Double] = [],
  max_iter~ : Int32 = 100,
  tol~ : Double = 1.0e-6,
) -> Bf3Compartment raise CoolerError {
  // 定位染色体 (同 bf3_contactmap 的定位逻辑)
  let mut offset_opt : Int32? = None
  let mut run = 0
  for name in cooler.chrom_names {
    if name == chrom {
      offset_opt = Some(run)
      break
    }
    run = run +
      (cooler.chrom_lengths[name] + cooler.bin_size - 1) / cooler.bin_size
  }
  let offset = match offset_opt {
    Some(o) => o
    None => raise CoolerError("chrom not registered in cooler: " + chrom)
  }
  let n_chrom_bins =
    (cooler.chrom_lengths[chrom] + cooler.bin_size - 1) / cooler.bin_size
  let s = if start_bin < 0 { 0 } else { start_bin }
  let e_raw = if end_bin < 0 || end_bin > n_chrom_bins {
    n_chrom_bins
  } else {
    end_bin
  }
  if e_raw - s <= 0 {
    raise CoolerError("empty bin range: [\{s}, \{e_raw}) on \{chrom}")
  }
  let n = e_raw - s
  let weights = if balanced {
    cooler.balance()
  } else {
    Array::make(cooler.bin_count(), 1.0)
  }
  // bin 接触向量 (balanced, 可选对角置 0)
  let rows : Array[Array[Double]] = []
  for i = 0; i < n; i = i + 1 {
    let row = Array::make(n, 0.0)
    for j = 0; j < n; j = j + 1 {
      if !(exclude_diagonal && i == j) {
        let raw = match cooler.get(offset + s + i, offset + s + j) {
          Some(v) => v.to_double()
          None => 0.0
        }
        row[j] = raw * weights[offset + s + i] * weights[offset + s + j]
      }
    }
    rows.push(row)
  }
  // Pearson 相关矩阵 (全零行整体置零 — 相关无定义)
  let active : Array[Bool] = []
  for i = 0; i < n; i = i + 1 {
    let mut sum = 0.0
    for j = 0; j < n; j = j + 1 {
      sum = sum + rows[i][j]
    }
    active.push(sum > 0.0)
  }
  let r_mat : Array[Array[Double]] = []
  for i = 0; i < n; i = i + 1 {
    let row = Array::make(n, 0.0)
    if active[i] {
      for j = 0; j < n; j = j + 1 {
        if active[j] {
          row[j] = if i == j {
            1.0
          } else {
            bf3_cmp_pearson(rows[i], rows[j])
          }
        }
      }
    }
    r_mat.push(row)
  }
  // 幂迭代: b ← R·b / ||R·b||
  let mut b = Array::make(n, 1.0)
  let mut converged = false
  let mut iters = 0
  let rounds = if max_iter <= 0 { 100 } else { max_iter }
  while iters < rounds {
    let mut norm = 0.0
    let nb = Array::make(n, 0.0)
    for i = 0; i < n; i = i + 1 {
      let mut acc = 0.0
      for j = 0; j < n; j = j + 1 {
        acc = acc + r_mat[i][j] * b[j]
      }
      nb[i] = acc
      norm = norm + acc * acc
    }
    norm = bf3_cmp_sqrt(norm)
    if norm <= 1.0e-12 {
      break
    }
    let mut diff = 0.0
    for i = 0; i < n; i = i + 1 {
      nb[i] = nb[i] / norm
      let d = (nb[i] - b[i]).abs()
      if d > diff {
        diff = d
      }
    }
    b = nb
    iters = iters + 1
    if diff < tol {
      converged = true
      break
    }
  }
  // 符号校正: GC 信号与 PC1 负相关 → 翻转 (A = 高 GC 惯例)
  let mut sign = 1.0
  if gc_track.length() == n {
    let corr = bf3_cmp_pearson(gc_track, b)
    if corr < 0.0 {
      sign = -1.0
    }
  }
  // 注释: 非零行按 PC1 符号, 低覆盖 bin 0
  let comps : Array[Int32] = []
  let pc1 : Array[Double] = []
  for i = 0; i < n; i = i + 1 {
    if active[i] {
      pc1.push(b[i] * sign)
      comps.push(if b[i] * sign > 0.0 { 1 } else { -1 })
    } else {
      pc1.push(0.0)
      comps.push(0)
    }
  }
  // 连续同号块 (0 分隔)
  let blocks : Array[(Int32, Int32, Int32)] = []
  let mut blk_start = 0
  while blk_start < n {
    let c = comps[blk_start]
    if c == 0 {
      blk_start = blk_start + 1
      continue
    }
    let mut k = blk_start + 1
    while k < n && comps[k] == c {
      k = k + 1
    }
    blocks.push((s + blk_start, s + k, c))
    blk_start = k
  }
  Bf3Compartment::{
    chrom,
    bin_size: cooler.bin_size,
    start_bin: s,
    pc1,
    compartments: comps,
    blocks,
    converged,
    iterations: iters,
  }
}

// ---------------------------------------------------------------------------
// A/B 轨道 SVG (PC1 曲线 + 色带)
// ---------------------------------------------------------------------------

///|
/// compartment 轨道 SVG: 上部 PC1 折线 (0 轴虚线) + 下部 A/B 色带
/// (A=#e5545b 橙红 / B=#3b528b 蓝 / 无数据灰) + 顶部 bp 轴刻度.
pub fn bf3_compartment_track_svg(
  comp : Bf3Compartment,
  title~ : String = "",
  width~ : Int32 = 560,
) -> String {
  let n = comp.pc1.length()
  let margin = 44
  let plot_w = if width - margin * 2 > 0 { width - margin * 2 } else { 1 }
  let curve_h = 120
  let band_h = 18
  let height = margin * 2 + curve_h + band_h + 12
  let sb = StringBuilder()
  sb.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\">\n",
  )
  sb.write_string(
    "<rect x=\"0\" y=\"0\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\" fill=\"#ffffff\"/>\n",
  )
  let heading = if title != "" {
    title
  } else {
    "\{comp.chrom} A/B compartment (PC1)"
  }
  sb.write_string(
    "<text x=\"4\" y=\"14\" font-size=\"11\" fill=\"#333\">" +
    heading +
    "</text>\n",
  )
  if n == 0 {
    sb.write_string("</svg>\n")
    return sb.to_string()
  }
  let cell = plot_w.to_double() / n.to_double()
  // PC1 值域 (对称化, 0 轴居中)
  let mut vmax = 1.0e-9
  for v in comp.pc1 {
    let a = v.abs()
    if a > vmax {
      vmax = a
    }
  }
  // 0 轴虚线
  let zero_y = margin + curve_h / 2
  sb.write_string(
    "<line x1=\"" +
    margin.to_string() +
    "\" y1=\"" +
    zero_y.to_string() +
    "\" x2=\"" +
    (margin + plot_w).to_string() +
    "\" y2=\"" +
    zero_y.to_string() +
    "\" stroke=\"#999\" stroke-width=\"0.5\" stroke-dasharray=\"4,2\"/>\n",
  )
  // PC1 折线
  let py = fn(v : Double) -> Int32 {
    let t = v / vmax
    (zero_y.to_double() - t * (curve_h / 2 - 4).to_double()).to_int()
  }
  sb.write_string("<polyline fill=\"none\" stroke=\"#333\" stroke-width=\"1.2\" points=\"")
  for i = 0; i < n; i = i + 1 {
    let x = (margin.to_double() + (i.to_double() + 0.5) * cell).to_int()
    if i > 0 {
      sb.write_char(' ')
    }
    sb.write_string("\{x},\{py(comp.pc1[i])}")
  }
  sb.write_string("\"/>\n")
  // A/B 色带 (块状绘制)
  let band_y = margin + curve_h + 8
  for (bs, be, c) in comp.blocks {
    let x = (margin.to_double() + (bs - comp.start_bin).to_double() * cell).to_int()
    let w = ((be - bs).to_double() * cell).to_int()
    let fill = if c > 0 { "#e5545b" } else { "#3b528b" }
    sb.write_string(
      "<rect x=\"" +
      x.to_string() +
      "\" y=\"" +
      band_y.to_string() +
      "\" width=\"" +
      w.to_string() +
      "\" height=\"" +
      band_h.to_string() +
      "\" fill=\"" +
      fill +
      "\"/>\n",
    )
  }
  // 色带边框
  sb.write_string(
    "<rect x=\"" +
    margin.to_string() +
    "\" y=\"" +
    band_y.to_string() +
    "\" width=\"" +
    plot_w.to_string() +
    "\" height=\"" +
    band_h.to_string() +
    "\" fill=\"none\" stroke=\"#999\" stroke-width=\"0.5\"/>\n",
  )
  // 图例
  sb.write_string(
    "<text x=\"" +
    margin.to_string() +
    "\" y=\"" +
    (band_y + band_h + 12).to_string() +
    "\" font-size=\"9\" fill=\"#555\">A (PC1&gt;0)</text>\n",
  )
  sb.write_string(
    "<rect x=\"" +
    (margin + 52).to_string() +
    "\" y=\"" +
    (band_y + band_h + 4).to_string() +
    "\" width=\"8\" height=\"8\" fill=\"#e5545b\"/>\n",
  )
  sb.write_string(
    "<rect x=\"" +
    (margin + 64).to_string() +
    "\" y=\"" +
    (band_y + band_h + 4).to_string() +
    "\" width=\"8\" height=\"8\" fill=\"#3b528b\"/>\n",
  )
  sb.write_string(
    "<text x=\"" +
    (margin + 76).to_string() +
    "\" y=\"" +
    (band_y + band_h + 12).to_string() +
    "\" font-size=\"9\" fill=\"#555\">B (PC1&lt;0)</text>\n",
  )
  // 顶部 bp 轴刻度 (start / mid / end)
  let tick = fn(k : Int32) -> Unit {
    let x = (margin.to_double() + k.to_double() * cell).to_int()
    sb.write_string(
      "<line x1=\"" +
      x.to_string() +
      "\" y1=\"" +
      (margin - 4).to_string() +
      "\" x2=\"" +
      x.to_string() +
      "\" y2=\"" +
      margin.to_string() +
      "\" stroke=\"#333\"/>\n",
    )
    let bp = (comp.start_bin + k) * comp.bin_size
    sb.write_string(
      "<text x=\"" +
      x.to_string() +
      "\" y=\"" +
      (margin - 7).to_string() +
      "\" font-size=\"9\" fill=\"#555\" text-anchor=\"middle\">" +
      bf3_cm_bp_label(bp) +
      "</text>\n",
    )
  }
  tick(0)
  tick(n / 2)
  tick(n)
  sb.write_string("</svg>\n")
  sb.to_string()
}
