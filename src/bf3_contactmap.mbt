/// bf3_contactmap.mbt — Hi-C contact map SVG 热图 (第 18 项, cooler.show 对照).
///
/// 数据栈: Cooler (cooler.mbt) 的 get/balance/coarsen + bf3_hic_intervals 的
/// insulation/boundary/dots 特征, 全部现成——本模块为纯渲染层.
///
/// 渲染语义 (cooler.show / coolermatplotlib 对照):
///   - 单染色体 (或 bin 区段) 上三角连续矩阵: 行 i, 列 j>=i, 稀疏像素取
///     Cooler::get 归一化交换, 零值格照画 (连续矩阵惯例)
///   - balanced~ 时计数乘 ICE 权重 w[i]*w[j] (Cooler::balance)
///   - transform~: log2(v+1) / log10(v+1) / linear / none (未识别回退 log2)
///   - vmax~<=0 自动截断: 变换后非零值 95 分位 (教学级)
///   - colormap~: "fall" (coolermatplotlib 默认白→黄→橙→深红简化锚点)
///     / "viridis" (五锚点简化)
///   - boundaries~: TAD 边界 (局部 bin) — 对角格处十字虚线分隔
///     (教学级简化, 非 coolermatplotlib 的对角三角分块)
///   - dots~: (bin1, bin2) 局部 bin 对 — 白色虚线圆圈 (loop 惯例)
///
/// 诚实声明: colormap 为简化锚点插值非精确 coolermatplotlib 采样;
/// 分位截断/虚线边界均为教学级近似; `.cool` HDF5 不解析 (Cooler 为自持结构).

// ---------------------------------------------------------------------------
// 色标 (colormap)
// ---------------------------------------------------------------------------

///|
/// 解析 "#RRGGBB" → (r, g, b). 非法输入返回黑色.
fn bf3_cm_hex_to_rgb(hex : String) -> (Int32, Int32, Int32) {
  if hex.length() != 7 {
    return (0, 0, 0)
  }
  fn ch(s : String, i : Int32) -> Int32 {
    match s.unsafe_get(i).unsafe_to_char() {
      c if c >= '0' && c <= '9' => c.to_int() - 48
      c if c >= 'a' && c <= 'f' => c.to_int() - 97 + 10
      c if c >= 'A' && c <= 'F' => c.to_int() - 65 + 10
      _ => 0
    }
  }
  let r = ch(hex, 1) * 16 + ch(hex, 2)
  let g = ch(hex, 3) * 16 + ch(hex, 4)
  let b = ch(hex, 5) * 16 + ch(hex, 6)
  (r, g, b)
}

///|
/// 分段线性插值色标: stops 按 t 升序排列, t 截断到 [0, 1].
fn bf3_cm_lerp(stops : Array[(Double, String)], t : Double) -> String {
  let tt = if t < 0.0 {
    0.0
  } else if t > 1.0 {
    1.0
  } else {
    t
  }
  let mut idx = stops.length() - 1
  for i = 0; i < stops.length() - 1; i = i + 1 {
    if tt >= stops[i].0 && tt <= stops[i + 1].0 {
      idx = i
      break
    }
  }
  if stops.length() == 0 {
    return "#000000"
  }
  if idx >= stops.length() - 1 {
    return stops[stops.length() - 1].1
  }
  let (t0, c0) = stops[idx]
  let (t1, c1) = stops[idx + 1]
  let (r0, g0, b0) = bf3_cm_hex_to_rgb(c0)
  let (r1, g1, b1) = bf3_cm_hex_to_rgb(c1)
  let f = if t1 > t0 { (tt - t0) / (t1 - t0) } else { 0.0 }
  let r = (r0.to_double() + (r1.to_double() - r0.to_double()) * f).to_int()
  let g = (g0.to_double() + (g1.to_double() - g0.to_double()) * f).to_int()
  let b = (b0.to_double() + (b1.to_double() - b0.to_double()) * f).to_int()
  let sb = StringBuilder()
  sb.write_char('#')
  for v in [r, g, b] {
    let vv = if v < 0 {
      0
    } else if v > 255 {
      255
    } else {
      v
    }
    let hi = vv / 16
    let lo = vv % 16
    for d in [hi, lo] {
      if d < 10 {
        sb.write_char((48 + d).unsafe_to_char())
      } else {
        sb.write_char((87 + d).unsafe_to_char())
      }
    }
  }
  sb.to_string()
}

///|
/// "fall" colormap (coolermatplotlib 默认的简化锚点):
/// 白 → 淡黄 → 橙 → 红橙 → 深红.
pub fn bf3_cm_fall(t : Double) -> String {
  bf3_cm_lerp(
    [
      (0.0, "#ffffff"),
      (0.25, "#fff0c4"),
      (0.5, "#fca55d"),
      (0.75, "#e5545b"),
      (1.0, "#b01030"),
    ],
    t,
  )
}

///|
/// "viridis" colormap (五锚点简化).
pub fn bf3_cm_viridis(t : Double) -> String {
  bf3_cm_lerp(
    [
      (0.0, "#440154"),
      (0.25, "#3b528b"),
      (0.5, "#21918c"),
      (0.75, "#5ec962"),
      (1.0, "#fde725"),
    ],
    t,
  )
}

///|
/// 色标分派: "viridis" → viridis, 其余 (含未识别) → fall.
fn bf3_cm_color(t : Double, colormap : String) -> String {
  if colormap == "viridis" {
    bf3_cm_viridis(t)
  } else {
    bf3_cm_fall(t)
  }
}

// ---------------------------------------------------------------------------
// 值变换与标签
// ---------------------------------------------------------------------------

///|
/// 值变换: "log2"→log2(v+1), "log10"→log10(v+1), "linear"/"none"→原值,
/// 未识别回退 log2. v<0 按 0 处理.
pub fn bf3_cm_transform(v : Double, mode : String) -> Double {
  let vv = if v < 0.0 { 0.0 } else { v }
  match mode {
    "linear" | "none" => vv
    "log10" => @math.log10(vv + 1.0)
    _ => @math.log2(vv + 1.0)
  }
}

///|
/// bp 长度标签: >=1Mb → "x.xxMb", >=1kb → "x.xkb", 否则 "N".
pub fn bf3_cm_bp_label(bp : Int32) -> String {
  let d = bp.to_double()
  if d >= 1000000.0 {
    let v = (d / 1000000.0 * 100.0 + 0.5).to_int().to_double() / 100.0
    "\{v}Mb"
  } else if d >= 1000.0 {
    let v = (d / 1000.0 * 10.0 + 0.5).to_int().to_double() / 10.0
    "\{v}kb"
  } else {
    "\{bp}"
  }
}

///|
/// 变换后值域标签 (色标两端): 按 transform 模式还原语义.
fn bf3_cm_scale_label(vmax : Double, mode : String) -> (String, String) {
  let fmt = fn(v : Double) -> String {
    let rounded = (v * 10.0 + 0.5).to_int().to_double() / 10.0
    "\{rounded}"
  }
  match mode {
    "log2" => ("log2(0+1)=0", "log2(vmax+1)=\{fmt(vmax)}")
    "log10" => ("log10(0+1)=0", "log10(vmax+1)=\{fmt(vmax)}")
    _ => ("0", fmt(vmax))
  }
}

// ---------------------------------------------------------------------------
// 热图 SVG
// ---------------------------------------------------------------------------

///|
/// 单染色体 (bin 区段) 上三角 contact map SVG. Matches cooler.show /
/// coolermatplotlibHiC plot 语义的教学级简化:
///   - balanced~: 计数乘 ICE 权重 (Cooler::balance)
///   - transform~: "log2" (默认) / "log10" / "linear" / "none"
///   - vmax~<=0: 变换后非零值 95 分位自动截断
///   - colormap~: "fall" (默认) / "viridis"
///   - boundaries~: TAD 边界 (局部 bin 索引, 与 insulation/boundary_calling
///     产出同参照系) — 对角格十字虚线
///   - dots~: (bin1, bin2) 局部 bin 对 — 白色虚线圆圈
/// 未注册 chrom 或空 bin 区段 → CoolerError.
pub fn bf3_contact_map_svg(
  cooler : Cooler,
  chrom : String,
  start_bin~ : Int32 = 0,
  end_bin~ : Int32 = -1,
  balanced~ : Bool = false,
  transform~ : String = "log2",
  vmax~ : Double = 0.0,
  colormap~ : String = "fall",
  boundaries~ : Array[Bf3Boundary] = [],
  dots~ : Array[(Int32, Int32)] = [],
  title~ : String = "",
  width~ : Int32 = 560,
) -> String raise CoolerError {
  // 定位染色体
  let mut offset_opt : Int32? = None
  let mut run = 0
  for name in cooler.chrom_names {
    if name == chrom {
      offset_opt = Some(run)
      break
    }
    run = run + (cooler.chrom_lengths[name] + cooler.bin_size - 1) / cooler.bin_size
  }
  let offset = match offset_opt {
    Some(o) => o
    None =>
      raise CoolerError("chrom not registered in cooler: " + chrom)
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
    raise CoolerError(
      "empty bin range: [\{s}, \{e_raw}) on \{chrom}",
    )
  }
  let n = e_raw - s
  // ICE 权重 (balanced) 或全 1
  let weights = if balanced {
    cooler.balance()
  } else {
    Array::make(cooler.bin_count(), 1.0)
  }
  // 变换值上三角矩阵 (局部索引): vals[i][j] for j >= i
  let vals : Array[Array[Double]] = []
  let nonzero : Array[Double] = []
  for i = 0; i < n; i = i + 1 {
    let row = Array::make(n, 0.0)
    for j = i; j < n; j = j + 1 {
      let raw = match cooler.get(offset + s + i, offset + s + j) {
        Some(v) => v.to_double()
        None => 0.0
      }
      let w = weights[offset + s + i] * weights[offset + s + j]
      let v = bf3_cm_transform(raw * w, transform)
      row[j] = v
      if raw > 0.0 {
        nonzero.push(v)
      }
    }
    vals.push(row)
  }
  // vmax: 自动 (非零值 95 分位) 或显式
  let vmax_eff : Double = if vmax > 0.0 {
    vmax
  } else if nonzero.length() == 0 {
    1.0
  } else {
    nonzero.sort_by(fn(a, b) {
      if a < b {
        -1
      } else if a > b {
        1
      } else {
        0
      }
    })
    let idx_f = (nonzero.length().to_double() * 0.95).to_int()
    let idx = if idx_f < 0 {
      0
    } else if idx_f > nonzero.length() - 1 {
      nonzero.length() - 1
    } else {
      idx_f
    }
    let v = nonzero[idx]
    if v <= 0.0 { 1.0 } else { v }
  }
  // 布局
  let margin = 44
  let colorbar_w = 64
  let plot_w = if width - margin * 2 - colorbar_w > 0 {
    width - margin * 2 - colorbar_w
  } else {
    1
  }
  let cell = plot_w.to_double() / n.to_double()
  let plot_h = (cell * n.to_double()).to_int()
  let height = margin * 2 + plot_h + 40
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
  let heading = if title != "" { title } else { "\{chrom} contact map (\{n} bins × \{cooler.bin_size}bp)" }
  sb.write_string(
    "<text x=\"4\" y=\"14\" font-size=\"11\" fill=\"#333\">" +
    heading +
    "</text>\n",
  )
  // 上三角格子 (零值照画, 连续矩阵惯例)
  for i = 0; i < n; i = i + 1 {
    for j = i; j < n; j = j + 1 {
      let t = vals[i][j] / vmax_eff
      let x = (margin.to_double() + j.to_double() * cell).to_int()
      let y = (margin.to_double() + i.to_double() * cell).to_int()
      let csize = (cell + 0.5).to_int()
      sb.write_string(
        "<rect x=\"" +
        x.to_string() +
        "\" y=\"" +
        y.to_string() +
        "\" width=\"" +
        csize.to_string() +
        "\" height=\"" +
        csize.to_string() +
        "\" fill=\"" +
        bf3_cm_color(t, colormap) +
        "\"/>\n",
      )
    }
  }
  // TAD 边界十字虚线 (对角格处分隔)
  for b in boundaries {
    if b.is_boundary && b.pos >= s && b.pos < e_raw {
      let k = b.pos - s
      let xk = (margin.to_double() + k.to_double() * cell).to_int()
      let yk = (margin.to_double() + k.to_double() * cell).to_int()
      // 垂直: 从对角点向上到热图顶
      sb.write_string(
        "<line x1=\"" +
        xk.to_string() +
        "\" y1=\"" +
        margin.to_string() +
        "\" x2=\"" +
        xk.to_string() +
        "\" y2=\"" +
        yk.to_string() +
        "\" stroke=\"#555\" stroke-width=\"1\" stroke-dasharray=\"3,2\"/>\n",
      )
      // 水平: 从左缘到对角点
      sb.write_string(
        "<line x1=\"" +
        margin.to_string() +
        "\" y1=\"" +
        yk.to_string() +
        "\" x2=\"" +
        xk.to_string() +
        "\" y2=\"" +
        yk.to_string() +
        "\" stroke=\"#555\" stroke-width=\"1\" stroke-dasharray=\"3,2\"/>\n",
      )
    }
  }
  // loop/dot 白色虚线圆圈
  for (di, dj) in dots {
    if di >= 0 && dj >= di && di < n && dj < n {
      let cx = (margin.to_double() + (dj.to_double() + 0.5) * cell).to_int()
      let cy = (margin.to_double() + (di.to_double() + 0.5) * cell).to_int()
      let r = (cell * 0.7).to_int()
      sb.write_string(
        "<circle cx=\"" +
        cx.to_string() +
        "\" cy=\"" +
        cy.to_string() +
        "\" r=\"" +
        r.to_string() +
        "\" fill=\"none\" stroke=\"#ffffff\" stroke-width=\"1.5\" stroke-dasharray=\"4,2\"/>\n",
      )
    }
  }
  // 顶部轴刻度 (start / mid / end, bin → bp)
  let tick = fn(k : Int32) -> Unit {
    let x = (margin.to_double() + k.to_double() * cell).to_int()
    let bp = (offset + s + k) * cooler.bin_size
    let _ = bp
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
    sb.write_string(
      "<text x=\"" +
      x.to_string() +
      "\" y=\"" +
      (margin - 7).to_string() +
      "\" font-size=\"9\" fill=\"#555\" text-anchor=\"middle\">" +
      bf3_cm_bp_label((s + k) * cooler.bin_size) +
      "</text>\n",
    )
  }
  tick(0)
  tick(n / 2)
  tick(n)
  // 色标 (horizontal gradient + 标签)
  let (lmin, lmax) = bf3_cm_scale_label(vmax_eff, transform)
  sb.write_string(
    "<defs><linearGradient id=\"cmgrad\" x1=\"0\" y1=\"0\" x2=\"1\" y2=\"0\">",
  )
  for step = 0; step <= 10; step = step + 1 {
    let t = step.to_double() / 10.0
    sb.write_string(
      "<stop offset=\"" +
      (t * 100.0).to_int().to_string() +
      "%\" stop-color=\"" +
      bf3_cm_color(t, colormap) +
      "\"/>",
    )
  }
  sb.write_string("</linearGradient></defs>\n")
  let bar_y = margin + plot_h + 14
  let bar_x = margin
  let bar_w = plot_w
  sb.write_string(
    "<rect x=\"" +
    bar_x.to_string() +
    "\" y=\"" +
    bar_y.to_string() +
    "\" width=\"" +
    bar_w.to_string() +
    "\" height=\"10\" fill=\"url(#cmgrad)\" stroke=\"#999\" stroke-width=\"0.5\"/>\n",
  )
  sb.write_string(
    "<text x=\"" +
    bar_x.to_string() +
    "\" y=\"" +
    (bar_y + 22).to_string() +
    "\" font-size=\"9\" fill=\"#555\">" +
    lmin +
    "</text>\n",
  )
  sb.write_string(
    "<text x=\"" +
    (bar_x + bar_w).to_string() +
    "\" y=\"" +
    (bar_y + 22).to_string() +
    "\" font-size=\"9\" fill=\"#555\" text-anchor=\"end\">" +
    lmax +
    "</text>\n",
  )
  // 95 分位截断声明 (自动 vmax 时)
  if vmax <= 0.0 && nonzero.length() > 0 {
    sb.write_string(
      "<text x=\"" +
      (bar_x + bar_w / 2).to_string() +
      "\" y=\"" +
      (bar_y + 22).to_string() +
      "\" font-size=\"8\" fill=\"#999\" text-anchor=\"middle\">auto vmax=p95</text>\n",
    )
  }
  sb.write_string("</svg>\n")
  sb.to_string()
}

///|
/// Hi-C 特征全流程便捷入口: cooler → insulation → boundary calling →
/// 带边界叠加的热图 SVG. pixels 为 (bin1, bin2, count) 局部上三角.
pub fn bf3_contact_map_with_tad_svg(
  cooler : Cooler,
  chrom : String,
  pixels : Array[(Int32, Int32, Double)],
  chrom_size : Int32,
  bin_size : Int32,
  window_bins~ : Int32 = 3,
  min_strength~ : Double = 0.5,
  start_bin~ : Int32 = 0,
  end_bin~ : Int32 = -1,
  balanced~ : Bool = false,
  transform~ : String = "log2",
  vmax~ : Double = 0.0,
  colormap~ : String = "fall",
  title~ : String = "",
) -> String raise CoolerError {
  let insulation = bf3_insulation_score(pixels, chrom_size, bin_size, window_bins)
  let boundaries = bf3_boundary_calling(insulation, min_strength, window_bins)
  bf3_contact_map_svg(
    cooler,
    chrom,
    start_bin=start_bin,
    end_bin=end_bin,
    balanced=balanced,
    transform=transform,
    vmax=vmax,
    colormap=colormap,
    boundaries=boundaries,
    title=title,
  )
}
