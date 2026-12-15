/// bf3_zoomify.mbt — cooler zoomify 多分辨率金字塔 (第 19 项, cooler
/// zoomify 对照).
///
/// 数据栈: Cooler (cooler.mbt) 的 pixels/bin_location/get——contact map
/// 渲染见 bf3_contactmap.mbt (第 18 项), compartment 见 bf3_compartment.mbt
/// (第 17 项). 本模块补齐 zoomify 用途: 多分辨率金字塔 + 基因组 overview.
///
/// 设计:
///   - cooler_zoomify: 逐级 ×2 染色体感知聚合 (bin_location 换算局部
///     索引, 每染色体独立 /2 — 避免既有 Cooler::coarsen 全局除法在染色体
///     bin 数为奇数时的跨染色体混合; 教学级声明: 该限制属 coarsen 既定
///     语义, zoomify 不复用)
///   - 级别序列 factors = 1,2,4,8,... (levels[i] = base × 2^i); 止于
///     每染色体 ≤1 bin / 无法更粗 / max_levels
///   - bf3_zoom_overview_svg: 最深级别按染色体对聚合 trans 接触网格
///     (对角 cis), log 变换 + fall 色标 (复用 bf3_cm_*)
///
/// 诚实声明: 金字塔为自持结构非 .mcool HDF5; overview 网格为染色体级
/// 总接触 (HiGlass genome view 的教学级简化, 非逐 bin 矩阵).

// ---------------------------------------------------------------------------
// 染色体感知聚合
// ---------------------------------------------------------------------------

///|
/// 染色体感知 ×2 聚合: 经 bin_location 换算每像素的 (染色体, 局部 bin),
/// 每染色体独立 /factor 后回填新级别全局索引 — 不跨染色体混合.
fn bf3_zoom_coarsen_aware(
  c : Cooler,
  factor : Int32,
) -> Cooler raise CoolerError {
  let out = Cooler::new(c.bin_size * factor)
  for name in c.chrom_names {
    ignore(out.add_chrom(name, c.chrom_lengths[name]))
  }
  for p in c.pixels() {
    let loc1 = c.bin_location(p.bin1)
    let loc2 = c.bin_location(p.bin2)
    match (loc1, loc2) {
      (Some(x1), Some(x2)) => {
        let (c1, bp1) = x1
        let (c2, bp2) = x2
        let l1 = bp1 / c.bin_size / factor
        let l2 = bp2 / c.bin_size / factor
        let off1 = match cooler_chrom_offset(out, c1) {
          Some(o) => o
          None => continue
        }
        let off2 = match cooler_chrom_offset(out, c2) {
          Some(o) => o
          None => continue
        }
        ignore(out.add_pixel(off1 + l1, off2 + l2, p.count))
      }
      _ => ()
    }
  }
  out
}

// ---------------------------------------------------------------------------
// 金字塔
// ---------------------------------------------------------------------------

///|
/// 多分辨率金字塔: levels[0] = base 副本, levels[i] = base × 2^i
/// (逐级染色体感知 ×2 聚合). 停止条件: 每染色体 ≤1 bin / 无法更粗 /
/// max_levels. factors 为 [1, 2, 4, ...].
pub(all) struct CoolerZoom {
  /// 基础分辨率 cooler.
  base : Cooler
  /// 各级别 cooler (levels[0] 与 base 同分辨率).
  levels : Array[Cooler]
}

///|
/// Build the pyramid. max_levels 截断最深级别 (含 base 级).
pub fn cooler_zoomify(
  base : Cooler,
  max_levels~ : Int32 = 8,
) -> CoolerZoom raise CoolerError {
  let levels : Array[Cooler] = []
  let first = base.coarsen(1)
  levels.push(first)
  let n_chroms = base.chrom_names.length()
  let cap = if max_levels <= 0 { 8 } else { max_levels }
  while levels.length() < cap {
    let prev = levels[levels.length() - 1]
    if prev.bin_count() <= n_chroms {
      // 已达每染色体 ≤1 bin
      break
    }
    let next = bf3_zoom_coarsen_aware(prev, 2)
    if next.bin_count() >= prev.bin_count() {
      // 无法更粗 (染色体数主导)
      break
    }
    levels.push(next)
  }
  CoolerZoom::{ base, levels, }
}

///|
/// 级别数.
pub fn CoolerZoom::n_levels(self : CoolerZoom) -> Int32 {
  self.levels.length()
}

///|
/// 第 i 级 cooler (越界 → CoolerError).
pub fn CoolerZoom::level(
  self : CoolerZoom,
  i : Int32,
) -> Cooler raise CoolerError {
  if i < 0 || i >= self.levels.length() {
    raise CoolerError(
      "zoom level out of range: \{i} (n_levels=\{self.levels.length()})",
    )
  }
  self.levels[i]
}

///|
/// 第 i 级 bin 大小 (base.bin_size × 2^i).
pub fn CoolerZoom::bin_size_at(
  self : CoolerZoom,
  i : Int32,
) -> Int32 raise CoolerError {
  let _ = self.level(i)
  self.base.bin_size * (1 << i)
}

///|
/// 第 i 级聚合因子 (2^i; level 0 → 1).
pub fn CoolerZoom::factor_at(
  self : CoolerZoom,
  i : Int32,
) -> Int32 raise CoolerError {
  let _ = self.level(i)
  1 << i
}

///|
/// 最深级别索引.
pub fn CoolerZoom::deepest(self : CoolerZoom) -> Int32 {
  self.levels.length() - 1
}

///|
/// 第 i 级上 `chrom` 的 bin 数 (未注册 chrom → 0).
pub fn CoolerZoom::bins_per_chrom(
  self : CoolerZoom,
  chrom : String,
  i : Int32,
) -> Int32 raise CoolerError {
  let c = self.level(i)
  match c.chrom_lengths.get(chrom) {
    Some(len) => (len + c.bin_size - 1) / c.bin_size
    None => 0
  }
}

///|
/// 指定级别取 `chrom` 局部 bin 区段 [start_bin, end_bin) 的像素
/// (局部 bin 对, count). base 级局部 bin 经 /2^i 换算到目标级别;
/// level~ = -1 取最深级别. 单边像素对 (bin1 > 区段) 不返回.
pub fn CoolerZoom::get_region_pixels(
  self : CoolerZoom,
  chrom : String,
  start_bin : Int32,
  end_bin : Int32,
  level~ : Int32 = -1,
) -> Array[(Int32, Int32, Int32)] raise CoolerError {
  let li = if level < 0 { self.deepest() } else { level }
  let c = self.level(li)
  let f = 1 << li
  let off = match cooler_chrom_offset(c, chrom) {
    Some(o) => o
    None => raise CoolerError("chrom not registered in cooler: " + chrom)
  }
  let nbins = match c.chrom_lengths.get(chrom) {
    Some(len) => (len + c.bin_size - 1) / c.bin_size
    None => 0
  }
  let s = if start_bin / f < 0 { 0 } else { start_bin / f }
  let e_raw = if end_bin <= 0 || end_bin / f > nbins {
    nbins
  } else {
    end_bin / f
  }
  let out : Array[(Int32, Int32, Int32)] = []
  if e_raw - s <= 0 {
    return out
  }
  for a = s; a < e_raw; a = a + 1 {
    for b = a; b < e_raw; b = b + 1 {
      match c.get(off + a, off + b) {
        Some(v) => out.push((a, b, v))
        None => ()
      }
    }
  }
  out
}

// ---------------------------------------------------------------------------
// 基因组 overview SVG (染色体间 trans 接触网格)
// ---------------------------------------------------------------------------

///|
/// 基因组 overview SVG: 最深级别按染色体对聚合 — n×n 对称网格 (对角 =
/// 染色体 cis 总接触, 非对角 = trans 总接触), 行列标签为染色体名,
/// log2 变换 + fall 色标 + 顶端值域标签. 空金字塔 (无染色体) → 空网格.
pub fn bf3_zoom_overview_svg(
  zoom : CoolerZoom,
  title~ : String = "",
  transform~ : String = "log2",
  colormap~ : String = "fall",
  width~ : Int32 = 560,
) -> String {
  let deep = zoom.levels[zoom.deepest()]
  let names = deep.chrom_names
  let n = names.length()
  // 染色体名 → 网格索引
  let idx : Map[String, Int32] = Map([])
  for i = 0; i < n; i = i + 1 {
    idx.set(names[i], i)
  }
  // 累计 cis/trans 总接触 (对称化)
  let grid : Array[Array[Double]] = []
  for i = 0; i < n; i = i + 1 {
    grid.push(Array::make(n, 0.0))
  }
  for p in deep.pixels() {
    match (deep.bin_location(p.bin1), deep.bin_location(p.bin2)) {
      (Some(x1), Some(x2)) => {
        let i1 = match idx.get(x1.0) {
          Some(i) => i
          None => continue
        }
        let i2 = match idx.get(x2.0) {
          Some(i) => i
          None => continue
        }
        grid[i1][i2] = grid[i1][i2] + p.count.to_double()
        if i1 != i2 {
          grid[i2][i1] = grid[i2][i1] + p.count.to_double()
        }
      }
      _ => ()
    }
  }
  // 变换 + 自动 vmax (变换后最大值, 空网格回退 1)
  let mut vmax = 0.0
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < n; j = j + 1 {
      let v = bf3_cm_transform(grid[i][j], transform)
      grid[i][j] = v
      if v > vmax {
        vmax = v
      }
    }
  }
  if vmax <= 0.0 {
    vmax = 1.0
  }
  // 布局
  let margin = 52
  let colorbar_w = 64
  let plot_w = if width - margin - colorbar_w > 0 {
    width - margin - colorbar_w
  } else {
    1
  }
  let cell = if n > 0 {
    plot_w.to_double() / n.to_double()
  } else {
    plot_w.to_double()
  }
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
  let heading = if title != "" {
    title
  } else {
    "genome overview (\{n} chroms, bin \{deep.bin_size}bp)"
  }
  sb.write_string(
    "<text x=\"4\" y=\"14\" font-size=\"11\" fill=\"#333\">" +
    heading +
    "</text>\n",
  )
  // 网格格子 (对角 cis 深, 非对角 trans)
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < n; j = j + 1 {
      let t = grid[i][j] / vmax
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
  // 行列染色体名标签 (前 3 字符)
  for i = 0; i < n; i = i + 1 {
    let x = (margin.to_double() + (i.to_double() + 0.5) * cell).to_int()
    let label = if names[i].length() > 3 {
      names[i][0:3].to_owned()
    } else {
      names[i]
    }
    sb.write_string(
      "<text x=\"" +
      x.to_string() +
      "\" y=\"" +
      (margin - 6).to_string() +
      "\" font-size=\"9\" fill=\"#555\" text-anchor=\"middle\">" +
      label +
      "</text>\n",
    )
    let yl = (margin.to_double() + (i.to_double() + 0.5) * cell).to_int()
    sb.write_string(
      "<text x=\"" +
      (margin - 6).to_string() +
      "\" y=\"" +
      yl.to_string() +
      "\" font-size=\"9\" fill=\"#555\" text-anchor=\"end\">" +
      label +
      "</text>\n",
    )
  }
  // 色标
  let (lmin, lmax) = bf3_cm_scale_label(vmax, transform)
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
  let bar_w = plot_w
  sb.write_string(
    "<rect x=\"" +
    margin.to_string() +
    "\" y=\"" +
    bar_y.to_string() +
    "\" width=\"" +
    bar_w.to_string() +
    "\" height=\"10\" fill=\"url(#cmgrad)\" stroke=\"#999\" stroke-width=\"0.5\"/>\n",
  )
  sb.write_string(
    "<text x=\"" +
    margin.to_string() +
    "\" y=\"" +
    (bar_y + 22).to_string() +
    "\" font-size=\"9\" fill=\"#555\">" +
    lmin +
    "</text>\n",
  )
  sb.write_string(
    "<text x=\"" +
    (margin + bar_w).to_string() +
    "\" y=\"" +
    (bar_y + 22).to_string() +
    "\" font-size=\"9\" fill=\"#555\" text-anchor=\"end\">" +
    lmax +
    "</text>\n",
  )
  // cis/trans 图例
  sb.write_string(
    "<text x=\"" +
    (margin + bar_w / 2).to_string() +
    "\" y=\"" +
    (bar_y + 22).to_string() +
    "\" font-size=\"8\" fill=\"#999\" text-anchor=\"middle\">diagonal=cis off-diagonal=trans</text>\n",
  )
  sb.write_string("</svg>\n")
  sb.to_string()
}
