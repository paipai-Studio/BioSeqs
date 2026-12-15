/// scanpy_pl.mbt — scanpy.pl 核心绘图包装（第 35 项，scanpy.pl scatter/
/// dotplot/violin/matrixplot 对照——ecology 唯一大缺口的实现）。
///
/// 数据栈现成：AnnData obsm（embedding 坐标，umap/tsne 产出）、obs 列
/// （分组）、X 矩阵（表达值）、var_names 索引。SVG 为本模块自实现紧凑
/// 基元（点阵/格点/箱带/格子——教学级；complex_heatmap/pheatmap 的
/// to_string 为描述性输出非 SVG，故不自依赖）。
///
/// 诚实声明：SVG 静态图非交互（scanpy.pl 基于 matplotlib 交互式渲染的
/// 参数子集不模拟——如 frameon/legend_loc 精细布局）；violin 为 15-bin
/// 多边形带近似（真核密度估计省略，教学级）；连续着色渐变为简化蓝→红
/// 色带。

// ---------------------------------------------------------------------------
// 配色 helpers
// ---------------------------------------------------------------------------

///|
/// Discrete category palette (8 colors, cycles).
fn pl_color_discrete(i : Int32) -> String {
  let palette = [
    "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2",
    "#7f7f7f",
  ]
  let k = i % palette.length()
  palette[k]
}

///|
/// Continuous gradient blue→white→red at t ∈ [0, 1] (clamped). Simplified
/// diverging palette.
fn pl_color_continuous(t : Double) -> String {
  let tt = if t < 0.0 { 0.0 } else if t > 1.0 { 1.0 } else { t }
  // 三段插值: 蓝(31,119,180) → 白(255,255,255) → 红(214,39,40)
  let r = if tt < 0.5 {
    31.0 + (255.0 - 31.0) * (tt / 0.5)
  } else {
    255.0 + (214.0 - 255.0) * ((tt - 0.5) / 0.5)
  }
  let g = if tt < 0.5 {
    119.0 + (255.0 - 119.0) * (tt / 0.5)
  } else {
    255.0 + (39.0 - 255.0) * ((tt - 0.5) / 0.5)
  }
  let b = if tt < 0.5 {
    180.0 + (255.0 - 180.0) * (tt / 0.5)
  } else {
    255.0 + (40.0 - 255.0) * ((tt - 0.5) / 0.5)
  }
  let sb = StringBuilder()
  sb.write_string("#")
  for v in [r.to_int(), g.to_int(), b.to_int()] {
    let hi = v / 16
    let lo = v % 16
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
/// Percent-style fixed formatting: 2 fraction digits.
fn pl_fmt2(v : Double) -> String {
  let scaled = (v * 100.0 + 0.5).to_int().to_double() / 100.0
  "\{scaled}"
}

///|
/// Var name → column index in var_names (−1 when absent).
fn pl_var_index(adata : AnnData, var_name : String) -> Int32 {
  for i = 0; i < adata.var_names.length(); i = i + 1 {
    if adata.var_names[i] == var_name {
      return i
    }
  }
  -1
}

// ---------------------------------------------------------------------------
// pl.scatter
// ---------------------------------------------------------------------------

///|
/// `scanpy.pl.scatter` 对照：在 embedding 坐标（`obsm["X_<embedding>"]`）
/// 上绘制细胞点阵 SVG。着色 `color~`：obs 列名（分类 → 离散色环 + 图例）
/// 或 var 基因名（表达值 → 连续渐变 + 色标）；空 → 全灰点。坐标缺失
/// （embedding 未算）→ 占位标题 SVG（教学级容错）。
pub fn scanpy_pl_scatter(
  adata : AnnData,
  embedding~ : String = "umap",
  color~ : String = "",
  title~ : String = "",
  width~ : Int32 = 420,
  height~ : Int32 = 360,
  obsm_key~ : String = "",
) -> String {
  // 第 37 项：obsm_key~ 直接指定键（如 pl.spatial 的 "spatial" 惯例键，
  // 无 X_ 前缀）；空 → 默认 "X_<embedding>" 拼接
  let key = if obsm_key != "" { obsm_key } else { "X_" + embedding }
  let sb = StringBuilder()
  sb.write_string("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"")
  sb.write_string(width.to_string())
  sb.write_string("\" height=\"")
  sb.write_string(height.to_string())
  sb.write_string("\">\n")
  sb.write_string("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n")
  let heading = if title != "" { title } else { "\{embedding} embedding" }
  sb.write_string(
    "<text x=\"4\" y=\"14\" font-size=\"12\" fill=\"#333\">" +
    heading +
    "</text>\n",
  )
  let coords = match adata.get_obsm(key) {
    Some(c) => c
    None => {
      sb.write_string(
        "<text x=\"10\" y=\"60\" font-size=\"11\" fill=\"#999\">missing embedding: " +
        key +
        "</text>\n</svg>",
      )
      return sb.to_string()
    }
  }
  let n = coords.length()
  if n == 0 {
    sb.write_string("</svg>")
    return sb.to_string()
  }
  // 坐标范围 → 绘图区映射
  let margin = 36
  let plot_w = width - margin * 2
  let plot_h = height - margin * 2
  let mut xmin = 1.0e18
  let mut xmax = -1.0e18
  let mut ymin = 1.0e18
  let mut ymax = -1.0e18
  for i = 0; i < n; i = i + 1 {
    if coords[i].length() >= 2 {
      if coords[i][0] < xmin {
        xmin = coords[i][0]
      }
      if coords[i][0] > xmax {
        xmax = coords[i][0]
      }
      if coords[i][1] < ymin {
        ymin = coords[i][1]
      }
      if coords[i][1] > ymax {
        ymax = coords[i][1]
      }
    }
  }
  let xr = xmax - xmin
  let yr = ymax - ymin
  let sx = if xr > 0.0 { plot_w.to_double() / xr } else { 1.0 }
  let sy = if yr > 0.0 { plot_h.to_double() / yr } else { 1.0 }
  // 着色来源
  let obs_color = match adata.obs_column(color) {
    Some(v) => Some(v)
    None => None
  }
  let var_idx = if obs_color is None && color != "" {
    pl_var_index(adata, color)
  } else {
    -1
  }
  // 连续着色值域（var 表达或数值 obs）
  let mut cmin = 0.0
  let mut cmax = 1.0
  let x = adata.x_matrix()
  if var_idx >= 0 && x.length() > 0 {
    let mut lo = 1.0e18
    let mut hi = -1.0e18
    for i = 0; i < n && i < x.length(); i = i + 1 {
      if var_idx < x[i].length() {
        if x[i][var_idx] < lo {
          lo = x[i][var_idx]
        }
        if x[i][var_idx] > hi {
          hi = x[i][var_idx]
        }
      }
    }
    cmin = lo
    cmax = hi
  }
  // 分类图例（obs 着色时）
  let legend : Array[String] = []
  if obs_color is Some(_) {
    match obs_color {
      Some(vals) =>
        for i = 0; i < n; i = i + 1 {
          let v = if i < vals.length() { vals[i] } else { "" }
          let mut seen = false
          for l in legend {
            if l == v {
              seen = true
              break
            }
          }
          if !seen {
            legend.push(v)
          }
        }
      None => ()
    }
  }
  // 点阵
  for i = 0; i < n; i = i + 1 {
    if coords[i].length() < 2 {
      continue
    }
    let px = margin.to_double() + (coords[i][0] - xmin) * sx
    let py = (height - margin).to_double() - (coords[i][1] - ymin) * sy
    let mut fill = "#bbbbbb"
    if obs_color is Some(_) {
      match obs_color {
        Some(vals) => {
          let v = if i < vals.length() { vals[i] } else { "" }
          let mut k = 0
          for l in legend {
            if l == v {
              break
            }
            k = k + 1
          }
          fill = pl_color_discrete(k)
        }
        None => ()
      }
    } else if var_idx >= 0 {
      let v = if i < x.length() && var_idx < x[i].length() {
        x[i][var_idx]
      } else {
        0.0
      }
      let t = if cmax > cmin { (v - cmin) / (cmax - cmin) } else { 0.0 }
      fill = pl_color_continuous(t)
    }
    sb.write_string("<circle cx=\"")
    sb.write_string(px.to_string())
    sb.write_string("\" cy=\"")
    sb.write_string(py.to_string())
    sb.write_string("\" r=\"3\" fill=\"")
    sb.write_string(fill)
    sb.write_string("\" fill-opacity=\"0.85\"/>\n")
  }
  // 分类图例
  if legend.length() > 0 {
    for i = 0; i < legend.length(); i = i + 1 {
      let ly = 24 + i * 14
      sb.write_string("<rect x=\"")
      sb.write_string((width - 62).to_string())
      sb.write_string("\" y=\"")
      sb.write_string(ly.to_string())
      sb.write_string("\" width=\"10\" height=\"10\" fill=\"")
      sb.write_string(pl_color_discrete(i))
      sb.write_string("\"/>\n")
      sb.write_string("<text x=\"")
      sb.write_string((width - 48).to_string())
      sb.write_string("\" y=\"")
      sb.write_string((ly + 9).to_string())
      sb.write_string("\" font-size=\"10\" fill=\"#333\">")
      sb.write_string(legend[i])
      sb.write_string("</text>\n")
    }
  }
  sb.write_string("</svg>")
  sb.to_string()
}

// ---------------------------------------------------------------------------
// pl.dotplot
// ---------------------------------------------------------------------------

///|
/// `scanpy.pl.dotplot` 对照：分组 dotplot SVG——x 轴 = var_names（基因），
/// y 轴 = 分组（groupby 列分类值），每格圆点半径 ∝ 组内表达分数（count > 0
/// 比例），色 = 组内平均表达（连续渐变 + 色标条）。
pub fn scanpy_pl_dotplot(
  adata : AnnData,
  groupby~ : String,
  var_names~ : Array[String],
  width~ : Int32 = 520,
) -> String {
  let x = adata.x_matrix()
  let groups = match adata.obs_column(groupby) {
    Some(v) => v
    None => {
      let sb = StringBuilder()
      sb.write_string("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"")
      sb.write_string(width.to_string())
      sb.write_string(
        "\" height=\"200\"><text x=\"10\" y=\"60\" font-size=\"11\" fill=\"#999\">missing groupby: ",
      )
      sb.write_string(groupby)
      sb.write_string("</text></svg>")
      return sb.to_string()
    }
  }
  // 组去重保序
  let uniq : Array[String] = []
  for g in groups {
    let mut seen = false
    for u in uniq {
      if u == g {
        seen = true
        break
      }
    }
    if !seen {
      uniq.push(g)
    }
  }
  let n_groups = uniq.length()
  let n_vars = var_names.length()
  // 分组平均表达 + 分数（逐行新建——Array::make 嵌套共享引用 bug）
  let means : Array[Array[Double]] = []
  let fracs : Array[Array[Double]] = []
  for g = 0; g < n_groups; g = g + 1 {
    means.push(Array::make(n_vars, 0.0))
    fracs.push(Array::make(n_vars, 0.0))
  }
  for g = 0; g < n_groups; g = g + 1 {
    for vi = 0; vi < n_vars; vi = vi + 1 {
      let col = pl_var_index(adata, var_names[vi])
      if col < 0 {
        continue
      }
      let mut sum = 0.0
      let mut cnt = 0
      let mut pos_cnt = 0
      for i = 0; i < x.length() && i < groups.length(); i = i + 1 {
        if groups[i] == uniq[g] && col < x[i].length() {
          sum = sum + x[i][col]
          cnt = cnt + 1
          if x[i][col] > 0.0 {
            pos_cnt = pos_cnt + 1
          }
        }
      }
      let mean = if cnt > 0 { sum / cnt.to_double() } else { 0.0 }
      let frac = if cnt > 0 {
        pos_cnt.to_double() / cnt.to_double()
      } else {
        0.0
      }
      means[g][vi] = mean
      fracs[g][vi] = frac
    }
  }
  // 全局 mean 范围（色标）
  let mut lo = 1.0e18
  let mut hi = -1.0e18
  for g = 0; g < n_groups; g = g + 1 {
    for vi = 0; vi < n_vars; vi = vi + 1 {
      if means[g][vi] < lo {
        lo = means[g][vi]
      }
      if means[g][vi] > hi {
        hi = means[g][vi]
      }
    }
  }
  let span = hi - lo
  // 布局
  let margin_l = 60
  let margin_t = 30
  let cell_w = if n_vars > 0 { 52 } else { 52 }
  let cell_h = 34
  let plot_w = n_vars * cell_w + margin_l + 20
  let plot_h = n_groups * cell_h + margin_t + 90
  let sb = StringBuilder()
  sb.write_string("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"")
  sb.write_string(plot_w.to_string())
  sb.write_string("\" height=\"")
  sb.write_string(plot_h.to_string())
  sb.write_string("\">\n")
  sb.write_string("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n")
  sb.write_string(
    "<text x=\"4\" y=\"14\" font-size=\"12\" fill=\"#333\">dotplot (mean expression / fraction expressed)</text>\n",
  )
  // var 轴标签（列）
  for vi = 0; vi < n_vars; vi = vi + 1 {
    let cx = margin_l + vi * cell_w + cell_w / 2
    sb.write_string("<text x=\"")
    sb.write_string(cx.to_string())
    sb.write_string("\" y=\"")
    sb.write_string((margin_t - 8).to_string())
    sb.write_string("\" text-anchor=\"middle\" font-size=\"11\" fill=\"#333\">")
    sb.write_string(var_names[vi])
    sb.write_string("</text>\n")
  }
  // 组行 + 格点
  for g = 0; g < n_groups; g = g + 1 {
    let cy = margin_t + g * cell_h + cell_h / 2
    sb.write_string("<text x=\"")
    sb.write_string((margin_l - 6).to_string())
    sb.write_string("\" y=\"")
    sb.write_string(cy.to_string())
    sb.write_string("\" text-anchor=\"end\" font-size=\"11\" fill=\"#333\">")
    sb.write_string(uniq[g])
    sb.write_string("</text>\n")
    for vi = 0; vi < n_vars; vi = vi + 1 {
      let cx = margin_l + vi * cell_w + cell_w / 2
      let r = 3.0 + fracs[g][vi] * 9.0
      let t = if span > 0.0 { (means[g][vi] - lo) / span } else { 0.0 }
      sb.write_string("<circle cx=\"")
      sb.write_string(cx.to_string())
      sb.write_string("\" cy=\"")
      sb.write_string(cy.to_string())
      sb.write_string("\" r=\"")
      sb.write_string(r.to_string())
      sb.write_string("\" fill=\"")
      sb.write_string(pl_color_continuous(t))
      sb.write_string("\" stroke=\"#555\" stroke-width=\"0.5\"/>\n")
    }
  }
  // 色标条
  let bar_y = margin_t + n_groups * cell_h + 20
  let bar_x = margin_l
  let bar_w = n_vars * cell_w
  sb.write_string(
    "<defs><linearGradient id=\"plgrad\" x1=\"0\" y1=\"0\" x2=\"1\" y2=\"0\">",
  )
  for step = 0; step <= 10; step = step + 1 {
    let t = step.to_double() / 10.0
    sb.write_string("<stop offset=\"")
    sb.write_string((t * 100.0).to_int().to_string())
    sb.write_string("%\" stop-color=\"")
    sb.write_string(pl_color_continuous(t))
    sb.write_string("\"/>")
  }
  sb.write_string("</linearGradient></defs>\n")
  sb.write_string(
    "<rect x=\"" +
    bar_x.to_string() +
    "\" y=\"" +
    bar_y.to_string() +
    "\" width=\"" +
    bar_w.to_string() +
    "\" height=\"10\" fill=\"url(#plgrad)\" stroke=\"#999\" stroke-width=\"0.5\"/>\n",
  )
  sb.write_string(
    "<text x=\"" +
    bar_x.to_string() +
    "\" y=\"" +
    (bar_y + 22).to_string() +
    "\" font-size=\"9\" fill=\"#555\">mean expression (group)</text>\n",
  )
  sb.write_string("</svg>")
  sb.to_string()
}

// ---------------------------------------------------------------------------
// pl.violin
// ---------------------------------------------------------------------------

///|
/// `scanpy.pl.violin` 对照（教学级）：per-key 分布带 SVG——每个 key 一个
/// 面板，值域 15-bin 多边形带（真核密度省略，教学级近似——scanpy 用
/// KDE，这里直方包络替代），带内画中位线。分组时每 key 分组错列；无
/// groupby 时全体一个带。
pub fn scanpy_pl_violin(
  adata : AnnData,
  keys~ : Array[String],
  groupby~ : String = "",
  width~ : Int32 = 520,
) -> String {
  let x = adata.x_matrix()
  let groups = adata.obs_column(groupby)
  let panel_w = width / keys.length()
  let height = 280
  let sb = StringBuilder()
  sb.write_string("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"")
  sb.write_string(width.to_string())
  sb.write_string("\" height=\"")
  sb.write_string(height.to_string())
  sb.write_string("\">\n")
  sb.write_string("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n")
  let groups_u : Array[String] = []
  match groups {
    Some(vals) =>
      for g in vals {
        let mut seen = false
        for u in groups_u {
          if u == g {
            seen = true
            break
          }
        }
        if !seen {
          groups_u.push(g)
        }
      }
    None => ()
  }
  let n_bands = if groups_u.length() > 0 {
    groups_u.length() * keys.length()
  } else {
    keys.length()
  }
  let panel_w_d = panel_w.to_double()
  let n_sub_d = if groups_u.length() > 0 {
    groups_u.length().to_double()
  } else {
    keys.length().to_double()
  }
  let band_w = if n_bands > 0 { panel_w_d / n_sub_d } else { panel_w_d }
  for ki = 0; ki < keys.length(); ki = ki + 1 {
    let col = pl_var_index(adata, keys[ki])
    let px_d = ki.to_double() * panel_w_d
    // 面板标题
    sb.write_string("<text x=\"")
    sb.write_string((px_d + panel_w_d / 2.0).to_string())
    sb.write_string(
      "\" y=\"14\" text-anchor=\"middle\" font-size=\"11\" fill=\"#333\">",
    )
    sb.write_string(keys[ki])
    sb.write_string("</text>\n")
    if col < 0 {
      continue
    }
    // 全局 key 值域（组间统一刻度）
    let mut lo = 1.0e18
    let mut hi = -1.0e18
    for i = 0; i < x.length() && col < x[i].length(); i = i + 1 {
      if x[i][col] < lo {
        lo = x[i][col]
      }
      if x[i][col] > hi {
        hi = x[i][col]
      }
    }
    let span = hi - lo
    let plot_top = 24.0
    let plot_h = height.to_double() - plot_top - 30.0
    let n_sub = if groups_u.length() > 0 { groups_u.length() } else { 1 }
    for s = 0; s < n_sub; s = s + 1 {
      // 收集该子带值
      let vals : Array[Double] = []
      for i = 0; i < x.length() && col < x[i].length(); i = i + 1 {
        let take = match groups {
          Some(vals2) =>
            if s < vals2.length() {
              vals2[i] == groups_u[s]
            } else {
              false
            }
          None => true
        }
        if take {
          vals.push(x[i][col])
        }
      }
      if vals.length() == 0 {
        continue
      }
      // 15-bin 包络
      let nbins = 15
      let counts = Array::make(nbins, 0)
      for v in vals {
        let mut bi = if span > 0.0 {
          ((v - lo) / span * nbins.to_double()).to_int()
        } else {
          0
        }
        if bi < 0 {
          bi = 0
        }
        if bi >= nbins {
          bi = nbins - 1
        }
        counts[bi] = counts[bi] + 1
      }
      let mut maxc = 1
      for c in counts {
        if c > maxc {
          maxc = c
        }
      }
      // 带中心 x
      let band_x = px_d + band_w * s.to_double() + band_w * 0.5
      let half = band_w * 0.4
      // 多边形带（bin 包络对称展开）
      let pts : Array[String] = []
      for b = 0; b < nbins; b = b + 1 {
        let yv = plot_top + (b.to_double() + 0.5) / nbins.to_double() * plot_h
        let w = counts[b].to_double() / maxc.to_double() * half
        pts.push("\{(band_x - w)},\{yv}")
        pts.push("\{(band_x + w)},\{yv}")
      }
      // 上半 + 下半（对称闭合）
      let sb2 = StringBuilder()
      sb2.write_string("<polygon points=\"")
      for p = 0; p < pts.length(); p = p + 1 {
        if p > 0 {
          sb2.write_char(' ')
        }
        sb2.write_string(pts[p])
      }
      sb2.write_string(
        "\" fill=\"#aec7e8\" fill-opacity=\"0.7\" stroke=\"#1f77b4\" stroke-width=\"1\"/>\n",
      )
      sb.write_string(sb2.to_string())
      // 组标签（分组时）
      if groups_u.length() > 0 {
        sb.write_string("<text x=\"")
        sb.write_string(band_x.to_string())
        sb.write_string("\" y=\"")
        sb.write_string((height - 8).to_string())
        sb.write_string(
          "\" text-anchor=\"middle\" font-size=\"9\" fill=\"#555\">",
        )
        sb.write_string(groups_u[s])
        sb.write_string("</text>\n")
      }
    }
  }
  sb.write_string("</svg>")
  sb.to_string()
}

// ---------------------------------------------------------------------------
// pl.heatmap（分组平均表达热图）
// ---------------------------------------------------------------------------

///|
/// `scanpy.pl.heatmap` 对照（教学级 matrixplot）：分组平均表达矩阵
/// （组 × var_names）SVG 热图——格子色 = pl_color_continuous 归一梯度 +
/// 组/var 标签 + 色标条。
pub fn scanpy_pl_heatmap(
  adata : AnnData,
  groupby~ : String,
  var_names~ : Array[String],
  width~ : Int32 = 520,
) -> String {
  let x = adata.x_matrix()
  let groups = match adata.obs_column(groupby) {
    Some(v) => v
    None => {
      let sb = StringBuilder()
      sb.write_string("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"")
      sb.write_string(width.to_string())
      sb.write_string(
        "\" height=\"200\"><text x=\"10\" y=\"60\" font-size=\"11\" fill=\"#999\">missing groupby: ",
      )
      sb.write_string(groupby)
      sb.write_string("</text></svg>")
      return sb.to_string()
    }
  }
  let uniq : Array[String] = []
  for g in groups {
    let mut seen = false
    for u in uniq {
      if u == g {
        seen = true
        break
      }
    }
    if !seen {
      uniq.push(g)
    }
  }
  let n_groups = uniq.length()
  let n_vars = var_names.length()
  let mat : Array[Array[Double]] = []
  for g = 0; g < n_groups; g = g + 1 {
    mat.push(Array::make(n_vars, 0.0))
  }
  for g = 0; g < n_groups; g = g + 1 {
    for vi = 0; vi < n_vars; vi = vi + 1 {
      let col = pl_var_index(adata, var_names[vi])
      if col < 0 {
        continue
      }
      let mut sum = 0.0
      let mut cnt = 0
      for i = 0; i < x.length() && i < groups.length(); i = i + 1 {
        if groups[i] == uniq[g] && col < x[i].length() {
          sum = sum + x[i][col]
          cnt = cnt + 1
        }
      }
      mat[g][vi] = if cnt > 0 { sum / cnt.to_double() } else { 0.0 }
    }
  }
  let mut lo = 1.0e18
  let mut hi = -1.0e18
  for g = 0; g < n_groups; g = g + 1 {
    for vi = 0; vi < n_vars; vi = vi + 1 {
      if mat[g][vi] < lo {
        lo = mat[g][vi]
      }
      if mat[g][vi] > hi {
        hi = mat[g][vi]
      }
    }
  }
  let span = hi - lo
  let margin_l = 60
  let margin_t = 30
  let cell_w = 52
  let cell_h = 34
  let plot_w = n_vars * cell_w + margin_l + 20
  let plot_h = n_groups * cell_h + margin_t + 90
  let sb = StringBuilder()
  sb.write_string("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"")
  sb.write_string(plot_w.to_string())
  sb.write_string("\" height=\"")
  sb.write_string(plot_h.to_string())
  sb.write_string("\">\n")
  sb.write_string("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n")
  sb.write_string(
    "<text x=\"4\" y=\"14\" font-size=\"12\" fill=\"#333\">heatmap (group mean expression)</text>\n",
  )
  for vi = 0; vi < n_vars; vi = vi + 1 {
    let cx = margin_l + vi * cell_w + cell_w / 2
    sb.write_string("<text x=\"")
    sb.write_string(cx.to_string())
    sb.write_string("\" y=\"")
    sb.write_string((margin_t - 8).to_string())
    sb.write_string("\" text-anchor=\"middle\" font-size=\"11\" fill=\"#333\">")
    sb.write_string(var_names[vi])
    sb.write_string("</text>\n")
  }
  for g = 0; g < n_groups; g = g + 1 {
    let cy = margin_t + g * cell_h
    sb.write_string("<text x=\"")
    sb.write_string((margin_l - 6).to_string())
    sb.write_string("\" y=\"")
    sb.write_string((cy + cell_h / 2).to_string())
    sb.write_string("\" text-anchor=\"end\" font-size=\"11\" fill=\"#333\">")
    sb.write_string(uniq[g])
    sb.write_string("</text>\n")
    for vi = 0; vi < n_vars; vi = vi + 1 {
      let t = if span > 0.0 { (mat[g][vi] - lo) / span } else { 0.0 }
      sb.write_string("<rect x=\"")
      sb.write_string((margin_l + vi * cell_w).to_string())
      sb.write_string("\" y=\"")
      sb.write_string(cy.to_string())
      sb.write_string("\" width=\"")
      sb.write_string(cell_w.to_string())
      sb.write_string("\" height=\"")
      sb.write_string(cell_h.to_string())
      sb.write_string("\" fill=\"")
      sb.write_string(pl_color_continuous(t))
      sb.write_string("\" stroke=\"white\"/>\n")
    }
  }
  // 色标条
  let bar_y = margin_t + n_groups * cell_h + 20
  let bar_w = n_vars * cell_w
  sb.write_string(
    "<defs><linearGradient id=\"hmgrad\" x1=\"0\" y1=\"0\" x2=\"1\" y2=\"0\">",
  )
  for step = 0; step <= 10; step = step + 1 {
    let t = step.to_double() / 10.0
    sb.write_string("<stop offset=\"")
    sb.write_string((t * 100.0).to_int().to_string())
    sb.write_string("%\" stop-color=\"")
    sb.write_string(pl_color_continuous(t))
    sb.write_string("\"/>")
  }
  sb.write_string("</linearGradient></defs>\n")
  sb.write_string(
    "<rect x=\"" +
    margin_l.to_string() +
    "\" y=\"" +
    bar_y.to_string() +
    "\" width=\"" +
    bar_w.to_string() +
    "\" height=\"10\" fill=\"url(#hmgrad)\" stroke=\"#999\" stroke-width=\"0.5\"/>\n",
  )
  sb.write_string(
    "<text x=\"" +
    margin_l.to_string() +
    "\" y=\"" +
    (bar_y + 22).to_string() +
    "\" font-size=\"9\" fill=\"#555\">mean expression: " +
    pl_fmt2(lo) +
    " .. " +
    pl_fmt2(hi) +
    "</text>\n",
  )
  sb.write_string("</svg>")
  sb.to_string()
}

// ============================================================================
// 第 37 项：scanpy.pl 第二梯队（tracksplot/stacked_violin/paga/
// rank_genes_groups_dotplot/spatial——数据栈全部现成，SVG 基元复用第 35 项
// helpers；诚实声明：tracksplot 为条带近似〔每细胞固定宽度列〕、paga 布局
// 为节点真实中心坐标非 force-directed、pl.spatial 为 pl.scatter 的
// spatial 键语义别名薄包装）
// ============================================================================

///|
/// `scanpy.pl.tracksplot` 对照（教学级条带近似）：沿 `ordering~`（细胞
/// 排序索引——调用方传 dpt/velocity_pseudotime 排序结果）的多基因表达
/// 条带热图——每个 var 一行色带（竖条 x 轴 = 细胞序、y 轴 = 基因），色 =
/// pl_color_continuous 归一表达。`groupby~` 非空时每行追加组分隔标签。
/// 空 ordering → 空占位（教学级容错）。
pub fn scanpy_pl_tracksplot(
  adata : AnnData,
  var_names~ : Array[String],
  ordering~ : Array[Int32],
  groupby~ : String = "",
  width~ : Int32 = 640,
) -> String {
  let height = 60 +
    var_names.length() * 30 +
    (if groupby != "" { 20 } else { 0 })
  let sb = StringBuilder()
  sb.write_string("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"")
  sb.write_string(width.to_string())
  sb.write_string("\" height=\"")
  sb.write_string(height.to_string())
  sb.write_string("\">\n")
  sb.write_string("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n")
  sb.write_string(
    "<text x=\"4\" y=\"14\" font-size=\"12\" fill=\"#333\">tracksplot (along ordering)</text>\n",
  )
  let x = adata.x_matrix()
  let n_cells = ordering.length()
  if n_cells == 0 || var_names.length() == 0 {
    sb.write_string("</svg>")
    return sb.to_string()
  }
  // 全局值域（跨 var 归一）
  let mut lo = 1.0e18
  let mut hi = -1.0e18
  for oi = 0; oi < n_cells; oi = oi + 1 {
    let ci = ordering[oi]
    if ci < x.length() {
      for vi = 0; vi < var_names.length(); vi = vi + 1 {
        let col = pl_var_index(adata, var_names[vi])
        if col >= 0 && col < x[ci].length() {
          if x[ci][col] < lo {
            lo = x[ci][col]
          }
          if x[ci][col] > hi {
            hi = x[ci][col]
          }
        }
      }
    }
  }
  let span = hi - lo
  let col_w = width.to_double() / n_cells.to_double()
  let band_h = 30.0
  for vi = 0; vi < var_names.length(); vi = vi + 1 {
    let col = pl_var_index(adata, var_names[vi])
    let y0 = 30.0 + vi.to_double() * band_h
    // 行标签
    sb.write_string("<text x=\"4\" y=\"")
    sb.write_string((y0 + band_h / 2.0 + 4.0).to_string())
    sb.write_string("\" font-size=\"10\" fill=\"#333\">")
    sb.write_string(var_names[vi])
    sb.write_string("</text>\n")
    if col < 0 {
      continue
    }
    // 逐细胞竖条（固定宽度列——条带近似，doc 声明）
    for oi = 0; oi < n_cells; oi = oi + 1 {
      let ci = ordering[oi]
      if ci >= x.length() || col >= x[ci].length() {
        continue
      }
      let t = if span > 0.0 { (x[ci][col] - lo) / span } else { 0.0 }
      let xx = col_w * oi.to_double()
      sb.write_string("<rect x=\"")
      sb.write_string(xx.to_string())
      sb.write_string("\" y=\"")
      sb.write_string(y0.to_string())
      sb.write_string("\" width=\"")
      sb.write_string((col_w + 0.5).to_string())
      sb.write_string("\" height=\"")
      sb.write_string(band_h.to_string())
      sb.write_string("\" fill=\"")
      sb.write_string(pl_color_continuous(t))
      sb.write_string("\"/>\n")
    }
  }
  // 组分隔标签（groupby 非空：runs of same group along ordering）
  if groupby != "" {
    match adata.obs_column(groupby) {
      Some(vals) => {
        let y_labels = 30.0 + var_names.length().to_double() * band_h + 12.0
        let mut oi = 0
        while oi < n_cells {
          let ci = ordering[oi]
          let g = if ci < vals.length() { vals[ci] } else { "" }
          let mut run_end = oi + 1
          while run_end < n_cells {
            let c2 = ordering[run_end]
            let g2 = if c2 < vals.length() { vals[c2] } else { "" }
            if g2 == g {
              run_end = run_end + 1
            } else {
              break
            }
          }
          let x_mid = col_w *
            (oi.to_double() + (run_end - oi).to_double() / 2.0)
          sb.write_string("<text x=\"")
          sb.write_string(x_mid.to_string())
          sb.write_string("\" y=\"")
          sb.write_string(y_labels.to_string())
          sb.write_string(
            "\" text-anchor=\"middle\" font-size=\"10\" fill=\"#555\">",
          )
          sb.write_string(g)
          sb.write_string("</text>\n")
          oi = run_end
        }
      }
      None => ()
    }
  }
  sb.write_string("</svg>")
  sb.to_string()
}

///|
/// `scanpy.pl.stacked_violin` 对照（教学级堆叠带）：多基因竖向堆叠——每个
/// key 一层（y 方向堆叠），层内按 groupby 分组画 15-bin 包络带（复用
/// violin 的直方包络近似），层间标题分隔。
pub fn scanpy_pl_stacked_violin(
  adata : AnnData,
  keys~ : Array[String],
  groupby~ : String = "",
  width~ : Int32 = 520,
) -> String {
  let x = adata.x_matrix()
  let groups = adata.obs_column(groupby)
  let layer_h = 90.0
  let header_h = 16.0
  let height = keys.length().to_double() * (layer_h + header_h) + 30.0
  let sb = StringBuilder()
  sb.write_string("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"")
  sb.write_string(width.to_string())
  sb.write_string("\" height=\"")
  sb.write_string(height.to_string())
  sb.write_string("\">\n")
  sb.write_string("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n")
  let groups_u : Array[String] = []
  match groups {
    Some(vals) =>
      for g in vals {
        let mut seen = false
        for u in groups_u {
          if u == g {
            seen = true
            break
          }
        }
        if !seen {
          groups_u.push(g)
        }
      }
    None => ()
  }
  let n_sub = if groups_u.length() > 0 { groups_u.length() } else { 1 }
  let band_w = width.to_double() / n_sub.to_double()
  for ki = 0; ki < keys.length(); ki = ki + 1 {
    let col = pl_var_index(adata, keys[ki])
    let y_base = ki.to_double() * (layer_h + header_h)
    // 层标题
    sb.write_string("<text x=\"4\" y=\"")
    sb.write_string((y_base + header_h - 4.0).to_string())
    sb.write_string("\" font-size=\"11\" fill=\"#333\">")
    sb.write_string(keys[ki])
    sb.write_string("</text>\n")
    if col < 0 {
      continue
    }
    let plot_top = y_base + header_h
    let plot_h = layer_h - 8.0
    // 全局值域
    let mut lo = 1.0e18
    let mut hi = -1.0e18
    for i = 0; i < x.length() && col < x[i].length(); i = i + 1 {
      if x[i][col] < lo {
        lo = x[i][col]
      }
      if x[i][col] > hi {
        hi = x[i][col]
      }
    }
    let span = hi - lo
    for s = 0; s < n_sub; s = s + 1 {
      let vals : Array[Double] = []
      for i = 0; i < x.length() && col < x[i].length(); i = i + 1 {
        let take = match groups {
          Some(vals2) =>
            if s < vals2.length() {
              vals2[i] == groups_u[s]
            } else {
              false
            }
          None => true
        }
        if take {
          vals.push(x[i][col])
        }
      }
      if vals.length() == 0 {
        continue
      }
      let nbins = 15
      let counts = Array::make(nbins, 0)
      for v in vals {
        let mut bi = if span > 0.0 {
          ((v - lo) / span * nbins.to_double()).to_int()
        } else {
          0
        }
        if bi < 0 {
          bi = 0
        }
        if bi >= nbins {
          bi = nbins - 1
        }
        counts[bi] = counts[bi] + 1
      }
      let mut maxc = 1
      for c in counts {
        if c > maxc {
          maxc = c
        }
      }
      let band_x = band_w * s.to_double() + band_w * 0.5
      let half = band_w * 0.4
      let pts : Array[String] = []
      for b = 0; b < nbins; b = b + 1 {
        let yv = plot_top + (b.to_double() + 0.5) / nbins.to_double() * plot_h
        let w = counts[b].to_double() / maxc.to_double() * half
        pts.push("\{(band_x - w)},\{yv}")
        pts.push("\{(band_x + w)},\{yv}")
      }
      let sb2 = StringBuilder()
      sb2.write_string("<polygon points=\"")
      for p = 0; p < pts.length(); p = p + 1 {
        if p > 0 {
          sb2.write_char(' ')
        }
        sb2.write_string(pts[p])
      }
      sb2.write_string(
        "\" fill=\"#aec7e8\" fill-opacity=\"0.7\" stroke=\"#1f77b4\" stroke-width=\"1\"/>\n",
      )
      sb.write_string(sb2.to_string())
      if groups_u.length() > 0 {
        sb.write_string("<text x=\"")
        sb.write_string(band_x.to_string())
        sb.write_string("\" y=\"")
        sb.write_string((plot_top + plot_h + 12.0).to_string())
        sb.write_string(
          "\" text-anchor=\"middle\" font-size=\"9\" fill=\"#555\">",
        )
        sb.write_string(groups_u[s])
        sb.write_string("</text>\n")
      }
    }
  }
  sb.write_string("</svg>")
  sb.to_string()
}

///|
/// `scanpy.pl.paga` 对照（教学级）：paga 结果的节点-边 SVG——节点 = 各簇
/// 成员在 embedding（`obsm["X_<embedding>"]`）上的中心坐标，色 = 组别
/// 离散色环，标签 = 组名；边 = `paga_matrix~`（`scanpy_paga` 产物 n×n 连
/// 接强度）非零对——线宽 ∝ 强度。`paga_matrix~` 行列序对应 `labels~`
/// 去重后的组序。空矩阵 → 仅节点（教学级容错）。
pub fn scanpy_pl_paga(
  adata : AnnData,
  paga_matrix~ : Array[Array[Double]],
  labels~ : Array[Int32],
  embedding~ : String = "umap",
  width~ : Int32 = 420,
) -> String {
  let coords = match adata.get_obsm("X_" + embedding) {
    Some(c) => c
    None => {
      let sb = StringBuilder()
      sb.write_string("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"")
      sb.write_string(width.to_string())
      sb.write_string(
        "\" height=\"300\"><text x=\"10\" y=\"60\" font-size=\"11\" fill=\"#999\">missing embedding: X_",
      )
      sb.write_string(embedding)
      sb.write_string("</text></svg>")
      return sb.to_string()
    }
  }
  // 组去重保序（labels Int32 → 字符串组键）
  let uniq : Array[String] = []
  for l in labels {
    let k = l.to_string()
    let mut seen = false
    for u in uniq {
      if u == k {
        seen = true
        break
      }
    }
    if !seen {
      uniq.push(k)
    }
  }
  let n_clusters = uniq.length()
  // 簇中心坐标（embedding 均值）
  let centers = Array::make(n_clusters, [0.0, 0.0])
  let counts = Array::make(n_clusters, 0)
  let acc_x = Array::make(n_clusters, 0.0)
  let acc_y = Array::make(n_clusters, 0.0)
  for i = 0; i < labels.length() && i < coords.length(); i = i + 1 {
    if coords[i].length() >= 2 {
      let k = labels[i]
      if k >= 0 && k < n_clusters {
        acc_x[k] = acc_x[k] + coords[i][0]
        acc_y[k] = acc_y[k] + coords[i][1]
        counts[k] = counts[k] + 1
      }
    }
  }
  for k = 0; k < n_clusters; k = k + 1 {
    if counts[k] > 0 {
      centers[k] = [
        acc_x[k] / counts[k].to_double(),
        acc_y[k] / counts[k].to_double(),
      ]
    }
  }
  // 坐标域映射到画布
  let margin = 50.0
  let height = 360
  let plot_w = width.to_double() - margin * 2.0
  let plot_h = height.to_double() - margin * 2.0
  let mut xmin = 1.0e18
  let mut xmax = -1.0e18
  let mut ymin = 1.0e18
  let mut ymax = -1.0e18
  for k = 0; k < n_clusters; k = k + 1 {
    if centers[k][0] < xmin {
      xmin = centers[k][0]
    }
    if centers[k][0] > xmax {
      xmax = centers[k][0]
    }
    if centers[k][1] < ymin {
      ymin = centers[k][1]
    }
    if centers[k][1] > ymax {
      ymax = centers[k][1]
    }
  }
  let xr = xmax - xmin
  let yr = ymax - ymin
  let sx = if xr > 0.0 { plot_w / xr } else { 1.0 }
  let sy = if yr > 0.0 { plot_h / yr } else { 1.0 }
  let px = fn(k : Int32) -> Double { margin + (centers[k][0] - xmin) * sx }
  let py = fn(k : Int32) -> Double {
    height.to_double() - margin - (centers[k][1] - ymin) * sy
  }
  let sb = StringBuilder()
  sb.write_string("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"")
  sb.write_string(width.to_string())
  sb.write_string("\" height=\"")
  sb.write_string(height.to_string())
  sb.write_string("\">\n")
  sb.write_string("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n")
  sb.write_string(
    "<text x=\"4\" y=\"14\" font-size=\"12\" fill=\"#333\">PAGA (</text>\n",
  )
  // 边（对称矩阵上三角，线宽 ∝ 强度）
  let mut max_w = 1.0e-9
  for i = 0; i < n_clusters; i = i + 1 {
    for j = i + 1; j < n_clusters; j = j + 1 {
      if i < paga_matrix.length() && j < paga_matrix[i].length() {
        if paga_matrix[i][j] > max_w {
          max_w = paga_matrix[i][j]
        }
      }
    }
  }
  for i = 0; i < n_clusters; i = i + 1 {
    for j = i + 1; j < n_clusters; j = j + 1 {
      if i < paga_matrix.length() && j < paga_matrix[i].length() {
        let w = paga_matrix[i][j]
        if w > 0.0 {
          let lw = 1.0 + w / max_w * 4.0
          sb.write_string("<line x1=\"")
          sb.write_string(px(i).to_string())
          sb.write_string("\" y1=\"")
          sb.write_string(py(i).to_string())
          sb.write_string("\" x2=\"")
          sb.write_string(px(j).to_string())
          sb.write_string("\" y2=\"")
          sb.write_string(py(j).to_string())
          sb.write_string("\" stroke=\"#999\" stroke-width=\"")
          sb.write_string(lw.to_string())
          sb.write_string("\"/>\n")
        }
      }
    }
  }
  // 节点（圆 + 标签）
  for k = 0; k < n_clusters; k = k + 1 {
    sb.write_string("<circle cx=\"")
    sb.write_string(px(k).to_string())
    sb.write_string("\" cy=\"")
    sb.write_string(py(k).to_string())
    sb.write_string("\" r=\"12\" fill=\"")
    sb.write_string(pl_color_discrete(k))
    sb.write_string("\" stroke=\"#333\"/>\n")
    sb.write_string("<text x=\"")
    sb.write_string(px(k).to_string())
    sb.write_string("\" y=\"")
    sb.write_string((py(k) + 4.0).to_string())
    sb.write_string(
      "\" text-anchor=\"middle\" font-size=\"10\" fill=\"white\">",
    )
    sb.write_string(uniq[k])
    sb.write_string("</text>\n")
  }
  sb.write_string("</svg>")
  sb.to_string()
}

///|
/// `scanpy.pl.rank_genes_groups_dotplot` 对照（教学级）：rank_genes 结果的
/// 单组 dotplot——x 轴 = 基因（`gene_names~` 与 result.gene_indices 对应），
/// 每格圆点色 = `mean_group~`（组内平均表达差代理）、半径 ∝
/// `pts_group~`（组内表达分数）。解耦签名：调用方从
/// `scanpy_rank_genes_dotplot_data(result)` 解包传参（RankGenesExtResult
/// 跨包不可构造——教学级）。
pub fn scanpy_pl_rank_genes_dotplot(
  gene_names~ : Array[String],
  mean_group~ : Array[Double],
  pts_group~ : Array[Double],
) -> String {
  let n_genes = gene_names.length()
  let n = if mean_group.length() < n_genes {
    mean_group.length()
  } else {
    n_genes
  }
  let n = if pts_group.length() < n { pts_group.length() } else { n }
  let cell_w = 60
  let cell_h = 60
  let margin_l = 30
  let margin_t = 40
  let plot_w = n_genes * cell_w + margin_l
  let plot_h = cell_h + margin_t + 100
  let sb = StringBuilder()
  sb.write_string("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"")
  sb.write_string(plot_w.to_string())
  sb.write_string("\" height=\"")
  sb.write_string(plot_h.to_string())
  sb.write_string("\">\n")
  sb.write_string("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n")
  sb.write_string(
    "<text x=\"4\" y=\"14\" font-size=\"12\" fill=\"#333\">rank_genes_groups dotplot</text>\n",
  )
  // 全局 mean 范围
  let mut lo = 1.0e18
  let mut hi = -1.0e18
  for i = 0; i < n; i = i + 1 {
    if mean_group[i] < lo {
      lo = mean_group[i]
    }
    if mean_group[i] > hi {
      hi = mean_group[i]
    }
  }
  let span = hi - lo
  for i = 0; i < n; i = i + 1 {
    let cx = margin_l + i * cell_w + cell_w / 2
    // 基因标签
    sb.write_string("<text x=\"")
    sb.write_string(cx.to_string())
    sb.write_string("\" y=\"")
    sb.write_string((margin_t - 10).to_string())
    sb.write_string("\" text-anchor=\"middle\" font-size=\"11\" fill=\"#333\">")
    sb.write_string(gene_names[i])
    sb.write_string("</text>\n")
    // 圆点（径 ∝ pts_group，色 = mean_group）
    let cy = margin_t + cell_h / 2
    let r = 3.0 + pts_group[i] * 9.0
    let t = if span > 0.0 { (mean_group[i] - lo) / span } else { 0.0 }
    sb.write_string("<circle cx=\"")
    sb.write_string(cx.to_string())
    sb.write_string("\" cy=\"")
    sb.write_string(cy.to_string())
    sb.write_string("\" r=\"")
    sb.write_string(r.to_string())
    sb.write_string("\" fill=\"")
    sb.write_string(pl_color_continuous(t))
    sb.write_string("\" stroke=\"#555\" stroke-width=\"0.5\"/>\n")
    // pts 标注
    sb.write_string("<text x=\"")
    sb.write_string(cx.to_string())
    sb.write_string("\" y=\"")
    sb.write_string((cy + cell_h / 2 - 6).to_string())
    sb.write_string("\" text-anchor=\"middle\" font-size=\"9\" fill=\"#555\">")
    sb.write_string(pl_fmt2(pts_group[i]))
    sb.write_string("</text>\n")
  }
  // 色标条
  let bar_y = margin_t + cell_h + 40
  sb.write_string(
    "<defs><linearGradient id=\"rggrad\" x1=\"0\" y1=\"0\" x2=\"1\" y2=\"0\">",
  )
  for step = 0; step <= 10; step = step + 1 {
    let t = step.to_double() / 10.0
    sb.write_string("<stop offset=\"")
    sb.write_string((t * 100.0).to_int().to_string())
    sb.write_string("%\" stop-color=\"")
    sb.write_string(pl_color_continuous(t))
    sb.write_string("\"/>")
  }
  sb.write_string("</linearGradient></defs>\n")
  sb.write_string(
    "<rect x=\"" +
    margin_l.to_string() +
    "\" y=\"" +
    bar_y.to_string() +
    "\" width=\"" +
    (n_genes * cell_w).to_string() +
    "\" height=\"10\" fill=\"url(#rggrad)\" stroke=\"#999\" stroke-width=\"0.5\"/>\n",
  )
  sb.write_string(
    "<text x=\"" +
    margin_l.to_string() +
    "\" y=\"" +
    (bar_y + 22).to_string() +
    "\" font-size=\"9\" fill=\"#555\">mean expression in group: " +
    pl_fmt2(lo) +
    " .. " +
    pl_fmt2(hi) +
    "</text>\n",
  )
  sb.write_string("</svg>")
  sb.to_string()
}

///|
/// `scanpy.pl.spatial` 对照（教学级语义别名薄包装）：visium 空间坐标
/// （`obsm["spatial"]` 像素尺度——**注意无 X_ 前缀**，故委托
/// `scanpy_pl_scatter` 时经 `obsm_key~="spatial"` 直传键）基因/obs 着色
/// 点图——坐标原样像素尺度映射，非归一化 embedding（doc 声明）。
pub fn scanpy_pl_spatial(
  adata : AnnData,
  color~ : String = "",
  title~ : String = "spatial",
) -> String {
  scanpy_pl_scatter(
    adata,
    embedding="spatial",
    color~,
    title~,
    obsm_key="spatial",
  )
}
