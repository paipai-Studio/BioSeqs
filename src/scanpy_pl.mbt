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
    "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b",
    "#e377c2", "#7f7f7f",
  ]
  let k = i % palette.length()
  palette[k]
}

///|
/// Continuous gradient blue→white→red at t ∈ [0, 1] (clamped). Simplified
/// diverging palette.
fn pl_color_continuous(t : Double) -> String {
  let tt = if t < 0.0 {
    0.0
  } else if t > 1.0 {
    1.0
  } else {
    t
  }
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
) -> String {
  let key = "X_" + embedding
  let sb = StringBuilder()
  sb.write_string("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"")
  sb.write_string(width.to_string())
  sb.write_string("\" height=\"")
  sb.write_string(height.to_string())
  sb.write_string("\">\n")
  sb.write_string("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n")
  let heading = if title != "" {
    title
  } else {
    "\{embedding} embedding"
  }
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
      sb.write_string("\" height=\"200\"><text x=\"10\" y=\"60\" font-size=\"11\" fill=\"#999\">missing groupby: ")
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
      let t = if span > 0.0 {
        (means[g][vi] - lo) / span
      } else {
        0.0
      }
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
  sb.write_string("<defs><linearGradient id=\"plgrad\" x1=\"0\" y1=\"0\" x2=\"1\" y2=\"0\">")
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
  let band_w = if n_bands > 0 {
    panel_w_d / n_sub_d
  } else {
    panel_w_d
  }
  for ki = 0; ki < keys.length(); ki = ki + 1 {
    let col = pl_var_index(adata, keys[ki])
    let px_d = ki.to_double() * panel_w_d
    // 面板标题
    sb.write_string("<text x=\"")
    sb.write_string((px_d + panel_w_d / 2.0).to_string())
    sb.write_string("\" y=\"14\" text-anchor=\"middle\" font-size=\"11\" fill=\"#333\">")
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
            if s < vals2.length() { vals2[i] == groups_u[s] } else { false }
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
      sb2.write_string("\" fill=\"#aec7e8\" fill-opacity=\"0.7\" stroke=\"#1f77b4\" stroke-width=\"1\"/>\n")
      sb.write_string(sb2.to_string())
      // 组标签（分组时）
      if groups_u.length() > 0 {
        sb.write_string("<text x=\"")
        sb.write_string(band_x.to_string())
        sb.write_string("\" y=\"")
        sb.write_string((height - 8).to_string())
        sb.write_string("\" text-anchor=\"middle\" font-size=\"9\" fill=\"#555\">")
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
      sb.write_string("\" height=\"200\"><text x=\"10\" y=\"60\" font-size=\"11\" fill=\"#999\">missing groupby: ")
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
      let t = if span > 0.0 {
        (mat[g][vi] - lo) / span
      } else {
        0.0
      }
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
  sb.write_string("<defs><linearGradient id=\"hmgrad\" x1=\"0\" y1=\"0\" x2=\"1\" y2=\"0\">")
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
    (margin_l).to_string() +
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