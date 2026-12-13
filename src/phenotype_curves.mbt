/// phenotype_curves.mbt — 微孔板生长曲线: 拟合模型 + 数据驱动估计 + 曲线 SVG.
///
/// 对应 Biopython Bio/phenotype/pm_fitting.py (Zwietering et al. 1990 四模型)
/// 与 phen_micro.py (PlateReader/Array 解析), 补齐 Biopython 对照盘点中
/// 最后一个真缺口.
///
/// 1. 生长模型 (五参数 A/u/d/v/y0, 与 pm_fitting.py 公式同源):
///    - `phc_logistic`  y = A/(1+exp((4u/A)(d-x)+2)) + y0
///    - `phc_gompertz`  y = A*exp(-exp((u*e/A)*(d-x)+1)) + y0
///    - `phc_richards`  y = A*(1+v+exp(1+v)*exp((u/A)(1+v)(1+1/v)(d-x)))^(-1/v) + y0
///    参数: A = 最大生长量, u = 最大比生长速率, d = 拐点时间, v = Richards
///    曲率参数, y0 = 初始本底.
/// 2. 数据驱动估计: `phc_guess_lag` (Biopython 同语义: 差分超 mean+std 的
///    首个拐点) 与 `phc_guess_plateau` (接近最大值的平台).
/// 3. 教学级拟合: `phc_fit_growth` — 初值 = (plateau, 4, lag, 0.1, min(y)),
///    **坐标下降网格精化**逐参数扫描最小化 SSE (诚实声明: 环境无 scipy
///    curve_fit, 非.Levenberg-Marquardt 真优化, 网格粒度 1e-3 量级).
/// 4. PlateReader CSV 解析: `phc_parse_plate_csv` — 首行时间点, 后续行
///    = 孔位 ID + 逐时间 OD 值.
/// 5. 曲线 SVG: `phc_plot_curves` — 多孔叠加 + 可选拟合虚线 + 轴.
///
/// 诚实声明 (与 scipy.optimize.curve_fit / Biopython pm_fitting 的差距):
/// - 拟合为坐标下降网格精化, 参数精度受网格与轮数限制 (默认 ~1e-3 量级),
///   不含协方差矩阵/置信区间;
/// - 模型公式与 Biopython 同源 (Zwietering 1990), 但未做物理约束的
///   参数正则 (A/u 可为负等病态组合依赖输入数据质量);
/// - PlateReader 解析为教学级 CSV (首行时间), Biolog/Array 原始格式与
///   多板布局未覆盖;
/// - 筛查/教学级定位.

// ---------------------------------------------------------------------------
// 生长模型 (Zwietering et al. 1990)
// ---------------------------------------------------------------------------

///|
/// Logistic 模型: y = A/(1+exp((4u/A)(d-x)+2)) + y0.
pub fn phc_logistic(
  x : Double,
  a : Double,
  u : Double,
  d : Double,
  y0~ : Double = 0.0,
) -> Double {
  // logistic 模型无曲率参数 v — 签名仅含 A/u/d/y0
  a / (1.0 + @math.exp(((4.0 * u) / a) * (d - x) + 2.0)) + y0
}

///|
/// Gompertz 模型: y = A*exp(-exp((u*e/A)*(d-x)+1)) + y0.
pub fn phc_gompertz(
  x : Double,
  a : Double,
  u : Double,
  d : Double,
  y0~ : Double = 0.0,
) -> Double {
  // gompertz 模型同样无曲率参数 v
  a * @math.exp(-@math.exp(((u * 2.718281828459045) / a) * (d - x) + 1.0)) + y0
}

///|
/// Richards 模型 (等价 Stannard):
/// y = A*(1 + v + exp(1+v)*exp((u/A)(1+v)(1+1/v)(d-x)))^(-1/v) + y0.
pub fn phc_richards(
  x : Double,
  a : Double,
  u : Double,
  d : Double,
  v~ : Double = 1.0,
  y0~ : Double = 0.0,
) -> Double {
  let inner = 1.0 + v +
    @math.exp(1.0 + v) *
    @math.exp((u / a) * (1.0 + v) * (1.0 + 1.0 / v) * (d - x))
  a * @math.pow(inner, -(1.0 / v)) + y0
}

///|
/// 生长模型枚举 (拟合与绘制的模型选择).
pub(all) enum PhcModel {
  Logistic
  Gompertz
  Richards
}

///|
/// 用给定参数在 x 处求模型值.
pub fn phc_model_eval(
  model : PhcModel,
  x : Double,
  a : Double,
  u : Double,
  d : Double,
  v : Double,
  y0 : Double,
) -> Double {
  match model {
    Logistic => phc_logistic(x, a, u, d, y0~)
    Gompertz => phc_gompertz(x, a, u, d, y0~)
    Richards => phc_richards(x, a, u, d, v~, y0~)
  }
}

// ---------------------------------------------------------------------------
// 数据驱动估计 (Biopython guess_lag / guess_plateau 同语义)
// ---------------------------------------------------------------------------

///|
/// lag 拐点估计: 相邻差分 > mean+std 的首个时间点 (未找到返回末值,
/// 长度不等或 <2 返回 0).
pub fn phc_guess_lag(x : Array[Double], y : Array[Double]) -> Double {
  if x.length() != y.length() || x.length() < 2 {
    return 0.0
  }
  let n = x.length()
  let diffs : Array[Double] = Array(capacity=n - 1)
  let mut i = 0
  while i < n - 1 {
    diffs.push(y[i + 1] - y[i])
    i = i + 1
  }
  let dsum = diffs.fold(init=0.0, fn(acc, v) { acc + v })
  let dmean = dsum / diffs.length().to_double()
  let mut dvar = 0.0
  for v in diffs {
    let dd = v - dmean
    dvar = dvar + dd * dd
  }
  let dstd = (dvar / diffs.length().to_double()).sqrt()
  let mut flex = x[n - 1]
  i = 0
  while i < n - 1 {
    if y[i + 1] - y[i] > dmean + dstd {
      flex = x[i]
      break
    }
    i = i + 1
  }
  flex
}

///|
/// plateau 估计: 首个进入 [ymax-std, ymax+std] 邻域的 y 值 (未找到返回
/// 末值, 长度不等或 <2 返回 0).
pub fn phc_guess_plateau(x : Array[Double], y : Array[Double]) -> Double {
  if x.length() != y.length() || x.length() < 2 {
    return 0.0
  }
  let n = y.length()
  let diffs : Array[Double] = Array(capacity=n - 1)
  let mut i = 0
  while i < n - 1 {
    diffs.push(y[i + 1] - y[i])
    i = i + 1
  }
  let dsum = diffs.fold(init=0.0, fn(acc, v) { acc + v })
  let dmean = dsum / diffs.length().to_double()
  let mut dvar = 0.0
  for v in diffs {
    let dd = v - dmean
    dvar = dvar + dd * dd
  }
  let dstd = (dvar / diffs.length().to_double()).sqrt()
  let mut ymax = y[n - 1]
  i = 0
  while i < n {
    if y[i] > ymax - dstd && y[i] < ymax + dstd {
      ymax = y[i]
      break
    }
    i = i + 1
  }
  ymax
}

// ---------------------------------------------------------------------------
// 教学级拟合 (坐标下降网格精化)
// ---------------------------------------------------------------------------

///|
/// 生长拟合结果 (五参数 + 拟合质量).
pub(all) struct PhcFitResult {
  /// 最大生长量参数.
  a : Double
  /// 最大比生长速率参数.
  u : Double
  /// 拐点时间参数.
  d : Double
  /// Richards 曲率参数 (logistic/gompertz 固定 1).
  v : Double
  /// 初始本底.
  y0 : Double
  /// 所用模型.
  model : PhcModel
  /// 拟合 SSE (残差平方和).
  sse : Double
  /// lag 估计 (数据驱动).
  lag_guess : Double
  /// plateau 估计 (数据驱动).
  plateau_guess : Double
}

///|
/// 模型 SSE (给定参数对数据的残差平方和).
fn phc_sse(
  model : PhcModel,
  x : Array[Double],
  y : Array[Double],
  a : Double,
  u : Double,
  d : Double,
  v : Double,
  y0 : Double,
) -> Double {
  let mut sse = 0.0
  let mut i = 0
  while i < x.length() {
    let e = phc_model_eval(model, x[i], a, u, d, v, y0) - y[i]
    sse = sse + e * e
    i = i + 1
  }
  sse
}

///|
/// 单参数一维网格精化: 在 [center-step, center+step] 内扫 9 档取 SSE 最小.
fn phc_refine_param(
  model : PhcModel,
  x : Array[Double],
  y : Array[Double],
  a : Double,
  u : Double,
  d : Double,
  v : Double,
  y0 : Double,
  which : Int,
  step : Double,
) -> Double {
  let cur = match which {
    0 => a
    1 => u
    2 => d
    3 => v
    _ => y0
  }
  let mut best = cur
  let mut best_sse = phc_sse(model, x, y, a, u, d, v, y0)
  let mut k = -4
  while k <= 4 {
    let cand = cur + step * k.to_double()
    if cand <= 0.0 && which <= 1 {
      // A/u 非正: 跳过 (生长量/速率参数物理非负)
      k = k + 1
      continue
    }
    let sse = match which {
      0 => phc_sse(model, x, y, cand, u, d, v, y0)
      1 => phc_sse(model, x, y, a, cand, d, v, y0)
      2 => phc_sse(model, x, y, a, u, cand, v, y0)
      3 => phc_sse(model, x, y, a, u, d, cand, y0)
      _ => phc_sse(model, x, y, a, u, d, v, cand)
    }
    if sse < best_sse {
      best_sse = sse
      best = cand
    }
    k = k + 1
  }
  best
}

///|
/// 生长拟合 (教学级): 初值 = (plateau, 4, lag, 0.1, min(y)), 坐标下降
/// 网格精化 — 每轮对五参数各做一维 9 档扫描, 步长逐轮减半, 共 6 轮.
/// 诚实声明: 无 scipy curve_fit, 非真 LM 优化, 精度 ~1e-3·初值量级.
pub fn phc_fit_growth(
  x : Array[Double],
  y : Array[Double],
  model~ : PhcModel = Logistic,
) -> PhcFitResult? {
  if x.length() != y.length() || x.length() < 3 {
    return None
  }
  // 初值 (Biopython fit() 的 p0 同源: plateau/4/lag/0.1/min(y))
  let mut a = phc_guess_plateau(x, y)
  let mut u = 4.0
  let mut d = phc_guess_lag(x, y)
  let mut v = 1.0
  let mut y0 = 1.0e30
  for val in y {
    if val < y0 {
      y0 = val
    }
  }
  if a <= 0.0 {
    a = 1.0
  }
  // 坐标下降: 步长逐轮减半
  let mut step = a.max(1.0) * 0.25
  let mut rounds = 0
  while rounds < 6 {
    a = phc_refine_param(model, x, y, a, u, d, v, y0, 0, step)
    u = phc_refine_param(model, x, y, a, u, d, v, y0, 1, step)
    d = phc_refine_param(model, x, y, a, u, d, v, y0, 2, step)
    y0 = phc_refine_param(model, x, y, a, u, d, v, y0, 4, step)
    if model is Richards {
      v = phc_refine_param(model, x, y, a, u, d, v, y0, 3, step * 0.1)
    }
    step = step / 2.0
    rounds = rounds + 1
  }
  let sse = phc_sse(model, x, y, a, u, d, v, y0)
  Some(
    PhcFitResult::{
      a,
      u,
      d,
      v,
      y0,
      model,
      sse,
      lag_guess: phc_guess_lag(x, y),
      plateau_guess: phc_guess_plateau(x, y),
    },
  )
}

///|
/// 曲线下面积 (梯形积分, Biopython get_area 同语义).
pub fn phc_get_area(y : Array[Double], x : Array[Double]) -> Double {
  let n = if y.length() < x.length() { y.length() } else { x.length() }
  let mut area = 0.0
  let mut i = 1
  while i < n {
    let width = x[i] - x[i - 1]
    let h = (y[i] + y[i - 1]) / 2.0
    area = area + width * h
    i = i + 1
  }
  area
}

// ---------------------------------------------------------------------------
// PlateReader CSV 解析
// ---------------------------------------------------------------------------

///|
/// 一个孔位的生长曲线.
pub(all) struct PhcWell {
  /// 孔位 ID (如 "A1").
  well_id : String
  /// (时间, OD) 数据点.
  points : Array[(Double, Double)]
}

///|
/// 解析后的微孔板 (多孔位).
pub(all) struct PhcPlate {
  /// 孔位列表.
  wells : Array[PhcWell]
  /// 时间点 (首行, 供全局轴).
  times : Array[Double]
}

///|
/// PlateReader 教学级 CSV 解析: 首行为表头 — 第 1 列 "well"/"id", 其后
/// 各列对应时间点; 后续行 = 孔位 ID + 逐时间 OD 值. 空单元跳过.
pub fn phc_parse_plate_csv(csv : String) -> PhcPlate? {
  let lines = csv.split("\n").collect()
  let rows : Array[Array[String]] = []
  for line in lines {
    let l = line.to_owned()
    if l == "" || l.has_prefix("#") {
      continue
    }
    let parts = l.split(",").collect()
    let row : Array[String] = []
    for p in parts {
      let t = p.to_owned()
      // trim 空白
      let mut s0 = 0
      let mut e0 = t.length()
      while s0 < e0 && t.unsafe_get(s0).unsafe_to_char() == ' ' {
        s0 = s0 + 1
      }
      while e0 > s0 && t.unsafe_get(e0 - 1).unsafe_to_char() == ' ' {
        e0 = e0 - 1
      }
      row.push(web_take_before(t, s0, e0))
    }
    rows.push(row)
  }
  if rows.length() < 2 {
    return None
  }
  // 首行: [well/id, t1, t2, ...]
  let header = rows[0]
  if header.length() < 2 {
    return None
  }
  let times : Array[Double] = []
  let mut i = 1
  while i < header.length() {
    match web_parse_double(header[i]) {
      Some(t) => times.push(t)
      None => ()
    }
    i = i + 1
  }
  if times.length() == 0 {
    return None
  }
  let wells : Array[PhcWell] = []
  let mut ri = 1
  while ri < rows.length() {
    let row = rows[ri]
    if row.length() < 2 {
      ri = ri + 1
      continue
    }
    let well_id = row[0]
    let points : Array[(Double, Double)] = []
    let mut k = 1
    while k < row.length() && k - 1 < times.length() {
      match web_parse_double(row[k]) {
        Some(v) => points.push((times[k - 1], v))
        None => ()
      }
      k = k + 1
    }
    if points.length() > 0 {
      wells.push(PhcWell::{ well_id, points })
    }
    ri = ri + 1
  }
  if wells.length() == 0 {
    return None
  }
  Some(PhcPlate::{ wells, times })
}

// ---------------------------------------------------------------------------
// 曲线 SVG
// ---------------------------------------------------------------------------

///|
/// 生长曲线 SVG: 多孔曲线叠加 (蓝→红按序渐变) + 可选拟合虚线 + 坐标轴.
/// `curves` 元素为 (孔位 ID, 数据点).
pub fn phc_plot_curves(
  curves : Array[(String, Array[(Double, Double)])],
  fit~ : PhcFitResult? = None,
  model_points~ : Array[(Double, Double)] = [],
  width~ : Int32 = 560,
  height~ : Int32 = 340,
) -> String {
  let sb = StringBuilder()
  sb.write_string(dkp_svg_open(width, height))
  let total = curves.fold(init=0, fn(acc, c) { acc + c.1.length() })
  sb.write_string(
    "<text x=\"8\" y=\"16\" font-size=\"11\">growth curves (n_wells=" +
    curves.length().to_string() +
    ", n_points=" +
    total.to_string() +
    ")</text>\n",
  )
  if curves.length() == 0 {
    sb.write_string("</svg>\n")
    return sb.to_string()
  }
  // 全局范围
  let mut x_min = 1.0e30
  let mut x_max = -1.0e30
  let mut y_max = -1.0e30
  for c in curves {
    for kv in c.1 {
      if kv.0 < x_min {
        x_min = kv.0
      }
      if kv.0 > x_max {
        x_max = kv.0
      }
      if kv.1 > y_max {
        y_max = kv.1
      }
    }
  }
  for kv in model_points {
    if kv.0 < x_min {
      x_min = kv.0
    }
    if kv.0 > x_max {
      x_max = kv.0
    }
    if kv.1 > y_max {
      y_max = kv.1
    }
  }
  let span_x = if x_max - x_min < 1.0e-9 { 1.0 } else { x_max - x_min }
  let span_y = if y_max <= 0.0 { 1.0 } else { y_max * 1.15 }
  let ox = 46.0
  let oy = 26.0
  let plot_w = width.to_double() - ox - 16.0
  let plot_h = height.to_double() - oy - 40.0
  let sx = fn(xv : Double) -> Double {
    ox + (xv - x_min) / span_x * plot_w
  }
  let sy = fn(yv : Double) -> Double {
    oy + plot_h - (yv / span_y) * plot_h
  }
  // 轴
  sb.write_string(
    "<line x1=\"" +
    ox.to_string() +
    "\" y1=\"" +
    (oy + plot_h).to_string() +
    "\" x2=\"" +
    (ox + plot_w).to_string() +
    "\" y2=\"" +
    (oy + plot_h).to_string() +
    "\" stroke=\"#888\"/>\n" +
    "<line x1=\"" +
    ox.to_string() +
    "\" y1=\"" +
    oy.to_string() +
    "\" x2=\"" +
    ox.to_string() +
    "\" y2=\"" +
    (oy + plot_h).to_string() +
    "\" stroke=\"#888\"/>\n",
  )
  // y 轴刻度 (4 档)
  let mut t = 0
  while t <= 4 {
    let v = span_y * t.to_double() / 4.0
    let yy = sy(v)
    sb.write_string(
      "<text x=\"" +
      (ox - 6.0).to_string() +
      "\" y=\"" +
      (yy + 3.0).to_string() +
      "\" font-size=\"8\" fill=\"#666\" text-anchor=\"end\">" +
      flx_fmt2(v) +
      "</text>\n",
    )
    t = t + 1
  }
  // 各孔曲线 (蓝→红按序)
  let colors = tms_cluster_colors()
  let mut ci = 0
  for c in curves {
    let color = colors[ci % colors.length()]
    let mut pts = ""
    let mut first = true
    for kv in c.1 {
      if first {
        first = false
      } else {
        pts = pts + " "
      }
      pts = pts +
        dkp_fmt1(sx(kv.0)) +
        "," +
        dkp_fmt1(sy(kv.1))
    }
    sb.write_string(
      "<polyline points=\"" +
      pts +
      "\" fill=\"none\" stroke=\"" +
      color +
      "\" stroke-width=\"1.4\"/>\n" +
      "<text x=\"" +
      (ox + plot_w + 2.0).to_string() +
      "\" y=\"" +
      (oy + 12.0 + ci.to_double() * 12.0).to_string() +
      "\" font-size=\"8\" fill=\"" +
      color +
      "\">" +
      c.0 +
      "</text>\n",
    )
    ci = ci + 1
  }
  // 拟合曲线 (虚线 — 使用 model_points 采样)
  if model_points.length() >= 2 {
    let mut pts = ""
    let mut first = true
    for kv in model_points {
      if first {
        first = false
      } else {
        pts = pts + " "
      }
      pts = pts + dkp_fmt1(sx(kv.0)) + "," + dkp_fmt1(sy(kv.1))
    }
    sb.write_string(
      "<polyline points=\"" +
      pts +
      "\" fill=\"none\" stroke=\"#333\" stroke-width=\"1\" stroke-dasharray=\"5 3\"/>\n",
    )
  }
  // x 轴标签
  sb.write_string(
    "<text x=\"" +
    (ox + plot_w / 2.0).to_string() +
    "\" y=\"" +
    (height.to_double() - 8.0).to_string() +
    "\" font-size=\"9\" fill=\"#666\" text-anchor=\"middle\">time (h)</text>\n",
  )
  // 拟合参数注记
  if fit is Some(ff) {
    sb.write_string(
      "<text x=\"" +
      ox.to_string() +
      "\" y=\"" +
      (oy + plot_h - 6.0).to_string() +
      "\" font-size=\"9\" fill=\"#333\">A=" +
      flx_fmt2(ff.a) +
      " u=" +
      flx_fmt2(ff.u) +
      " d=" +
      flx_fmt2(ff.d) +
      " SSE=" +
      flx_fmt2(ff.sse) +
      "</text>\n",
    )
  }
  sb.write_string("</svg>\n")
  sb.to_string()
}

///|
/// 由拟合结果生成模型采样曲线 (供 SVG 虚线绘制).
pub fn PhcFitResult::model_curve(
  self : PhcFitResult,
  x_min : Double,
  x_max : Double,
  n_samples~ : Int32 = 60,
) -> Array[(Double, Double)] {
  let out : Array[(Double, Double)] = []
  if n_samples < 2 {
    return out
  }
  let mut i = 0
  while i < n_samples {
    let xv = x_min +
      (x_max - x_min) * i.to_double() / (n_samples - 1).to_double()
    out.push(
      (xv, phc_model_eval(self.model, xv, self.a, self.u, self.d, self.v, self.y0)),
    )
    i = i + 1
  }
  out
}

///|
/// 孔位拟合便捷入口: 对单孔数据拟合生长模型.
pub fn PhcWell::fit(self : PhcWell, model~ : PhcModel = Logistic) -> PhcFitResult? {
  let xs : Array[Double] = []
  let ys : Array[Double] = []
  for kv in self.points {
    xs.push(kv.0)
    ys.push(kv.1)
  }
  phc_fit_growth(xs, ys, model~)
}
