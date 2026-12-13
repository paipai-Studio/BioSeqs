///|
/// phenotype_curves demo — 微孔板生长曲线: 解析 → 拟合 → 可视化.
///
/// 场景: 96 孔板中 3 个菌株的生长曲线 (合成 OD 数据, fixture 生成, 数据
/// 不出本机) — PlateReader CSV 解析 → 教学级坐标下降拟合 (logistic) →
/// 生长参数对比 → 曲线 SVG (多孔叠加 + 拟合虚线).

///|
/// 合成单孔生长曲线: logistic 真实参数 + 少量确定性噪声.
fn phc_demo_well(
  well_id : String,
  a : Double,
  u : Double,
  d : Double,
  noise : Double,
) -> (String, Array[(Double, Double)]) {
  let points : Array[(Double, Double)] = []
  let mut t = 0.0
  let mut i = 0
  while t <= 30.0 {
    let true_y = @src.phc_logistic(t, a, u, d, y0=0.05)
    let n = noise * @math.sin(t * 1.7 + i.to_double())
    points.push((t, (true_y + n).max(0.0)))
    t = t + 2.0
    i = i + 1
  }
  (well_id, points)
}

///|
fn main {
  println("=== 1. PlateReader CSV parsing ===")
  let csv = "well,0,4,8,12,16,20,24,28,30\nA1,0.05,0.2,0.9,1.7,2.1,2.25,2.3,2.32,2.33\nB1,0.04,0.12,0.35,0.8,1.3,1.7,1.95,2.1,2.15\nC1,0.03,0.06,0.1,0.18,0.3,0.45,0.62,0.8,0.9\n"
  let plate = @src.phc_parse_plate_csv(csv).unwrap()
  let t_last = plate.times[plate.times.length() - 1]
  println(
    "wells=\{plate.wells.length()} time_points=\{plate.times.length()} (0..\{t_last} h)",
  )

  println("\n=== 2. Growth fitting (teaching-level coordinate descent) ===")
  let fits : Array[(String, @src.PhcFitResult)] = []
  for w in plate.wells {
    match w.fit(model=Logistic) {
      Some(f) => {
        println(
          "  \{w.well_id}: A=\{f.a} u=\{f.u} d=\{f.d} y0=\{f.y0} SSE=\{f.sse}",
        )
        fits.push((w.well_id, f))
      }
      None => println("  \{w.well_id}: fit failed (insufficient data)")
    }
  }

  println("\n=== 3. Data-driven estimates (Biopython guess semantics) ===")
  for w in plate.wells {
    let xs : Array[Double] = []
    let ys : Array[Double] = []
    for kv in w.points {
      xs.push(kv.0)
      ys.push(kv.1)
    }
    println(
      "  \{w.well_id}: lag_guess=\{@src.phc_guess_lag(xs, ys)} plateau_guess=\{@src.phc_guess_plateau(xs, ys)}",
    )
  }

  println("\n=== 4. Area under curve (trapezoid) ===")
  for w in plate.wells {
    let xs : Array[Double] = []
    let ys : Array[Double] = []
    for kv in w.points {
      xs.push(kv.0)
      ys.push(kv.1)
    }
    println("  \{w.well_id}: AUC=\{@src.phc_get_area(ys, xs)}")
  }

  println("\n=== 5. Curve SVG (overlay + fit dashed line) ===")
  let curves : Array[(String, Array[(Double, Double)])] = []
  let mut ci = 0
  let n_wells = plate.wells.length()
  let mut wi = 0
  while wi < n_wells {
    let w = plate.wells[wi]
    curves.push((w.well_id, w.points))
    wi = wi + 1
  }
  // 取 A1 的拟合结果生成模型虚线采样
  let model_pts = match fits.get(0) {
    Some(pair) => pair.1.model_curve(0.0, 30.0)
    None => []
  }
  let fit_opt = match fits.get(0) {
    Some(pair) => Some(pair.1)
    None => None
  }
  let svg = @src.phc_plot_curves(curves, fit=fit_opt, model_points=model_pts)
  println("svg bytes=\{svg.length()} overlay=\{curves.length()} curves")
  ci = ci + 1
  let _ = ci
  ignore(ci)

  println("\n=== 6. Model comparison (A1 fitted params across models) ===")
  let (xs0, ys0) = {
    let xs : Array[Double] = []
    let ys : Array[Double] = []
    for kv in plate.wells[0].points {
      xs.push(kv.0)
      ys.push(kv.1)
    }
    (xs, ys)
  }
  let model_names = ["Logistic", "Gompertz", "Richards"]
  let model_list = [@src.Logistic, @src.Gompertz, @src.Richards]
  let mut mi = 0
  for m in model_list {
    let name = model_names[mi]
    match @src.phc_fit_growth(xs0, ys0, model=m) {
      Some(f) =>
        println(
          "  \{name}: A=\{f.a} u=\{f.u} d=\{f.d} v=\{f.v} SSE=\{f.sse}",
        )
      None => println("  \{name}: fit failed")
    }
    mi = mi + 1
  }
}
