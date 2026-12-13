///|
/// Tests for phenotype_curves: Zwietering growth models (logistic/gompertz/
/// richards), data-driven lag/plateau estimation, teaching-level coordinate-
/// descent fitting, PlateReader CSV parsing and curve SVG.

// --- growth models ----------------------------------------------------------

///|
test "phc_logistic_formula" {
  // logistic 在拐点 x=d 处: y = A/(1+exp(2)) + y0 (手算锚点)
  let y = @src.phc_logistic(5.0, 1.0, 1.0, 5.0, y0=0.0)
  assert_true(@moonbit.assert_close_e6(y, 0.1192029220221177))
  // y0 本底
  let y2 = @src.phc_logistic(0.0, 2.0, 1.0, 10.0, y0=0.1)
  // x=0, d=10: exp((4u/A)(d-x)+2) = exp(82) → 趋近 0 → y ≈ y0
  assert_true(y2 > 0.09 && y2 < 0.11)
}

///|
test "phc_gompertz_formula" {
  // gompertz 在拐点 x=d 处: y = A*exp(-exp(1)) (手算锚点)
  let y = @src.phc_gompertz(5.0, 1.0, 1.0, 5.0, y0=0.0)
  assert_true(@moonbit.assert_close_e6(y, 0.06598803584531254))
}

///|
test "phc_richards_monotone_range" {
  // Richards (v=2): 在 [0, 20] 单调递增且不超过 A + y0
  let ys : Array[Double] = []
  let mut x = 0.0
  while x <= 20.0 {
    ys.push(@src.phc_richards(x, 1.0, 1.0, 5.0, v=2.0, y0=0.0))
    x = x + 1.0
  }
  let mut mono = true
  let mut i = 1
  while i < ys.length() {
    if ys[i] < ys[i - 1] {
      mono = false
    }
    i = i + 1
  }
  assert_true(mono)
  for v in ys {
    assert_true(v >= 0.0 && v <= 1.0)
  }
}

///|
test "phc_model_eval_dispatch" {
  // 三模型统一求值分派 (logistic 无 v 参数)
  let a = @src.phc_model_eval(
    Logistic, 5.0, 1.0, 1.0, 5.0, 1.0, 0.0,
  )
  let b = @src.phc_logistic(5.0, 1.0, 1.0, 5.0, y0=0.0)
  assert_true(@moonbit.assert_close_e6(a, b))
}

// --- lag / plateau estimation ------------------------------------------------

///|
test "phc_guess_lag_step_function" {
  // 阶梯数据: 差分 [0,0,5,0,0] → mean+std=2.95, 差分 5 超阈值 → lag=x[2]=2
  let xs : Array[Double] = []
  let ys : Array[Double] = []
  let mut i = 0
  while i < 6 {
    xs.push(i.to_double())
    ys.push(if i < 3 { 0.0 } else { 5.0 })
    i = i + 1
  }
  let lag = @src.phc_guess_lag(xs, ys)
  assert_true(@moonbit.assert_close_e6(lag, 2.0))
}

///|
test "phc_guess_plateau_value" {
  let xs : Array[Double] = []
  let ys : Array[Double] = []
  let mut i = 0
  while i < 6 {
    xs.push(i.to_double())
    ys.push(if i < 3 { 0.0 } else { 5.0 })
    i = i + 1
  }
  let plateau = @src.phc_guess_plateau(xs, ys)
  assert_true(@moonbit.assert_close_e6(plateau, 5.0))
}

///|
test "phc_guess_edge_cases" {
  // 长度不等 → 0
  let xs : Array[Double] = [0.0, 1.0, 2.0]
  let ys : Array[Double] = [0.0, 1.0]
  assert_true(@moonbit.assert_close_e6(@src.phc_guess_lag(xs, ys), 0.0))
  assert_true(@moonbit.assert_close_e6(@src.phc_guess_plateau(xs, ys), 0.0))
  // 单点 → 0
  assert_true(@moonbit.assert_close_e6(@src.phc_guess_lag([0.0], [1.0]), 0.0))
}

// --- fitting -----------------------------------------------------------------

///|
/// 合成 logistic 数据 (A=2, u=0.5, d=8, y0=0.1; 无噪声).
fn phc_test_synthetic() -> (Array[Double], Array[Double]) {
  let xs : Array[Double] = []
  let ys : Array[Double] = []
  let mut i = 0
  while i <= 10 {
    let xv = i.to_double() * 2.0
    xs.push(xv)
    ys.push(
      @src.phc_logistic(xv, 2.0, 0.5, 8.0, y0=0.1),
    )
    i = i + 1
  }
  (xs, ys)
}

///|
test "phc_fit_growth_converges" {
  let (xs, ys) = phc_test_synthetic()
  let fit = @src.phc_fit_growth(xs, ys, model=Logistic).unwrap()
  // 参数收敛到真实值邻域 (教学级网格精化精度)
  assert_true(fit.a > 1.4 && fit.a < 2.8)
  assert_true(fit.d > 5.0 && fit.d < 11.0)
  assert_true(fit.sse < 0.2)
  // 数据驱动估计与拟合结果一致量级
  assert_true(fit.plateau_guess > 1.5)
  assert_true(fit.lag_guess >= 0.0)
}

///|
test "phc_fit_growth_models_variants" {
  let (xs, ys) = phc_test_synthetic()
  for m in [
    @src.Gompertz,
    @src.Richards,
  ] {
    let fit = @src.phc_fit_growth(xs, ys, model=m).unwrap()
    assert_true(fit.sse >= 0.0)
  }
  // 数据不足 → None
  let short_x : Array[Double] = [0.0, 1.0]
  let short_y : Array[Double] = [0.0, 1.0]
  assert_true(@src.phc_fit_growth(short_x, short_y) is None)
}

///|
test "phc_get_area_trapezoid" {
  // 梯形积分: 常值 y=2 在 [0,10] → 面积 20
  let xs : Array[Double] = [0.0, 5.0, 10.0]
  let ys : Array[Double] = [2.0, 2.0, 2.0]
  assert_true(@moonbit.assert_close_e6(@src.phc_get_area(ys, xs), 20.0))
  // 线性斜坡 [0,10] over [0,10] → 50
  let y2 : Array[Double] = [0.0, 5.0, 10.0]
  assert_true(@moonbit.assert_close_e6(@src.phc_get_area(y2, xs), 50.0))
}

// --- PlateReader CSV ---------------------------------------------------------

///|
test "phc_parse_plate_csv_basic" {
  let csv = "well,0,2,4,6,8\nA1,0.05,0.3,1.2,2.1,2.4\nA2,0.04,0.1,0.4,0.9,1.5\n"
  let plate = @src.phc_parse_plate_csv(csv).unwrap()
  assert_eq(plate.wells.length(), 2)
  assert_eq(plate.times.length(), 5)
  assert_true(@moonbit.assert_close_e6(plate.times[2], 4.0))
  let w0 = plate.wells[0]
  assert_eq(w0.well_id, "A1")
  assert_eq(w0.points.length(), 5)
  assert_true(@moonbit.assert_close_e6(w0.points[1].1, 0.3))
  // 空行/注释容错
  let csv2 = "# comment\n\nwell,0,5\nB1,0.1,1.0\n"
  let plate2 = @src.phc_parse_plate_csv(csv2).unwrap()
  assert_eq(plate2.wells.length(), 1)
  assert_true(@moonbit.assert_close_e6(plate2.times[1], 5.0))
  // 空输入 → None
  assert_true(@src.phc_parse_plate_csv("") is None)
  assert_true(@src.phc_parse_plate_csv("well\n") is None)
}

///|
test "phc_well_fit_entry" {
  let csv = "well,0,4,8,12,16,20,24\nA1,0.05,0.35,0.9,1.6,2.0,2.2,2.3\n"
  let plate = @src.phc_parse_plate_csv(csv).unwrap()
  let fit = plate.wells[0].fit(model=Logistic).unwrap()
  assert_true(fit.a > 1.5 && fit.a < 3.5)
  assert_true(fit.sse >= 0.0)
}

// --- SVG ---------------------------------------------------------------------

///|
test "phc_plot_curves_svg" {
  let (xs, ys) = phc_test_synthetic()
  let fit = @src.phc_fit_growth(xs, ys, model=Logistic).unwrap()
  let curves : Array[(String, Array[(Double, Double)])] = [
    ("A1", xs.zip(ys)),
  ]
  let model_pts = fit.model_curve(0.0, 22.0)
  let svg = @src.phc_plot_curves(curves, fit=Some(fit), model_points=model_pts)
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("<polyline"))
  assert_true(svg.contains("growth curves"))
  assert_true(svg.contains("A1"))
  assert_true(svg.contains("A="))
  assert_true(svg.contains("time (h)"))
}

///|
test "phc_plot_curves_multi_and_empty" {
  let c1 : Array[(Double, Double)] = [(0.0, 0.1), (5.0, 0.5), (10.0, 1.0)]
  let c2 : Array[(Double, Double)] = [(0.0, 0.05), (5.0, 0.2), (10.0, 0.6)]
  let curves : Array[(String, Array[(Double, Double)])] = [("A1", c1), ("B2", c2)]
  let svg = @src.phc_plot_curves(curves)
  assert_true(svg.contains("A1"))
  assert_true(svg.contains("B2"))
  // 空曲线 → 空 SVG 骨架
  let empty : Array[(String, Array[(Double, Double)])] = []
  let svg0 = @src.phc_plot_curves(empty)
  assert_true(svg0.contains("<svg"))
  assert_true(svg0.contains("n_wells=0"))
}
