///|
/// ramachandran_demo — 拉氏图 SVG (phi-psi 散点 + favored 区域).
///
/// 场景: 合成结构 (fixture 生成, 数据不出本机) 的 phi/psi 数据三联展示 —
/// General (α 螺旋簇 + β 链簇 + 少量 outlier) / Glycine (开放平面) /
/// Proline (窄带), 外加 outlier 统计.

///|
/// 合成 φ/ψ 数据: 按残基类型簇采样 + 少量确定性离群.
fn ram_demo_points(
  n_alpha~ : Int32,
  n_beta~ : Int32,
  n_out~ : Int32,
) -> Array[(Double, Double)] {
  let out : Array[(Double, Double)] = []
  // α 螺旋簇: 中心 (-63, -45), 小幅正弦扰动
  let mut i = 0
  while i < n_alpha {
    let t = i.to_double() * 0.7
    out.push(
      (-63.0 + 6.0 * @math.sin(t), -45.0 + 8.0 * @math.cos(t * 1.1)),
    )
    i = i + 1
  }
  // β 链簇: 中心 (-150, 130)? β 区 psi 偏正 — 中心 (-120, 130)
  i = 0
  while i < n_beta {
    let t = i.to_double() * 0.9
    out.push(
      (-120.0 + 10.0 * @math.sin(t), 130.0 + 12.0 * @math.cos(t)),
    )
    i = i + 1
  }
  // outlier (右上角, 非 favored)
  i = 0
  while i < n_out {
    out.push((60.0 + 5.0 * i.to_double(), 150.0))
    i = i + 1
  }
  out
}

///|
fn main {
  println("=== 1. General Ramachandran plot ===")
  let general = ram_demo_points(n_alpha=30, n_beta=20, n_out=3)
  let regions = @src.ram_general_favored()
  let outliers = @src.ram_outlier_count(general, regions)
  println(
    "points=\{general.length()} favored_regions=\{regions.length()} outliers=\{outliers}",
  )
  for r in regions {
    let nv = r.polygon.length()
    println("  region: " + r.name + " (" + nv.to_string() + " vertices)")
  }

  println("\n=== 2. Glycine / Proline variants ===")
  // Gly: 开放平面采样
  let gly : Array[(Double, Double)] = []
  let mut i = 0
  while i < 12 {
    gly.push(((-180.0 + i.to_double() * 30.0), (-150.0 + i.to_double() * 25.0)))
    i = i + 1
  }
  println("glycine outliers=\{@src.ram_outlier_count(gly, @src.ram_glycine_favored())} (开放平面)")
  // Pro: 窄带采样 + 带外
  let pro : Array[(Double, Double)] = [(-70.0, -30.0), (-80.0, -10.0), (-63.0, 150.0)]
  println(
    "proline outliers=\{@src.ram_outlier_count(pro, @src.ram_proline_favored())} (3 采样, 1 带外)",
  )

  println("\n=== 3. Triple SVG (general / glycine / proline) ===")
  let triple = @src.ram_plot_triple_svg(general, gly, pro)
  println("triple SVG: \{triple.length()} bytes")

  println("\n=== 4. Single general SVG ===")
  let svg = @src.ram_plot_svg(general, kind="general")
  println("general SVG: \{svg.length()} bytes")
}
