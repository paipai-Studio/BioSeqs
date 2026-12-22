/// ramachandran_svg.mbt — 拉氏图 (Ramachandran plot) SVG 可视化.
///
/// 对接既有数据栈: dssp.mbt 的 `calculate_ramachandran_plot` /
/// internal_coords.mbt 的 `ic_ramachandran_data` / mda_ramachandran.mbt 的
/// 轨迹版均产出 (phi, psi) 点列, 本模块补齐可视化层 (Biopython 无对应
/// Graphics 组件, 参照 Richardson 拉氏图惯例的教学级简化).
///
/// 区域模型 (教学级简化多边形, **非 Lovell 2003 精确 favored/allowed
/// 轮廓**):
/// - general: β 链区 / α 螺旋区 / 左上边缘区 三个 favored 多边形;
/// - glycine: Gly 无侧链, 整个 phi-psi 平面近乎开放 (简化为全图 favored);
/// - proline: Pro 环闭合限制 φ 至 [-90, -55] 附近的窄带.
/// 落在 favored 多边形之外的点记为 outlier (教学级无 allowed 中间带).

// ---------------------------------------------------------------------------
// 区域定义
// ---------------------------------------------------------------------------

///|
/// 一个 favored 区域 (名称 + 多边形顶点, phi/psi 度数).
pub(all) struct RamRegion {
  /// 区域名 (如 "beta", "alpha", "left", "general").
  name : String
  /// 多边形顶点 (phi, psi).
  polygon : Array[(Double, Double)]
  /// 填充色.
  color : String
}

///|
/// 通用残基 (非 Gly/Pro) 的 favored 区域集合 (教学级简化边界).
pub fn ram_general_favored() -> Array[RamRegion] {
  [
    RamRegion::{
      name: "beta",
      // β 链区 (左下大区)
      polygon: [
        (-180.0, -180.0),
        (-180.0, 60.0),
        (-60.0, 60.0),
        (-120.0, -180.0),
      ],
      color: "#FFF3C4",
    },
    RamRegion::{
      name: "alpha",
      // α 螺旋区 (中心约 -63/-45)
      polygon: [
        (-160.0, -80.0),
        (-60.0, -80.0),
        (-45.0, -20.0),
        (-160.0, -20.0),
      ],
      color: "#C7E2C7",
    },
    RamRegion::{
      name: "left",
      // 左上边缘区 (右界 -90: 覆盖 β 链 psi>0 簇)
      polygon: [
        (-180.0, 110.0),
        (-180.0, 180.0),
        (-90.0, 180.0),
        (-90.0, 110.0),
      ],
      color: "#C7E2C7",
    },
  ]
}

///|
/// Glycine 的 favored 区域: 无侧链 → 整个平面开放 (教学级简化).
pub fn ram_glycine_favored() -> Array[RamRegion] {
  [
    RamRegion::{
      name: "gly-open",
      polygon: [
        (-180.0, -180.0),
        (-180.0, 180.0),
        (180.0, 180.0),
        (180.0, -180.0),
      ],
      color: "#E8F0E8",
    },
  ]
}

///|
/// Proline 的 favored 区域: 环闭合限制 φ ∈ [-90, -55], ψ ∈ [-60, 0] 窄带.
pub fn ram_proline_favored() -> Array[RamRegion] {
  [
    RamRegion::{
      name: "pro",
      polygon: [(-90.0, -60.0), (-55.0, -60.0), (-55.0, 0.0), (-90.0, 0.0)],
      color: "#C7E2C7",
    },
  ]
}

// ---------------------------------------------------------------------------
// 几何: 射线法点在多边形内判定
// ---------------------------------------------------------------------------

///|
/// 射线法判定 (phi, psi) 是否在多边形内 (教学级).
pub fn ram_point_in_polygon(
  phi : Double,
  psi : Double,
  polygon : Array[(Double, Double)],
) -> Bool {
  let n = polygon.length()
  if n < 3 {
    return false
  }
  let mut inside = false
  let mut i = 0
  let mut j = n - 1
  while i < n {
    let (xi, yi) = polygon[i]
    let (xj, yj) = polygon[j]
    let intersect = (yi > psi) != (yj > psi) &&
      phi < (xj - xi) * (psi - yi) / (yj - yi + 1.0e-30) + xi
    if intersect {
      inside = !inside
    }
    j = i
    i = i + 1
  }
  inside
}

///|
/// 点是否落入任一 favored 区域.
pub fn ram_is_favored(
  phi : Double,
  psi : Double,
  regions : Array[RamRegion],
) -> Bool {
  let mut ok = false
  for r in regions {
    if ram_point_in_polygon(phi, psi, r.polygon) {
      ok = true
      break
    }
  }
  ok
}

///|
/// outlier 计数: 落在全部 favored 区域之外的点数.
pub fn ram_outlier_count(
  points : Array[(Double, Double)],
  regions : Array[RamRegion],
) -> Int32 {
  let mut n = 0
  for p in points {
    if !ram_is_favored(p.0, p.1, regions) {
      n = n + 1
    }
  }
  n
}

// ---------------------------------------------------------------------------
// SVG 渲染
// ---------------------------------------------------------------------------

///|
/// 拉氏图 SVG: favored 区域着色 + 散点 (favored 蓝/outlier 红) + 轴.
/// `kind` 为 "general" / "glycine" / "proline" (决定区域集合).
pub fn ram_plot_svg(
  points : Array[(Double, Double)],
  kind~ : String = "general",
  width~ : Int32 = 460,
  height~ : Int32 = 460,
) -> String {
  let regions = if kind == "glycine" {
    ram_glycine_favored()
  } else if kind == "proline" {
    ram_proline_favored()
  } else {
    ram_general_favored()
  }
  // title 显示解析后的区域名 (未知 kind 回退 general)
  let kind_label = if kind == "glycine" {
    "glycine"
  } else if kind == "proline" {
    "proline"
  } else {
    "general"
  }
  let sb = StringBuilder()
  sb.write_string("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"")
  sb.write_string(width.to_string())
  sb.write_string("\" height=\"")
  sb.write_string(height.to_string())
  sb.write_string("\" viewBox=\"0 0 ")
  sb.write_string(width.to_string())
  sb.write_string(" ")
  sb.write_string(height.to_string())
  sb.write_string("\">\n")
  sb.write_string(
    "<text x=\"8\" y=\"16\" font-size=\"11\">Ramachandran plot (" +
    kind_label +
    ", n=" +
    points.length().to_string() +
    ", outliers=" +
    ram_outlier_count(points, regions).to_string() +
    ")</text>\n",
  )
  let ox = 42.0
  let oy = 26.0
  let plot_w = width.to_double() - ox - 20.0
  let plot_h = height.to_double() - oy - 36.0
  let sx = fn(phi : Double) -> Double { ox + (phi + 180.0) / 360.0 * plot_w }
  let sy = fn(psi : Double) -> Double { oy + (180.0 - psi) / 360.0 * plot_h }
  // favored 区域多边形 (fill + 细描边)
  for r in regions {
    let mut pts = ""
    let mut first = true
    for kv in r.polygon {
      if first {
        first = false
      } else {
        pts = pts + " "
      }
      pts = pts + sx(kv.0).to_string() + "," + sy(kv.1).to_string()
    }
    sb.write_string(
      "<polygon points=\"" +
      pts +
      "\" fill=\"" +
      r.color +
      "\" fill-opacity=\"0.75\" stroke=\"#999\" stroke-width=\"0.6\"/>\n" +
      "<text x=\"" +
      sx(-90.0).to_string() +
      "\" y=\"" +
      sy(-45.0).to_string() +
      "\" font-size=\"8\" fill=\"#555\" text-anchor=\"middle\">" +
      r.name +
      "</text>\n",
    )
  }
  // 边框与中心十字
  sb.write_string(
    "<rect x=\"" +
    ox.to_string() +
    "\" y=\"" +
    oy.to_string() +
    "\" width=\"" +
    plot_w.to_string() +
    "\" height=\"" +
    plot_h.to_string() +
    "\" fill=\"none\" stroke=\"#888\"/>\n" +
    "<line x1=\"" +
    sx(0.0).to_string() +
    "\" y1=\"" +
    oy.to_string() +
    "\" x2=\"" +
    sx(0.0).to_string() +
    "\" y2=\"" +
    (oy + plot_h).to_string() +
    "\" stroke=\"#BBBBBB\" stroke-width=\"0.6\"/>\n" +
    "<line x1=\"" +
    ox.to_string() +
    "\" y1=\"" +
    sy(0.0).to_string() +
    "\" x2=\"" +
    (ox + plot_w).to_string() +
    "\" y2=\"" +
    sy(0.0).to_string() +
    "\" stroke=\"#BBBBBB\" stroke-width=\"0.6\"/>\n",
  )
  // 散点: favored 蓝 / outlier 红
  let regions = regions
  for p in points {
    let favored = ram_is_favored(p.0, p.1, regions)
    let color = if favored { "#2166AC" } else { "#B2182B" }
    sb.write_string(
      "<circle cx=\"" +
      sx(p.0).to_string() +
      "\" cy=\"" +
      sy(p.1).to_string() +
      "\" r=\"2.4\" fill=\"" +
      color +
      "\" fill-opacity=\"0.85\"/>\n",
    )
  }
  // 轴标签
  sb.write_string(
    "<text x=\"" +
    (ox + plot_w / 2.0).to_string() +
    "\" y=\"" +
    (height.to_double() - 8.0).to_string() +
    "\" font-size=\"9\" fill=\"#666\" text-anchor=\"middle\">phi (deg)</text>\n" +
    "<text x=\"6\" y=\"" +
    (oy + 10.0).to_string() +
    "\" font-size=\"9\" fill=\"#666\">psi</text>\n" +
    "<text x=\"" +
    ox.to_string() +
    "\" y=\"" +
    (height.to_double() - 20.0).to_string() +
    "\" font-size=\"8\" fill=\"#888\">-180</text>\n" +
    "<text x=\"" +
    (ox + plot_w - 24.0).to_string() +
    "\" y=\"" +
    (height.to_double() - 20.0).to_string() +
    "\" font-size=\"8\" fill=\"#888\">180</text>\n",
  )
  sb.write_string("</svg>\n")
  sb.to_string()
}

///|
/// 三类残基的拉氏图组合 SVG (general/glycine/proline 三联并排).
pub fn ram_plot_triple_svg(
  general_pts : Array[(Double, Double)],
  gly_pts : Array[(Double, Double)],
  pro_pts : Array[(Double, Double)],
  width~ : Int32 = 1320,
  height~ : Int32 = 460,
) -> String {
  let w = width / 3
  let sb = StringBuilder()
  sb.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\">\n",
  )
  // 平移各子图 (嵌套 SVG viewBox 偏移)
  let s1 = ram_plot_svg(general_pts, kind="general", width=w, height~)
  let s2 = ram_plot_svg(gly_pts, kind="glycine", width=w, height~)
  let s3 = ram_plot_svg(pro_pts, kind="proline", width=w, height~)
  sb.write_string("<g transform=\"translate(0,0)\">")
  sb.write_string(s1)
  sb.write_string("</g>\n<g transform=\"translate(")
  sb.write_string(w.to_string())
  sb.write_string(",0)\">")
  sb.write_string(s2)
  sb.write_string("</g>\n<g transform=\"translate(")
  sb.write_string((2 * w).to_string())
  sb.write_string(",0)\">")
  sb.write_string(s3)
  sb.write_string("</g>\n")
  sb.write_string("</svg>\n")
  sb.to_string()
}
