///|
/// Tests for bf3_contactmap: Hi-C contact map SVG (cooler.show 对照) —
/// colormap 插值 / 值变换 / 上三角格子 / ICE 平衡 / vmax 截断 / dots 与
/// TAD 边界叠加 / 受控校验.

// --- fixture -----------------------------------------------------------------

///|
/// 构造 4-bin 单染色体 cooler (bin_size=1000): 4 对角接触 + 1 低值 + 1 高值.
fn cm_fixture() -> @src.Cooler raise {
  let c = @src.Cooler::new(1000)
  ignore(c.add_chrom("chr1", 4000))
  ignore(c.add_pixel(0, 0, 1))
  ignore(c.add_pixel(1, 1, 1))
  ignore(c.add_pixel(2, 2, 1))
  ignore(c.add_pixel(3, 3, 1))
  ignore(c.add_pixel(0, 1, 1))
  ignore(c.add_pixel(2, 3, 100))
  c
}

///|
/// 统计子串出现次数.
fn cm_occurrences(haystack : String, needle : String) -> Int32 {
  let mut count = 0
  let mut i = 0
  while i < haystack.length() - needle.length() + 1 {
    if haystack[i:i + needle.length()] == needle {
      count = count + 1
      i = i + needle.length()
    } else {
      i = i + 1
    }
  }
  count
}

// --- colormap ------------------------------------------------------------------

///|
test "bf3_cm_fall_viridis_anchors" {
  // fall 锚点: 0=白, 1=深红 (lerp 输出统一小写 hex)
  assert_eq(@src.bf3_cm_fall(0.0), "#ffffff")
  assert_eq(@src.bf3_cm_fall(1.0), "#b01030")
  // 中间插值落在两端色之间 (非锚点色)
  let mid = @src.bf3_cm_fall(0.5)
  assert_eq(mid, "#fca55d")
  // 截断: t<0 → 白, t>1 → 深红
  assert_eq(@src.bf3_cm_fall(-0.5), "#ffffff")
  assert_eq(@src.bf3_cm_fall(2.0), "#b01030")
  // viridis 锚点
  assert_eq(@src.bf3_cm_viridis(0.0), "#440154")
  assert_eq(@src.bf3_cm_viridis(1.0), "#fde725")
  // 中点 = 第三锚点
  assert_eq(@src.bf3_cm_viridis(0.5), "#21918c")
}

///|
test "bf3_cm_transform" {
  // log2: log2(0+1)=0, log2(3+1)=2
  assert_true(@src.bf3_cm_transform(0.0, "log2") < 1.0e-9)
  assert_true(
    (@src.bf3_cm_transform(3.0, "log2") - 2.0).abs() < 1.0e-9,
  )
  // log10: log10(9+1)=1
  assert_true(
    (@src.bf3_cm_transform(9.0, "log10") - 1.0).abs() < 1.0e-9,
  )
  // linear / none 原值
  assert_eq(@src.bf3_cm_transform(7.5, "linear"), 7.5)
  assert_eq(@src.bf3_cm_transform(7.5, "none"), 7.5)
  // 未识别模式回退 log2
  assert_true(
    (@src.bf3_cm_transform(3.0, "unknown") - 2.0).abs() < 1.0e-9,
  )
  // 负值按 0
  assert_true(@src.bf3_cm_transform(-5.0, "linear") < 1.0e-9)
}

///|
test "bf3_cm_bp_label" {
  assert_eq(@src.bf3_cm_bp_label(999), "999")
  assert_eq(@src.bf3_cm_bp_label(1000), "1kb")
  assert_eq(@src.bf3_cm_bp_label(50000), "50kb")
  assert_eq(@src.bf3_cm_bp_label(1000000), "1Mb")
  assert_eq(@src.bf3_cm_bp_label(2500000), "2.5Mb")
}

// --- SVG 渲染 --------------------------------------------------------------------

///|
test "bf3_contact_map_svg_basic" {
  let c = cm_fixture()
  let svg = @src.bf3_contact_map_svg(c, "chr1", title="demo")
  // svg 头/标题
  assert_true(svg.has_prefix("<svg"))
  assert_true(svg.contains("demo"))
  // 上三角连续矩阵: 4 bins → 10 格 + 背景 + 色标 = 12 个 rect
  assert_eq(cm_occurrences(svg, "<rect"), 12)
  // 色标 gradient
  assert_true(svg.contains("linearGradient"))
  assert_true(svg.contains("cmgrad"))
}

///|
test "bf3_contact_map_svg_value_color" {
  let c = cm_fixture()
  let svg = @src.bf3_contact_map_svg(c, "chr1")
  // 高值格 (count=100) 命中 fall 顶端色
  assert_true(svg.contains("#b01030"))
  // 低值/零值格不应为顶端色 (热图层次)
  assert_true(!svg.contains("fill=\"#b01030\"/><rect x=\"146\" y=\"248\""))
}

///|
test "bf3_contact_map_svg_vmax_truncation" {
  let c = cm_fixture()
  // vmax=5 截断: count=100 与 count=1 的 log2 值均超 5 → 同为顶端色
  let svg = @src.bf3_contact_map_svg(c, "chr1", vmax=5.0)
  // 顶端色 #b01030 出现 ≥2 次 (高值格 + 多个截断格)
  assert_true(cm_occurrences(svg, "#b01030") >= 2)
  // 显式 vmax 时不出现 auto 标注
  assert_true(!svg.contains("auto vmax=p95"))
  // 自动 vmax 时出现标注
  let svg2 = @src.bf3_contact_map_svg(c, "chr1")
  assert_true(svg2.contains("auto vmax=p95"))
}

///|
test "bf3_contact_map_svg_balanced" {
  let c = cm_fixture()
  let svg_raw = @src.bf3_contact_map_svg(c, "chr1")
  let svg_bal = @src.bf3_contact_map_svg(c, "chr1", balanced=true)
  // ICE 平衡改变色阶 → SVG 不同 (高覆盖对角权重下降)
  assert_true(svg_raw != svg_bal)
}

///|
test "bf3_contact_map_svg_colormap" {
  let c = cm_fixture()
  let svg_fall = @src.bf3_contact_map_svg(c, "chr1")
  let svg_vir = @src.bf3_contact_map_svg(c, "chr1", colormap="viridis")
  // viridis 顶端色出现; fall 顶端色不出现
  assert_true(svg_vir.contains("#fde725"))
  assert_true(!svg_vir.contains("#b01030"))
  assert_true(svg_fall.contains("#b01030"))
  // 未识别 colormap 回退 fall
  let svg_unk = @src.bf3_contact_map_svg(c, "chr1", colormap="turbo")
  assert_true(svg_unk.contains("#b01030"))
}

///|
test "bf3_contact_map_svg_dots_overlay" {
  let c = cm_fixture()
  let dots : Array[(Int32, Int32)] = [(1, 3), (0, 2)]
  let svg = @src.bf3_contact_map_svg(c, "chr1", dots=dots)
  // 2 个白色虚线圆圈
  assert_eq(cm_occurrences(svg, "<circle"), 2)
  assert_true(svg.contains("stroke-dasharray=\"4,2\""))
}

///|
test "bf3_contact_map_svg_boundaries_overlay" {
  let c = cm_fixture()
  // Bf3Boundary 跨包只读 — 经 boundary_calling 从 insulation 深谷产出
  let insulation : Array[(Int32, Double)] = [
    (0, 1.0), (1, 1.0), (2, 0.1), (3, 1.0), (4, 1.0),
  ]
  let boundaries = @src.bf3_boundary_calling(insulation, 0.5, 1)
  assert_true(boundaries.length() >= 1)
  let svg = @src.bf3_contact_map_svg(c, "chr1", boundaries=boundaries)
  // 边界虚线 (垂直 + 水平), 与顶部 3 个轴刻度 line 并存
  // ("<line x1" 避开 <linearGradient 前缀误匹配)
  assert_true(svg.contains("stroke-dasharray=\"3,2\""))
  assert_eq(cm_occurrences(svg, "<line x1"), 2 + 3)
}

///|
test "bf3_contact_map_svg_axis_labels" {
  let c = cm_fixture()
  let svg = @src.bf3_contact_map_svg(c, "chr1")
  // 顶部轴 3 刻度: 0 / 2kb / 4kb (bin→bp)
  assert_true(svg.contains("0"))
  assert_true(svg.contains("2kb"))
  assert_true(svg.contains("4kb"))
}

///|
test "bf3_contact_map_svg_single_bin" {
  // 1x1 矩阵 (start_bin == end_bin-1) 最小渲染
  let c = cm_fixture()
  let svg = @src.bf3_contact_map_svg(c, "chr1", start_bin=2, end_bin=3)
  assert_true(svg.has_prefix("<svg"))
  // 1 格 + 背景 + 色标 = 3 rect
  assert_eq(cm_occurrences(svg, "<rect"), 3)
}

///|
test "bf3_contact_map_svg_errors" {
  let c = cm_fixture()
  // 未注册 chrom
  let msg1 = try {
    ignore(@src.bf3_contact_map_svg(c, "chrX"))
    "NO_ERROR"
  } catch {
    CoolerError(m) => m
  }
  assert_true(msg1.contains("chrom not registered"))
  // 空 bin 区段
  let msg2 = try {
    ignore(@src.bf3_contact_map_svg(c, "chr1", start_bin=3, end_bin=1))
    "NO_ERROR"
  } catch {
    CoolerError(m) => m
  }
  assert_true(msg2.contains("empty bin range"))
}

///|
test "bf3_contact_map_with_tad_svg_pipeline" {
  // 全流程: pixels → insulation → boundary → 带边界叠加热图
  let c = @src.Cooler::new(1000)
  ignore(c.add_chrom("chr2", 5000))
  let pixels : Array[(Int32, Int32, Double)] = [
    (0, 0, 20.0),
    (1, 1, 20.0),
    (2, 2, 20.0),
    (3, 3, 20.0),
    (4, 4, 20.0),
    (0, 1, 10.0),
    (1, 2, 8.0),
    (2, 3, 2.0),
    (3, 4, 8.0),
    (0, 2, 5.0),
    (2, 4, 5.0),
    (0, 4, 1.0),
  ]
  for p in pixels {
    ignore(c.add_pixel(p.0, p.1, p.2.to_int()))
  }
  let svg = @src.bf3_contact_map_with_tad_svg(
    c,
    "chr2",
    pixels,
    5000,
    1000,
    window_bins=2,
    min_strength=0.3,
  )
  assert_true(svg.has_prefix("<svg"))
  assert_true(svg.contains("chr2 contact map"))
  assert_true(svg.contains("stroke-dasharray=\"3,2\""))
}
