///|
/// Tests for bf3_zoomify: cooler zoomify 多分辨率金字塔 (第 19 项) —
/// 染色体感知聚合 / 级别序列 / 区域像素 / overview SVG.

// --- fixtures ----------------------------------------------------------------

///|
/// 单染色体 16 bins (16000bp): 对角全 10 + 远距 dot (0,8)=50.
fn zoom_fixture_single() -> @src.Cooler raise {
  let c = @src.Cooler::new(1000)
  ignore(c.add_chrom("chr1", 16000))
  for i = 0; i < 16; i = i + 1 {
    ignore(c.add_pixel(i, i, 10))
  }
  ignore(c.add_pixel(0, 8, 50))
  c
}

///|
/// 双染色体各 3 bins (奇数 bin 数 — 全局除法会跨染色体混合):
/// A(0,0)=3, A(2,2)=1, B(0,0)=5 (全局索引 A=[0,3) B=[3,6)).
fn zoom_fixture_two_chroms() -> @src.Cooler raise {
  let c = @src.Cooler::new(1000)
  ignore(c.add_chrom("chrA", 3000))
  ignore(c.add_chrom("chrB", 3000))
  ignore(c.add_pixel(0, 0, 3))
  ignore(c.add_pixel(2, 2, 1))
  ignore(c.add_pixel(3, 3, 5))
  c
}

// --- 级别序列 -----------------------------------------------------------------

///|
test "bf3_zoomify_levels" {
  let c = zoom_fixture_single()
  let zoom = @src.cooler_zoomify(c)
  // 16→8→4→2→1 (≤1 chrom) = 5 级
  assert_eq(zoom.n_levels(), 5)
  assert_eq(zoom.deepest(), 4)
  // bin_size 序列
  assert_eq(zoom.bin_size_at(0), 1000)
  assert_eq(zoom.bin_size_at(1), 2000)
  assert_eq(zoom.bin_size_at(2), 4000)
  assert_eq(zoom.bin_size_at(4), 16000)
  // 因子序列
  assert_eq(zoom.factor_at(0), 1)
  assert_eq(zoom.factor_at(3), 8)
  // 每级该染色体 bin 数
  assert_eq(zoom.bins_per_chrom("chr1", 0), 16)
  assert_eq(zoom.bins_per_chrom("chr1", 4), 1)
}

///|
test "bf3_zoomify_max_levels" {
  let c = zoom_fixture_single()
  let zoom = @src.cooler_zoomify(c, max_levels=2)
  assert_eq(zoom.n_levels(), 2)
  assert_eq(zoom.bin_size_at(1), 2000)
}

///|
test "bf3_zoomify_empty" {
  // 无染色体 cooler → 1 级 (base 副本) 不崩
  let c = @src.Cooler::new(1000)
  let zoom = @src.cooler_zoomify(c)
  assert_eq(zoom.n_levels(), 1)
  assert_eq(zoom.base.bin_size, 1000)
}

///|
test "bf3_zoomify_level_oob" {
  let c = zoom_fixture_single()
  let zoom = @src.cooler_zoomify(c)
  let msg = try {
    ignore(zoom.level(99))
    "NO_ERROR"
  } catch {
    CoolerError(m) => m
  }
  assert_true(msg.contains("zoom level out of range"))
}

// --- 染色体感知聚合 ------------------------------------------------------------

///|
test "bf3_zoomify_chrom_aware_no_mix" {
  // 奇数 bin 数 (3 bins/染色体): 全局除法会把 B 的 bin 3/2=1 混进 A 段;
  // 染色体感知聚合后 B 像素保持 B 段.
  let c = zoom_fixture_two_chroms()
  let zoom = @src.cooler_zoomify(c)
  assert_eq(zoom.n_levels(), 3)
  // level 1 (factor 2): A 2 bins [0,2), B 2 bins [2,4)
  let l1 = zoom.level(1)
  assert_eq(l1.bin_count(), 4)
  // A(0,0)=3 → level1 A 局部 0 (全局 0)
  assert_eq(l1.get(0, 0), Some(3))
  // A(2,2)=1 → level1 A 局部 1 (全局 1)
  assert_eq(l1.get(1, 1), Some(1))
  // B(0,0)=5 → level1 B 局部 0 (全局 2) — 不跨染色体混合
  assert_eq(l1.get(2, 2), Some(5))
}

///|
test "bf3_zoomify_aggregation_sum" {
  // 相邻 bin 同格聚合求和: 对角块 (0,0)(0,1)(1,1) 全并入 level1 (0,0)
  let c = @src.Cooler::new(1000)
  ignore(c.add_chrom("chrA", 4000))
  ignore(c.add_pixel(0, 0, 3))
  ignore(c.add_pixel(1, 1, 4))
  ignore(c.add_pixel(0, 1, 9))
  let zoom = @src.cooler_zoomify(c)
  let l1 = zoom.level(1)
  // 2x2 上三角全并入 (0,0): 3+4+9=16
  assert_eq(l1.get(0, 0), Some(16))
  assert_eq(l1.get(0, 1), None)
  assert_eq(l1.get(1, 1), None)
}

// --- 区域像素 -----------------------------------------------------------------

///|
test "bf3_zoom_get_region_pixels" {
  let c = zoom_fixture_single()
  let zoom = @src.cooler_zoomify(c)
  // base 级区段 [0,8): 对角 8 个 + dot (0,8) 出界不返 → 8 像素
  let px0 = zoom.get_region_pixels("chr1", 0, 8, level=0)
  assert_eq(px0.length(), 8)
  assert_eq(px0[0], (0, 0, 10))
  // level 1: 区段 [0,8) → [0,4) 对角 4 个
  let px1 = zoom.get_region_pixels("chr1", 0, 8, level=1)
  assert_eq(px1.length(), 4)
  assert_eq(px1[0].0, 0)
  // level=-1 默认最深 + end_bin<=0 全染色体: 1 bin → 对角 1 个
  let pxd = zoom.get_region_pixels("chr1", 0, 0)
  assert_eq(pxd.length(), 1)
  // 最深级 (1 bin) 下 base 区段 [0,8) 换算 [0,0) → 空
  let pxe = zoom.get_region_pixels("chr1", 0, 8)
  assert_eq(pxe.length(), 0)
  // 未注册 chrom
  let msg = try {
    ignore(zoom.get_region_pixels("chrX", 0, 4))
    "NO_ERROR"
  } catch {
    CoolerError(m) => m
  }
  assert_true(msg.contains("chrom not registered"))
}

// --- overview SVG ---------------------------------------------------------------

///|
test "bf3_zoom_overview_svg_grid" {
  let c = zoom_fixture_single()
  let zoom = @src.cooler_zoomify(c)
  let svg = @src.bf3_zoom_overview_svg(zoom, title="ov")
  assert_true(svg.has_prefix("<svg"))
  assert_true(svg.contains("ov"))
  // 1 染色体 → 1×1 格 + 背景 + 色标 = 3 rect
  let mut rects = 0
  let mut i = 0
  while i < svg.length() - 5 {
    if svg[i:i + 5] == "<rect" {
      rects = rects + 1
    }
    i = i + 1
  }
  assert_eq(rects, 3)
  // 色标 + cis/trans 图例
  assert_true(svg.contains("linearGradient"))
  assert_true(svg.contains("diagonal=cis"))
}

///|
test "bf3_zoom_overview_trans_values" {
  // 两染色体 1 bin/染色体级: trans (A,B)=50 → 网格非对角命中顶端色
  let c = zoom_fixture_two_chroms()
  let zoom = @src.cooler_zoomify(c)
  let svg = @src.bf3_zoom_overview_svg(zoom)
  // 2×2 格 + 背景 + 色标 = 6 rect
  let mut rects = 0
  let mut i = 0
  while i < svg.length() - 5 {
    if svg[i:i + 5] == "<rect" {
      rects = rects + 1
    }
    i = i + 1
  }
  assert_eq(rects, 6)
  // trans 值 5: log2(6)>0 非白; cis A=3+1=4, B=5 → 值域顶端色出现
  assert_true(svg.contains("#b01030"))
  // 染色体标签 (chr 截断 3 字符)
  assert_true(svg.contains("chr"))
}
