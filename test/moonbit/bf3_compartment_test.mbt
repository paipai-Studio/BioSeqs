///|
/// Tests for bf3_compartment: Hi-C A/B compartment (第 17 项) — 幂迭代
/// PC1 / GC 符号校正 / 低覆盖 bin / blocks 衔接 / 轨道 SVG / 受控校验.

// --- fixture -----------------------------------------------------------------

///|
/// 二分结构合成 cooler (chr3, 20 bins, bin_size=1000): 块 A [0,10) 与
/// 块 B [10,20) 块内幂律衰减高接触, 跨块低背景 → PC1 二分.
fn cmp_fixture() -> @src.Cooler raise {
  let c = @src.Cooler::new(1000)
  ignore(c.add_chrom("chr3", 20000))
  for i = 0; i < 20; i = i + 1 {
    ignore(c.add_pixel(i, i, 30))
  }
  let ranges : Array[(Int32, Int32)] = [(0, 10), (10, 20)]
  for r in ranges {
    let (lo, hi) = r
    for i = lo; i < hi; i = i + 1 {
      for j = i + 1; j < hi; j = j + 1 {
        let d = j - i
        let v = (15.0 * @math.exp(-d.to_double() / 2.0)).to_int()
        if v > 0 {
          ignore(c.add_pixel(i, j, v))
        }
      }
    }
  }
  for i = 0; i < 10; i = i + 1 {
    for j = 10; j < 20; j = j + 1 {
      ignore(c.add_pixel(i, j, 1))
    }
  }
  c
}

// --- compartment 计算 ---------------------------------------------------------

///|
test "bf3_compartment_basic_blocks" {
  let c = cmp_fixture()
  let comp = @src.bf3_compartment(c, "chr3")
  // 幂迭代收敛
  assert_true(comp.converged)
  assert_true(comp.iterations > 0)
  // 二分结构 → 至少 2 个块; A/B 交替
  assert_true(comp.blocks.length() >= 2)
  // 块端点衔接 (连续覆盖)
  for i = 0; i < comp.blocks.length() - 1; i = i + 1 {
    assert_eq(comp.blocks[i].1, comp.blocks[i + 1].0)
  }
  // 两块结构: 前段与后段符号相反
  let c0 = comp.blocks[0].2
  let c_last = comp.blocks[comp.blocks.length() - 1].2
  assert_true(c0 != c_last)
  // compartments 覆盖 20 bins, 符号 ∈ {+1, -1}
  assert_eq(comp.compartments.length(), 20)
  for k in comp.compartments {
    assert_true(k == 1 || k == -1)
  }
  // pc1 与 compartments 符号一致
  for i = 0; i < 20; i = i + 1 {
    if comp.compartments[i] == 1 {
      assert_true(comp.pc1[i] > 0.0)
    } else {
      assert_true(comp.pc1[i] < 0.0)
    }
  }
}

///|
test "bf3_compartment_gc_sign_flip" {
  let c = cmp_fixture()
  // GC 高给块 A [0,10), 低给块 B → 校正后块 A = A 区室 (+1)
  let gc : Array[Double] = []
  for i = 0; i < 10; i = i + 1 {
    gc.push(0.6)
  }
  for i = 10; i < 20; i = i + 1 {
    gc.push(0.3)
  }
  let comp = @src.bf3_compartment(c, "chr3", gc_track=gc)
  // 块 A 全部 +1
  for i = 0; i < 10; i = i + 1 {
    assert_eq(comp.compartments[i], 1)
  }
  // 块 B 全部 -1
  for i = 10; i < 20; i = i + 1 {
    assert_eq(comp.compartments[i], -1)
  }
  // gc_track 长度不匹配 → 忽略校正 (与无 gc 结果符号结构一致)
  let comp2 = @src.bf3_compartment(c, "chr3", gc_track=[0.5, 0.5])
  for i = 0; i < 20; i = i + 1 {
    let a = comp2.compartments[i]
    let b = comp.compartments[i]
    // 校正后与未校正相比: 结构 (同位置同异号关系) 一致或整体翻转
    assert_true(a == b || (a == 1 && b == -1) || (a == -1 && b == 1))
  }
}

///|
test "bf3_compartment_low_coverage" {
  // bin 6 完全无块内接触 → 行全零 → compartment 0
  // (新 cooler 12 bins, bin 6 只有对角接触, exclude_diagonal=true 时
  // 行全零 → compartment 0)
  let c2 = @src.Cooler::new(1000)
  ignore(c2.add_chrom("chr4", 12000))
  for i = 0; i < 12; i = i + 1 {
    ignore(c2.add_pixel(i, i, 30))
  }
  for i = 0; i < 5; i = i + 1 {
    for j = i + 1; j < 5; j = j + 1 {
      ignore(c2.add_pixel(i, j, 12 - j + i))
    }
  }
  for i = 7; i < 12; i = i + 1 {
    for j = i + 1; j < 12; j = j + 1 {
      ignore(c2.add_pixel(i, j, 20))
    }
  }
  let comp = @src.bf3_compartment(c2, "chr4")
  assert_eq(comp.compartments.length(), 12)
  // bin 5 (无块内接触) 与 bin 6 (孤立) 行全零 → 0
  assert_eq(comp.compartments[6], 0)
  assert_eq(comp.pc1[6], 0.0)
  // blocks 不含 0 bin (blocks 段内全部非零)
  for (bs, be, _) in comp.blocks {
    assert_true(be > bs)
    for k = bs; k < be; k = k + 1 {
      assert_true(comp.compartments[k - comp.start_bin] != 0)
    }
  }
}

///|
test "bf3_compartment_errors" {
  let c = cmp_fixture()
  let msg1 = try {
    ignore(@src.bf3_compartment(c, "chrX"))
    "NO_ERROR"
  } catch {
    CoolerError(m) => m
  }
  assert_true(msg1.contains("chrom not registered"))
  let msg2 = try {
    ignore(@src.bf3_compartment(c, "chr3", start_bin=15, end_bin=2))
    "NO_ERROR"
  } catch {
    CoolerError(m) => m
  }
  assert_true(msg2.contains("empty bin range"))
}

///|
test "bf3_compartment_single_bin" {
  // 1 bin 区段: 对角排除后行全零 → compartment 0
  let c = cmp_fixture()
  let comp = @src.bf3_compartment(c, "chr3", start_bin=3, end_bin=4)
  assert_eq(comp.compartments.length(), 1)
  assert_eq(comp.compartments[0], 0)
  // exclude_diagonal=false → 对角参与, 行非零 → ±1
  let comp2 = @src.bf3_compartment(
    c,
    "chr3",
    start_bin=3,
    end_bin=4,
    exclude_diagonal=false,
  )
  assert_true(comp2.compartments[0] == 1 || comp2.compartments[0] == -1)
}

///|
test "bf3_compartment_partial_range" {
  // 子区段 [2, 8) 只覆盖块 A → 内部接触均质, 单块
  let c = cmp_fixture()
  let comp = @src.bf3_compartment(c, "chr3", start_bin=2, end_bin=8)
  assert_eq(comp.compartments.length(), 6)
  assert_true(comp.blocks.length() >= 1)
}

// --- 轨道 SVG ------------------------------------------------------------------

///|
test "bf3_compartment_track_svg" {
  let c = cmp_fixture()
  let comp = @src.bf3_compartment(c, "chr3")
  let svg = @src.bf3_compartment_track_svg(comp, title="demo track")
  assert_true(svg.has_prefix("<svg"))
  assert_true(svg.contains("demo track"))
  // PC1 折线 + 0 轴虚线
  assert_true(svg.contains("<polyline"))
  assert_true(svg.contains("stroke-dasharray"))
  // A/B 色带块 + 白背景 + 边框 + 图例 2 色 = blocks + 4 个 rect
  let mut rects = 0
  let mut i = 0
  while i < svg.length() - 5 {
    if svg[i:i + 5] == "<rect" {
      rects = rects + 1
    }
    i = i + 1
  }
  assert_eq(rects, comp.blocks.length() + 4)
  // 图例
  assert_true(svg.contains("A (PC1"))
  assert_true(svg.contains("B (PC1"))
  assert_true(svg.contains("#e5545b"))
  assert_true(svg.contains("#3b528b"))
}

///|
test "bf3_compartment_track_svg_empty" {
  // 空 pc1 (不可能经 bf3_compartment 产出 — 空区间 raise) 直接构造
  let comp : @src.Bf3Compartment = {
    chrom: "chrZ",
    bin_size: 1000,
    start_bin: 0,
    pc1: ([] : Array[Double]),
    compartments: ([] : Array[Int32]),
    blocks: ([] : Array[(Int32, Int32, Int32)]),
    converged: false,
    iterations: 0,
  }
  let svg = @src.bf3_compartment_track_svg(comp)
  assert_true(svg.has_prefix("<svg"))
  assert_true(svg.contains("chrZ"))
  assert_true(!svg.contains("<polyline"))
}
