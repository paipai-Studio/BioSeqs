///|
/// Tests for rdkit_grid_depict: multi-molecule grid SVG + substructure
/// highlight + reaction depiction (第 28 项, Draw.MolsToGridImage /
/// ReactionDraw 对照).

// --- 网格布局 -----------------------------------------------------------------

///|
test "rdkit_grid_basic" {
  // 3 分子 cols=2 → 2 行: 总宽 440, 总高 2×(200+24)=448
  let svg = @src.rdkit_mols_to_grid_svg(
    ["c1ccccc1", "CCO", "O"],
    cols=2,
  )
  assert_true(svg.has_prefix("<svg"))
  assert_true(svg.contains("width=\"440\""))
  assert_true(svg.contains("height=\"448\""))
  // 每分子一个嵌套子 SVG
  assert_eq(cm_occurrences(svg, "<svg x=\""), 3)
  // 图例回退 = SMILES 截断（前 24 字符内不出省略号）
  assert_true(svg.contains("c1ccccc1"))
  assert_true(svg.contains("CCO"))
}

///|
test "rdkit_grid_legends" {
  let svg = @src.rdkit_mols_to_grid_svg(
    ["c1ccccc1", "CCO"],
    cols=2,
    legends=["Benzene", "Ethanol"],
  )
  assert_true(svg.contains("Benzene"))
  assert_true(svg.contains("Ethanol"))
  // 无 legend → SMILES 回退
  let svg2 = @src.rdkit_mols_to_grid_svg(["c1ccccc1", "CCO"], cols=2)
  assert_true(svg2.contains("Benzene") is false)
}

///|
test "rdkit_grid_highlight" {
  // 苯环子结构高亮: 苯分子命中 → 黄底 halo 圈; 乙醇不命中 → 无 halo
  let svg = @src.rdkit_mols_to_grid_svg(
    ["c1ccccc1", "CCO"],
    cols=2,
    highlight_query="c1ccccc1",
  )
  assert_true(svg.contains("#ffff99"))
  // halo 圈数 = 苯分子 6 原子
  assert_eq(cm_occurrences(svg, "#ffff99"), 6)
}

///|
test "rdkit_grid_rows_and_invalid" {
  // 4 分子 cols=2 → 2 行 448 高; cols=0 回退 3 列
  let four = ["C", "CC", "CCC", "CCCC"]
  let svg = @src.rdkit_mols_to_grid_svg(four, cols=2)
  assert_eq(cm_occurrences(svg, "<svg x=\""), 4)
  assert_true(svg.contains("height=\"448\""))
  let svg3 = @src.rdkit_mols_to_grid_svg(four, cols=0)
  assert_true(svg3.contains("width=\"660\""))
  // 无效 SMILES → 空分子 tile 仍渲染（教学级容错, 不崩溃）
  let svg_bad = @src.rdkit_mols_to_grid_svg(["C", "XX"], cols=1)
  assert_eq(cm_occurrences(svg_bad, "<svg x=\""), 2)
  // 空列表 → 空 SVG
  let svg_empty = @src.rdkit_mols_to_grid_svg([])
  assert_true(svg_empty.has_prefix("<svg"))
}

// --- 单分子 tile 高亮 -------------------------------------------------------------

///|
test "rdkit_depict_tile_highlight" {
  // 显式高亮 {0,1}: 2 原子 halo + 金色键
  let hl : Map[Int32, Bool] = Map([])
  hl.set(0, true)
  hl.set(1, true)
  let tile = @src.rdkit_depict_tile_svg("CCO", highlight=hl)
  // halo 圈 ×2（C/C）；金键仅 C-C（C-O 键只有 C 端高亮）×1
  assert_eq(cm_occurrences(tile, "#ffff99"), 2)
  assert_eq(cm_occurrences(tile, "#ffa500\" stroke-width=\"2.5"), 1)
  // 无高亮 → 无 halo
  let plain = @src.rdkit_depict_tile_svg("CCO")
  assert_true(plain.contains("#ffff99") is false)
}

// --- 反应式描绘 -------------------------------------------------------------------

///|
test "rdkit_reaction_layout" {
  // 2 反应物 + 1 产物: "+" ×1（反应物间）, 箭头 shaft+triangle, 嵌套 SVG ×3
  let svg = @src.rdkit_reaction_depict_svg(
    ["C", "CCO"],
    ["CCC"],
  )
  assert_true(svg.has_prefix("<svg"))
  assert_eq(cm_occurrences(svg, "<svg x=\""), 3)
  assert_eq(cm_occurrences(svg, ">+</text>"), 1)
  assert_eq(cm_occurrences(svg, "<polygon"), 1)
  assert_eq(cm_occurrences(svg, "stroke=\"black\" stroke-width=\"2\""), 1)
}

///|
test "rdkit_reaction_edges" {
  // 空产物 → 箭头仍渲染（教学级容错）
  let svg = @src.rdkit_reaction_depict_svg(["C"], [])
  assert_eq(cm_occurrences(svg, "<polygon"), 1)
  assert_eq(cm_occurrences(svg, "<svg x=\""), 1)
  // 2 产物 → "+" ×1（产物间）, 共 4 tile
  let svg2 = @src.rdkit_reaction_depict_svg(["C"], ["CC", "CCC"])
  assert_eq(cm_occurrences(svg2, "<svg x=\""), 3)
  assert_eq(cm_occurrences(svg2, ">+</text>"), 1)
  // 单反应物单产物: "+" ×0
  let svg3 = @src.rdkit_reaction_depict_svg(["C"], ["CC"])
  assert_eq(cm_occurrences(svg3, ">+</text>"), 0)
  assert_eq(cm_occurrences(svg3, "<svg x=\""), 2)
}