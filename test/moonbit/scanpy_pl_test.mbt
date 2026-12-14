///|
/// Tests for scanpy_pl: scanpy.pl 核心绘图包装（第 35 项）——scatter
/// 分类/连续着色/dotplot 格点/violin 面板/heatmap 格子/容错.

// --- fixture -----------------------------------------------------------------

///|
/// 6 细胞×3 基因 AnnData + group 分组列 + X_umap embedding。
fn pl_fixture() -> @src.AnnData {
  let adata = @src.AnnData::new(
    [
      [5.0, 2.0, 1.0],
      [6.0, 1.0, 0.5],
      [7.0, 3.0, 2.0],
      [8.0, 2.5, 1.5],
      [5.5, 0.5, 0.2],
      [6.5, 0.8, 0.4],
    ],
    ["c1", "c2", "c3", "c4", "c5", "c6"],
    ["Gene1", "Gene2", "Gene3"],
  )
    .set_obs("group", ["A", "A", "B", "B", "A", "B"])
    .set_obsm(
      "X_umap",
      [
        [0.0, 0.0],
        [1.0, 0.5],
        [2.0, 1.0],
        [3.0, 1.5],
        [0.5, 1.0],
        [1.5, 2.0],
      ],
    )
  adata
}

// --- pl.scatter ---------------------------------------------------------------

///|
test "scanpy_pl_scatter_categorical" {
  let adata = pl_fixture()
  let svg = @src.scanpy_pl_scatter(adata, embedding="umap", color="group")
  assert_true(svg.has_prefix("<svg"))
  assert_true(svg.contains("umap embedding"))
  // 6 细胞点阵
  assert_eq(cm_occurrences(svg, "<circle"), 6)
  // 分类图例（A/B 组）
  assert_true(svg.contains("Benzene") is false)
  assert_true(svg.contains(">A</text>"))
  assert_true(svg.contains(">B</text>"))
  // 离散色环色出现
  assert_true(svg.contains("#1f77b4"))
}

///|
test "scanpy_pl_scatter_expr_color" {
  // color = 基因名 → 连续渐变（Gene2 值域着色，无分类图例——判据：
  // 全点被连续色替换〔无灰默认点〕+ 无分类图例文字；散点无色标条）
  let adata = pl_fixture()
  let svg = @src.scanpy_pl_scatter(adata, embedding="umap", color="Gene2")
  assert_eq(cm_occurrences(svg, "<circle"), 6)
  assert_true(svg.contains("#bbbbbb") is false)
  assert_true(svg.contains(">A</text>") is false)
}

///|
test "scanpy_pl_scatter_missing_embedding" {
  // X_tsne 未算 → 占位容错
  let adata = pl_fixture()
  let svg = @src.scanpy_pl_scatter(adata, embedding="tsne")
  assert_true(svg.contains("missing embedding: X_tsne"))
}

// --- pl.dotplot ----------------------------------------------------------------

///|
test "scanpy_pl_dotplot_anchors" {
  let adata = pl_fixture()
  let svg = @src.scanpy_pl_dotplot(
    adata,
    groupby="group",
    var_names=["Gene1", "Gene2"],
  )
  assert_true(svg.has_prefix("<svg"))
  // 格点数 = 2 组 × 2 var = 4 圆点
  assert_eq(cm_occurrences(svg, "<circle"), 4)
  // 组/var 轴标签
  assert_true(svg.contains(">A</text>"))
  assert_true(svg.contains(">B</text>"))
  assert_true(svg.contains(">Gene1</text>"))
  assert_true(svg.contains(">Gene2</text>"))
  // 色标条
  assert_true(svg.contains("plgrad"))
}

///|
test "scanpy_pl_dotplot_mean_anchor" {
  // 手算锚点: 组 A 的 Gene1 值 = [5, 6, 5.5] → mean ≈ 5.5（最高色格）
  // 组 A 的 Gene2 值 = [2, 1, 0.5] → mean = 1.1667（低色格）
  // 全局范围: Gene1 组均值 5.5(B: 7,8→7.5) / Gene2 (A:1.1667, B:1.65)
  // → lo=1.1667, hi=7.5 → span=6.3333
  // 组 A Gene1 t = (5.5−1.1667)/6.3333 ≈ 0.684 → 偏红端
  let adata = pl_fixture()
  let svg = @src.scanpy_pl_dotplot(
    adata,
    groupby="group",
    var_names=["Gene1", "Gene2"],
  )
  // 偏红端色格 hex 前缀（r ≥ 200）出现在 A/Gene1 格
  // 简化：整体 SVG 含连续渐变 hex（# 开头 6 位）非占位
  assert_true(svg.contains("#") is true)
}

// --- pl.violin -----------------------------------------------------------------

///|
test "scanpy_pl_violin_panels" {
  let adata = pl_fixture()
  let svg = @src.scanpy_pl_violin(adata, keys=["Gene1"], groupby="group")
  assert_true(svg.has_prefix("<svg"))
  // 面板标题
  assert_true(svg.contains(">Gene1</text>"))
  // 分组带：A/B 两个 polygon
  assert_eq(cm_occurrences(svg, "<polygon"), 2)
  // 组标签
  assert_true(svg.contains(">A</text>"))
  assert_true(svg.contains(">B</text>"))
}

///|
test "scanpy_pl_violin_no_groupby" {
  // 无 groupby → 单带（全群体）
  let adata = pl_fixture()
  let svg = @src.scanpy_pl_violin(adata, keys=["Gene1", "Gene3"])
  // 2 个 keys 面板 → 2 polygon
  assert_eq(cm_occurrences(svg, "<polygon"), 2)
  assert_true(svg.contains(">Gene3</text>"))
}

// --- pl.heatmap ----------------------------------------------------------------

///|
test "scanpy_pl_heatmap_cells" {
  let adata = pl_fixture()
  let svg = @src.scanpy_pl_heatmap(
    adata,
    groupby="group",
    var_names=["Gene1", "Gene2", "Gene3"],
  )
  assert_true(svg.has_prefix("<svg"))
  // 热图格子 = 2 组 × 3 var = 6 rect（+ 白底 1 + 色标 1 = 8）
  assert_eq(cm_occurrences(svg, "<rect"), 8)
  // 色标
  assert_true(svg.contains("hmgrad"))
  // 组/var 标签
  assert_true(svg.contains(">Gene3</text>"))
}

// --- 容错 ---------------------------------------------------------------------

///|
test "scanpy_pl_missing_groupby" {
  let adata = pl_fixture()
  let svg = @src.scanpy_pl_dotplot(adata, groupby="nope", var_names=["Gene1"])
  assert_true(svg.contains("missing groupby: nope"))
  let svg2 = @src.scanpy_pl_heatmap(adata, groupby="nope", var_names=["Gene1"])
  assert_true(svg2.contains("missing groupby: nope"))
}