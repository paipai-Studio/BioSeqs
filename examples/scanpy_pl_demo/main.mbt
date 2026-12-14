///|
/// scanpy_pl demo — scanpy.pl 核心绘图包装（第 35 项）：scatter/dotplot/
/// violin/heatmap 四段（6 细胞×4 基因演示数据）.

///|
fn pl_demo_data() -> @src.AnnData {
  @src.AnnData::new(
    [
      [5.0, 2.0, 1.0, 0.1],
      [6.0, 1.0, 0.5, 0.2],
      [7.0, 3.0, 2.0, 0.15],
      [8.0, 2.5, 1.5, 0.12],
      [5.5, 0.5, 0.2, 0.4],
      [6.5, 0.8, 0.4, 0.5],
    ],
    ["c1", "c2", "c3", "c4", "c5", "c6"],
    ["GeneA", "GeneB", "GeneC", "GeneD"],
  )
    .set_obs("celltype", ["T", "T", "B", "B", "T", "B"])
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
}

///|
fn main {
  let adata = pl_demo_data()
  println("=== 1. pl.scatter（umap embedding + celltype 分类着色） ===")
  let s1 = @src.scanpy_pl_scatter(adata, embedding="umap", color="celltype")
  let s1_has_legend = s1.contains(">T</text>")
  println("  scatter svg: \{s1.length()} chars, legend T/B=\{s1_has_legend}")

  println("\n=== 2. pl.scatter（GeneB 表达连续着色） ===")
  let s2 = @src.scanpy_pl_scatter(adata, embedding="umap", color="GeneB")
  println("  expr-color svg: \{s2.length()} chars")

  println("\n=== 3. pl.dotplot（celltype × 2 基因） ===")
  let s3 = @src.scanpy_pl_dotplot(
    adata,
    groupby="celltype",
    var_names=["GeneA", "GeneB"],
  )
  let s3_grad = s3.contains("plgrad")
  println("  dotplot svg: \{s3.length()} chars, gradient=\{s3_grad}")

  println("\n=== 4. pl.violin（GeneA by celltype） ===")
  let s4 = @src.scanpy_pl_violin(adata, keys=["GeneA"], groupby="celltype")
  let s4_bands = s4.contains("<polygon")
  println("  violin svg: \{s4.length()} chars, bands=\{s4_bands}")

  println("\n=== 5. pl.heatmap（celltype × 2 基因均值） ===")
  let s5 = @src.scanpy_pl_heatmap(
    adata,
    groupby="celltype",
    var_names=["GeneA", "GeneB"],
  )
  let s5_grad = s5.contains("hmgrad")
  println("  heatmap svg: \{s5.length()} chars, gradient=\{s5_grad}")
}
