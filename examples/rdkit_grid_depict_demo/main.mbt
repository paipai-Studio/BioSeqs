///|
/// rdkit_grid_depict demo — 多分子网格 SVG + 子结构高亮 + 反应式描绘
/// （第 28 项，RDKit Draw.MolsToGridImage / ReactionDraw 对照）.

///|
fn main {
  println(
    "=== 1. MolsToGridImage 对照: 4 分子网格 + 苯环子结构高亮 ===",
  )
  let svg1 = @src.rdkit_mols_to_grid_svg(
    ["c1ccccc1", "CCO", "O", "CC(=O)N"],
    cols=2,
    legends=["Benzene", "Ethanol", "Water", "Acetamide"],
    highlight_query="c1ccccc1",
  )
  let has_tiles = svg1.contains("<svg x=")
  let halo = svg1.contains("#ffff99")
  println("  grid svg: \{svg1.length()} chars, tiles=\{has_tiles}")
  println("  benzene halo hits: \{halo}")

  println("\n=== 2. 图例回退（无 legends → SMILES 截断） ===")
  let svg2 = @src.rdkit_mols_to_grid_svg(["c1ccccc1", "CCO"], cols=2)
  let smile_label = svg2.contains("c1ccccc1")
  println(
    "  fallback legend svg: \{svg2.length()} chars, has smiles label=\{smile_label}",
  )

  println(
    "\n=== 3. 反应式描绘（酯化: 乙酸氯 + 乙醇 → 乙酸乙酯） ===",
  )
  let svg3 = @src.rdkit_reaction_depict_svg(["CC(=O)Cl", "CCO"], ["CC(=O)OCC"])
  let has_arrow = svg3.contains("<polygon")
  let has_plus = svg3.contains(">+</text>")
  println("  reaction svg: \{svg3.length()} chars, arrow=\{has_arrow}")
  println("  plus separators=\{has_plus}")
}
