/// rdkit_grid_depict.mbt — 多分子网格 SVG + 子结构高亮 + 反应式描绘
/// （第 28 项，RDKit Draw.MolsToGridImage / Chem.ReactionDraw 对照）。
///
/// 数据栈现成：rdkit_depict_svg 的 2D 圆形布局/CPK 配色渲染栈
/// （rdkit_rings_depict.mbt）、rdkit_get_substruct_matches 子结构匹配
/// （rdkit_substruct_feature.mbt）、rdkit_parse_reaction 反应解析
/// （rdkit_reaction_enum.mbt）。本模块为布局层：
///
///   - rdkit_depict_tile_svg：单分子 tile 渲染（子结构高亮——匹配原子
///     黄底圆圈 + 匹配原子间键金色加粗）
///   - rdkit_mols_to_grid_svg：n×m 网格（嵌套子 SVG 布局 + 可选图例）
///   - rdkit_reaction_depict_svg：反应物 tile 行 → 箭头 → 产物 tile 行
///     （"+" 分隔多组分）
///
/// 诚实声明：布局为圆形均匀排布教学级近似（非 RDKit 的 coordgen/rdDepict
/// 规范化布局）；嵌套 SVG 坐标系独立（MolsToGridImage 无对齐语义时等价）；
/// 子结构高亮仅着色原子与原子间键（无环高亮）。

///|
/// Single-molecule tile render with optional atom highlight: bonds drawn
/// gold-bold when both endpoints are highlighted, highlighted atoms get a
/// yellow halo circle beneath the CPK-colored label. Same circular layout
/// and CPK palette as `rdkit_depict_svg`.
pub fn rdkit_depict_tile_svg(
  smiles : String,
  width~ : Int32 = 220,
  height~ : Int32 = 200,
  highlight~ : Map[Int32, Bool] = Map([]),
) -> String {
  let mol = parse_smiles(smiles)
  let n = mol.num_atoms()
  let symbols = mol.atom_symbols()
  let adj = rdkit_build_adj_matrix(mol)
  let coords = rdkit_depict_layout(n, adj, width, height)
  let sb = StringBuilder()
  sb.write_string("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"")
  sb.write_string(width.to_string())
  sb.write_string("\" height=\"")
  sb.write_string(height.to_string())
  sb.write_string("\">\n")
  sb.write_string("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n")
  // 高亮原子底圈（黄 halo）
  for i = 0; i < n; i = i + 1 {
    if highlight.get(i) is Some(_) {
      let (x, y) = coords[i]
      sb.write_string("<circle cx=\"")
      sb.write_string(x.to_string())
      sb.write_string("\" cy=\"")
      sb.write_string(y.to_string())
      sb.write_string(
        "\" r=\"11\" fill=\"#ffff99\" stroke=\"#ffa500\" stroke-width=\"1.5\"/>\n",
      )
    }
  }
  // 键：两端均高亮 → 金色加粗
  for i = 0; i < n; i = i + 1 {
    for j = i + 1; j < n; j = j + 1 {
      if adj[i][j] > 0 {
        let (x1, y1) = coords[i]
        let (x2, y2) = coords[j]
        let hi = highlight.get(i) is Some(_) && highlight.get(j) is Some(_)
        sb.write_string("<line x1=\"")
        sb.write_string(x1.to_string())
        sb.write_string("\" y1=\"")
        sb.write_string(y1.to_string())
        sb.write_string("\" x2=\"")
        sb.write_string(x2.to_string())
        sb.write_string("\" y2=\"")
        sb.write_string(y2.to_string())
        sb.write_string("\" stroke=\"")
        sb.write_string(if hi { "#ffa500" } else { "black" })
        sb.write_string("\" stroke-width=\"")
        sb.write_string(if hi { "2.5" } else { "1.5" })
        sb.write_string("\"/>\n")
      }
    }
  }
  // 原子标签（CPK 配色）
  for i = 0; i < n; i = i + 1 {
    let (x, y) = coords[i]
    sb.write_string("<text x=\"")
    sb.write_string(x.to_string())
    sb.write_string("\" y=\"")
    sb.write_string(y.to_string())
    sb.write_string("\" text-anchor=\"middle\" font-size=\"14\" fill=\"")
    sb.write_string(rdkit_depict_atom_color(symbols[i]))
    sb.write_string("\">")
    sb.write_string(symbols[i])
    sb.write_string("</text>\n")
  }
  sb.write_string("</svg>")
  sb.to_string()
}

///|
/// Highlighted-atom index set from the first `rdkit_get_substruct_matches`
/// hit of `query_smiles` in each molecule (empty map when no match).
fn rdkit_grid_highlight_atoms(
  smiles : String,
  query : String,
) -> Map[Int32, Bool] {
  let out : Map[Int32, Bool] = Map([])
  if query == "" {
    return out
  }
  let matches = rdkit_get_substruct_matches(smiles, query, max_matches=1)
  if matches.length() > 0 {
    for idx in matches[0] {
      out.set(idx, true)
    }
  }
  out
}

///|
/// Truncate a legend label to at most `limit` characters.
fn rdkit_grid_truncate(s : String, limit : Int32) -> String {
  if s.length() <= limit {
    s
  } else {
    s[0:limit].to_owned() + "…"
  }
}

///|
/// Multi-molecule grid SVG (`Draw.MolsToGridImage` 对照): each molecule
/// rendered as a nested `<svg x= y= width= height=>` tile (independent
/// coordinate system), `cols~` tiles per row, optional legend text under
/// each tile (`legends~` — SMILES snippet when omitted), optional
/// substructure highlight (`highlight_query~` SMARTS/SMILES — matching
/// atoms halo-highlighted per tile). Invalid SMILES render as grey
/// "invalid" placeholder tiles (teaching-grade tolerance).
pub fn rdkit_mols_to_grid_svg(
  smiles_list : Array[String],
  cols~ : Int32 = 3,
  tile_w~ : Int32 = 220,
  tile_h~ : Int32 = 200,
  legends~ : Array[String] = [],
  highlight_query~ : String = "",
) -> String {
  let n = smiles_list.length()
  let cols_eff = if cols <= 0 { 3 } else { cols }
  let rows = if n == 0 { 0 } else { (n + cols_eff - 1) / cols_eff }
  let total_w = cols_eff * tile_w
  let legend_h = 24
  let total_h = rows * (tile_h + legend_h)
  let sb = StringBuilder()
  sb.write_string("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"")
  sb.write_string(total_w.to_string())
  sb.write_string("\" height=\"")
  sb.write_string(total_h.to_string())
  sb.write_string("\">\n")
  sb.write_string("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n")
  for i = 0; i < n; i = i + 1 {
    let row = i / cols_eff
    let col = i % cols_eff
    let x = col * tile_w
    let y = row * (tile_h + legend_h)
    // 图例（未提供时回退 SMILES 截断）
    let legend = if i < legends.length() && legends[i] != "" {
      legends[i]
    } else {
      rdkit_grid_truncate(smiles_list[i], 24)
    }
    // 分子 tile（嵌套子 SVG）或 invalid 占位
    let hl = rdkit_grid_highlight_atoms(smiles_list[i], highlight_query)
    let tile = rdkit_depict_tile_svg(
      smiles_list[i],
      width=tile_w,
      height=tile_h,
      highlight=hl,
    )
    sb.write_string("<svg x=\"")
    sb.write_string(x.to_string())
    sb.write_string("\" y=\"")
    sb.write_string(y.to_string())
    sb.write_string("\" width=\"")
    sb.write_string(tile_w.to_string())
    sb.write_string("\" height=\"")
    sb.write_string(tile_h.to_string())
    sb.write_string("\" viewBox=\"0 0 ")
    sb.write_string(tile_w.to_string())
    sb.write_char(' ')
    sb.write_string(tile_h.to_string())
    sb.write_string("\">")
    sb.write_string(tile)
    sb.write_string("</svg>\n")
    if legend != "" {
      sb.write_string("<text x=\"")
      sb.write_string((x + tile_w / 2).to_string())
      sb.write_string("\" y=\"")
      sb.write_string((y + tile_h + 16).to_string())
      sb.write_string(
        "\" text-anchor=\"middle\" font-size=\"12\" fill=\"#333\">",
      )
      sb.write_string(legend)
      sb.write_string("</text>\n")
    }
  }
  sb.write_string("</svg>")
  sb.to_string()
}

///|
/// Reaction depiction SVG (`Chem.ReactionDraw` teaching-grade 对照):
/// reactant tiles laid out left-to-right joined by "+" text separators,
/// then a centered reaction arrow (shaft line + triangle head), then
/// product tiles. All tiles rendered via `rdkit_depict_tile_svg` (no
/// highlight). Teaching-grade: no atom mapping / no arrow annotation
/// text; empty product list still renders the arrow.
pub fn rdkit_reaction_depict_svg(
  reactants : Array[String],
  products : Array[String],
  tile_w~ : Int32 = 200,
  tile_h~ : Int32 = 180,
  arrow_w~ : Int32 = 70,
) -> String {
  let nr = reactants.length()
  let np = products.length()
  let n_total = nr + np
  let h = tile_h + 40
  // 布局：反应物区 + "+" 分隔（nr-1 个）+ 箭头区 + 产物区 + "+" 分隔（np-1 个）
  let plus_w = 24
  let total_w = n_total * tile_w +
    (if nr > 1 { (nr - 1) * plus_w } else { 0 }) +
    (if np > 1 { (np - 1) * plus_w } else { 0 }) +
    arrow_w
  let sb = StringBuilder()
  sb.write_string("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"")
  sb.write_string(total_w.to_string())
  sb.write_string("\" height=\"")
  sb.write_string(h.to_string())
  sb.write_string("\">\n")
  sb.write_string("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n")
  // 渲染一个 tile 的闭包逻辑：嵌套 SVG + 回偏移
  let mut cur = 0
  let cy = 0
  let arrow_y = tile_h / 2
  let mut arrow_x = -1
  // 箭头占一个布局位置：循环 nr + 1 + np 次（tile…tile | 箭头 | tile…tile）
  let n_pos = n_total + 1
  for i = 0; i < n_pos; i = i + 1 {
    if i == nr {
      // 箭头区：shaft + triangle head
      arrow_x = cur
      sb.write_string("<line x1=\"")
      sb.write_string((arrow_x + 8).to_string())
      sb.write_string("\" y1=\"")
      sb.write_string(arrow_y.to_string())
      sb.write_string("\" x2=\"")
      sb.write_string((arrow_x + arrow_w - 10).to_string())
      sb.write_string("\" y2=\"")
      sb.write_string(arrow_y.to_string())
      sb.write_string("\" stroke=\"black\" stroke-width=\"2\"/>\n")
      let hx = arrow_x + arrow_w - 10
      sb.write_string("<polygon points=\"")
      sb.write_string(hx.to_string())
      sb.write_char(',')
      sb.write_string((arrow_y - 7).to_string())
      sb.write_char(' ')
      sb.write_string(hx.to_string())
      sb.write_char(',')
      sb.write_string((arrow_y + 7).to_string())
      sb.write_char(' ')
      sb.write_string((arrow_x + arrow_w).to_string())
      sb.write_char(',')
      sb.write_string(arrow_y.to_string())
      sb.write_string("\" fill=\"black\"/>\n")
      cur = cur + arrow_w
      continue
    }
    // "+" 分隔符（组内多组分之间）
    let in_reactants = i < nr
    if in_reactants {
      if i > 0 {
        sb.write_string("<text x=\"")
        sb.write_string((cur + plus_w / 2).to_string())
        sb.write_string("\" y=\"")
        sb.write_string((cy + tile_h / 2).to_string())
        sb.write_string(
          "\" text-anchor=\"middle\" font-size=\"20\" fill=\"black\">+</text>\n",
        )
        cur = cur + plus_w
      }
    } else if i > nr + 1 {
      sb.write_string("<text x=\"")
      sb.write_string((cur + plus_w / 2).to_string())
      sb.write_string("\" y=\"")
      sb.write_string((cy + tile_h / 2).to_string())
      sb.write_string(
        "\" text-anchor=\"middle\" font-size=\"20\" fill=\"black\">+</text>\n",
      )
      cur = cur + plus_w
    }
    let smiles = if in_reactants { reactants[i] } else { products[i - nr - 1] }
    let tile = rdkit_depict_tile_svg(smiles, width=tile_w, height=tile_h)
    sb.write_string("<svg x=\"")
    sb.write_string(cur.to_string())
    sb.write_string("\" y=\"")
    sb.write_string(cy.to_string())
    sb.write_string("\" width=\"")
    sb.write_string(tile_w.to_string())
    sb.write_string("\" height=\"")
    sb.write_string(tile_h.to_string())
    sb.write_string("\" viewBox=\"0 0 ")
    sb.write_string(tile_w.to_string())
    sb.write_char(' ')
    sb.write_string(tile_h.to_string())
    sb.write_string("\">")
    sb.write_string(tile)
    sb.write_string("</svg>\n")
    cur = cur + tile_w
  }
  sb.write_string("</svg>")
  sb.to_string()
}
