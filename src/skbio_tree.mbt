///|
/// scikit-bio `skbio.tree`（TreeNode 核心）+ 基于树的 UniFrac 距离。
///
/// 这里实现的是 UniFrac 所需的 TreeNode 最小子集：带分支长度的有根树 +
/// Newick 解析 + tips 访问，以及 unweighted/weighted UniFrac。语义对照
/// scikit-bio 0.7.3（`tree/_tree.py` `to_array` 的分支长度约定 + `diversity/
/// beta/_unifrac.py` 的算法）。

///|
/// A node in a rooted tree with branch lengths. `length` is the length of the
/// edge connecting this node to its **parent** (the `name:length` value in
/// Newick); the root's length is 0. `name` is `None` for unnamed internal
/// nodes.
pub struct SkbioNode {
  name : String?
  length : Double
  children : Array[SkbioNode]
}

///|
pub fn SkbioNode::new(
  name : String?,
  length : Double,
  children : Array[SkbioNode],
) -> SkbioNode {
  SkbioNode::{ name, length, children, }
}

///|
/// A tip (leaf) is a node with no children.
pub fn SkbioNode::is_tip(self : SkbioNode) -> Bool {
  self.children.length() == 0
}

///|
fn skbio_collect_tips(node : SkbioNode, out : Array[String]) -> Unit {
  if node.is_tip() {
    match node.name {
      Some(n) => out.push(n)
      None => ()
    }
  } else {
    for child in node.children {
      skbio_collect_tips(child, out)
    }
  }
}

///|
/// Names of all tip (leaf) nodes, in preorder.
pub fn SkbioNode::tips(self : SkbioNode) -> Array[String] {
  let out : Array[String] = Array(capacity=0)
  skbio_collect_tips(self, out)
  out
}

///|
/// Parse `name[:length]` starting at `i`; returns (name, length, next_index).
fn skbio_parse_label(s : String, i : Int32) -> (String?, Double, Int32) {
  let n = s.length()
  let mut j = i
  let mut name = ""
  while j < n {
    let c = char_at(s, j)
    if c == ":" || c == "," || c == ")" || c == "(" {
      break
    }
    name = name + c
    j = j + 1
  }
  let name_opt : String? = if name == "" { None } else { Some(name) }
  let mut length = 0.0
  if j < n && char_at(s, j) == ":" {
    j = j + 1
    let mut num = ""
    while j < n {
      let c = char_at(s, j)
      if c == ":" || c == "," || c == ")" || c == "(" {
        break
      }
      num = num + c
      j = j + 1
    }
    length = match parse_double(num) {
      Some(v) => v
      None => 0.0
    }
  }
  (name_opt, length, j)
}

///|
/// Recursive-descent Newick node parser; returns (node, next_index).
fn skbio_parse_node(s : String, i : Int32) -> (SkbioNode, Int32) {
  if char_at(s, i) == "(" {
    let mut j = i + 1
    let children : Array[SkbioNode] = Array(capacity=0)
    let (c, nj) = skbio_parse_node(s, j)
    children.push(c)
    j = nj
    while j < s.length() && char_at(s, j) == "," {
      let (c2, nj2) = skbio_parse_node(s, j + 1)
      children.push(c2)
      j = nj2
    }
    // s[j] is now ')'
    let after_close = j + 1
    let (name, length, nj3) = skbio_parse_label(s, after_close)
    (SkbioNode::{ name, length, children, }, nj3)
  } else {
    let (name, length, nj) = skbio_parse_label(s, i)
    (SkbioNode::{ name, length, children: [], }, nj)
  }
}

///|
/// Read a rooted Newick string into a `SkbioNode` tree (the `TreeNode.read`
/// subset). Supports nested parentheses, comma-separated children, tip and
/// internal-node labels, and `:branch-length` on every node.
/// 第 42 项修复：顶层多子解析——`((a,b),c),d` 类 newick 的 root 有多个
/// 顶层逗号分隔的子，parse_node 只解析第一个顶层子（剩余 ",d" 丢失）——
/// 顶层循环收集全部子后合成虚拟 root（无名 length 0）。单顶层子 newick
/// （如 "(a,b);"、"((a,b),(c,d));"）行为不变。
pub fn skbio_tree_read(newick : String) -> SkbioNode {
  let s = newick.trim().replace(old=";", new="").to_owned()
  if s.length() == 0 {
    return SkbioNode::{ name: None, length: 0.0, children: [], }
  }
  // 顶层多子循环（第 42 项修复）：parse_node 只解析第一个顶层子，
  // 剩余顶层逗号子逐个收集——合成虚拟 root。
  let children : Array[SkbioNode] = Array(capacity=0)
  let mut pos = 0
  let mut iter_guard = 0
  while pos < s.length() && iter_guard < 100000 {
    iter_guard = iter_guard + 1
    let (c, nj) = skbio_parse_node(s, pos)
    children.push(c)
    pos = nj
    if pos < s.length() && char_at(s, pos) == "," {
      pos = pos + 1
      continue
    }
    break
  }
  if children.length() == 1 {
    return children[0]
  }
  // 多顶层子 → 虚拟 root（无名、length 0——newick 顶层多子惯例）
  SkbioNode::new(None, 0.0, children)
}

///|
fn skbio_taxon_index(taxa : Array[String], name : String) -> Int32 {
  for i = 0; i < taxa.length(); i = i + 1 {
    if taxa[i] == name {
      return i
    }
  }
  -1
}

///|
/// Postorder accumulation: for every node, count of `u`/`v` reads descending
/// from (i.e. in the subtree below) that node. Appends (length, cu, cv) per
/// node into the three out arrays.
fn skbio_unifrac_accumulate(
  node : SkbioNode,
  taxa : Array[String],
  u_counts : Array[Double],
  v_counts : Array[Double],
  lengths : Array[Double],
  cu : Array[Double],
  cv : Array[Double],
) -> (Double, Double) {
  let mut u = 0.0
  let mut v = 0.0
  if node.is_tip() {
    match node.name {
      None => ()
      Some(n) => {
        let idx = skbio_taxon_index(taxa, n)
        if idx >= 0 {
          u = u_counts[idx]
          v = v_counts[idx]
        }
      }
    }
  }
  for child in node.children {
    let (cu_sub, cv_sub) = skbio_unifrac_accumulate(
      child, taxa, u_counts, v_counts, lengths, cu, cv,
    )
    u = u + cu_sub
    v = v + cv_sub
  }
  lengths.push(node.length)
  cu.push(u)
  cv.push(v)
  (u, v)
}

///|
fn skbio_unifrac_arrays(
  tree : SkbioNode,
  taxa : Array[String],
  u_counts : Array[Double],
  v_counts : Array[Double],
) -> (Array[Double], Array[Double], Array[Double]) {
  let lengths : Array[Double] = Array(capacity=0)
  let cu : Array[Double] = Array(capacity=0)
  let cv : Array[Double] = Array(capacity=0)
  let (_, _) = skbio_unifrac_accumulate(
    tree, taxa, u_counts, v_counts, lengths, cu, cv,
  )
  (lengths, cu, cv)
}

///|
/// Unweighted UniFrac distance between two samples (`unweighted_unifrac`):
/// Σ len·XOR(present_u, present_v) / Σ len·OR(present_u, present_v), where
/// present = node count > 0, summed over all nodes (root contributes len 0).
pub fn skbio_unweighted_unifrac(
  u_counts : Array[Double],
  v_counts : Array[Double],
  taxa : Array[String],
  tree : SkbioNode,
) -> Double {
  let (lengths, cu, cv) = skbio_unifrac_arrays(tree, taxa, u_counts, v_counts)
  let mut unique = 0.0
  let mut observed = 0.0
  for i = 0; i < lengths.length(); i = i + 1 {
    let pu = cu[i] > 0.0
    let pv = cv[i] > 0.0
    if pu != pv {
      unique = unique + lengths[i]
    }
    if pu || pv {
      observed = observed + lengths[i]
    }
  }
  if observed == 0.0 {
    0.0
  } else {
    unique / observed
  }
}

///|
/// Weighted UniFrac distance (`weighted_unifrac`): Σ len · |prop_u − prop_v|,
/// where prop = node count / total reads. `normalized~` = true applies the
/// scikit-bio `normalized=True` variant: divide by Σ len · min(prop_u,
/// prop_v). No shared branch mass (denominator 0) → NaN. Note the
/// normalized value follows the scikit-bio implementation and is not
/// guaranteed ≤ 1 (teaching-grade, mirrors `_normalized_weighted_unifrac`).
pub fn skbio_weighted_unifrac(
  u_counts : Array[Double],
  v_counts : Array[Double],
  taxa : Array[String],
  tree : SkbioNode,
  normalized~ : Bool = false,
) -> Double {
  let (lengths, cu, cv) = skbio_unifrac_arrays(tree, taxa, u_counts, v_counts)
  let mut tu = 0.0
  for x in u_counts {
    tu = tu + x
  }
  let mut tv = 0.0
  for x in v_counts {
    tv = tv + x
  }
  let mut wu = 0.0
  for i = 0; i < lengths.length(); i = i + 1 {
    let pu = if tu > 0.0 { cu[i] / tu } else { cu[i] }
    let pv = if tv > 0.0 { cv[i] / tv } else { cv[i] }
    wu = wu + lengths[i] * (pu - pv).abs()
  }
  if normalized {
    let mut d = 0.0
    for i = 0; i < lengths.length(); i = i + 1 {
      let pu = if tu > 0.0 { cu[i] / tu } else { cu[i] }
      let pv = if tv > 0.0 { cv[i] / tv } else { cv[i] }
      let m = if pu < pv { pu } else { pv }
      d = d + lengths[i] * m
    }
    if d <= 0.0 {
      return 0.0 / 0.0
    }
    return wu / d
  }
  wu
}

///|
/// Generalized UniFrac distance (Chen et al. 2012; `generalized` in the
/// biocore/unifrac SSU library). Official C++ semantics from
/// `_generalized_unifrac_task` (sucpp/unifrac.cpp): over branches with
/// p_u + p_v > 0, numerator = Σ len·(p_u+p_v)^α·|p_u−p_v|/(p_u+p_v) and
/// denominator = Σ len·(p_u+p_v)^α; the distance is numerator/denominator.
/// The root branch is excluded (its length is 0 in this tree representation,
/// contributing nothing to either sum). α=1 reduces exactly to the SSU
/// weighted-normalized UniFrac (Σ len·|Δ| / Σ len·(p_u+p_v)); α→0
/// approximates the unweighted variant when proportions are dichotomized.
/// Both sums are 0 (identical samples or all-empty inputs) → 0.0.
pub fn skbio_generalized_unifrac(
  u_counts : Array[Double],
  v_counts : Array[Double],
  taxa : Array[String],
  tree : SkbioNode,
  alpha~ : Double = 1.0,
) -> Double {
  let (lengths, cu, cv) = skbio_unifrac_arrays(tree, taxa, u_counts, v_counts)
  let mut tu = 0.0
  for x in u_counts {
    tu = tu + x
  }
  let mut tv = 0.0
  for x in v_counts {
    tv = tv + x
  }
  let mut numer = 0.0
  let mut denom = 0.0
  for i = 0; i < lengths.length(); i = i + 1 {
    let pu = if tu > 0.0 { cu[i] / tu } else { cu[i] }
    let pv = if tv > 0.0 { cv[i] / tv } else { cv[i] }
    let s = pu + pv
    if s > 0.0 {
      let w = lengths[i] * @math.pow(s, alpha)
      numer = numer + w * (pu - pv).abs() / s
      denom = denom + w
    }
  }
  if denom == 0.0 {
    0.0
  } else {
    numer / denom
  }
}

// ============================================================================
// faith_pd（系统发育多样性）
// ============================================================================

///|
fn skbio_faith_accumulate(
  node : SkbioNode,
  taxa : Array[String],
  counts : Array[Double],
  lengths : Array[Double],
  observed : Array[Double],
) -> Double {
  let mut c = 0.0
  if node.is_tip() {
    match node.name {
      None => ()
      Some(n) => {
        let idx = skbio_taxon_index(taxa, n)
        if idx >= 0 {
          c = counts[idx]
        }
      }
    }
  }
  for child in node.children {
    c = c + skbio_faith_accumulate(child, taxa, counts, lengths, observed)
  }
  lengths.push(node.length)
  observed.push(c)
  c
}

///|
/// Faith's Phylogenetic Diversity (`skbio.diversity.alpha.faith_pd`): the
/// total branch length of the minimal subtree connecting the root to all
/// observed species (count > 0). Root length is normally 0 and contributes
/// nothing.
pub fn skbio_faith_pd(
  counts : Array[Double],
  taxa : Array[String],
  tree : SkbioNode,
) -> Double {
  let lengths : Array[Double] = Array(capacity=0)
  let observed : Array[Double] = Array(capacity=0)
  let _ = skbio_faith_accumulate(tree, taxa, counts, lengths, observed)
  let mut total = 0.0
  for i = 0; i < lengths.length(); i = i + 1 {
    if observed[i] > 0.0 {
      total = total + lengths[i]
    }
  }
  total
}

// ============================================================================
// 第 24 项：树拓扑——Robinson-Foulds 距离与 tip-tip 距离矩阵
// （scikit-bio TreeNode.compare_rfd / tip_tip_distances 对照）。
// 诚实声明：RF 逻辑跨库已有 3 份实现（biopython_tree_distance/dendropy/
// phylo_metrics 系树类型），本项补 scikit-bio SkbioNode 对照域完整性；
// 公式按文献标准形式实现（环境离线无 scikit-bio 源码，教学级）。
// ============================================================================

///|
/// Sorted copy of a string array.
fn skbio_tree_sorted_str(a : Array[String]) -> Array[String] {
  let out = Array::from_iter(a.iter())
  out.sort_by(fn(x, y) { if x < y { -1 } else if x > y { 1 } else { 0 } })
  out
}

///|
/// Comma-joined key of a string list.
fn skbio_tree_join(a : Array[String]) -> String {
  let sb = StringBuilder()
  for i = 0; i < a.length(); i = i + 1 {
    if i > 0 {
      sb.write_char(',')
    }
    sb.write_string(a[i])
  }
  sb.to_string()
}

///|
/// Collect leaf names of a subtree (sorted), registering this internal
/// node's split into `out` (skipped for the root itself):
///   - rooted: every non-root internal node contributes its leaf set
///   - unrooted: splits are normalized to the lexicographically smaller
///     of {split, complement}, and trivial splits (single leaf / n−1) are
///     excluded — matching the classic Robinson-Foulds convention
fn skbio_node_splits(
  node : SkbioNode,
  is_root : Bool,
  rooted : Bool,
  all_sorted : Array[String],
  out : Map[String, Bool],
) -> Array[String] {
  if node.is_tip() {
    let name = match node.name {
      Some(s) => s
      None => ""
    }
    return [name]
  }
  let acc : Array[String] = []
  for ch in node.children {
    let sub = skbio_node_splits(ch, false, rooted, all_sorted, out)
    for x in sub {
      acc.push(x)
    }
  }
  if !is_root {
    let sorted = skbio_tree_sorted_str(acc)
    if rooted {
      out.set(skbio_tree_join(sorted), true)
    } else {
      let size = sorted.length().to_double()
      let n = all_sorted.length().to_double()
      if !(size <= 1.0 || size >= n - 1.0) {
        let comp : Array[String] = []
        for x in all_sorted {
          let mut found = false
          for y in sorted {
            if x == y {
              found = true
              break
            }
          }
          if !found {
            comp.push(x)
          }
        }
        let key = skbio_tree_join(sorted)
        let ck = skbio_tree_join(skbio_tree_sorted_str(comp))
        if key < ck {
          out.set(key, true)
        } else {
          out.set(ck, true)
        }
      }
    }
  }
  acc
}

///|
/// Robinson-Foulds distance between two trees (`TreeNode.compare_rfd`):
/// symmetric difference of their split sets. `rooted~` = false counts
/// non-trivial unrooted splits (normalized split/complement, single-leaf
/// and n−1 splits excluded); true counts every non-root internal-node
/// leaf set. Trees with different tip-name sets → −1 (sentinel; the
/// scikit-bio counterpart raises instead — teaching-grade deviation).
pub fn SkbioNode::compare_rfd(
  self : SkbioNode,
  other : SkbioNode,
  rooted~ : Bool = false,
) -> Int32 {
  let s1 = skbio_tree_sorted_str(self.tips())
  let s2 = skbio_tree_sorted_str(other.tips())
  if s1.length() != s2.length() {
    return -1
  }
  for i = 0; i < s1.length(); i = i + 1 {
    if s1[i] != s2[i] {
      return -1
    }
  }
  let out1 : Map[String, Bool] = Map([])
  let out2 : Map[String, Bool] = Map([])
  let _ = skbio_node_splits(self, true, rooted, s1, out1)
  let _ = skbio_node_splits(other, true, rooted, s1, out2)
  let mut common = 0
  for (k, _) in out1 {
    if out2.get(k) is Some(_) {
      common = common + 1
    }
  }
  let total = out1.length() + out2.length() - 2 * common
  total
}

///|
/// Root→leaf accumulated branch length (including the leaf's own length).
fn skbio_node_leaf_depths(
  node : SkbioNode,
  acc : Double,
  out : Map[String, Double],
) -> Unit {
  let here = acc + node.length
  if node.is_tip() {
    match node.name {
      Some(s) => out.set(s, here)
      None => ()
    }
    return
  }
  for ch in node.children {
    skbio_node_leaf_depths(ch, here, out)
  }
}

///|
/// Depth (accumulated length, self length included) of the deepest node
/// containing both leaves n1 and n2 — the path-merge LCA. Returns the
/// number of the two targets found in this subtree (0/1/2); `best[0]` is
/// set once, at the deepest matching node.
fn skbio_node_lca_depth(
  node : SkbioNode,
  acc : Double,
  n1 : String,
  n2 : String,
  best : Array[Double],
) -> Int32 {
  let here = acc + node.length
  if node.is_tip() {
    let mut cnt = 0
    match node.name {
      Some(s) => {
        if s == n1 {
          cnt = cnt + 1
        }
        if s == n2 {
          cnt = cnt + 1
        }
      }
      None => ()
    }
    return cnt
  }
  let mut cnt = 0
  for ch in node.children {
    cnt = cnt + skbio_node_lca_depth(ch, here, n1, n2, best)
  }
  if cnt == 2 && best[0] < 0.0 {
    best[0] = here
  }
  cnt
}

///|
/// All-pairs leaf-to-leaf path distances (`TreeNode.tip_tip_distances`):
/// d(u,v) = depth(u) + depth(v) − 2·depth(LCA(u,v)), where depth is the
/// accumulated branch length from the root. Returns `(leaf_names, matrix)`
/// — zero diagonal, symmetric. Duplicate leaf names collapse in the depth
/// map (teaching-grade: unique names assumed, as in scikit-bio).
pub fn SkbioNode::tip_tip_distances(
  self : SkbioNode,
) -> (Array[String], Array[Array[Double]]) {
  let leaves = self.tips()
  let n = leaves.length()
  let depths : Map[String, Double] = Map([])
  skbio_node_leaf_depths(self, 0.0, depths)
  let matrix : Array[Array[Double]] = Array(capacity=n)
  for i = 0; i < n; i = i + 1 {
    let row = Array::make(n, 0.0)
    for j = 0; j < n; j = j + 1 {
      if i != j {
        let best : Array[Double] = [-1.0]
        let _ = skbio_node_lca_depth(self, 0.0, leaves[i], leaves[j], best)
        let du = match depths.get(leaves[i]) {
          Some(d) => d
          None => 0.0
        }
        let dv = match depths.get(leaves[j]) {
          Some(d) => d
          None => 0.0
        }
        let dl = if best[0] < 0.0 { 0.0 } else { best[0] }
        row[j] = du + dv - 2.0 * dl
      }
    }
    matrix.push(row)
  }
  (leaves, matrix)
}

// ============================================================================
// 第 42 项：TreeNode 高级操作（ladderize / shear / compare_subsets）
// ============================================================================

///|
/// Subtree leaf count.
fn skbio_node_leaf_count(node : SkbioNode) -> Int32 {
  if node.is_tip() {
    return 1
  }
  let mut cnt = 0
  for ch in node.children {
    cnt = cnt + skbio_node_leaf_count(ch)
  }
  cnt
}

///|
/// String membership in an array（线性查找，小数组足够）.
fn skbio_tree_str_in(arr : Array[String], s : String) -> Bool {
  for x in arr {
    if x == s {
      return true
    }
  }
  false
}

///|
/// `TreeNode.ladderize` 对照（第 42 项）：递归 copy-on-write——每节点
/// children 先各自 ladderize（深层优先），再按子树叶数排序（`ascending~`
/// 默认 true = 少叶在前，scikit-bio ladderize(ascending=True) 对照；叶数
/// 相同保持原序——稳定排序）。
pub fn SkbioNode::ladderize(
  self : SkbioNode,
  ascending~ : Bool = true,
) -> SkbioNode {
  let new_children : Array[SkbioNode] = Array(capacity=0)
  for ch in self.children {
    new_children.push(ch.ladderize(ascending~))
  }
  let pairs : Array[(Int32, SkbioNode)] = Array(capacity=0)
  for ch in new_children {
    pairs.push((skbio_node_leaf_count(ch), ch))
  }
  let idx : Array[Int32] = Array(capacity=0)
  for i = 0; i < pairs.length(); i = i + 1 {
    idx.push(i)
  }
  idx.sort_by(fn(a, b) {
    let sa = pairs[a].0
    let sb = pairs[b].0
    let cmp = if sa < sb { -1 } else if sa > sb { 1 } else { 0 }
    if ascending {
      cmp
    } else {
      -cmp
    }
  })
  let sorted_ch : Array[SkbioNode] = Array(capacity=0)
  for i = 0; i < idx.length(); i = i + 1 {
    sorted_ch.push(pairs[idx[i]].1)
  }
  SkbioNode::new(self.name, self.length, sorted_ch)
}

///|
/// `TreeNode.shear` 对照（第 42 项）：keep only tips whose names are in
/// `keep`——叶名不在 keep → 剪除；内部节点 children 逐个 shear 后全空 →
/// 剪除。**教学级不折叠单子内部节点**（scikit-bio shear 同样保留骨架，
/// doc 声明）。全部 tips 被删 → None。
pub fn SkbioNode::shear(self : SkbioNode, keep : Array[String]) -> SkbioNode? {
  if self.is_tip() {
    match self.name {
      Some(nm) =>
        if skbio_tree_str_in(keep, nm) {
          return Some(self)
        } else {
          return None
        }
      None => return None
    }
  }
  let new_children : Array[SkbioNode] = Array(capacity=0)
  for ch in self.children {
    match ch.shear(keep) {
      Some(sub) => new_children.push(sub)
      None => ()
    }
  }
  if new_children.length() == 0 {
    return None
  }
  Some(SkbioNode::new(self.name, self.length, new_children))
}

///|
/// `TreeNode.compare_subsets` 对照（第 42 项）：单向 split 计数——self 的
/// splits 中不在 other 的数量（compare_rfd 的对称差为双向 2·count）。
/// Trees with different tip-name sets → −1（哨兵对齐 compare_rfd）。
pub fn SkbioNode::compare_subsets(
  self : SkbioNode,
  other : SkbioNode,
  rooted~ : Bool = false,
) -> Int32 {
  let s1 = skbio_tree_sorted_str(self.tips())
  let s2 = skbio_tree_sorted_str(other.tips())
  if s1.length() != s2.length() {
    return -1
  }
  for i = 0; i < s1.length(); i = i + 1 {
    if s1[i] != s2[i] {
      return -1
    }
  }
  let out1 : Map[String, Bool] = Map([])
  let out2 : Map[String, Bool] = Map([])
  let _ = skbio_node_splits(self, true, rooted, s1, out1)
  let _ = skbio_node_splits(other, true, rooted, s1, out2)
  let mut missing = 0
  for (k, _) in out1 {
    if out2.get(k) is None {
      missing = missing + 1
    }
  }
  missing
}
