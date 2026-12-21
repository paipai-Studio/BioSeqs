///|
/// Tests for the scikit-bio tree + UniFrac port. Expected values are the exact
/// doctest outputs from scikit-bio 0.7.3 `diversity/beta/_unifrac.py`.

///|
test "skbio_tree_read_and_tips" {
  let tree = @src.skbio_tree_read("(a:1,b:2);")
  assert_false(tree.is_tip())
  assert_eq(tree.children.length(), 2)
  assert_true(tree.children[0].is_tip())
  assert_true(tree.children[1].is_tip())
  assert_eq(tree.tips().length(), 2)
  assert_eq(tree.tips()[0], "a")
  assert_eq(tree.tips()[1], "b")
}

///|
test "skbio_unifrac" {
  let tree = @src.skbio_tree_read(
    "(((((U1:0.5,U2:0.5):0.5,U3:1.0):1.0):0.0," +
    "(U4:0.75,(U5:0.5,((U6:0.33,U7:0.62):0.5,U8:0.5):0.5):0.5):1.25):0.0)root;",
  )
  let taxa = ["U1", "U2", "U3", "U4", "U5", "U6", "U7", "U8"]
  let u = [1.0, 0.0, 0.0, 4.0, 1.0, 2.0, 3.0, 0.0]
  let v = [0.0, 1.0, 1.0, 6.0, 0.0, 1.0, 0.0, 0.0]
  // doctest: uu = 0.37, wu = 1.54
  let uu = @src.skbio_unweighted_unifrac(u, v, taxa, tree)
  assert_true(@moonbit.assert_num_close(uu, 0.37, 0.005))
  let wu = @src.skbio_weighted_unifrac(u, v, taxa, tree)
  assert_true(@moonbit.assert_num_close(wu, 1.54, 0.005))
  // identical samples -> distance 0
  let z = @src.skbio_unweighted_unifrac(u, u, taxa, tree)
  assert_true(@moonbit.assert_num_close(z, 0.0, 1.0e-12))
}

// ============================================================
// faith_pd
// ============================================================

///|
test "skbio_faith_pd" {
  // root(0) → node1(1.0) → [A(0.5), B(0.5)] + C(2.0)
  let a = @src.SkbioNode::new(Some("A"), 0.5, [])
  let b = @src.SkbioNode::new(Some("B"), 0.5, [])
  let node1 = @src.SkbioNode::new(None, 1.0, [a, b])
  let c = @src.SkbioNode::new(Some("C"), 2.0, [])
  let root = @src.SkbioNode::new(None, 0.0, [node1, c])
  // A、C observed，B 未 observed → PD = A(0.5) + node1(1.0) + C(2.0) = 3.5
  let pd = @src.skbio_faith_pd([1.0, 0.0, 1.0], ["A", "B", "C"], root)
  assert_true(@moonbit.assert_num_close(pd, 3.5, 1.0e-9))
}

// ============================================================
// weighted UniFrac normalized (第 22 项)
// ============================================================

///|
test "skbio_weighted_unifrac_normalized_anchor" {
  // 手算锚点: tree (a:1,b:2); u=[10,0] v=[5,5]
  //   分支 a: len 1, pu=1.0 pv=0.5 → W 0.5, min 0.5
  //   分支 b: len 2, pu=0.0 pv=0.5 → W 1.0, min 0.0
  //   W = 1.5, D = 0.5 → normalized = 3.0; unnormalized = 1.5
  let tree = @src.skbio_tree_read("(a:1,b:2);")
  let u = [10.0, 0.0]
  let v = [5.0, 5.0]
  let wu = @src.skbio_weighted_unifrac(u, v, ["a", "b"], tree)
  assert_true(@moonbit.assert_num_close(wu, 1.5, 1.0e-9))
  let wun = @src.skbio_weighted_unifrac(u, v, ["a", "b"], tree, normalized=true)
  assert_true(@moonbit.assert_num_close(wun, 3.0, 1.0e-9))
}

///|
test "skbio_weighted_unifrac_norm_properties" {
  let tree = @src.skbio_tree_read(
    "(((((U1:0.5,U2:0.5):0.5,U3:1.0):1.0):0.0," +
    "(U4:0.75,(U5:0.5,((U6:0.33,U7:0.62):0.5,U8:0.5):0.5):0.5):1.25):0.0)root;",
  )
  let taxa = ["U1", "U2", "U3", "U4", "U5", "U6", "U7", "U8"]
  let u = [1.0, 0.0, 0.0, 4.0, 1.0, 2.0, 3.0, 0.0]
  let v = [0.0, 1.0, 1.0, 6.0, 0.0, 1.0, 0.0, 0.0]
  let wun = @src.skbio_weighted_unifrac(u, v, taxa, tree, normalized=true)
  // 对称性: 交换 u/v 不变
  let wun_sw = @src.skbio_weighted_unifrac(v, u, taxa, tree, normalized=true)
  assert_true(@moonbit.assert_num_close(wun, wun_sw, 1.0e-9))
  // 相同样本 → 0
  let same = @src.skbio_weighted_unifrac(u, u, taxa, tree, normalized=true)
  assert_true(@moonbit.assert_num_close(same, 0.0, 1.0e-12))
  // 默认参数行为不变 (normalized=false → 与原实现一致)
  let plain = @src.skbio_weighted_unifrac(u, v, taxa, tree)
  assert_true(@moonbit.assert_num_close(plain, 1.54, 0.005))
  // normalized 版本为 plain 除以 D (D>0), 且两者同号
  assert_true(wun > 0.0 && plain > 0.0)
}

///|
test "skbio_weighted_unifrac_norm_nan" {
  // 无共享分支: (a:1,b:1); u 全在 a, v 全在 b → D = 0 → NaN
  let tree = @src.skbio_tree_read("(a:1,b:1);")
  let r = @src.skbio_weighted_unifrac(
    [10.0, 0.0],
    [0.0, 10.0],
    ["a", "b"],
    tree,
    normalized=true,
  )
  assert_true(r.is_nan())
  // unnormalized 版仍为有限值
  let plain = @src.skbio_weighted_unifrac(
    [10.0, 0.0],
    [0.0, 10.0],
    ["a", "b"],
    tree,
  )
  assert_false(plain.is_nan())
}

// ============================================================
// 第 24 项：Robinson-Foulds 距离与 tip-tip 距离矩阵
// ============================================================

///|
test "skbio_rf_distance_anchors" {
  let t1 = @src.skbio_tree_read("((a,b),(c,d));")
  let t2 = @src.skbio_tree_read("((a,c),(b,d));")
  // unrooted 经典 RF：非平凡分裂 {ab|cd} vs {ac|bd} → 对称差 2
  assert_eq(t1.compare_rfd(t2), 2)
  // rooted：全部内部分裂 {ab},{cd} vs {ac},{bd} → 对称差 4
  assert_eq(t1.compare_rfd(t2, rooted=true), 4)
  // 同树 → 0
  assert_eq(t1.compare_rfd(t1), 0)
  assert_eq(t1.compare_rfd(t1, rooted=true), 0)
  // 叶集不等 → 哨兵 -1
  let t3 = @src.skbio_tree_read("((a,b),(c,e));")
  assert_eq(t1.compare_rfd(t3), -1)
  // n=3：全分裂平凡 → unrooted 0；rooted {ab} vs {bc} → 2
  let t4 = @src.skbio_tree_read("((a,b),c);")
  let t5 = @src.skbio_tree_read("(a,(b,c));")
  assert_eq(t4.compare_rfd(t5), 0)
  assert_eq(t4.compare_rfd(t5, rooted=true), 2)
  // 对称性
  assert_eq(t2.compare_rfd(t1), t1.compare_rfd(t2))
}

///|
test "skbio_tip_tip_distances_anchors" {
  // (a:1,b:2) → a-b 路径 1+2=3
  let t1 = @src.skbio_tree_read("(a:1,b:2);")
  let (names, m1) = t1.tip_tip_distances()
  assert_eq(names.length(), 2)
  assert_true(@moonbit.assert_num_close(m1[0][1], 3.0, 1.0e-9))
  assert_true(@moonbit.assert_num_close(m1[1][0], 3.0, 1.0e-9))
  // 对角 0
  for i = 0; i < 2; i = i + 1 {
    assert_true(@moonbit.assert_num_close(m1[i][i], 0.0, 1.0e-12))
  }
  // 三层树：(a:1,b:2):0.5,c:3 → a-c = 1+0.5+3 = 4.5; b-c = 2+0.5+3 = 5.5
  let t2 = @src.skbio_tree_read("((a:1,b:2):0.5,c:3);")
  let (names2, m2) = t2.tip_tip_distances()
  assert_eq(names2.length(), 3)
  let mut ia = 0
  let mut ib = 0
  let mut ic = 0
  for i = 0; i < 3; i = i + 1 {
    match names2[i] {
      "a" => ia = i
      "b" => ib = i
      "c" => ic = i
      _ => ()
    }
  }
  assert_true(@moonbit.assert_num_close(m2[ia][ib], 3.0, 1.0e-9))
  assert_true(@moonbit.assert_num_close(m2[ia][ic], 4.5, 1.0e-9))
  assert_true(@moonbit.assert_num_close(m2[ib][ic], 5.5, 1.0e-9))
  // 对称性
  assert_true(@moonbit.assert_num_close(m2[ia][ic], m2[ic][ia], 1.0e-9))
  // doctest 8-taxa 树：矩阵尺寸 + 对角全 0
  let t3 = @src.skbio_tree_read(
    "(((((U1:0.5,U2:0.5):0.5,U3:1.0):1.0):0.0," +
    "(U4:0.75,(U5:0.5,((U6:0.33,U7:0.62):0.5,U8:0.5):0.5):0.5):1.25):0.0)root;",
  )
  let (names3, m3) = t3.tip_tip_distances()
  assert_eq(names3.length(), 8)
  for i = 0; i < 8; i = i + 1 {
    assert_true(@moonbit.assert_num_close(m3[i][i], 0.0, 1.0e-12))
  }
}

// ============================================================
// 第 42 项：TreeNode 高级操作（ladderize / shear / compare_subsets）
// ============================================================

///|
test "skbio_ladderize_ascending" {
  // ((a,b),c) ascending：internal 2 叶 > c 1 叶 → 升序 [c, (a,b)]
  // children[0] 是 tip c（少叶在前）
  let t = @src.skbio_tree_read("((a,b),c);")
  let out = t.ladderize()
  assert_eq(out.children.length(), 2)
  assert_true(out.children[0].is_tip())
  assert_true(out.children[0].name.unwrap() == "c")
  assert_true(out.children[1].is_tip() is false)
}

///|
test "skbio_ladderize_descending" {
  // descending：多叶在前 → children[0] 是 internal (a,b)
  let t = @src.skbio_tree_read("((a,b),c);")
  let out = t.ladderize(ascending=false)
  assert_true(out.children[0].is_tip() is false)
  assert_true(out.children[1].is_tip())
}

///|
test "skbio_ladderize_deep_and_stable" {
  // 嵌套：root [internal((a,b),c) 3叶, d 1叶] → 升序 [d, internal]；
  // internal 内部 [(a,b) 2叶, c 1叶] → 升序 [c, (a,b)]（深层递归）
  let t = @src.skbio_tree_read("((a,b),c),d);")
  let out = t.ladderize()
  // 深层：root children 升序 [d(1叶), internal(3叶)]
  assert_true(out.children[0].is_tip())
  assert_true(out.children[0].name.unwrap() == "d")
  let internal = out.children[1]
  assert_true(internal.is_tip() is false)
  // internal 内部升序 [c(1叶), (a,b)(2叶)]
  assert_true(internal.children[0].name.unwrap() == "c")
  assert_true(internal.children[1].is_tip() is false)
  // 深层稳定：两 tip 叶数相同 → 保持原序（x 先 y 后）
  let t2 = @src.skbio_tree_read("(x,y);")
  let out2 = t2.ladderize()
  assert_true(out2.children[0].name.unwrap() == "x")
  assert_true(out2.children[1].name.unwrap() == "y")
}

///|
test "skbio_shear_partial" {
  // ((a,b),c) keep [a]：b 剪、c 剪、a 保留——单子内部节点不折叠
  // （教学级：scikit-bio shear 同样保留骨架）
  let t = @src.skbio_tree_read("((a,b),c);")
  let sheared = t.shear(["a"]).unwrap()
  assert_eq(sheared.children.length(), 1)
  let internal = sheared.children[0]
  assert_true(internal.is_tip() is false)
  assert_eq(internal.children.length(), 1)
  assert_eq(internal.children[0].name.unwrap(), "a")
}

///|
test "skbio_shear_none_and_full" {
  // 全部 tips 被删 → None；全部保留 → 原树等价
  let t = @src.skbio_tree_read("((a,b),c);")
  assert_true(t.shear(["x"]) is None)
  let full = t.shear(["a", "b", "c"]).unwrap()
  assert_eq(full.children.length(), 2)
}

///|
test "skbio_compare_subsets_anchors" {
  // unrooted：((a,b),(c,d)) vs ((a,c),(b,d))——S1={ab} S2={ac}（规范化
  // 后各 1 个非平凡 split）→ 单向 1（rfd 对称差 2 = 2×1）
  let t1 = @src.skbio_tree_read("((a,b),(c,d));")
  let t2 = @src.skbio_tree_read("((a,c),(b,d));")
  assert_eq(t1.compare_subsets(t2), 1)
  // rooted：{ab},{cd} vs {ac},{bd} → 单向 2（rfd rooted 4 = 2+2）
  assert_eq(t1.compare_subsets(t2, rooted=true), 2)
  // 同树 → 0
  assert_eq(t1.compare_subsets(t1), 0)
  // 叶集不等 → -1 哨兵
  let t3 = @src.skbio_tree_read("((a,b),(c,e));")
  assert_eq(t1.compare_subsets(t3), -1)
}

///|
/// Generalized UniFrac 手算锚（biocore/unifrac SSU C++ `_generalized_unifrac_task`
/// 语义）：树 ((A:0.5,B:0.5):0.5,(C:1.0,D:1.0):1.0)root、u=[1,0,1,0]（total 2）、
/// v=[0,1,1,1]（total 3）。六个非 root 分支的 p_u/p_v/len：
///   A  : 0.5  / 0    / 0.5   B  : 0    / 1/3  / 0.5
///   AB : 0.5  / 1/3  / 0.5   C  : 1/2  / 1/3  / 1.0
///   D  : 0    / 1/3  / 1.0   CD : 1/2  / 2/3  / 1.0
/// 分子 = Σ len·(p_u+p_v)^α·|Δ|/(p_u+p_v)、分母 = Σ len·(p_u+p_v)^α（sum>0）：
///   α=0.5: 分子 1.64774300、分母 3.66900761 → 0.44909772
///   α=1  : 分子 Σ len·|Δ| = 1.16666667、分母 Σ len·(p_u+p_v) = 3.16666667
///          → 0.36842105（= SSU weighted-normalized；其分子即加权未归一
///          UniFrac W = 1.16666667）
///   α=0  : 分子 2.44285714、分母 4.5 → 0.54285714（α=0 只在比例二值化时
///          近似 unweighted UniFrac = 0.44444444，官方 docstring 声明一致）
test "skbio_generalized_unifrac_official" {
  let tree = @src.skbio_tree_read("((A:0.5,B:0.5):0.5,(C:1.0,D:1.0):1.0)root;")
  let taxa = ["A", "B", "C", "D"]
  let u = [1.0, 0.0, 1.0, 0.0]
  let v = [0.0, 1.0, 1.0, 1.0]
  let d05 = @src.skbio_generalized_unifrac(u, v, taxa, tree, alpha=0.5)
  assert_true(@moonbit.assert_num_close(d05, 0.44909772, 1.0e-8))
  let d1 = @src.skbio_generalized_unifrac(u, v, taxa, tree, alpha=1.0)
  assert_true(@moonbit.assert_num_close(d1, 0.36842105, 1.0e-8))
  let d0 = @src.skbio_generalized_unifrac(u, v, taxa, tree, alpha=0.0)
  assert_true(@moonbit.assert_num_close(d0, 0.54285714, 1.0e-8))
  // α=1 分子恒等式：d×分母 = Σ len·|Δ| = 加权未归一 UniFrac
  let wu = @src.skbio_weighted_unifrac(u, v, taxa, tree)
  assert_true(@moonbit.assert_num_close(wu, 1.16666667, 1.0e-8))
  // 相同样本 → 分子分母同为 0 → 距离 0（identical → 分母 0 走 0.0 兜底）
  let z = @src.skbio_generalized_unifrac(u, u, taxa, tree, alpha=0.5)
  assert_true(@moonbit.assert_num_close(z, 0.0, 1.0e-12))
}
