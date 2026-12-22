///|
/// CellPhoneDB 教学版对照测试 — 官方语义手算锚点固化
/// （官方 cpdb_statistical_analysis_helper.py 语义：cluster mean 含零
/// 均值、pair mean=(m_receptor+m_ligand)/2 任一端 0 则 0、低表达标志
/// positive 比例 < threshold → 1、pair 两端都高表达 → 参与置换、
/// p = shuffled 严格大于次数/iterations、significant 过滤
/// min_significant_mean、rank = 显著数/总列数 round3）

///|
/// 均值表与 p 值端点手算锚：3 cluster × 2 genes × 1 interaction。
/// cluster means：G1@A=3、G1@B=0、G1@C=4/3；G2@A=0、G2@B=3、G2@C=2。
/// pair mean（receptor=G1、ligand=G2）：A|A=0、A|B=(3+3)/2=3、
/// A|C=(3+2)/2=5/2、B|*=0（G1@B=0）、C|A=0、C|B=(4/3+3)/2=13/6、
/// C|C=(4/3+2)/2=5/3。
/// 低表达标志（threshold=0.1）：G1@A 2/2→0、G1@B 0/1→1、G1@C 2/3→0；
/// G2@A 0/2→1、G2@B 1/1→0、G2@C 1/3→0。pair 过阈=两端都高：
/// A|B、A|C、C|B、C|C 过阈（→置换 p ∈ [0,1]），其余 5 格 pair 不过阈
/// 或 mean=0 → p=1.0 精确（官方 build_percent_result 端点分支）。
test "cellphonedb_means_and_pvalue_endpoints" {
  let res = @src.cellphonedb_statistical_analysis(
    ["G1", "G2"],
    [[2.0, 4.0, 0.0, 1.0, 3.0, 0.0], [0.0, 0.0, 3.0, 0.0, 0.0, 6.0]],
    ["A", "A", "B", "C", "C", "C"],
    [@src.CpdbInteraction::{ receptor: "G1", ligand: "G2", }],
    threshold=0.1,
    iterations=3,
  )
  assert_eq(res.interacting_pairs, ["G1_G2"])
  assert_eq(res.cluster_pairs, [
    "A|A", "A|B", "A|C", "B|A", "B|B", "B|C", "C|A", "C|B", "C|C",
  ])
  // 均值表 9 格手算锚
  let m = res.means[0]
  assert_true(m[0] == 0.0)
  assert_true(m[1] == 3.0)
  assert_true(m[2] == 2.5)
  assert_true(m[3] == 0.0)
  assert_true(m[4] == 0.0)
  assert_true(m[5] == 0.0)
  assert_true(m[6] == 0.0)
  assert_true((m[7] - 13.0 / 6.0).abs() < 1.0e-12)
  assert_true((m[8] - 5.0 / 3.0).abs() < 1.0e-12)
  // p 值端点：不过阈或 mean=0 的 5 格 → 1.0 精确
  let pv = res.pvalues[0]
  assert_true(pv[0] == 1.0)
  assert_true(pv[3] == 1.0)
  assert_true(pv[4] == 1.0)
  assert_true(pv[5] == 1.0)
  assert_true(pv[6] == 1.0)
  // 过阈的 4 格走置换检验：p ∈ [0,1]
  for q in [1, 2, 7, 8] {
    assert_true(pv[q] >= 0.0 && pv[q] <= 1.0)
  }
}

///|
/// 低表达端点：threshold=0.5 时 G1@A positive 比例 1/4=0.25 < 0.5 → 低
/// 表达（官方 counts_percent 严格小于）→ pair A|B 不过阈 → p=1.0，尽管
/// mean=(25+8)/2=16.5 > 0（官方 percent=0 分支）。全部格 p=1 →
/// significant 全空 → rank=0 → 1+max_rank=1（官方 call 层语义）。
test "cellphonedb_low_expression_pair_pvalue_one" {
  let res = @src.cellphonedb_statistical_analysis(
    ["G1", "G2"],
    [[100.0, 0.0, 0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 0.0, 8.0, 8.0]],
    ["A", "A", "A", "A", "B", "B"],
    [@src.CpdbInteraction::{ receptor: "G1", ligand: "G2", }],
    threshold=0.5,
    iterations=5,
  )
  let m = res.means[0]
  assert_true(m[0] == 0.0)
  assert_true(m[1] == 16.5)
  assert_true(m[2] == 0.0)
  assert_true(m[3] == 0.0)
  let pv = res.pvalues[0]
  assert_true(pv[0] == 1.0)
  assert_true(pv[1] == 1.0)
  assert_true(pv[2] == 1.0)
  assert_true(pv[3] == 1.0)
  for s in res.significant_means[0] {
    assert_true(s == 0.0)
  }
  for r in res.ranks {
    assert_true(r == 1.0)
  }
}

///|
/// 单 cluster 退化：全同标签下 shuffle 打乱后标签不变 → 每轮置换均值
/// 恒等于 real mean → 严格大于计数 0 → p=0.0 精确（数学结构端点，与
/// seed 无关）；全格显著 → rank=1。
test "cellphonedb_single_cluster_shuffle_invariant" {
  let res = @src.cellphonedb_statistical_analysis(
    ["G1"],
    [[1.0, 2.0, 3.0, 4.0]],
    ["A", "A", "A", "A"],
    [@src.CpdbInteraction::{ receptor: "G1", ligand: "G1", }],
    iterations=5,
  )
  assert_eq(res.cluster_pairs, ["A|A"])
  assert_true(res.means[0][0] == 2.5)
  assert_true(res.pvalues[0][0] == 0.0)
  assert_true(res.significant_means[0][0] == 2.5)
  assert_true(res.ranks[0] == 1.0)
}

///|
/// 置换上限结构锚：G1 只在 cluster A 高（两 cell 均 10）、G2 只在
/// cluster B 高（单 cell 8）→ real mean (A|B)=(10+8)/2=9；任一 shuffle
/// 后 G1@A' ≤ 10（取等需 A' 恰为原两 A cell）且 G2@B' ≤ 8（取等需
/// B' 恰为原 B cell）→ shuffled mean ≤ 9 = real → 严格大于恒 0 次
/// → p=0.0 精确（与 seed 无关）；rank = 1/9 → 0.111（round 3），
/// 其余 8 格 mean=0 → p=1 → significant 只保留 (A|B)。
test "cellphonedb_permutation_upper_bound_p_zero" {
  let res = @src.cellphonedb_statistical_analysis(
    ["G1", "G2"],
    [[10.0, 10.0, 0.0, 0.0], [0.0, 0.0, 8.0, 0.0]],
    ["A", "A", "B", "C"],
    [@src.CpdbInteraction::{ receptor: "G1", ligand: "G2", }],
    iterations=50,
  )
  assert_eq(res.cluster_pairs.length(), 9)
  let q_ab = 1 // "A|B"
  assert_true(res.means[0][q_ab] == 9.0)
  assert_true(res.pvalues[0][q_ab] == 0.0)
  assert_true(res.significant_means[0][q_ab] == 9.0)
  assert_true((res.ranks[0] - 0.111).abs() < 1.0e-12)
  for q = 0; q < 9; q = q + 1 {
    if q != q_ab {
      assert_true(res.pvalues[0][q] == 1.0)
      assert_true(res.significant_means[0][q] == 0.0)
    }
  }
}
