// ===========================================================================
// cobra3_design_test.mbt — gapfill / minimal_medium / 包络 / MCS / 采样 / FastCC
// ===========================================================================

///|
fn cobra3_gap_base() -> @src.Cobra3Model {
  let mut m = @src.cobra3_model_new("gapbase")
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("EX_A", [("A", -1.0)], -10.0, 1000.0, ""),
  )
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("R2", [("B", -1.0)], 0.0, 1000.0, ""),
  )
  m = @src.cobra3_model_set_objective(m, "R2", 1.0)
  m
}

///|
test "cobra3 design gapfill restores growth" {
  let base = cobra3_gap_base()
  assert_true(@src.cobra3_model_optimize(base).objective_value.abs() < 1.0e-9)
  let mut universal = @src.cobra3_model_new("universal")
  universal = @src.cobra3_model_add_reaction(
    universal,
    cobra3_make_rxn("R1", [("A", -1.0), ("B", 1.0)], 0.0, 1000.0, ""),
  )
  let res = @src.cobra3_gapfill(base, universal, lower_bound=0.05)
  assert_true(res.status is @src.Cobra3Status::Optimal)
  assert_eq(res.added_reactions.length(), 1)
  assert_eq(res.added_reactions[0], "R1")
  assert_true(res.objective_value >= 0.05 - 1.0e-6)
}

///|
test "cobra3 design minimal medium" {
  let m = cobra3_toy()
  let res = @src.cobra3_minimal_medium(m, min_growth=5.0, max_import=10.0)
  assert_true(res.status is @src.Cobra3Status::Optimal)
  assert_eq(res.n_components, 1)
  assert_true(res.medium["EX_A"] > 1.0e-9)
  assert_true(res.medium["EX_A"] <= 10.0 + 1.0e-9)
  assert_true(res.objective_value >= 5.0 - 1.0e-6)
}

///|
test "cobra3 design production envelope" {
  let m = cobra3_toy()
  let env = @src.cobra3_production_envelope(m, "R2", points=3)
  assert_eq(env.length(), 3)
  let mid = env[1]
  assert_true((mid.target_flux - 5.0).abs() < 1.0e-6)
  assert_true((mid.objective_max - 5.0).abs() < 1.0e-6)
}

///|
test "cobra3 design minimal cut sets" {
  let m = cobra3_toy()
  let mcs = @src.cobra3_minimal_cut_sets(m, threshold=0.01)
  assert_true(mcs.length() > 0)
  assert_true(mcs[0].size == 1)
}

///|
test "cobra3 design minimal cut sets includes disjoint pairs" {
  let mut m = @src.cobra3_model_new("mcs")
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("EX_A", [("A", -1.0)], -20.0, 1000.0, ""),
  )
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("R1", [("A", -1.0), ("B", 1.0)], 0.0, 1000.0, ""),
  )
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("R2", [("A", -1.0), ("B", 1.0)], 0.0, 1000.0, ""),
  )
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("R3", [("A", -1.0), ("C", 1.0)], 0.0, 1000.0, ""),
  )
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("BIO", [("B", -1.0), ("C", -1.0)], 0.0, 1000.0, ""),
  )
  m = @src.cobra3_model_set_objective(m, "BIO", 1.0)
  let mcs = @src.cobra3_minimal_cut_sets(m, threshold=0.01)
  let mut has_r3 = false
  let mut has_pair = false
  for s in mcs {
    if s.size == 1 && s.reaction_ids[0] == "R3" {
      has_r3 = true
    }
    if s.size == 2 &&
      s.reaction_ids.contains("R1") &&
      s.reaction_ids.contains("R2") {
      has_pair = true
    }
  }
  assert_true(has_r3)
  assert_true(has_pair)
  // 含单割集元素的双组合不是极小割集
  for s in mcs {
    if s.size == 2 {
      assert_true(!s.reaction_ids.contains("R3"))
    }
  }
}

///|
test "cobra3 design minimal cut sets supports triple knockouts" {
  let mut m = @src.cobra3_model_new("mcs3")
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("EX_A", [("A", -1.0)], -20.0, 1000.0, ""),
  )
  for id in ["P1", "P2", "P3"] {
    m = @src.cobra3_model_add_reaction(
      m,
      cobra3_make_rxn(id, [("A", -1.0), ("P", 1.0)], 0.0, 1000.0, ""),
    )
  }
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("BIO", [("P", -1.0)], 0.0, 1000.0, ""),
  )
  m = @src.cobra3_model_set_objective(m, "BIO", 1.0)
  // 任意两个产 P 反应被敲除后仍有通路，生长不降，故 size<=2 找不到该割集
  let two = @src.cobra3_minimal_cut_sets(m, threshold=0.01, max_size=2)
  for s in two {
    assert_true(s.size <= 2)
  }
  let three = @src.cobra3_minimal_cut_sets(m, threshold=0.01, max_size=3)
  let mut has_triple = false
  for s in three {
    if s.size == 3 &&
      s.reaction_ids.contains("P1") &&
      s.reaction_ids.contains("P2") &&
      s.reaction_ids.contains("P3") {
      has_triple = true
    }
  }
  assert_true(has_triple)
  // max_candidates 限流：只允许测试一个组合
  let capped = @src.cobra3_minimal_cut_sets(
    m,
    threshold=0.01,
    max_size=3,
    max_candidates=1,
  )
  assert_true(capped.length() <= 1)
}

///|
test "cobra3 design minimal cut sets honors exclude" {
  let mut m = @src.cobra3_model_new("mcs_exclude")
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("EX_A", [("A", -1.0)], -20.0, 1000.0, ""),
  )
  for id in ["P1", "P2", "P3"] {
    m = @src.cobra3_model_add_reaction(
      m,
      cobra3_make_rxn(id, [("A", -1.0), ("P", 1.0)], 0.0, 1000.0, ""),
    )
  }
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("BIO", [("P", -1.0)], 0.0, 1000.0, ""),
  )
  m = @src.cobra3_model_set_objective(m, "BIO", 1.0)
  let all = @src.cobra3_minimal_cut_sets(m, threshold=0.01, max_size=3)
  let mut all_has_ex_a = false
  for s in all {
    if s.reaction_ids.contains("EX_A") {
      all_has_ex_a = true
    }
  }
  assert_true(all_has_ex_a)
  let mcs = @src.cobra3_minimal_cut_sets(m, threshold=0.01, max_size=3, exclude=[
    "EX_A",
  ])
  let mut has_bio = false
  let mut has_triple = false
  for s in mcs {
    assert_true(!s.reaction_ids.contains("EX_A"))
    if s.size == 1 && s.reaction_ids[0] == "BIO" {
      has_bio = true
    }
    if s.size == 3 &&
      s.reaction_ids.contains("P1") &&
      s.reaction_ids.contains("P2") &&
      s.reaction_ids.contains("P3") {
      has_triple = true
    }
  }
  assert_true(has_bio)
  assert_true(has_triple)
}

///|
test "cobra3 design minimal cut sets milp finds triple cut" {
  let mut m = @src.cobra3_model_new("mcs_milp3")
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("EX_A", [("A", -1.0)], -20.0, 1000.0, ""),
  )
  for id in ["P1", "P2", "P3"] {
    m = @src.cobra3_model_add_reaction(
      m,
      cobra3_make_rxn(id, [("A", -1.0), ("P", 1.0)], 0.0, 1000.0, ""),
    )
  }
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("BIO", [("P", -1.0)], 0.0, 1000.0, ""),
  )
  m = @src.cobra3_model_set_objective(m, "BIO", 1.0)
  // 单层 MILP 若把"存在低目标通量"写错，会被零通量平凡满足而返回空；
  // 这里排除 BIO/EX_A 后唯一最小割集必须同时敲掉三条并行通路。
  let mcs = @src.cobra3_minimal_cut_sets_milp(m, threshold=0.01, exclude=[
    "BIO", "EX_A",
  ])
  assert_eq(mcs.length(), 1)
  assert_eq(mcs[0].size, 3)
  assert_true(mcs[0].reaction_ids.contains("P1"))
  assert_true(mcs[0].reaction_ids.contains("P2"))
  assert_true(mcs[0].reaction_ids.contains("P3"))
  assert_true(mcs[0].growth <= 0.01 + 1.0e-6)
}

///|
test "cobra3 design minimal cut sets milp enumerates all minimal cuts" {
  let mut m = @src.cobra3_model_new("mcs_milp_all")
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("EX_A", [("A", -1.0)], -20.0, 1000.0, ""),
  )
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("R1", [("A", -1.0), ("B", 1.0)], 0.0, 1000.0, ""),
  )
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("R2", [("A", -1.0), ("B", 1.0)], 0.0, 1000.0, ""),
  )
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("R3", [("A", -1.0), ("C", 1.0)], 0.0, 1000.0, ""),
  )
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("BIO", [("B", -1.0), ("C", -1.0)], 0.0, 1000.0, ""),
  )
  m = @src.cobra3_model_set_objective(m, "BIO", 1.0)
  // 排除 EX_A/BIO 后恰有两个极小割集：单割集 {R3} 与双割集 {R1,R2}
  let mcs = @src.cobra3_minimal_cut_sets_milp(
    m,
    threshold=0.01,
    exclude=["EX_A", "BIO"],
    max_solutions=3,
  )
  assert_eq(mcs.length(), 2)
  let mut has_r3 = false
  let mut has_pair = false
  for s in mcs {
    if s.size == 1 && s.reaction_ids[0] == "R3" {
      has_r3 = true
    }
    if s.size == 2 &&
      s.reaction_ids.contains("R1") &&
      s.reaction_ids.contains("R2") {
      has_pair = true
    }
  }
  assert_true(has_r3)
  assert_true(has_pair)
}

///|
test "cobra3 design minimal cut sets treat infeasible knockout as cut" {
  let mut m = @src.cobra3_model_new("mcs_infeasible")
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("R1", [("A", 1.0)], 0.0, 10.0, ""),
  )
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("R2", [("A", -1.0), ("B", 1.0)], 2.0, 2.0, ""),
  )
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("BIO", [("B", -1.0)], 0.0, 1000.0, ""),
  )
  m = @src.cobra3_model_set_objective(m, "BIO", 1.0)
  assert_true(
    (@src.cobra3_model_optimize(m).objective_value - 2.0).abs() < 1.0e-6,
  )
  // R2 强制消耗 A（lb=2）；敲掉唯一 A 来源 R1 后模型不可行，
  // 此时"不可行"也应视为被阻断（COBRApy 里生长视为 0）。
  let mcs = @src.cobra3_minimal_cut_sets(m, threshold=0.01, max_size=1, exclude=[
    "R2", "BIO",
  ])
  assert_eq(mcs.length(), 1)
  assert_eq(mcs[0].reaction_ids[0], "R1")
  let mcs_milp = @src.cobra3_minimal_cut_sets_milp(m, threshold=0.01, exclude=[
    "R2", "BIO",
  ])
  assert_eq(mcs_milp.length(), 1)
  assert_eq(mcs_milp[0].reaction_ids[0], "R1")
}

///|
test "cobra3 design minimal cut sets milp returns empty when no cut needed" {
  let m = cobra3_toy()
  let mcs = @src.cobra3_minimal_cut_sets_milp(m, threshold=100.0)
  assert_eq(mcs.length(), 0)
}

///|
test "cobra3 design nullspace dimension" {
  let m = cobra3_toy()
  let basis = @src.cobra3_nullspace_basis(m)
  assert_eq(basis.length(), 1)
  let s = @src.cobra3_model_stoichiometric_matrix(m)
  // S * v = 0
  for i in 0..<s.length() {
    let mut sum = 0.0
    for j in 0..<s[i].length() {
      sum = sum + s[i][j] * basis[0][j]
    }
    assert_true(sum.abs() < 1.0e-9)
  }
}

///|
test "cobra3 design sampling respects steady state" {
  let m = cobra3_toy()
  let samples = @src.cobra3_sample(m, n_samples=12, seed=7, warmup=4)
  assert_eq(samples.length(), 12)
  let s = @src.cobra3_model_stoichiometric_matrix(m)
  for sample in samples {
    for i in 0..<s.length() {
      let mut sum = 0.0
      for j in 0..<s[i].length() {
        sum = sum + s[i][j] * sample[j]
      }
      assert_true(sum.abs() < 1.0e-6)
    }
    assert_true(sample[0] >= -10.0 - 1.0e-9)
    assert_true(sample[2] >= -1.0e-9)
  }
}

///|
test "cobra3 design sample flux statistics" {
  let m = cobra3_toy()
  let samples = @src.cobra3_sample(m, n_samples=20, seed=3, warmup=5)
  let dist = @src.cobra3_sample_flux(m, samples)
  assert_eq(dist.length(), 3)
  assert_true(dist[2].minimum >= -1.0e-9)
  assert_true(dist[2].maximum <= 10.0 + 1.0e-9)
  assert_true(dist[2].mean >= 0.0)
}

///|
test "cobra3 design sampling diagnostics" {
  let samples : Array[Double] = Array(capacity=50)
  for i in 0..<50 {
    samples.push((i * 7 % 11).to_double())
  }
  let diag = @src.cobra3_sampling_diagnostics(samples)
  assert_true(diag.r_hat > 0.0)
  assert_true(diag.effective_sample_size > 0.0)
}

///|
fn cobra3_test_rand_next(state : Int32) -> Int32 {
  let s = (state * 1103515245 + 12345) % 2147483647
  if s < 0 {
    -s
  } else {
    s
  }
}

///|
test "cobra3 design ess near n for iid samples" {
  let n = 2000
  let samples : Array[Double] = Array(capacity=n)
  let mut state = 7
  for _ in 0..<n {
    state = cobra3_test_rand_next(state)
    samples.push(state.to_double() / 2147483647.0)
  }
  let diag = @src.cobra3_sampling_diagnostics(samples)
  assert_true(diag.effective_sample_size > n.to_double() * 0.3)
  assert_true(diag.effective_sample_size <= n.to_double() + 1.0e-9)
  assert_true(diag.geweke_z.abs() < 5.0)
}

///|
test "cobra3 design ess small for autocorrelated samples" {
  let n = 2000
  let samples : Array[Double] = Array(capacity=n)
  let mut state = 11
  let mut x = 0.0
  for _ in 0..<n {
    state = cobra3_test_rand_next(state)
    let noise = state.to_double() / 2147483647.0 - 0.5
    x = 0.95 * x + noise
    samples.push(x)
  }
  let diag = @src.cobra3_sampling_diagnostics(samples)
  assert_true(diag.effective_sample_size < n.to_double() * 0.25)
  assert_true(diag.effective_sample_size >= 1.0)
}

///|
test "cobra3 design geweke detects mean drift" {
  let n = 1000
  let samples : Array[Double] = Array(capacity=n)
  let mut state = 3
  for i in 0..<n {
    state = cobra3_test_rand_next(state)
    let noise = (state.to_double() / 2147483647.0 - 0.5) * 0.2
    let base = if i < n / 10 { 0.0 } else { 5.0 }
    samples.push(base + noise)
  }
  let diag = @src.cobra3_sampling_diagnostics(samples)
  assert_true(diag.geweke_z.abs() > 5.0)
}

///|
test "cobra3 design sampling diagnostics chains" {
  let chains : Array[Array[Double]] = Array(capacity=4)
  for _ in 0..<4 {
    let xs : Array[Double] = Array(capacity=50)
    for i in 0..<50 {
      xs.push((i * 7 % 11).to_double())
    }
    chains.push(xs)
  }
  let same = @src.cobra3_sampling_diagnostics_chains(chains)
  assert_true(same.r_hat >= 1.0 - 1.0e-9)
  assert_true(same.r_hat < 1.0 + 1.0e-9)
  let shifted : Array[Array[Double]] = Array(capacity=2)
  let a : Array[Double] = Array(capacity=20)
  let b : Array[Double] = Array(capacity=20)
  for i in 0..<20 {
    a.push(i.to_double())
    b.push((i + 100).to_double())
  }
  shifted.push(a)
  shifted.push(b)
  let diff = @src.cobra3_sampling_diagnostics_chains(shifted)
  assert_true(diff.r_hat > 1.5)
}

///|
test "cobra3 design sample chains shape" {
  let m = cobra3_toy()
  let chains = @src.cobra3_sample_chains(m, n_chains=2, n_samples=10, warmup=5)
  assert_eq(chains.length(), 2)
  assert_eq(chains[0].length(), 10)
  assert_eq(chains[0][0].length(), 3)
}

///|
test "cobra3 design fastcc keeps viable reactions" {
  let m = cobra3_toy()
  let res = @src.cobra3_fastcc(m)
  assert_eq(res.removed_reactions.length(), 0)
  assert_eq(res.consistent_model.reactions.length(), 3)
}

///|
test "cobra3 design detect loops on linear chain" {
  let m = cobra3_toy()
  let loops = @src.cobra3_detect_loops(m)
  assert_eq(loops.length(), 0)
}

///|
test "cobra3 design loopless fba keeps growth" {
  let m = cobra3_toy()
  let res = @src.cobra3_loopless_fba(m)
  assert_true(res.status is @src.Cobra3Status::Optimal)
  assert_true((res.objective_value - 10.0).abs() < 1.0e-6)
}

///|
test "cobra3 design loopless fba removes internal cycle" {
  let mut m = @src.cobra3_model_new("cycle")
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("EX_A", [("A", -1.0)], -10.0, 1000.0, ""),
  )
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("R1", [("A", -1.0), ("B", 1.0)], 0.0, 1000.0, ""),
  )
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("R2", [("B", -1.0), ("A", 1.0)], 0.0, 1000.0, ""),
  )
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("BIO", [("B", -1.0)], 0.0, 1000.0, ""),
  )
  m = @src.cobra3_model_set_objective(m, "BIO", 1.0)
  let res = @src.cobra3_loopless_fba(m)
  assert_true(res.status is @src.Cobra3Status::Optimal)
  assert_true((res.objective_value - 10.0).abs() < 1.0e-5)
  let r2 = @src.cobra3_model_reaction_index(m, "R2")
  let r1 = @src.cobra3_model_reaction_index(m, "R1")
  assert_true(res.fluxes[r2].abs() < 1.0e-5)
  assert_true((res.fluxes[r1] - 10.0).abs() < 1.0e-5)
}

// ---- nullspace_fast_snp（official cobra.flux_analysis.nullspace_fast_snp）----

///|
test "cobra3 nullspace fast snp gaussian basis anchors" {
  // S=[[1,-1,0]]：零空间基 [[1,1,0],[0,0,1]]（2 自由列——RREF 手算）
  let s1 = [[1.0, -1.0, 0.0]]
  match @src.cobra_nullspace_fast_snp(s1) {
    Some(basis) => {
      assert_eq(basis.length(), 2)
      assert_eq(basis[0].length(), 3)
      assert_true(basis[0][0] == 1.0)
      assert_true(basis[0][1] == 1.0)
      assert_true(basis[0][2] == 0.0)
      assert_true(basis[1][0] == 0.0)
      assert_true(basis[1][1] == 0.0)
      assert_true(basis[1][2] == 1.0)
      // S·v ≈ 0 数学性质验证（双基向量）
      for v in basis {
        let mut sum = 0.0
        for j in 0..<s1[0].length() {
          sum = sum + s1[0][j] * v[j]
        }
        assert_true(sum.abs() < 1.0e-9)
      }
    }
    None => assert_true(false)
  }
}

///|
test "cobra3 nullspace fast snp rank one matrix" {
  // S=[[1,1],[1,1]]：rank 1 → 零空间基 [[-1,1]]
  let s2 = [[1.0, 1.0], [1.0, 1.0]]
  match @src.cobra_nullspace_fast_snp(s2) {
    Some(basis) => {
      assert_eq(basis.length(), 1)
      assert_true(basis[0][0] == -1.0)
      assert_true(basis[0][1] == 1.0)
      // S·v ≈ 0 验证
      for row in s2 {
        let mut sum = 0.0
        for j in 0..<row.length() {
          sum = sum + row[j] * basis[0][j]
        }
        assert_true(sum.abs() < 1.0e-9)
      }
    }
    None => assert_true(false)
  }
}

///|
test "cobra3 nullspace fast snp directions validation" {
  // directions 合法（2 列四形态）
  let s2 = [[1.0, 1.0], [1.0, 1.0]]
  match @src.cobra_nullspace_fast_snp(s2, directions=[(0, 1), (-1, 1)]) {
    Some(basis) => assert_eq(basis.length(), 1)
    None => assert_true(false)
  }
  // 非法方向值（1 不是 0/-1）→ None
  match @src.cobra_nullspace_fast_snp(s2, directions=[(1, 1), (0, 1)]) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  // directions 长度 ≠ S 列数 → None
  match @src.cobra_nullspace_fast_snp(s2, directions=[(0, 1)]) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  // 空矩阵 → None
  match @src.cobra_nullspace_fast_snp([]) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

// ---- spectra_cc（official cobra.flux_analysis.spectra_cc）--------------------

///|
/// spectra_cc 测试模型构造辅助：FbaReaction 六字段（pub(all) 跨包可构造）。
fn spec22_reaction(id : String, lb : Double, ub : Double) -> @src.FbaReaction {
  { id, name: id, lower_bound: lb, upper_bound: ub, objective: 0.0, genes: [], }
}

///|
test "cobra3 spectra cc removes blocked reactions" {
  // 4 代谢物 5 反应：R_ex_A → R1 → R2 → R_ex_C 链通；R3 是 D 孤儿（blocked）
  // cobra 计量约定：substrate 负/product 正（R1: A→B 应 A=-1, B=+1）
  let m = @src.FbaModel::{
    metabolites: ["A", "B", "C", "D"],
    reactions: [
      spec22_reaction("R_ex_A", 0.0, 10.0),
      spec22_reaction("R1", 0.0, 10.0),
      spec22_reaction("R2", 0.0, 10.0),
      spec22_reaction("R_ex_C", 0.0, 10.0),
      spec22_reaction("R3", 0.0, 10.0),
    ],
    stoichiometry: [
      [1.0, -1.0, 0.0, 0.0, 0.0],
      [0.0, 1.0, -1.0, 0.0, 0.0],
      [0.0, 0.0, 1.0, -1.0, 0.0],
      [0.0, 0.0, 0.0, 0.0, 1.0],
    ],
  }
  let out = @src.cobra_spectra_cc(m)
  // R3 blocked（D 无消耗者）→ consistent 子模型保留 4 反应
  assert_eq(out.reactions.length(), 4)
  assert_eq(out.reactions[0].id, "R_ex_A")
  assert_eq(out.reactions[1].id, "R1")
  assert_eq(out.reactions[2].id, "R2")
  assert_eq(out.reactions[3].id, "R_ex_C")
  // metabolites 全保留（官方 _subset_model 语义——孤立代谢物也保留）
  assert_eq(out.metabolites.length(), 4)
  // stoichiometry 列裁剪（5→4），D 行保留 [0,0,0,0]
  assert_eq(out.stoichiometry.length(), 4)
  assert_eq(out.stoichiometry[0].length(), 4)
  assert_true(out.stoichiometry[0][0] == 1.0)
  assert_true(out.stoichiometry[3][0] == 0.0)
  assert_true(out.stoichiometry[3][3] == 0.0)
  // 纯函数：原模型不变
  assert_eq(m.reactions.length(), 5)
}

///|
test "cobra3 spectra cc fully consistent model unchanged" {
  // R3 剔除后的 4 反应模型：全部 consistent → 返回同 reactions
  let m = @src.FbaModel::{
    metabolites: ["A", "B", "C", "D"],
    reactions: [
      spec22_reaction("R_ex_A", 0.0, 10.0),
      spec22_reaction("R1", 0.0, 10.0),
      spec22_reaction("R2", 0.0, 10.0),
      spec22_reaction("R_ex_C", 0.0, 10.0),
    ],
    stoichiometry: [
      [1.0, -1.0, 0.0, 0.0],
      [0.0, 1.0, -1.0, 0.0],
      [0.0, 0.0, 1.0, -1.0],
      [0.0, 0.0, 0.0, 0.0],
    ],
  }
  let out = @src.cobra_spectra_cc(m)
  assert_eq(out.reactions.length(), 4)
  assert_eq(out.reactions[0].id, "R_ex_A")
  assert_eq(out.reactions[3].id, "R_ex_C")
  assert_eq(out.stoichiometry[0].length(), 4)
}

///|
test "cobra3 spectra cc zero cutoff forwarded to blocked detection" {
  // zero_cutoff > 0 传递给 blocked 检测（官方 zero_cutoff=None→model.tolerance
  // 的 None 哨兵为 0.0）；默认 0.0 与显式正值路径均产出合法子模型
  let m = @src.FbaModel::{
    metabolites: ["A", "B", "C", "D"],
    reactions: [
      spec22_reaction("R_ex_A", 0.0, 10.0),
      spec22_reaction("R1", 0.0, 10.0),
      spec22_reaction("R2", 0.0, 10.0),
      spec22_reaction("R_ex_C", 0.0, 10.0),
      spec22_reaction("R3", 0.0, 10.0),
    ],
    stoichiometry: [
      [1.0, -1.0, 0.0, 0.0, 0.0],
      [0.0, 1.0, -1.0, 0.0, 0.0],
      [0.0, 0.0, 1.0, -1.0, 0.0],
      [0.0, 0.0, 0.0, 0.0, 1.0],
    ],
  }
  let out = @src.cobra_spectra_cc(m, zero_cutoff=1.0e-9)
  assert_eq(out.reactions.length(), 4)
  // tol/seed 记录不建模（官方随机权重 LP 教学级未建模）——默认参数调用即验证
  let out2 = @src.cobra_spectra_cc(m, tol=1.0e-3, seed=42)
  assert_eq(out2.reactions.length(), 4)
}

// ---- add_loopless（official cobra.flux_analysis.add_loopless）----------------

///|
/// add_loopless 循环模型构造辅助：R_ex_A + A→B→C→A 循环（R1/R2/R3）+ R_ex_C。
fn spec24_cycle_model() -> @src.FbaModel {
  @src.FbaModel::{
    metabolites: ["A", "B", "C"],
    reactions: [
      spec22_reaction("R_ex_A", 0.0, 10.0),
      spec22_reaction("R1", 0.0, 10.0),
      spec22_reaction("R2", 0.0, 10.0),
      spec22_reaction("R3", 0.0, 10.0),
      spec22_reaction("R_ex_C", 0.0, 10.0),
    ],
    stoichiometry: [
      [1.0, -1.0, 0.0, 1.0, 0.0],
      [0.0, 1.0, -1.0, 0.0, 0.0],
      [0.0, 0.0, 1.0, -1.0, -1.0],
    ],
  }
}

///|
test "cobra add loopless cycle model has nullspace basis" {
  // A→B→C→A 循环：零空间基 [1,1,1]（R1=R2=R3，dim 1）
  let m = spec24_cycle_model()
  match
    @src.cobra_add_loopless(m, method_name="original", reactions=[
      "R1", "R2", "R3",
    ]) {
    Some(plan) => {
      // R_ex_A/R_ex_C 是 boundary 不参与约束；R1/R2/R3 的零空间基
      assert_eq(plan.nullspace_ids.length(), 3)
      assert_eq(plan.basis.length(), 1)
      assert_eq(plan.basis[0].length(), 3)
      // 基向量分量等值（R1=R2=R3 循环关系）
      let v = plan.basis[0]
      assert_true(v[0].abs() == v[1].abs())
      assert_true(v[1].abs() == v[2].abs())
      assert_true(v[0].abs() > 1.0e-9)
      // 三反应都获得 indicator（非零基行）
      assert_eq(plan.constrained_ids.length(), 3)
      // 纯函数：原模型不变
      assert_eq(m.reactions.length(), 5)
    }
    None => assert_true(false)
  }
}

///|
test "cobra add loopless acyclic model empty basis" {
  // 无环链模型：R_ex_A → R1 → R2 → R_ex_C——零空间空（满列秩）
  let m = @src.FbaModel::{
    metabolites: ["A", "B", "C"],
    reactions: [
      spec22_reaction("R_ex_A", 0.0, 10.0),
      spec22_reaction("R1", 0.0, 10.0),
      spec22_reaction("R2", 0.0, 10.0),
      spec22_reaction("R_ex_C", 0.0, 10.0),
    ],
    stoichiometry: [
      [1.0, -1.0, 0.0, 0.0],
      [0.0, 1.0, -1.0, 0.0],
      [0.0, 0.0, 1.0, -1.0],
    ],
  }
  match
    @src.cobra_add_loopless(m, method_name="original", reactions=["R1", "R2"]) {
    Some(plan) => {
      // R1/R2 子矩阵满列秩 → 零空间空 → 无 indicator
      assert_eq(plan.basis.length(), 0)
      assert_eq(plan.constrained_ids.length(), 0)
    }
    None => assert_true(false)
  }
}

///|
test "cobra add loopless boundary exclusion and reactions narrowing" {
  // reactions 窄化到单反应 R1：子矩阵 [[-1],[1]] 满列秩 → 零空间空
  let m = spec24_cycle_model()
  match @src.cobra_add_loopless(m, method_name="original", reactions=["R1"]) {
    Some(plan) => {
      assert_eq(plan.nullspace_ids.length(), 1)
      assert_eq(plan.nullspace_ids[0], "R1")
      assert_eq(plan.basis.length(), 0)
    }
    None => assert_true(false)
  }
}

///|
test "cobra add loopless unsupported method returns none" {
  let m = spec24_cycle_model()
  // 官方 ValueError（unsupported method）→ None
  match @src.cobra_add_loopless(m, method_name="SGD") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

// ---- add_moma（official cobra.flux_analysis.add_moma）------------------------

///|
test "cobra add moma reference from fba solve" {
  // 链模型 R_ex_A → R1 → R2 → R_ex_C，R1 objective=1.0 → FBA 解全 10
  let m = @src.FbaModel::{
    metabolites: ["A", "B", "C"],
    reactions: [
      {
        id: "R_ex_A",
        name: "R_ex_A",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 0.0,
        genes: [],
      },
      {
        id: "R1",
        name: "R1",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 1.0,
        genes: [],
      },
      {
        id: "R2",
        name: "R2",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 0.0,
        genes: [],
      },
      {
        id: "R_ex_C",
        name: "R_ex_C",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 0.0,
        genes: [],
      },
    ],
    stoichiometry: [
      [1.0, -1.0, 0.0, 0.0],
      [0.0, 1.0, -1.0, 0.0],
      [0.0, 0.0, 1.0, -1.0],
    ],
  }
  match @src.cobra_add_moma(m) {
    Some(plan) => {
      // 官方 moma_old_objective = 原目标值（FBA max R1 = 10）
      assert_true(plan.old_objective == 10.0)
      assert_true(plan.linear)
      // reference fluxes：四反应全 10（链通 ub=10）
      assert_eq(plan.reference_fluxes.length(), 4)
      assert_eq(plan.reference_fluxes[0].0, "R_ex_A")
      assert_true(plan.reference_fluxes[0].1 == 10.0)
      assert_true(plan.reference_fluxes[1].1 == 10.0)
      assert_true(plan.reference_fluxes[3].1 == 10.0)
      // 纯函数：原模型不变
      assert_eq(m.reactions.length(), 4)
    }
    None => assert_true(false)
  }
}

///|
test "cobra add moma solution overrides fba values" {
  // 官方 solution 参数：提供条目覆盖 FBA 解（per reaction id）
  let m = @src.FbaModel::{
    metabolites: ["A", "B", "C"],
    reactions: [
      {
        id: "R_ex_A",
        name: "R_ex_A",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 0.0,
        genes: [],
      },
      {
        id: "R1",
        name: "R1",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 1.0,
        genes: [],
      },
      {
        id: "R2",
        name: "R2",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 0.0,
        genes: [],
      },
      {
        id: "R_ex_C",
        name: "R_ex_C",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 0.0,
        genes: [],
      },
    ],
    stoichiometry: [
      [1.0, -1.0, 0.0, 0.0],
      [0.0, 1.0, -1.0, 0.0],
      [0.0, 0.0, 1.0, -1.0],
    ],
  }
  match @src.cobra_add_moma(m, solution=[("R1", 5.0), ("R2", 5.0)]) {
    Some(plan) => {
      // 提供条目覆盖（R1=5, R2=5），未提供条目用 FBA 解（R_ex_A=10, R_ex_C=10）
      assert_true(plan.reference_fluxes[1].1 == 5.0)
      assert_true(plan.reference_fluxes[2].1 == 5.0)
      assert_true(plan.reference_fluxes[0].1 == 10.0)
      assert_true(plan.reference_fluxes[3].1 == 10.0)
      // old_objective 恒来自当前模型 FBA 解（教学级参数形态无 objective 字段）
      assert_true(plan.old_objective == 10.0)
    }
    None => assert_true(false)
  }
}

///|
test "cobra add moma quadratic path returns none" {
  // 官方 linear=False → QP solver 回退 choose_solver(qp=True)——MoonBit
  // 无 QP 求解器 → None 诚实声明
  let m = @src.FbaModel::{
    metabolites: ["A", "B"],
    reactions: [
      {
        id: "R_ex_A",
        name: "R_ex_A",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 0.0,
        genes: [],
      },
      {
        id: "R1",
        name: "R1",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 1.0,
        genes: [],
      },
    ],
    stoichiometry: [[1.0, -1.0]],
  }
  match @src.cobra_add_moma(m, linear=false) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

// ---- add_room（official cobra.flux_analysis.add_room）------------------------

///|
test "cobra add room binary tolerances" {
  // 官方默认 linear=False（二元 indicator）：容差窗口
  // w_u = flux + delta*|flux| + epsilon = 10 + 0.3 + 0.001 = 10.301
  // w_l = flux - delta*|flux| - epsilon = 10 - 0.3 - 0.001 = 9.699
  let m = @src.FbaModel::{
    metabolites: ["A", "B", "C"],
    reactions: [
      {
        id: "R_ex_A",
        name: "R_ex_A",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 0.0,
        genes: [],
      },
      {
        id: "R1",
        name: "R1",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 1.0,
        genes: [],
      },
      {
        id: "R2",
        name: "R2",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 0.0,
        genes: [],
      },
      {
        id: "R_ex_C",
        name: "R_ex_C",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 0.0,
        genes: [],
      },
    ],
    stoichiometry: [
      [1.0, -1.0, 0.0, 0.0],
      [0.0, 1.0, -1.0, 0.0],
      [0.0, 0.0, 1.0, -1.0],
    ],
  }
  match @src.cobra_add_room(m) {
    Some(plan) => {
      // 官方默认 linear=False（与 MOMA linear=True 默认相反）
      assert_true(!plan.linear)
      // room_old_objective = 原目标值（FBA max R1 = 10）
      assert_true(plan.old_objective == 10.0)
      // reference fluxes：四反应全 10
      assert_eq(plan.reference_fluxes.length(), 4)
      assert_eq(plan.reference_fluxes[0].0, "R_ex_A")
      assert_true(plan.reference_fluxes[0].1 == 10.0)
      // 容差窗口手算锚点：w_u = 10 + 0.3 + 0.001 = 10.301
      assert_true((plan.upper_tolerances[1].1 - 10.301).abs() < 1.0e-9)
      // w_l = 10 - 0.3 - 0.001 = 9.699
      assert_true((plan.lower_tolerances[1].1 - 9.699).abs() < 1.0e-9)
      // 纯函数：原模型不变
      assert_eq(m.reactions.length(), 4)
    }
    None => assert_true(false)
  }
}

///|
test "cobra add room linear relaxation forces zero tolerances" {
  // 官方 linear=True 强制 delta = epsilon = 0.0（循环内归零——
  // 与二元 formulation 的可观测差异）：w_u = w_l = flux = 10.0
  let m = @src.FbaModel::{
    metabolites: ["A", "B", "C"],
    reactions: [
      {
        id: "R_ex_A",
        name: "R_ex_A",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 0.0,
        genes: [],
      },
      {
        id: "R1",
        name: "R1",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 1.0,
        genes: [],
      },
      {
        id: "R2",
        name: "R2",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 0.0,
        genes: [],
      },
      {
        id: "R_ex_C",
        name: "R_ex_C",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 0.0,
        genes: [],
      },
    ],
    stoichiometry: [
      [1.0, -1.0, 0.0, 0.0],
      [0.0, 1.0, -1.0, 0.0],
      [0.0, 0.0, 1.0, -1.0],
    ],
  }
  match @src.cobra_add_room(m, linear=true, delta=0.03, epsilon=0.001) {
    Some(plan) => {
      assert_true(plan.linear)
      // 容差窗口归零：w_u = w_l = 10.0
      assert_true((plan.upper_tolerances[1].1 - 10.0).abs() < 1.0e-12)
      assert_true((plan.lower_tolerances[1].1 - 10.0).abs() < 1.0e-12)
    }
    None => assert_true(false)
  }
}

///|
test "cobra add room solution overrides tolerance centers" {
  // 官方 solution 参数：提供条目覆盖 FBA 解（容差中心 w_i 平移）
  let m = @src.FbaModel::{
    metabolites: ["A", "B", "C"],
    reactions: [
      {
        id: "R_ex_A",
        name: "R_ex_A",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 0.0,
        genes: [],
      },
      {
        id: "R1",
        name: "R1",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 1.0,
        genes: [],
      },
      {
        id: "R2",
        name: "R2",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 0.0,
        genes: [],
      },
      {
        id: "R_ex_C",
        name: "R_ex_C",
        lower_bound: 0.0,
        upper_bound: 10.0,
        objective: 0.0,
        genes: [],
      },
    ],
    stoichiometry: [
      [1.0, -1.0, 0.0, 0.0],
      [0.0, 1.0, -1.0, 0.0],
      [0.0, 0.0, 1.0, -1.0],
    ],
  }
  match @src.cobra_add_room(m, solution=[("R1", 5.0)]) {
    Some(plan) => {
      // R1 容差中心平移到 5：w_u = 5 + 0.15 + 0.001 = 5.151
      assert_true((plan.reference_fluxes[1].1 - 5.0).abs() < 1.0e-12)
      assert_true((plan.upper_tolerances[1].1 - 5.151).abs() < 1.0e-9)
      // w_l = 5 - 0.15 - 0.001 = 4.849
      assert_true((plan.lower_tolerances[1].1 - 4.849).abs() < 1.0e-9)
      // 未提供条目用 FBA 解（R_ex_A = 10）：w_u = 10.301
      assert_true((plan.upper_tolerances[0].1 - 10.301).abs() < 1.0e-9)
      // old_objective 恒来自当前模型 FBA 解
      assert_true(plan.old_objective == 10.0)
    }
    None => assert_true(false)
  }
}

///|
fn cobra3_mcs_triple_model() -> @src.Cobra3Model {
  let mut m = @src.cobra3_model_new("mcs_milp3_amp")
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("EX_A", [("A", -1.0)], -20.0, 1000.0, ""),
  )
  for id in ["P1", "P2", "P3"] {
    m = @src.cobra3_model_add_reaction(
      m,
      cobra3_make_rxn(id, [("A", -1.0), ("P", 1.0)], 0.0, 1000.0, ""),
    )
  }
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("BIO", [("P", -1.0)], 0.0, 1000.0, ""),
  )
  m = @src.cobra3_model_set_objective(m, "BIO", 1.0)
  m
}

///|
test "cobra3 design mcs milp amplifies big_m without losing cuts" {
  // 证书变量上界取 big_m：显式给小 big_m=10 走触顶/放大路径（外层
  // 最多放大 10 倍重解 5 轮），结果必须与默认 big_m 完全一致——
  // 证明放大接线既不漏解也不多解。
  let m = cobra3_mcs_triple_model()
  let mcs_default = @src.cobra3_minimal_cut_sets_milp(m, threshold=0.01, exclude=[
    "BIO", "EX_A",
  ])
  let mcs_small = @src.cobra3_minimal_cut_sets_milp(
    m,
    threshold=0.01,
    exclude=["BIO", "EX_A"],
    big_m=10.0,
  )
  assert_eq(mcs_small.length(), mcs_default.length())
  assert_eq(mcs_small.length(), 1)
  assert_eq(mcs_small[0].size, 3)
  assert_true(mcs_small[0].reaction_ids.contains("P1"))
  assert_true(mcs_small[0].reaction_ids.contains("P2"))
  assert_true(mcs_small[0].reaction_ids.contains("P3"))
}

///|
fn cobra3_optgp_chain_model() -> @src.Cobra3Model {
  let mut m = @src.cobra3_model_new("optgp_chain")
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("EX_A", [("A", -1.0)], -10.0, 10.0, ""),
  )
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("R1", [("A", -1.0), ("B", 1.0)], 0.0, 10.0, ""),
  )
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("EX_B", [("B", -1.0)], 0.0, 10.0, ""),
  )
  m
}

///|
test "cobra3 design optgp warmup and sample validate feasible" {
  // 官方 OptGPSampler 语义（Megchelenbrink 2014）：FVA warmup 点集每个
  // 点可行（等式 + 界）；单链 artificial centering 采样全部样本通过
  // validate 的 "v" 校验
  let m = cobra3_optgp_chain_model()
  let warm = @src.cobra3_optgp_warmup(m)
  assert_true(warm.length() >= 2)
  let wcodes = @src.cobra3_sample_validate(m, warm)
  for c in wcodes {
    assert_eq(c, "v")
  }
  let samples = @src.cobra3_optgp_sample(m, n_samples=10, thinning=20, seed=7)
  assert_eq(samples.length(), 10)
  let codes = @src.cobra3_sample_validate(m, samples)
  for c in codes {
    assert_eq(c, "v")
  }
}

///|
test "cobra3 design sample validate codes official order" {
  // 官方 validate 码序：下界 l → 上界 u → 等式 e；全可行 "v"
  // S：A 行 [EX_A −1, R1 −1]、B 行 [R1 +1, EX_B −1]
  let m = cobra3_optgp_chain_model()
  let samples : Array[Array[Double]] = [
    [-10.0, 10.0, 10.0], // S·v = 0 且界内 → "v"
    [0.0, 5.0, 5.0], // A: 0−5 = −5 等式违反 → "e"
    [-15.0, 15.0, 15.0], // v0 < lb(−10) → l；v1 > ub(10) → u → "lu"
  ]
  let codes = @src.cobra3_sample_validate(m, samples)
  assert_eq(codes.length(), 3)
  assert_eq(codes[0], "v")
  assert_eq(codes[1], "e")
  assert_eq(codes[2], "lu")
}
