///|
/// Biopython Bio.HMM 对照测试 — 2 状态 CpG 岛例手算锚点固化
/// （Durbin 书参数：L/H 转移 0.9/0.1、L 均匀发射 0.25、H 偏 GC 0.20/0.30/
/// 0.30/0.20、初始 0.5/0.5）
///
/// 手算锚点：
///   Viterbi "G"：δ0(L)=ln(0.5·0.25)=−2.0794、δ0(H)=ln(0.5·0.30)=−1.8971
///     → 路径 [H]、ll=−1.8971
///   Viterbi "GG"：δ1(H)=max(−2.0794+ln0.1, −1.8971+ln0.9)+ln0.30
///     = −2.0024−1.2040 = −3.2064 → 路径 [H,H]
///   Forward "G"：P=0.125+0.15=0.275 → −1.2910
///   Forward "GG"：α1(L)=0.125·0.9·0.25+0.15·0.1·0.25=0.031875、
///     α1(H)=0.125·0.1·0.30+0.15·0.9·0.30=0.04425、P=0.076125 → −2.5754
///   Posterior "GG"：β0(L)=0.9·0.25+0.1·0.30=0.255、β0(H)=0.1·0.25+0.9·0.30
///     =0.295；γ0(H)=0.15·0.295/0.076125=0.5812、γ1(H)=α1(H)/P=0.5812
///   快切换 HMM（L→H 0.9/H→L 0.9）Viterbi "TG"：δ0(T)=L(−2.0794)、
///     δ1(G)=−2.0794+ln0.9+ln0.30=−3.3888 → 路径 [L,H]

///|
/// 经典 CpG 岛 HMM 构造（Durbin 书参数）。
fn bio_hmm_test_cpg() -> @src.BioHmm {
  @src.bio_hmm_new(
    states=["L", "H"],
    symbols=["A", "C", "G", "T"],
    initial=[0.5, 0.5],
    transitions=[[0.9, 0.1], [0.1, 0.9]],
    emissions=[[0.25, 0.25, 0.25, 0.25], [0.2, 0.3, 0.3, 0.2]],
  ).unwrap()
}

///|
test "test_bio_hmm_new_validation" {
  // 正常构造
  let ok = bio_hmm_test_cpg()
  assert_eq(ok.num_states(), 2)
  assert_eq(ok.num_symbols(), 4)
  // 初始概率行和 ≠ 1 → None
  assert_true(
    @src.bio_hmm_new(
      states=["L", "H"],
      symbols=["A", "C"],
      initial=[0.6, 0.5],
      transitions=[[0.5, 0.5], [0.5, 0.5]],
      emissions=[[0.5, 0.5], [0.5, 0.5]],
    )
    is None,
  )
  // 转移行和 ≠ 1 → None
  assert_true(
    @src.bio_hmm_new(
      states=["L", "H"],
      symbols=["A", "C"],
      initial=[0.5, 0.5],
      transitions=[[0.6, 0.5], [0.5, 0.5]],
      emissions=[[0.5, 0.5], [0.5, 0.5]],
    )
    is None,
  )
  // 维度不匹配 → None（initial 长度/转移列数/发射列数）
  assert_true(
    @src.bio_hmm_new(
      states=["L", "H"],
      symbols=["A", "C"],
      initial=[1.0],
      transitions=[[0.5, 0.5], [0.5, 0.5]],
      emissions=[[0.5, 0.5], [0.5, 0.5]],
    )
    is None,
  )
  assert_true(
    @src.bio_hmm_new(
      states=["L", "H"],
      symbols=["A", "C"],
      initial=[0.5, 0.5],
      transitions=[[0.5, 0.5], [0.5]],
      emissions=[[0.5, 0.5], [0.5, 0.5]],
    )
    is None,
  )
  assert_true(
    @src.bio_hmm_new(
      states=["L", "H"],
      symbols=["A", "C"],
      initial=[0.5, 0.5],
      transitions=[[0.5, 0.5], [0.5, 0.5]],
      emissions=[[0.5], [0.5, 0.5]],
    )
    is None,
  )
  // 负概率 → None
  assert_true(
    @src.bio_hmm_new(
      states=["L", "H"],
      symbols=["A", "C"],
      initial=[1.5, -0.5],
      transitions=[[0.5, 0.5], [0.5, 0.5]],
      emissions=[[0.5, 0.5], [0.5, 0.5]],
    )
    is None,
  )
  // 空状态 → None
  assert_true(
    @src.bio_hmm_new(states=[], symbols=["A"], initial=[], transitions=[], emissions=[])
    is None,
  )
}

///|
test "test_bio_hmm_viterbi_single" {
  // 手算锚点："G" → 路径 [H]、ll = ln(0.5·0.30) = ln(0.15) ≈ −1.8971
  let hmm = bio_hmm_test_cpg()
  let (ll, path) = @src.bio_hmm_viterbi(hmm, "G").unwrap()
  assert_eq(path.length(), 1)
  assert_eq(path[0], "H")
  let d = if ll > -1.8971 { ll - -1.8971 } else { -1.8971 - ll }
  assert_true(d < 0.001)
}

///|
test "test_bio_hmm_viterbi_double" {
  // 手算锚点："GG" → 路径 [H,H]、ll = −3.2064
  let hmm = bio_hmm_test_cpg()
  let (ll, path) = @src.bio_hmm_viterbi(hmm, "GG").unwrap()
  assert_eq(path.length(), 2)
  assert_eq(path[0], "H")
  assert_eq(path[1], "H")
  let d = if ll > -3.2064 { ll - -3.2064 } else { -3.2064 - ll }
  assert_true(d < 0.001)
}

///|
test "test_bio_hmm_viterbi_switch" {
  // 快切换 HMM（L→H 0.9/H→L 0.9/H→H 0.1）："TG" → 路径 [L,H]、
  // ll = ln(0.5·0.25·0.9·0.30) = ln(0.03375) ≈ −3.3888
  let hmm = @src.bio_hmm_new(
    states=["L", "H"],
    symbols=["A", "C", "G", "T"],
    initial=[0.5, 0.5],
    transitions=[[0.1, 0.9], [0.9, 0.1]],
    emissions=[[0.25, 0.25, 0.25, 0.25], [0.2, 0.3, 0.3, 0.2]],
  ).unwrap()
  let (ll, path) = @src.bio_hmm_viterbi(hmm, "TG").unwrap()
  assert_eq(path.length(), 2)
  assert_eq(path[0], "L")
  assert_eq(path[1], "H")
  let d = if ll > -3.3888 { ll - -3.3888 } else { -3.3888 - ll }
  assert_true(d < 0.001)
}

///|
test "test_bio_hmm_forward_single" {
  // 手算锚点："G" → P = 0.125+0.15 = 0.275 → ln = −1.2910
  let hmm = bio_hmm_test_cpg()
  let ll = @src.bio_hmm_forward(hmm, "G").unwrap()
  let d = if ll > -1.2910 { ll - -1.2910 } else { -1.2910 - ll }
  assert_true(d < 0.001)
}

///|
test "test_bio_hmm_forward_double" {
  // 手算锚点："GG" → P = 0.031875+0.04425 = 0.076125 → ln ≈ −2.5754
  let hmm = bio_hmm_test_cpg()
  let ll = @src.bio_hmm_forward(hmm, "GG").unwrap()
  let d = if ll > -2.5754 { ll - -2.5754 } else { -2.5754 - ll }
  assert_true(d < 0.002)
}

///|
test "test_bio_hmm_posterior" {
  // 手算锚点："GG" → γ0(H)=0.15·0.295/0.076125≈0.5812、
  // γ1(H)=0.04425/0.076125≈0.5812、每时刻行和 ≈ 1
  let hmm = bio_hmm_test_cpg()
  let gamma = @src.bio_hmm_posterior(hmm, "GG").unwrap()
  assert_eq(gamma.length(), 2)
  assert_eq(gamma[0].length(), 2)
  let dh0 = if gamma[0][1] > 0.5812 {
    gamma[0][1] - 0.5812
  } else {
    0.5812 - gamma[0][1]
  }
  assert_true(dh0 < 0.002)
  let dh1 = if gamma[1][1] > 0.5812 {
    gamma[1][1] - 0.5812
  } else {
    0.5812 - gamma[1][1]
  }
  assert_true(dh1 < 0.002)
  // 行和 ≈ 1
  let s0 = gamma[0][0] + gamma[0][1]
  let e0 = if s0 > 1.0 { s0 - 1.0 } else { 1.0 - s0 }
  assert_true(e0 < 0.001)
  let s1 = gamma[1][0] + gamma[1][1]
  let e1 = if s1 > 1.0 { s1 - 1.0 } else { 1.0 - s1 }
  assert_true(e1 < 0.001)
}

///|
test "test_bio_hmm_unknown_symbol" {
  // 观测含未知符号 'Z' → 全部 None
  let hmm = bio_hmm_test_cpg()
  assert_true(@src.bio_hmm_viterbi(hmm, "GZ") is None)
  assert_true(@src.bio_hmm_forward(hmm, "Z") is None)
  assert_true(@src.bio_hmm_posterior(hmm, "GZ") is None)
  // 空观测 → None
  assert_true(@src.bio_hmm_viterbi(hmm, "") is None)
  assert_true(@src.bio_hmm_forward(hmm, "") is None)
  assert_true(@src.bio_hmm_posterior(hmm, "") is None)
}

///|
test "test_bio_hmm_viterbi_le_forward" {
  // 数学不变量：任意序列 Viterbi 似然（最优单路径）≤ forward 总似然
  let hmm = bio_hmm_test_cpg()
  for seq in ["G", "GG", "CG", "TGC", "GGCG"] {
    let v = match @src.bio_hmm_viterbi(hmm, seq) {
      Some(pair) => pair.0
      None => abort("viterbi should succeed")
    }
    let f = @src.bio_hmm_forward(hmm, seq).unwrap()
    assert_true(v <= f + 0.000001)
  }
}
