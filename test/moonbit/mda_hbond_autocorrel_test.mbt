///|
/// MDAnalysis hbond_autocorrel 对照测试 — 手算锚点固化
/// （单氢键 [1,1,0,0] 连续 C=[1,0.5,0,0]；重组 [1,0,1,0] 连续=[1,0,0,0]
/// vs 间歇=[1,0,0.5,0]；多氢键 A=[1,1,1,1]/B=[1,0,0,0] 连续=[1,0.6,0.4,0.2]
/// 分母 5；τ 梯形 C=[1,0.5,0,0] dt=1 → 1.0）

///|
test "test_mda_hbac_continuous_single" {
  // 单氢键 4 帧 [1,1,0,0]：分母 2 → C=[1, 0.5, 0, 0]
  let states : Array[Array[Int32]] = [[1], [1], [0], [0]]
  let c = @src.mda_hbond_autocorrelation_continuous(states~).unwrap()
  assert_eq(c.length(), 4)
  assert_eq(c[0], 1.0)
  assert_eq(c[1], 0.5)
  assert_eq(c[2], 0.0)
  assert_eq(c[3], 0.0)
}

///|
test "test_mda_hbac_intermittent_vs_continuous" {
  // 重组 [1,0,1,0]：连续 = [1,0,0,0]（断裂即不再计）
  // 间歇 = [1,0,0.5,0]（t0=0 时 t=2 两端都在 → 计 1，分母 2）
  let states : Array[Array[Int32]] = [[1], [0], [1], [0]]
  let cont = @src.mda_hbond_autocorrelation_continuous(states~).unwrap()
  let inter = @src.mda_hbond_autocorrelation_intermittent(states~).unwrap()
  assert_eq(cont.length(), 4)
  assert_eq(cont[0], 1.0)
  assert_eq(cont[1], 0.0)
  assert_eq(cont[2], 0.0)
  assert_eq(cont[3], 0.0)
  // 间歇定义在 t=2 处检出重组（连续定义没有）——双定义区分锚点
  assert_eq(inter[0], 1.0)
  assert_eq(inter[1], 0.0)
  assert_eq(inter[2], 0.5)
  assert_eq(inter[3], 0.0)
}

///|
test "test_mda_hbac_multi_hbonds" {
  // 2 氢键 4 帧：A=[1,1,1,1]（全程）、B=[1,0,0,0]
  // 分母 = 4 + 1 = 5 → 连续 C = [1, 0.6, 0.4, 0.2]
  let states : Array[Array[Int32]] = [[1, 1], [1, 0], [1, 0], [1, 0]]
  let c = @src.mda_hbond_autocorrelation_continuous(states~).unwrap()
  assert_eq(c.length(), 4)
  assert_eq(c[0], 1.0)
  let d1 = if c[1] > 0.6 { c[1] - 0.6 } else { 0.6 - c[1] }
  assert_true(d1 < 0.000001)
  let d2 = if c[2] > 0.4 { c[2] - 0.4 } else { 0.4 - c[2] }
  assert_true(d2 < 0.000001)
  let d3 = if c[3] > 0.2 { c[3] - 0.2 } else { 0.2 - c[3] }
  assert_true(d3 < 0.000001)
}

///|
test "test_mda_hbac_tau" {
  // 梯形积分：[1,0.5,0,0] dt=1 → (1+0.5)/2 + (0.5+0)/2 + (0+0)/2 = 1.0
  let tau = @src.mda_hbond_lifetime_tau(autocorr=[1.0, 0.5, 0.0, 0.0], dt=1.0)
  let d = if tau > 1.0 { tau - 1.0 } else { 1.0 - tau }
  assert_true(d < 0.000001)
  // dt=2 线性缩放 → 2.0
  let tau2 = @src.mda_hbond_lifetime_tau(autocorr=[1.0, 0.5, 0.0, 0.0], dt=2.0)
  let d2 = if tau2 > 2.0 { tau2 - 2.0 } else { 2.0 - tau2 }
  assert_true(d2 < 0.000001)
  // 单点/空 → 0
  assert_eq(@src.mda_hbond_lifetime_tau(autocorr=[1.0], dt=1.0), 0.0)
  assert_eq(@src.mda_hbond_lifetime_tau(autocorr=[], dt=1.0), 0.0)
}

///|
test "test_mda_hbac_validation" {
  // 空矩阵 → None
  assert_true(@src.mda_hbond_autocorrelation_continuous(states=[]) is None)
  // 空列 → None
  assert_true(@src.mda_hbond_autocorrelation_intermittent(states=[[]]) is None)
  // 非 0/1 值 → None
  assert_true(
    @src.mda_hbond_autocorrelation_continuous(states=[[1], [2]]) is None,
  )
  // 行长度不一致 → None
  assert_true(
    @src.mda_hbond_autocorrelation_continuous(states=[[1, 0], [1]]) is None,
  )
  // 全 0（无有效氢键，分母 0）→ None（官方 ValueError 语义）
  assert_true(
    @src.mda_hbond_autocorrelation_continuous(states=[[0], [0]]) is None,
  )
  assert_true(
    @src.mda_hbond_autocorrelation_intermittent(states=[[0], [0]]) is None,
  )
}

///|
test "test_mda_hbac_shapes" {
  let states : Array[Array[Int32]] = [[1, 0, 1], [1, 1, 0]]
  assert_eq(@src.mda_hbac_num_frames(states), 2)
  assert_eq(@src.mda_hbac_num_hbonds(states), 3)
  assert_eq(@src.mda_hbac_num_frames([]), 0)
  assert_eq(@src.mda_hbac_num_hbonds([]), 0)
}
