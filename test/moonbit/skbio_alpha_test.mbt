///|
/// Tests for the scikit-bio alpha diversity metrics port. Expected values come
/// from running scikit-bio 0.7.3's `skbio.diversity.alpha` functions on the
/// same vectors.

///|
test "skbio_alpha_counts_and_richness" {
  // singletons / doubletons
  let c = [1.0, 1.0, 2.0, 2.0, 5.0, 8.0]
  assert_eq(@src.skbio_alpha_sobs(c), 6)
  assert_eq(@src.skbio_alpha_singles(c), 2)
  assert_eq(@src.skbio_alpha_doubles(c), 2)
  let osd = @src.skbio_alpha_osd(c)
  assert_eq(osd.0, 6)
  assert_eq(osd.1, 2)
  assert_eq(osd.2, 2)

  // zero counts are dropped
  let z = [1.0, 2.0, 0.0, 3.0, 0.0]
  assert_eq(@src.skbio_alpha_sobs(z), 3)
  assert_eq(@src.skbio_alpha_singles(z), 1)
  assert_eq(@src.skbio_alpha_doubles(z), 1)

  // single taxon
  let s = [7.0]
  assert_eq(@src.skbio_alpha_sobs(s), 1)
  assert_eq(@src.skbio_alpha_singles(s), 0)
  assert_eq(@src.skbio_alpha_doubles(s), 0)
}

///|
test "skbio_alpha_dominance_evenness" {
  let c = [1.0, 2.0, 3.0, 4.0]
  assert_true(@moonbit.assert_close_e6(@src.skbio_alpha_dominance(c), 0.3))
  assert_true(@moonbit.assert_close_e6(@src.skbio_alpha_simpson_d(c), 0.3))
  assert_true(
    @moonbit.assert_close_e6(@src.skbio_alpha_inv_simpson(c), 3.3333333333),
  )
  assert_true(
    @moonbit.assert_close_e6(@src.skbio_alpha_enspie(c), 3.3333333333),
  )
  assert_true(
    @moonbit.assert_close_e6(@src.skbio_alpha_berger_parker_d(c), 0.4),
  )
  assert_true(
    @moonbit.assert_close_e6(@src.skbio_alpha_simpson_e(c), 0.8333333333),
  )
  assert_true(
    @moonbit.assert_close_e6(@src.skbio_alpha_heip_e(c), 0.8653718222),
  )
  assert_true(@moonbit.assert_close_e6(@src.skbio_alpha_goods_coverage(c), 0.9))
}

///|
test "skbio_alpha_richness_indices" {
  let c = [1.0, 2.0, 3.0, 4.0]
  assert_true(
    @moonbit.assert_close_e6(@src.skbio_alpha_margalef(c), 1.3028834457),
  )
  assert_true(
    @moonbit.assert_close_e6(@src.skbio_alpha_menhinick(c), 1.26491106407),
  )
  assert_true(
    @moonbit.assert_close_e6(@src.skbio_alpha_mcintosh_d(c), 0.6614445864),
  )
  assert_true(
    @moonbit.assert_close_e6(@src.skbio_alpha_mcintosh_e(c), 0.7595545253),
  )
  assert_true(
    @moonbit.assert_close_e6(@src.skbio_alpha_brillouin_d(c), 0.9441452093),
  )
  assert_true(@moonbit.assert_close_e6(@src.skbio_alpha_strong(c), 0.2))
}

///|
test "skbio_alpha_generalized_entropy" {
  let c = [1.0, 2.0, 3.0, 4.0]
  assert_true(
    @moonbit.assert_close_e6(@src.skbio_alpha_renyi(c, 2.0), 1.2039728043),
  )
  assert_true(
    @moonbit.assert_close_e6(@src.skbio_alpha_renyi(c, 0.0), 1.3862943611),
  )
  assert_true(
    @moonbit.assert_close_e6(@src.skbio_alpha_renyi(c, 1.0), 1.2798542258),
  )
  assert_true(@moonbit.assert_close_e6(@src.skbio_alpha_tsallis(c, 2.0), 0.7))
  assert_true(
    @moonbit.assert_close_e6(@src.skbio_alpha_tsallis(c, 1.0), 1.2798542258),
  )
  assert_true(
    @moonbit.assert_close_e6(@src.skbio_alpha_hill(c, 2.0), 3.3333333333),
  )
  assert_true(@moonbit.assert_close_e6(@src.skbio_alpha_hill(c, 0.0), 4.0))
  assert_true(
    @moonbit.assert_close_e6(@src.skbio_alpha_hill(c, 1.0), 3.5961154666),
  )
}

///|
test "skbio_alpha_single_taxon_edge" {
  let s = [7.0]
  assert_true(@moonbit.assert_close_e6(@src.skbio_alpha_dominance(s), 1.0))
  assert_true(@moonbit.assert_close_e6(@src.skbio_alpha_simpson_e(s), 1.0))
  assert_true(@moonbit.assert_close_e6(@src.skbio_alpha_heip_e(s), 1.0))
  assert_true(@moonbit.assert_close_e6(@src.skbio_alpha_mcintosh_e(s), 1.0))
  assert_true(@moonbit.assert_close_e6(@src.skbio_alpha_mcintosh_d(s), 0.0))
  assert_true(@moonbit.assert_close_e6(@src.skbio_alpha_brillouin_d(s), 0.0))
  assert_true(@moonbit.assert_close_e6(@src.skbio_alpha_strong(s), 0.0))
  assert_true(@moonbit.assert_close_e6(@src.skbio_alpha_renyi(s, 2.0), 0.0))
  assert_true(@moonbit.assert_close_e6(@src.skbio_alpha_tsallis(s, 2.0), 0.0))
  assert_true(@moonbit.assert_close_e6(@src.skbio_alpha_hill(s, 2.0), 1.0))
}

// ============================================================
// subsample_power
// ============================================================

///|
test "skbio_subsample_power" {
  let counts = [4.0, 4.0, 4.0]
  let curve = @src.skbio_subsample_power(counts, 1, 12, 1)
  assert_eq(curve.length(), 12)
  assert_eq(curve[0].0, 1)
  assert_eq(curve[11].0, 12)
  // 满深度 = 3 个物种；曲线随深度单调递增
  assert_true(@moonbit.assert_num_close(curve[11].1, 3.0, 1.0e-9))
  assert_true(curve[1].1 >= curve[0].1)
  assert_true(curve[2].1 >= curve[1].1)
}

// ============================================================
// 第 21 项：alpha 官方声明缺口收敛
// ============================================================

///|
test "skbio_alpha_fisher" {
  // 解 S = α·ln(1 + N/α): counts=[10,10,10] (S=3, N=30) → α ≈ 0.830
  let a = @src.skbio_alpha_fisher([10.0, 10.0, 10.0])
  assert_true(@moonbit.assert_num_close(a, 0.83, 0.002))
  // 方程自洽: S ≈ α·ln(1 + N/α)
  let s = @math.ln(1.0 + 30.0 / a) * a
  assert_true(@moonbit.assert_num_close(s, 3.0, 1.0e-9))
  // 单一物种 → NaN
  assert_true(@src.skbio_alpha_fisher([5.0, 0.0, 0.0]).is_nan())
  // 全零 → NaN
  assert_true(@src.skbio_alpha_fisher([0.0, 0.0]).is_nan())
}

///|
test "skbio_alpha_kempton_taylor_q" {
  // counts=[1..8] (S=8): lower=round(2)=2, upper=round(6)=6
  // Q = (6−2) / ln(sorted[6]/sorted[2]) = 4 / ln(7/3) ≈ 4.7205
  let q = @src.skbio_alpha_kempton_taylor_q([
    1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0,
  ])
  assert_true(@moonbit.assert_num_close(q, 4.7205, 0.005))
  // 单一物种 → NaN
  assert_true(@src.skbio_alpha_kempton_taylor_q([5.0, 0.0]).is_nan())
  // 边界丰度相等（log 0）→ NaN: [1,1,1,1,2,2,2,2] lower idx 2 upper idx 6 值都为 1/2?
  // sorted=[1,1,1,1,2,2,2,2]: sorted[2]=1, sorted[6]=2 → 有效
  // 相等情形: sorted[lower]==sorted[upper] 构造 [1,1,1,1,1,1,1,2] → sorted[6]=1 → NaN
  assert_true(
    @src.skbio_alpha_kempton_taylor_q([1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 2.0]).is_nan(),
  )
}

///|
test "skbio_alpha_gini_index" {
  // log2([1,2,4,8]) = [0,1,2,3] → 无修正 G = 2·(1·0+2·1+3·2+4·3)/(4·6) − 5/4
  //   = 40/24 − 1.25 = 0.416667
  let g = @src.skbio_alpha_gini_index([1.0, 2.0, 4.0, 8.0])
  assert_true(@moonbit.assert_num_close(g, 0.416667, 0.001))
  // 等丰度 [1,1,1] → log2 全 0 → 完全平等 → 0
  assert_true(
    @moonbit.assert_num_close(
      @src.skbio_alpha_gini_index([1.0, 1.0, 1.0]),
      0.0,
      1.0e-12,
    ),
  )
  // 等比丰度 [2,2,2] → log2 全 1 → 常数 → 0
  assert_true(
    @moonbit.assert_num_close(
      @src.skbio_alpha_gini_index([2.0, 2.0, 2.0]),
      0.0,
      1.0e-12,
    ),
  )
  // 单一物种 → 0
  assert_true(
    @moonbit.assert_num_close(
      @src.skbio_alpha_gini_index([7.0, 0.0, 0.0]),
      0.0,
      1.0e-12,
    ),
  )
  // 与 composition stats 的 skbio_gini 语义不同（后者带 n/(n−1) 修正）:
  // gini_index([1,2,4,8]) = 无修正 0.416667 ≠ skbio_gini([0,1,2,3]) = 0.5556
  let with_bias = @src.skbio_gini([0.0, 1.0, 2.0, 3.0])
  assert_true(@moonbit.assert_num_close(with_bias, 0.555556, 0.001))
}

///|
test "skbio_alpha_esty_ci" {
  // counts=[1,1,2]: f1=2, f2=1, n=4 → W=0.5, half=1.959964·sqrt(0.25)=0.979982
  let (lo, hi) = @src.skbio_alpha_esty_ci([1.0, 1.0, 2.0])
  assert_true(@moonbit.assert_num_close(lo, 0.5 - 0.979982, 1.0e-4))
  assert_true(@moonbit.assert_num_close(hi, 0.5 + 0.979982, 1.0e-4))
  // 对称性: CI 关于 W=0.5 对称
  assert_true(@moonbit.assert_num_close((lo + hi) / 2.0, 0.5, 1.0e-9))
  // 无双例 (f2=0) → NaN
  let (lo2, hi2) = @src.skbio_alpha_esty_ci([1.0, 1.0, 3.0])
  assert_true(lo2.is_nan())
  assert_true(hi2.is_nan())
  // alpha=0.1 → z=1.6449 → 区间更窄
  let (lo3, hi3) = @src.skbio_alpha_esty_ci([1.0, 1.0, 2.0], alpha=0.1)
  let w90 = 1.6449 * 0.5
  assert_true(@moonbit.assert_num_close(lo3, 0.5 - w90, 1.0e-4))
  assert_true(@moonbit.assert_num_close(hi3, 0.5 + w90, 1.0e-4))
}
