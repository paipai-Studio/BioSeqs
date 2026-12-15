///|
/// Tests for skbio_beta_diversity: pairwise metrics + matrix dispatch —
/// 既有 6 指标锚点 + 第 23 项二元相似系数族/数量型补齐 9 指标（手算锚点）。

// --- 既有指标锚点 ---------------------------------------------------------------

///|
test "skbio_beta_existing_anchors" {
  // bray_curtis: Σ|1-3|+|2-1|=3, Σu+Σv=3+4=7 → 3/7 ≈ 0.4286（scipy 公式）
  let bc = @src.skbio_bray_curtis([1.0, 2.0], [3.0, 1.0])
  assert_true(@moonbit.assert_num_close(bc, 3.0 / 7.0, 1.0e-9))
  // euclidean: sqrt(4+1)=sqrt(5)
  let e = @src.skbio_euclidean([1.0, 2.0], [3.0, 1.0])
  assert_true(@moonbit.assert_num_close(e, 5.0.sqrt(), 1.0e-9))
  // manhattan: 3
  let m = @src.skbio_manhattan([1.0, 2.0], [3.0, 1.0])
  assert_true(@moonbit.assert_num_close(m, 3.0, 1.0e-9))
  // chebyshev: 2
  let c = @src.skbio_chebyshev([1.0, 2.0], [3.0, 1.0])
  assert_true(@moonbit.assert_num_close(c, 2.0, 1.0e-9))
  // canberra: |1-3|/(1+3) + |2-1|/(2+1) = 0.5 + 1/3 ≈ 0.8333
  let cb = @src.skbio_canberra([1.0, 2.0], [3.0, 1.0])
  assert_true(@moonbit.assert_num_close(cb, 0.5 + 1.0 / 3.0, 1.0e-9))
  // jaccard (binarized): [1,1,0,0]/[1,0,1,0] → 交 1 并 3 → 2/3
  let j = @src.skbio_jaccard([1.0, 1.0, 0.0, 0.0], [1.0, 0.0, 1.0, 0.0])
  assert_true(@moonbit.assert_num_close(j, 2.0 / 3.0, 1.0e-9))
}

// --- 二元相似系数族（第 23 项）-------------------------------------------------

///|
test "skbio_beta_binary_family_anchors" {
  // fixture: u=[1,1,0,0] v=[1,0,1,0] → a=1 b=1 c=1 d=1
  let u = [1.0, 1.0, 0.0, 0.0]
  let v = [1.0, 0.0, 1.0, 0.0]
  // dice = 1 − 2/(2+1+1) = 0.5
  assert_true(@moonbit.assert_num_close(@src.skbio_dice(u, v), 0.5, 1.0e-9))
  // matching = 1 − (1+1)/4 = 0.5
  assert_true(@moonbit.assert_num_close(@src.skbio_matching(u, v), 0.5, 1.0e-9))
  // hamming = 2/4 = 0.5 (= 1 − matching)
  assert_true(@moonbit.assert_num_close(@src.skbio_hamming(u, v), 0.5, 1.0e-9))
  // russellrao = 1 − 1/4 = 0.75
  assert_true(
    @moonbit.assert_num_close(@src.skbio_russellrao(u, v), 0.75, 1.0e-9),
  )
  // sokalmichener = 1 − 2·2/(2·2+1+1) = 1 − 2/3 = 1/3
  assert_true(
    @moonbit.assert_num_close(@src.skbio_sokalmichener(u, v), 1.0 / 3.0, 1.0e-9),
  )
  // sokalsneath(I) = 1 − 1/(1+2+2) = 0.8
  assert_true(
    @moonbit.assert_num_close(@src.skbio_sokalsneath(u, v), 0.8, 1.0e-9),
  )
}

///|
test "skbio_beta_binary_edge_cases" {
  // 完全相同非零向量 → 全部距离 0
  let u = [3.0, 2.0, 1.0]
  assert_true(@moonbit.assert_num_close(@src.skbio_dice(u, u), 0.0, 1.0e-9))
  assert_true(@moonbit.assert_num_close(@src.skbio_matching(u, u), 0.0, 1.0e-9))
  assert_true(@moonbit.assert_num_close(@src.skbio_hamming(u, u), 0.0, 1.0e-9))
  assert_true(
    @moonbit.assert_num_close(@src.skbio_sokalmichener(u, u), 0.0, 1.0e-9),
  )
  assert_true(
    @moonbit.assert_num_close(@src.skbio_sokalsneath(u, u), 0.0, 1.0e-9),
  )
  // 完全不相交（d=3）→ dice/russellrao/sokalsneath 距离 1
  let v = [0.0, 0.0, 4.0]
  let u2 = [1.0, 0.0, 0.0]
  assert_true(@moonbit.assert_num_close(@src.skbio_dice(u2, v), 1.0, 1.0e-9))
  assert_true(
    @moonbit.assert_num_close(@src.skbio_sokalsneath(u2, v), 1.0, 1.0e-9),
  )
  // 全空对 → dice NaN（2a+b+c = 0）
  assert_true(@src.skbio_dice([0.0, 0.0], [0.0, 0.0]).is_nan())
  // 对称性
  let a = [2.0, 0.0, 1.0]
  let b = [1.0, 3.0, 0.0]
  assert_true(
    @moonbit.assert_num_close(
      @src.skbio_dice(a, b),
      @src.skbio_dice(b, a),
      1.0e-9,
    ),
  )
  assert_true(
    @moonbit.assert_num_close(
      @src.skbio_sokalmichener(a, b),
      @src.skbio_sokalmichener(b, a),
      1.0e-9,
    ),
  )
}

// --- 数量型（第 23 项）------------------------------------------------------------

///|
test "skbio_beta_hellinger_cosine_correlation" {
  // hellinger: u=[1,0] v=[1,1] → p1=[1,0] p2=[0.5,0.5]
  //   Σ(√p1−√p2)² = (1−√0.5)² + (√0.5)² = 0.0858+0.5 → sqrt/2 ≈ 0.3827
  let h = @src.skbio_hellinger([1.0, 0.0], [1.0, 1.0])
  assert_true(@moonbit.assert_num_close(h, 0.3827, 0.001))
  // cosine: u=[1,0] v=[1,1] → cos=1/√2 → dist ≈ 0.2929
  let cd = @src.skbio_cosine_dist([1.0, 0.0], [1.0, 1.0])
  assert_true(@moonbit.assert_num_close(cd, 1.0 - 1.0 / 2.0.sqrt(), 1.0e-9))
  // 完全共线 → cosine 0
  assert_true(
    @moonbit.assert_num_close(
      @src.skbio_cosine_dist([1.0, 2.0, 3.0], [2.0, 4.0, 6.0]),
      0.0,
      1.0e-9,
    ),
  )
  // 完全线性相关 → correlation 0
  assert_true(
    @moonbit.assert_num_close(
      @src.skbio_correlation_dist([1.0, 2.0, 3.0], [2.0, 4.0, 6.0]),
      0.0,
      1.0e-9,
    ),
  )
  // 负相关 → correlation 2
  assert_true(
    @moonbit.assert_num_close(
      @src.skbio_correlation_dist([1.0, 2.0, 3.0], [3.0, 2.0, 1.0]),
      2.0,
      1.0e-9,
    ),
  )
  // 零范数/零方差 → NaN
  assert_true(@src.skbio_cosine_dist([0.0, 0.0], [1.0, 1.0]).is_nan())
  assert_true(
    @src.skbio_correlation_dist([1.0, 1.0, 1.0], [1.0, 2.0, 3.0]).is_nan(),
  )
  assert_true(@src.skbio_hellinger([0.0, 0.0], [1.0, 1.0]).is_nan())
  // 对称性
  assert_true(
    @moonbit.assert_num_close(
      @src.skbio_hellinger([1.0, 2.0], [3.0, 1.0]),
      @src.skbio_hellinger([3.0, 1.0], [1.0, 2.0]),
      1.0e-9,
    ),
  )
}

// --- 矩阵分派（第 23 项）----------------------------------------------------------

///|
test "skbio_beta_diversity_matrix_new_metrics" {
  // 3 样本：dice(s1,s2)=0.5 dice(s1,s3)=1 dice(s2,s3)=0.5
  let s1 = [1.0, 1.0, 0.0, 0.0]
  let s2 = [1.0, 0.0, 1.0, 0.0]
  let s3 = [0.0, 0.0, 1.0, 1.0]
  let m = @src.skbio_beta_diversity([s1, s2, s3], metric=@src.SkbioDice)
  assert_eq(m.length(), 3)
  // 对角 0
  for i = 0; i < 3; i = i + 1 {
    assert_true(@moonbit.assert_num_close(m[i][i], 0.0, 1.0e-12))
  }
  // 对称
  for i = 0; i < 3; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      assert_true(@moonbit.assert_num_close(m[i][j], m[j][i], 1.0e-9))
    }
  }
  // 锚点
  assert_true(@moonbit.assert_num_close(m[0][1], 0.5, 1.0e-9))
  assert_true(@moonbit.assert_num_close(m[0][2], 1.0, 1.0e-9))
  // 数量型枚举分派
  let m2 = @src.skbio_beta_diversity([s1, s2], metric=@src.SkbioCorrelation)
  assert_true(m2[0][1] >= 0.0)
  let m3 = @src.skbio_beta_diversity([s1, s2], metric=@src.SkbioHellinger)
  assert_true(m3[0][1] >= 0.0)
}
