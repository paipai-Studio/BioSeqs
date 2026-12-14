///|
/// Tests for the scikit-bio ordination + mantel port. Expected values come from
/// scikit-bio 0.7.3. CA score signs are arbitrary, so scores are compared by
/// magnitude; eigenvalues, proportions, centering, and the Mantel correlation
/// coefficient are compared exactly.

///|
test "skbio_center_distance_matrix" {
  let dm = [[0.0, 1.0, 2.0], [1.0, 0.0, 1.0], [2.0, 1.0, 0.0]]
  let c = @src.skbio_center_distance_matrix(dm)
  assert_true(@moonbit.assert_num_close(c[0][0], 1.0, 1.0e-9))
  assert_true(@moonbit.assert_num_close(c[0][1], 0.0, 1.0e-9))
  assert_true(@moonbit.assert_num_close(c[0][2], -1.0, 1.0e-9))
  assert_true(@moonbit.assert_num_close(c[1][0], 0.0, 1.0e-9))
  assert_true(@moonbit.assert_num_close(c[1][1], 0.0, 1.0e-9))
  assert_true(@moonbit.assert_num_close(c[2][0], -1.0, 1.0e-9))
  assert_true(@moonbit.assert_num_close(c[2][2], 1.0, 1.0e-9))
}

///|
test "skbio_ca_scaling1" {
  let x = [[1.0, 0.0, 2.0, 1.0], [0.0, 3.0, 1.0, 0.0], [2.0, 1.0, 0.0, 1.0]]
  let r = @src.skbio_ca(x, 1)
  assert_eq(r.eigvals.length(), 2)
  assert_true(@moonbit.assert_num_close(r.eigvals[0], 0.470162, 1.0e-5))
  assert_true(@moonbit.assert_num_close(r.eigvals[1], 0.238172, 1.0e-5))
  assert_true(
    @moonbit.assert_num_close(r.proportion_explained[0], 0.663758, 1.0e-5),
  )
  assert_true(
    @moonbit.assert_num_close(r.proportion_explained[1], 0.336242, 1.0e-5),
  )
  // samples (magnitude)
  assert_true(
    @moonbit.assert_num_close_mag(r.sample_scores[0][0], 0.548885, 1.0e-4),
  )
  assert_true(
    @moonbit.assert_num_close_mag(r.sample_scores[0][1], 0.568969, 1.0e-4),
  )
  assert_true(
    @moonbit.assert_num_close_mag(r.sample_scores[1][0], 0.966748, 1.0e-4),
  )
  assert_true(
    @moonbit.assert_num_close_mag(r.sample_scores[2][1], 0.622809, 1.0e-4),
  )
  // features (magnitude)
  assert_true(
    @moonbit.assert_num_close_mag(r.feature_scores[0][0], 0.981655, 1.0e-4),
  )
  assert_true(
    @moonbit.assert_num_close_mag(r.feature_scores[1][0], 1.319961, 1.0e-4),
  )
  assert_true(
    @moonbit.assert_num_close_mag(r.feature_scores[2][1], 1.667953, 1.0e-4),
  )
  assert_true(
    @moonbit.assert_num_close_mag(r.feature_scores[3][0], 1.028101, 1.0e-4),
  )
}

///|
test "skbio_ca_scaling2" {
  let x = [[1.0, 0.0, 2.0, 1.0], [0.0, 3.0, 1.0, 0.0], [2.0, 1.0, 0.0, 1.0]]
  let r = @src.skbio_ca(x, 2)
  assert_true(@moonbit.assert_num_close(r.eigvals[0], 0.470162, 1.0e-5))
  assert_true(@moonbit.assert_num_close(r.eigvals[1], 0.238172, 1.0e-5))
  assert_true(
    @moonbit.assert_num_close_mag(r.sample_scores[0][0], 0.800493, 1.0e-4),
  )
  assert_true(
    @moonbit.assert_num_close_mag(r.sample_scores[0][1], 1.165852, 1.0e-4),
  )
  assert_true(
    @moonbit.assert_num_close_mag(r.sample_scores[1][0], 1.409904, 1.0e-4),
  )
  assert_true(
    @moonbit.assert_num_close_mag(r.sample_scores[2][1], 1.276173, 1.0e-4),
  )
  assert_true(
    @moonbit.assert_num_close_mag(r.feature_scores[0][0], 0.673105, 1.0e-4),
  )
  assert_true(
    @moonbit.assert_num_close_mag(r.feature_scores[1][1], 0.236302, 1.0e-4),
  )
  assert_true(
    @moonbit.assert_num_close_mag(r.feature_scores[2][1], 0.814008, 1.0e-4),
  )
}

///|
test "skbio_mantel_correlation" {
  let x = [[0.0, 1.0, 2.0], [1.0, 0.0, 1.0], [2.0, 1.0, 0.0]]
  let y = [[0.0, 2.0, 7.0], [2.0, 0.0, 5.0], [7.0, 5.0, 0.0]]
  let r = @src.skbio_mantel(x, y, 999, 42)
  assert_true(@moonbit.assert_num_close(r.corr_coeff, 0.8029550685, 1.0e-7))
  assert_eq(r.n, 3)
  // p-value is permutation-based and must be a valid probability
  assert_true(r.p_value > 0.0 && r.p_value <= 1.0)
}

///|
test "skbio_rda_eigenvalues" {
  let y = [
    [1.0, 0.0, 2.0],
    [0.0, 3.0, 1.0],
    [2.0, 1.0, 0.0],
    [3.0, 1.0, 2.0],
    [1.0, 2.0, 3.0],
    [2.0, 0.0, 2.0],
  ]
  let x = [
    [0.5, 1.0],
    [1.0, 0.5],
    [1.5, 2.0],
    [2.5, 1.5],
    [1.0, 3.0],
    [2.0, 2.5],
  ]
  let r = @src.skbio_rda(y, x, 1)
  assert_eq(r.eigvals.length(), 5)
  assert_true(@moonbit.assert_num_close(r.eigvals[0], 2.109844, 1.0e-4))
  assert_true(@moonbit.assert_num_close(r.eigvals[1], 1.068605, 1.0e-4))
  assert_true(@moonbit.assert_num_close(r.eigvals[2], 2.681239, 1.0e-4))
  assert_true(@moonbit.assert_num_close(r.eigvals[4], 0.766759, 1.0e-4))
  assert_true(
    @moonbit.assert_num_close(r.proportion_explained[0], 0.242533, 1.0e-4),
  )
  assert_true(
    @moonbit.assert_num_close(r.proportion_explained[2], 0.308216, 1.0e-4),
  )
}

///|
test "skbio_rda_scores" {
  let y = [
    [1.0, 0.0, 2.0],
    [0.0, 3.0, 1.0],
    [2.0, 1.0, 0.0],
    [3.0, 1.0, 2.0],
    [1.0, 2.0, 3.0],
    [2.0, 0.0, 2.0],
  ]
  let x = [
    [0.5, 1.0],
    [1.0, 0.5],
    [1.5, 2.0],
    [2.5, 1.5],
    [1.0, 3.0],
    [2.0, 2.5],
  ]
  let r = @src.skbio_rda(y, x, 1)
  // scores are sign-ambiguous; compare magnitudes
  assert_true(
    @moonbit.assert_num_close_mag(r.sample_scores[0][0], 0.039104, 1.0e-3),
  )
  assert_true(
    @moonbit.assert_num_close_mag(r.sample_scores[1][0], 0.998972, 1.0e-3),
  )
  assert_true(
    @moonbit.assert_num_close_mag(r.feature_scores[0][0], 1.939639, 1.0e-3),
  )
  assert_true(
    @moonbit.assert_num_close_mag(r.feature_scores[1][0], 0.643055, 1.0e-3),
  )
}

///|
test "skbio_cca_eigenvalues" {
  let y = [
    [1.0, 0.0, 2.0],
    [0.0, 3.0, 1.0],
    [2.0, 1.0, 0.0],
    [3.0, 1.0, 2.0],
    [1.0, 2.0, 3.0],
    [2.0, 0.0, 2.0],
  ]
  let x = [
    [0.5, 1.0],
    [1.0, 0.5],
    [1.5, 2.0],
    [2.5, 1.5],
    [1.0, 3.0],
    [2.0, 2.5],
  ]
  let r = @src.skbio_cca(y, x, 1)
  assert_eq(r.eigvals.length(), 4)
  assert_true(@moonbit.assert_num_close(r.eigvals[0], 0.101833, 1.0e-4))
  assert_true(@moonbit.assert_num_close(r.eigvals[1], 0.019834, 1.0e-4))
  assert_true(@moonbit.assert_num_close(r.eigvals[2], 0.232221, 1.0e-4))
  assert_true(@moonbit.assert_num_close(r.eigvals[3], 0.090689, 1.0e-4))
  assert_true(
    @moonbit.assert_num_close(r.proportion_explained[0], 0.229055, 1.0e-4),
  )
  assert_true(
    @moonbit.assert_num_close(r.proportion_explained[2], 0.522341, 1.0e-4),
  )
}

///|
test "skbio_cca_scores" {
  let y = [
    [1.0, 0.0, 2.0],
    [0.0, 3.0, 1.0],
    [2.0, 1.0, 0.0],
    [3.0, 1.0, 2.0],
    [1.0, 2.0, 3.0],
    [2.0, 0.0, 2.0],
  ]
  let x = [
    [0.5, 1.0],
    [1.0, 0.5],
    [1.5, 2.0],
    [2.5, 1.5],
    [1.0, 3.0],
    [2.0, 2.5],
  ]
  let r = @src.skbio_cca(y, x, 1)
  assert_true(
    @moonbit.assert_num_close_mag(r.sample_scores[0][0], 0.24825, 1.0e-3),
  )
  assert_true(
    @moonbit.assert_num_close_mag(r.sample_scores[1][0], 1.00457, 1.0e-3),
  )
  assert_true(
    @moonbit.assert_num_close_mag(r.feature_scores[0][0], 1.26215, 1.0e-3),
  )
  assert_true(
    @moonbit.assert_num_close_mag(r.feature_scores[1][0], 1.25320, 1.0e-3),
  )
}

///|
test "skbio_pcoa" {
  let dm = [
    [0.0, 1.0, 2.0, 3.0],
    [1.0, 0.0, 1.0, 2.0],
    [2.0, 1.0, 0.0, 1.0],
    [3.0, 2.0, 1.0, 0.0],
  ]
  let r = @src.skbio_pcoa(dm)
  assert_true(@moonbit.assert_num_close(r.eigvals[0], 5.0, 1.0e-9))
  assert_true(@moonbit.assert_num_close(r.eigvals[1], 0.0, 1.0e-9))
  assert_true(@moonbit.assert_num_close(r.proportion_explained[0], 1.0, 1.0e-9))
  // samples are sign-ambiguous (eigenvector sign)
  assert_true(@moonbit.assert_num_close_mag(r.samples[0][0], 1.5, 1.0e-6))
  assert_true(@moonbit.assert_num_close_mag(r.samples[1][0], 0.5, 1.0e-6))
  assert_true(@moonbit.assert_num_close_mag(r.samples[3][0], 1.5, 1.0e-6))
}

///|
test "skbio_pcoa_biplot" {
  let dm = [
    [0.0, 1.0, 2.0, 3.0],
    [1.0, 0.0, 1.0, 2.0],
    [2.0, 1.0, 0.0, 1.0],
    [3.0, 2.0, 1.0, 0.0],
  ]
  let r = @src.skbio_pcoa(dm)
  let y = [[1.0, 4.0], [2.0, 3.0], [3.0, 2.0], [4.0, 1.0]]
  let feat = @src.skbio_pcoa_biplot(r.samples, r.eigvals, y)
  assert_true(@moonbit.assert_num_close_mag(feat[0][0], 1.0, 1.0e-6))
  assert_true(@moonbit.assert_num_close_mag(feat[1][0], 1.0, 1.0e-6))
}

///|
test "skbio_e_and_f_matrix" {
  let dm = [
    [0.0, 1.0, 2.0, 3.0],
    [1.0, 0.0, 1.0, 2.0],
    [2.0, 1.0, 0.0, 1.0],
    [3.0, 2.0, 1.0, 0.0],
  ]
  let e = @src.skbio_e_matrix(dm)
  assert_true(@moonbit.assert_num_close(e[0][1], -0.5, 1.0e-9))
  assert_true(@moonbit.assert_num_close(e[0][3], -4.5, 1.0e-9))
  let f = @src.skbio_f_matrix(e)
  assert_true(@moonbit.assert_num_close(f[0][0], 2.25, 1.0e-9))
  assert_true(@moonbit.assert_num_close(f[1][1], 0.25, 1.0e-9))
  assert_true(@moonbit.assert_num_close(f[0][3], -2.25, 1.0e-9))
}

///|
test "skbio_scale_corr_meanstd_svdrank" {
  // scale (center only)
  let a = [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]
  let scaled = @src.skbio_scale(a, true, false, 0)
  assert_true(@moonbit.assert_num_close(scaled[0][0], -1.5, 1.0e-9))
  assert_true(@moonbit.assert_num_close(scaled[1][0], 1.5, 1.0e-9))
  // corr
  let x = [[1.0, 4.0], [2.0, 3.0], [3.0, 2.0], [4.0, 1.0]]
  let y = [[1.0, 0.0], [0.0, 1.0], [1.0, 1.0], [2.0, 2.0]]
  let c = @src.skbio_corr(x, y)
  assert_true(@moonbit.assert_num_close(c[0][0], 0.632456, 1.0e-5))
  assert_true(@moonbit.assert_num_close(c[0][1], 0.948683, 1.0e-5))
  assert_true(@moonbit.assert_num_close(c[1][0], -0.632456, 1.0e-5))
  // mean_and_std
  let (m, s) = @src.skbio_mean_and_std(x, 0)
  assert_true(@moonbit.assert_num_close(m[0], 2.5, 1.0e-9))
  assert_true(@moonbit.assert_num_close(s[0], 1.118034, 1.0e-5))
  // svd_rank
  assert_eq(@src.skbio_svd_rank([3.0, 2.0, 0.0, 0.0], 4, 4), 2)
}

// ============================================================
// skbio_pwmantel (partial Mantel)
// ============================================================

///|
test "skbio_pwmantel_identical_x_y" {
  let x = [[0.0, 1.0, 2.0], [1.0, 0.0, 1.0], [2.0, 1.0, 0.0]]
  let c = [[0.0, 3.0, 1.0], [3.0, 0.0, 2.0], [1.0, 2.0, 0.0]]
  // x == y → partial corr 恒为 1（只要 x 与 c 不完全线性相关）
  let r = @src.skbio_pwmantel(x, x, c, 999, 42)
  assert_true(@moonbit.assert_num_close(r.corr_coeff, 1.0, 1.0e-6))
  assert_eq(r.n, 3)
  assert_true(r.p_value > 0.0 && r.p_value <= 1.0)
}

///|
test "skbio_pwmantel_bounds" {
  let x = [[0.0, 1.0, 2.0], [1.0, 0.0, 1.0], [2.0, 1.0, 0.0]]
  let y = [[0.0, 2.0, 7.0], [2.0, 0.0, 5.0], [7.0, 5.0, 0.0]]
  let c = [[0.0, 2.0, 1.0], [2.0, 0.0, 3.0], [1.0, 3.0, 0.0]]
  let r = @src.skbio_pwmantel(x, y, c, 99, 7)
  assert_eq(r.n, 3)
  assert_true(r.corr_coeff >= -1.0 && r.corr_coeff <= 1.0)
  assert_true(r.p_value > 0.0 && r.p_value <= 1.0)
}

// ============================================================
// 第 25 项：OrdinationResults 多段文本
// ============================================================

///|
test "skbio_pcoa_to_text_sections" {
  // 3 点等距线段 DM → PCoA 一维结构：eigvals ≈ [2,0,0]，prop ≈ [1,0,0]，
  // 样本第一维 = [-1,0,1]（符号不定，反相约束）
  let dm = [[0.0, 1.0, 2.0], [1.0, 0.0, 1.0], [2.0, 1.0, 0.0]]
  let result = @src.skbio_pcoa(dm)
  let text = @src.skbio_pcoa_to_text(
    result,
    ["s1", "s2", "s3"],
    dims=2,
  )
  // 三段标题
  assert_true(text.contains("samples\t3\t2"))
  assert_true(text.contains("Eigvals\t3"))
  assert_true(text.contains("Proportion explained\t3"))
  // 行结构：s1/s2/s3 各 2 列坐标
  assert_true(text.contains("s1\t") && text.contains("s2\t") && text.contains("s3\t"))
  // 首特征值 ≈ 2（文本级锚点）
  assert_true(text.contains("2.000000"))
  // prop[0] ≈ 1
  assert_true(text.contains("1.000000"))
  // names 长度不匹配 → 空串哨兵
  assert_eq(@src.skbio_pcoa_to_text(result, ["s1", "s2"]), "")
  // dims=0 → 全部维度（3 列）
  let text_all = @src.skbio_pcoa_to_text(
    result,
    ["s1", "s2", "s3"],
    dims=0,
  )
  assert_true(text_all.contains("samples\t3\t3"))
}

///|
test "skbio_pcoa_to_text_anchor_math" {
  // 数值锚点（非文本）：3 点线段 [-1,0,1] 嵌入
  let dm = [[0.0, 1.0, 2.0], [1.0, 0.0, 1.0], [2.0, 1.0, 0.0]]
  let result = @src.skbio_pcoa(dm)
  // 首特征值 = Σt² = 2
  assert_true(@moonbit.assert_num_close(result.eigvals[0], 2.0, 1.0e-6))
  assert_true(result.eigvals[1] < 1.0e-9)
  assert_true(result.eigvals[2] < 1.0e-9)
  // prop[0] = 1
  assert_true(@moonbit.assert_num_close(result.proportion_explained[0], 1.0, 1.0e-9))
  // 第一维样本坐标 = t（|x|=1, 0 反相；符号不定）
  let c0 = result.samples[0][0]
  let c1 = result.samples[1][0]
  let c2 = result.samples[2][0]
  assert_true(@moonbit.assert_num_close(c1.abs(), 0.0, 1.0e-9))
  assert_true(@moonbit.assert_num_close(c0.abs(), 1.0, 1.0e-6))
  assert_true(@moonbit.assert_num_close(c2.abs(), 1.0, 1.0e-6))
  // 反相
  assert_true(c0 * c2 < 0.0)
}
