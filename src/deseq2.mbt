///|
/// DESeq2 - Differential Expression Analysis for RNA-seq data.
/// Inspired by Bioconductor DESeq2 package.

///|
pub struct DESeqDataSet {
  counts : Array[Array[Int32]]
  row_names : Array[String]
  col_names : Array[String]
  design : Array[Array[Double]]
  size_factors : Array[Double]
  dispersions : Array[Double]
}

///|
pub fn DESeqDataSet::new(
  counts : Array[Array[Int32]],
  row_names : Array[String],
  col_names : Array[String],
  design : Array[Array[Double]],
) -> DESeqDataSet {
  let n_genes = counts.length()
  let n_samples = if counts.length() > 0 { counts[0].length() } else { 0 }

  DESeqDataSet::{
    counts,
    row_names,
    col_names,
    design,
    size_factors: Array::make(n_samples, 1.0),
    dispersions: Array::make(n_genes, 0.1),
  }
}

///|
pub struct DESeqResults {
  row_names : Array[String]
  base_mean : Array[Double]
  log2_fold_change : Array[Double]
  lfc_se : Array[Double]
  stat : Array[Double]
  p_value : Array[Double]
  padj : Array[Double]
}

///|
pub fn DESeqResults::new(
  row_names : Array[String],
  base_mean : Array[Double],
  log2_fold_change : Array[Double],
  lfc_se : Array[Double],
  stat : Array[Double],
  p_value : Array[Double],
  padj : Array[Double],
) -> DESeqResults {
  DESeqResults::{
    row_names,
    base_mean,
    log2_fold_change,
    lfc_se,
    stat,
    p_value,
    padj,
  }
}

///|
pub fn estimate_size_factors(dds : DESeqDataSet) -> DESeqDataSet {
  let n_genes = dds.counts.length()
  let n_samples = dds.col_names.length()

  let geo_means : Array[Double] = Array(capacity=0)
  for i = 0; i < n_genes; i = i + 1 {
    let gene_counts : Array[Double] = Array(capacity=0)
    for j = 0; j < n_samples; j = j + 1 {
      gene_counts.push(dds.counts[i][j].to_double())
    }
    geo_means.push(stat_geometric_mean(gene_counts))
  }

  let size_factors : Array[Double] = Array(capacity=0)
  for j = 0; j < n_samples; j = j + 1 {
    let ratios : Array[Double] = Array(capacity=0)
    for i = 0; i < n_genes; i = i + 1 {
      if geo_means[i] > 0.0 && dds.counts[i][j] > 0 {
        ratios.push(dds.counts[i][j].to_double() / geo_means[i])
      }
    }

    let median_val = if ratios.length() > 0 { stat_median(ratios) } else { 1.0 }
    size_factors.push(median_val)
  }

  let mut mean_sf = 0.0
  for sf in size_factors {
    mean_sf = mean_sf + sf
  }
  mean_sf = mean_sf / n_samples.to_double()

  let norm_sf : Array[Double] = Array(capacity=0)
  for sf in size_factors {
    norm_sf.push(sf / mean_sf)
  }

  DESeqDataSet::{
    counts: dds.counts,
    row_names: dds.row_names,
    col_names: dds.col_names,
    design: dds.design,
    size_factors: norm_sf,
    dispersions: dds.dispersions,
  }
}

///|
pub fn normalize_counts(dds : DESeqDataSet) -> Array[Array[Double]] {
  let n_genes = dds.counts.length()
  let n_samples = dds.col_names.length()

  let normalized : Array[Array[Double]] = Array(capacity=0)
  for i = 0; i < n_genes; i = i + 1 {
    let row : Array[Double] = Array(capacity=0)
    for j = 0; j < n_samples; j = j + 1 {
      if dds.size_factors[j] > 0.0 {
        row.push(dds.counts[i][j].to_double() / dds.size_factors[j])
      } else {
        row.push(dds.counts[i][j].to_double())
      }
    }
    normalized.push(row)
  }
  normalized
}

///|
pub fn log2_cpm(dds : DESeqDataSet) -> Array[Array[Double]] {
  let n_genes = dds.counts.length()
  let n_samples = dds.col_names.length()

  let normalized = normalize_counts(dds)

  let lib_sizes : Array[Double] = Array(capacity=0)
  for j = 0; j < n_samples; j = j + 1 {
    let mut sum = 0.0
    for i = 0; i < n_genes; i = i + 1 {
      sum = sum + normalized[i][j]
    }
    lib_sizes.push(sum)
  }

  let log2_cpm : Array[Array[Double]] = Array(capacity=0)
  for i = 0; i < n_genes; i = i + 1 {
    let row : Array[Double] = Array(capacity=0)
    for j = 0; j < n_samples; j = j + 1 {
      let cpm = if lib_sizes[j] > 0.0 {
        normalized[i][j] * 1000000.0 / lib_sizes[j]
      } else {
        0.0
      }
      row.push(if cpm > 0.0 { @math.ln(cpm) / @math.ln(2.0) } else { 0.0 })
    }
    log2_cpm.push(row)
  }
  log2_cpm
}

///|
/// 分散度估计（DESeq2 design-aware 教学级）：**组内方差**而非全样本方差——
/// design 第 2 列解释为 2 组指示符（≤0.5 对照/>0.5 处理），两组各自
/// norm 计数方差按 NB 参数化 α = (var/mean − 1)/mean 估计后样本量加权。
/// 组间倍数差异不再被计入方差（旧版全样本 var_obs 把 4× 组间差异混入 →
/// 分散度虚高 → Wald p 值反向不显著，2026-12-15 探针实证后修复）。
/// 组内计数恒定 → α 为负 → 夹下限 0.001（Poisson 级）。
/// 退化（单样本组/连续 design）回退全样本方差旧逻辑；prior 收缩混合保留。
pub fn estimate_dispersions(dds : DESeqDataSet) -> DESeqDataSet {
  let n_genes = dds.counts.length()
  let n_samples = dds.col_names.length()

  let normalized = normalize_counts(dds)

  let log_means : Array[Double] = Array(capacity=0)
  for i = 0; i < n_genes; i = i + 1 {
    let mut sum = 0.0
    for j = 0; j < n_samples; j = j + 1 {
      sum = sum + normalized[i][j]
    }
    log_means.push(
      if sum > 0.0 {
        @math.ln(sum / n_samples.to_double())
      } else {
        -10.0
      },
    )
  }

  let dispersions : Array[Double] = Array(capacity=0)
  for i = 0; i < n_genes; i = i + 1 {
    // 组内方差路径：design 第 2 列 2 组指示符
    let mut s0 = 0.0
    let mut n0 = 0.0
    let mut s1 = 0.0
    let mut n1 = 0.0
    for j = 0; j < n_samples; j = j + 1 {
      if dds.design[j][1] <= 0.5 {
        s0 = s0 + normalized[i][j]
        n0 = n0 + 1.0
      } else {
        s1 = s1 + normalized[i][j]
        n1 = n1 + 1.0
      }
    }
    if n0 >= 2.0 && n1 >= 2.0 {
      // 两非空组：组内 NB 参数化 α = (var/mean − 1)/mean，样本量加权
      let q0 = s0 / n0
      let q1 = s1 / n1
      let mut v0 = 0.0
      let mut v1 = 0.0
      for j = 0; j < n_samples; j = j + 1 {
        if dds.design[j][1] <= 0.5 {
          let d = normalized[i][j] - q0
          v0 = v0 + d * d
        } else {
          let d = normalized[i][j] - q1
          v1 = v1 + d * d
        }
      }
      v0 = v0 / (n0 - 1.0)
      v1 = v1 / (n1 - 1.0)
      let a0 = if q0 > 0.0 { (v0 / q0 - 1.0) / q0 } else { 0.1 }
      let a1 = if q1 > 0.0 { (v1 / q1 - 1.0) / q1 } else { 0.1 }
      let raw = (n0 * a0 + n1 * a1) / (n0 + n1)
      dispersions.push(if raw > 0.001 { raw } else { 0.001 })
    } else {
      // 退化回退：单样本组/连续 design/全 0 → 全样本方差旧逻辑
      let mut sum_counts = 0.0
      for j = 0; j < n_samples; j = j + 1 {
        sum_counts = sum_counts + dds.counts[i][j].to_double()
      }
      if sum_counts > 0.0 {
        let mu_hat = sum_counts / n_samples.to_double()
        let mut var_obs = 0.0
        for j = 0; j < n_samples; j = j + 1 {
          let diff = dds.counts[i][j].to_double() - mu_hat
          var_obs = var_obs + diff * diff
        }
        var_obs = var_obs / (n_samples - 1).to_double()
        if mu_hat > 0.0 {
          let disp_est = (var_obs / mu_hat - 1.0) / mu_hat
          dispersions.push(if disp_est > 0.001 { disp_est } else { 0.001 })
        } else {
          dispersions.push(0.1)
        }
      } else {
        dispersions.push(0.1)
      }
    }
  }

  let alpha = 0.1
  let beta = 0.5

  let final_dispersions : Array[Double] = Array(capacity=0)
  for i = 0; i < n_genes; i = i + 1 {
    let raw_disp = dispersions[i]
    let prior_disp = alpha * @math.exp(-beta * log_means[i])
    let weight = 1.0 / (1.0 / n_samples.to_double() + 1.0)
    final_dispersions.push((1.0 - weight) * prior_disp + weight * raw_disp)
  }

  DESeqDataSet::{
    counts: dds.counts,
    row_names: dds.row_names,
    col_names: dds.col_names,
    design: dds.design,
    size_factors: dds.size_factors,
    dispersions: final_dispersions,
  }
}

///|
fn pnorm(x : Double) -> Double {
  let t = 1.0 / (1.0 + 0.2316419 * x.abs())
  let d = 0.3989423 * @math.exp(-x * x / 2.0)
  let prob = d *
    t *
    (
      0.3193815 +
      t * (-0.3565638 + t * (1.781478 + t * (-1.821256 + t * 1.330274)))
    )
  if x >= 0.0 {
    1.0 - prob
  } else {
    prob
  }
}

///|
/// log 域 OLS 初值：y = log(norm)（≤0 记 0）——仅作 NB GLM IRLS 的起点
fn deseq2_ols_init(xs : Array[Double], ys : Array[Double]) -> (Double, Double) {
  let n = xs.length().to_double()
  let mut sum_x = 0.0
  let mut sum_y = 0.0
  let mut sum_xy = 0.0
  let mut sum_x2 = 0.0
  for j = 0; j < xs.length(); j = j + 1 {
    sum_x = sum_x + xs[j]
    sum_y = sum_y + ys[j]
    sum_xy = sum_xy + xs[j] * ys[j]
    sum_x2 = sum_x2 + xs[j] * xs[j]
  }
  let denom = n * sum_x2 - sum_x * sum_x
  let b1 = if denom != 0.0 { (n * sum_xy - sum_x * sum_y) / denom } else { 0.0 }
  let b0 = (sum_y - b1 * sum_x) / n
  (b0, b1)
}

///|
/// NB GLM IRLS 拟合（canonical log link，DESeq2 nbinomWaldTest 同框架教学级）：
///   η_j = β0 + β1·x_j，μ_j = sf_j·exp(η_j)
///   工作响应 z_j = η_j + (y_j − μ_j)/μ_j
///   权重 w_j = μ_j/(1 + α·μ_j)（NB 方差 μ + αμ² 的 Fisher 权重）
///   β ← (XᵀWX)⁻¹XᵀWz，X = [1, x]——2×2 解析逆，最多 25 步收敛 |Δβ|<1e-9
/// η 夹 ±30 防 exp 溢出；μ ≥ 1e-10 兜底；det ≤ 0（设计退化）提前跳出。
/// 0 计数天然处理（z_j = η − 1 有限，无需 log 域兜底）；低计数高噪声样本
/// 权重自动降低（旧版 log 域 OLS 无权重 → 1 vs 2 计数差异被放大成假显著）。
/// 返回 (β0, β1, SE(β1))，SE 来自最终 Fisher 信息 (XᵀWX)⁻¹[1][1]。
fn deseq2_irls_fit(
  xs : Array[Double],
  counts : Array[Int32],
  sfs : Array[Double],
  alpha : Double,
  b0_init : Double,
  b1_init : Double,
) -> (Double, Double, Double) {
  let n = xs.length()
  let mut b0 = b0_init
  let mut b1 = b1_init
  for _iter = 0; _iter < 25; _iter = _iter + 1 {
    let mut i00 = 0.0
    let mut i01 = 0.0
    let mut i11 = 0.0
    let mut g0 = 0.0
    let mut g1 = 0.0
    for j = 0; j < n; j = j + 1 {
      let eta = b0 + b1 * xs[j]
      let eta_c = if eta > 30.0 {
        30.0
      } else if eta < -30.0 {
        -30.0
      } else {
        eta
      }
      let mu = sfs[j] * @math.exp(eta_c)
      let safe_mu = if mu > 0.0000000001 { mu } else { 0.0000000001 }
      let w = safe_mu / (1.0 + alpha * safe_mu)
      let z = eta_c + (counts[j].to_double() - safe_mu) / safe_mu
      let x = xs[j]
      i00 = i00 + w
      i01 = i01 + w * x
      i11 = i11 + w * x * x
      g0 = g0 + w * z
      g1 = g1 + w * x * z
    }
    let det = i00 * i11 - i01 * i01
    if det <= 0.0 {
      break
    }
    let nb0 = (i11 * g0 - i01 * g1) / det
    let nb1 = (i00 * g1 - i01 * g0) / det
    let d0 = if nb0 > b0 { nb0 - b0 } else { b0 - nb0 }
    let d1 = if nb1 > b1 { nb1 - b1 } else { b1 - nb1 }
    b0 = nb0
    b1 = nb1
    if d0 < 0.000000001 && d1 < 0.000000001 {
      break
    }
  }
  // 最终 Fisher 信息 → SE(β1)
  let mut f00 = 0.0
  let mut f01 = 0.0
  let mut f11 = 0.0
  for j = 0; j < n; j = j + 1 {
    let eta = b0 + b1 * xs[j]
    let eta_c = if eta > 30.0 {
      30.0
    } else if eta < -30.0 {
      -30.0
    } else {
      eta
    }
    let mu = sfs[j] * @math.exp(eta_c)
    let safe_mu = if mu > 0.0000000001 { mu } else { 0.0000000001 }
    let w = safe_mu / (1.0 + alpha * safe_mu)
    let x = xs[j]
    f00 = f00 + w
    f01 = f01 + w * x
    f11 = f11 + w * x * x
  }
  let det = f00 * f11 - f01 * f01
  let se = if det > 0.0 { (f00 / det).sqrt() } else { 0.0 }
  (b0, b1, se)
}

///|
/// DESeq2 主流程（Wald 检验）——NB GLM IRLS 教学级对照：
///   - 均值拟合：NB GLM IRLS（log canonical link，权重 μ/(1+αμ)），替代旧版
///     log 域 OLS（无 NB 权重 → 低计数假显著/过分散真信号反向不显著）
///   - SE：最终 Fisher 信息 (XᵀWX)⁻¹ 对角元（官方 Wald 协方差的教学级近似，
///     不含分散度不确定性修正）
///   - z 统计量 = β1/SE，p = 2(1−Φ(|z|))（官方 Wald normal 近似同款）
///   - log2FC = β1/ln2（b1 为 ln 域斜率，ln→log2 换底是除法——issue #110
///     回归锚：旧版误乘 ln2 使 log2FC 与 lfc_se 双双缩水 ln2²≈0.48 倍），
///     lfc_se = SE/ln2，base_mean = mean(μ_j)
pub fn deseq(dds : DESeqDataSet) -> DESeqResults {
  let n_genes = dds.counts.length()
  let n_samples = dds.col_names.length()

  let base_mean : Array[Double] = Array(capacity=0)
  let log2_fold_change : Array[Double] = Array(capacity=0)
  let lfc_se : Array[Double] = Array(capacity=0)
  let stat : Array[Double] = Array(capacity=0)
  let p_value : Array[Double] = Array(capacity=0)

  let normalized = normalize_counts(dds)

  for i = 0; i < n_genes; i = i + 1 {
    // OLS 初值（log 域）
    let xs : Array[Double] = Array(capacity=0)
    let ys : Array[Double] = Array(capacity=0)
    for j = 0; j < n_samples; j = j + 1 {
      xs.push(dds.design[j][1])
      ys.push(
        if normalized[i][j] > 0.0 {
          @math.ln(normalized[i][j])
        } else {
          0.0
        },
      )
    }
    let (b0_ols, b1_ols) = deseq2_ols_init(xs, ys)

    // NB GLM IRLS 拟合（raw counts + size factors，天然处理 0 计数）
    let (b0, b1, se_b1) = deseq2_irls_fit(
      xs,
      dds.counts[i],
      dds.size_factors,
      dds.dispersions[i],
      b0_ols,
      b1_ols,
    )

    let mut sum_fitted = 0.0
    for j = 0; j < n_samples; j = j + 1 {
      let eta = b0 + b1 * xs[j]
      let eta_c = if eta > 30.0 {
        30.0
      } else if eta < -30.0 {
        -30.0
      } else {
        eta
      }
      sum_fitted = sum_fitted + dds.size_factors[j] * @math.exp(eta_c)
    }
    base_mean.push(sum_fitted / n_samples.to_double())

    // b1 为 ln 域斜率 → log2FC 换算是除以 ln2（旧版误乘 ln2 导致 log2FC
    // 缩水 0.693² ≈ 2.89 倍——探针 norm 4× 但 lfc=0.961 定位，连带修复）
    log2_fold_change.push(b1 / @math.ln(2.0))
    lfc_se.push(se_b1 / @math.ln(2.0))

    let z_stat = if se_b1 > 0.0 { b1 / se_b1 } else { 0.0 }
    stat.push(z_stat)

    p_value.push(2.0 * (1.0 - pnorm(z_stat.abs())))
  }

  let padj = deseq2_adjust_p_values(p_value)

  DESeqResults::new(
    dds.row_names,
    base_mean,
    log2_fold_change,
    lfc_se,
    stat,
    p_value,
    padj,
  )
}

///|
pub fn results(dds : DESeqDataSet, _contrast~ : Int32 = -1) -> DESeqResults {
  deseq(dds)
}

///|
fn deseq2_adjust_p_values(p_values : Array[Double]) -> Array[Double] {
  let n = p_values.length()
  if n == 0 {
    return []
  }

  let indices : Array[Int32] = Array(capacity=0)
  for i = 0; i < n; i = i + 1 {
    indices.push(i)
  }

  let sorted_indices = Array(capacity=0)
  for idx in indices {
    sorted_indices.push(idx)
  }
  for i = 0; i < n - 1; i = i + 1 {
    for j = 0; j < n - 1 - i; j = j + 1 {
      if p_values[sorted_indices[j]] > p_values[sorted_indices[j + 1]] {
        let tmp = sorted_indices[j]
        sorted_indices[j] = sorted_indices[j + 1]
        sorted_indices[j + 1] = tmp
      }
    }
  }

  let padj : Array[Double] = Array::make(n, 1.0)

  let mut min_padj = 1.0
  let mut i = n - 1
  while i >= 0 {
    let rank = (i + 1).to_double()
    let adj = p_values[sorted_indices[i]] * n.to_double() / rank
    if adj < min_padj {
      min_padj = adj
    }
    padj[sorted_indices[i]] = min_padj
    i = i - 1
  }

  let final_padj : Array[Double] = Array(capacity=0)
  for p in padj {
    final_padj.push(if p > 1.0 { 1.0 } else { p })
  }
  final_padj
}

///|
/// 对 Double 数组做原地排序（简单冒泡排序，测试用）
fn _ds2_sort_doubles(arr : Array[Double]) -> Array[Double] {
  let sorted : Array[Double] = Array(capacity=0)
  for v in arr {
    sorted.push(v)
  }
  let n = sorted.length()
  let mut i = 0
  while i < n - 1 {
    let mut j = 0
    while j < n - 1 - i {
      if sorted[j] > sorted[j + 1] {
        let tmp = sorted[j]
        sorted[j] = sorted[j + 1]
        sorted[j + 1] = tmp
      }
      j = j + 1
    }
    i = i + 1
  }
  sorted
}

///|
/// 数组中位数
fn _ds2_median(arr : Array[Double]) -> Double {
  let sorted = _ds2_sort_doubles(arr)
  let n = sorted.length()
  if n == 0 {
    return 0.0
  }
  if n % 2 == 1 {
    sorted[n / 2]
  } else {
    (sorted[n / 2 - 1] + sorted[n / 2]) / 2.0
  }
}

///|
/// DESeq2 lfcShrink "normal" prior_var 估计
///
/// 算法 (DESeq2 R 源码, DESeq2 1.34.x):
///   z_i = logFC_i / SE_i
///   prior_var = max((median(z^2) - 1) * median(SE^2), 0.01)
///
/// 解释：
///   在零假设 (logFC=0) 下 z ~ N(0,1), z^2 ~ chi2(1), median(z^2) ≈ 0.4555
///   median(z^2) - 1 衡量了"有信号"的程度
///   乘以 median(SE^2) 把 z-score scale 转回 logFC scale
///   最终 prior_var 被截尾在 0.01 以下
///
/// 这比硬编码 prior_var=0.5 精确得多///|
/// 公开：DESeq2 lfcShrink "normal" prior_var 估计
/// （暴露为公开函数以便测试和直接调用）
pub fn estimate_prior_var_for_shrink(
  logfcs : Array[Double],
  ses : Array[Double],
) -> Double {
  _ds2_estimate_prior_var(logfcs, ses)
}

///|
fn _ds2_estimate_prior_var(
  logfcs : Array[Double],
  ses : Array[Double],
) -> Double {
  let n = logfcs.length()
  if n == 0 {
    return 0.5
  }

  let z2 : Array[Double] = Array(capacity=0)
  let se2 : Array[Double] = Array(capacity=0)
  let mut i = 0
  while i < n {
    let se = ses[i]
    let safe_se = if se < 0.0000000001 { 0.0000000001 } else { se }
    let z = logfcs[i] / safe_se
    z2.push(z * z)
    se2.push(se * se)
    i = i + 1
  }

  let median_z2 = _ds2_median(z2)
  let median_se2 = _ds2_median(se2)

  // DESeq2 公式：prior_var = (median(z^2) - 1) * median(SE^2)
  // 但如果 median(z^2) < 1，说明信号不足，prior_var 用小值
  let prior_var_raw = (median_z2 - 1.0) * median_se2

  // 确保 prior_var > 0，否则用默认值
  let prior_var = if prior_var_raw > 0.01 { prior_var_raw } else { 0.01 }

  prior_var
}

///|
/// DESeq2 lfcShrink — 对 log2 fold change 做 shrinkage
///
/// 算法 DESeq2 "normal" method (DESeq2 1.34.x+):
///   - 从数据估计 prior_var（不是硬编码 0.5!）
///   - prior: logFC ~ Normal(0, prior_var)
///   - MAP posterior:
///       shrunk_lfc = prior_var * logFC / (SE^2 + prior_var)
///       shrunk_SE = sqrt(prior_var * SE^2 / (SE^2 + prior_var))
///
/// 参数:
///   - dds: DESeqDataSet（未使用，保留接口兼容）
///   - res: DESeqResults（含 log2_fold_change, lfc_se）
///   - coef: 对比系数索引（默认 -1 = 最后一个系数）
///
/// 返回: 新 DESeqResults，log2_fold_change 和 lfc_se 已 shrink
///
/// 与简化版 (硬编码 prior_var=0.5) 的差异：
///   prior_var 从数据估计 → 更精确的 shrinkage 强度
///   高表达基因（低 SE^2）被 shrink 得少
///   低表达基因（高 SE^2）被 shrink 得多
///
/// 例:
///   let res_shrunk = lfc_shrink(dds, res)
///   // res_shrunk.log2_fold_change 比 res.log2_fold_change 更接近 0
pub fn lfc_shrink(
  _dds : DESeqDataSet,
  res : DESeqResults,
  coef~ : Int32 = -1,
) -> DESeqResults {
  ignore(coef)
  let n_genes = res.log2_fold_change.length()

  let shrunk_lfc : Array[Double] = Array(capacity=0)
  let shrunk_se : Array[Double] = Array(capacity=0)

  // DESeq2 "normal" method: 从数据估计 prior_var
  let prior_var = _ds2_estimate_prior_var(res.log2_fold_change, res.lfc_se)

  let mut i = 0
  while i < n_genes {
    let raw_lfc = res.log2_fold_change[i]
    let raw_se = res.lfc_se[i]

    let se2 = raw_se * raw_se

    // 公式: shrunk = prior_var * lfc / (se2 + prior_var)
    shrunk_lfc.push(prior_var * raw_lfc / (se2 + prior_var))

    // shrunk_se^2 = se2 * prior_var / (se2 + prior_var)
    let shrunk_var = se2 * prior_var / (se2 + prior_var)
    shrunk_se.push(shrunk_var.sqrt())

    i = i + 1
  }

  DESeqResults::new(
    res.row_names,
    res.base_mean,
    shrunk_lfc,
    shrunk_se,
    res.stat,
    res.p_value,
    res.padj,
  )
}

///|
pub fn significant_genes(
  results : DESeqResults,
  alpha~ : Double = 0.05,
  lfc_threshold~ : Double = 0.0,
) -> Array[String] {
  let genes : Array[String] = Array(capacity=0)
  for i = 0; i < results.row_names.length(); i = i + 1 {
    if results.padj[i] < alpha &&
      results.log2_fold_change[i].abs() > lfc_threshold {
      genes.push(results.row_names[i])
    }
  }
  genes
}

///|
pub fn top_genes(
  results : DESeqResults,
  n~ : Int32 = 10,
) -> Array[(String, Double, Double)] {
  let n_genes = results.row_names.length()
  let actual_n = if n < n_genes { n } else { n_genes }

  let indices : Array[Int32] = Array(capacity=0)
  for i = 0; i < n_genes; i = i + 1 {
    indices.push(i)
  }

  let sorted_indices = Array(capacity=0)
  for idx in indices {
    sorted_indices.push(idx)
  }
  for i = 0; i < n_genes - 1; i = i + 1 {
    for j = 0; j < n_genes - 1 - i; j = j + 1 {
      if results.padj[sorted_indices[j]] > results.padj[sorted_indices[j + 1]] {
        let tmp = sorted_indices[j]
        sorted_indices[j] = sorted_indices[j + 1]
        sorted_indices[j + 1] = tmp
      }
    }
  }

  let top : Array[(String, Double, Double)] = Array(capacity=0)
  for i = 0; i < actual_n; i = i + 1 {
    let idx = sorted_indices[i]
    top.push(
      (results.row_names[idx], results.log2_fold_change[idx], results.padj[idx]),
    )
  }
  top
}

///|
pub fn sample_deseq_dataset() -> DESeqDataSet {
  let genes = [
    "GeneA", "GeneB", "GeneC", "GeneD", "GeneE", "GeneF", "GeneG", "GeneH", "GeneI",
    "GeneJ", "GeneK", "GeneL", "GeneM", "GeneN", "GeneO", "GeneP", "GeneQ", "GeneR",
    "GeneS", "GeneT",
  ]
  let samples = ["Ctrl1", "Ctrl2", "Ctrl3", "Treat1", "Treat2", "Treat3"]

  let counts : Array[Array[Int32]] = Array(capacity=0)
  for i = 0; i < 20; i = i + 1 {
    let row : Array[Int32] = Array(capacity=0)
    let base = 100.0 + i.to_double() * 50.0

    for j = 0; j < 3; j = j + 1 {
      let noise = ((i * 7 + j * 13) % 20 - 10).to_double() * 0.1
      row.push((base * (1.0 + noise)).to_int())
    }

    for j = 3; j < 6; j = j + 1 {
      let fold_change = if i < 5 { 2.5 } else if i >= 15 { 0.4 } else { 1.0 }
      let noise = ((i * 7 + j * 13) % 20 - 10).to_double() * 0.1
      row.push((base * fold_change * (1.0 + noise)).to_int())
    }

    counts.push(row)
  }

  let design : Array[Array[Double]] = [
    [1.0, 0.0],
    [1.0, 0.0],
    [1.0, 0.0],
    [1.0, 1.0],
    [1.0, 1.0],
    [1.0, 1.0],
  ]

  DESeqDataSet::new(counts, genes, samples, design)
}
