///|
/// DESeq2 推断增强 — 第 44 项交付（DESeq2 官方 API 增量补齐，核心 deseq2.mbt 已有的
/// size factors / 分散度 / Wald / lfcShrink / VST 之外补齐官方标志件）：
///
///   - cooks_distance:  DESeq2 results(cooksCutoff) 默认离群诊断——Cook's distance
///   - nbinom_lrt:      DESeq2 nbinomLRT——似然比检验（Wald 之外的官方第二检验）
///   - independent_filtering: DESeq2 results(independentFiltering=TRUE) 默认行为
///   - rlog:            DESeq2 官方两个方差稳定变换之一（vst 之外的另一个）
///   - plot_ma_data:    DESeq2 plotMA 数据形态
///   - collapse_replicates: DESeq2 collapseReplicates——重复样本合并
///
/// 教学级实现诚实声明：
///   - 均值拟合复用 deseq2.mbt 的 log 域 OLS 框架（教学级，非官方 IRLS NB GLM 全流程）
///   - Cook's distance 用 NB Pearson 残差 + 2×2 设计杠杆近似（官方用 NB GLM 权重矩阵）
///   - independent filtering 简化为分箱候选阈值 + 子集 BH（官方 genefilter::filtered_p
///     的 p 阈值单调合并细节未完全复刻，被滤基因 padj = max(原 padj, 保留集最大 padj))
///   - rlog 权重用 NB 方差型收缩 w = 1/(1 + α·norm)（官方 parametric fit σ²(mean) 先验）

// ===========================================================================
// 内部 helper
// ===========================================================================

///|
/// 负二项对数似然（size = 1/α 参数化，与 DESeq2 NB GLM 同式）：
///   ll = lgamma(y+size) − lgamma(size) − lgamma(y+1)
///        + size·ln(p) + y·ln(1−p)，  p = size/(size+μ)
fn ds2_nb_loglik(y : Double, mu : Double, alpha : Double) -> Double {
  let safe_mu = if mu > 0.0000000001 { mu } else { 0.0000000001 }
  let safe_alpha = if alpha > 0.000001 { alpha } else { 0.000001 }
  let size = 1.0 / safe_alpha
  let p = size / (size + safe_mu)
  lgamma(y + size) -
  lgamma(size) -
  lgamma(y + 1.0) +
  size * @math.ln(p) +
  y * @math.ln(1.0 - p)
}

// ===========================================================================
// Cook's distance（DESeq2 cooksCutoff 对照）
// ===========================================================================

///|
/// Cook's distance——DESeq2 results() 默认 cooksCutoff=4 的离群诊断对照。
///
/// 每基因每样本：
///   μ_ij = sf_j · q_g（g = design 第 2 列指示的组；q_g = 组内 norm 计数算术均值，
///          即 2 组指示符设计下 NB GLM 的 MLE 解析解，与 nbinom_lrt 同框架）
///   r_ij = (y_ij − μ_ij) / sqrt(μ_ij + α_i·μ_ij²)   （NB Pearson 残差）
///   杠杆 h_j 由 2×2 设计 [1, x] 与权重 w_j = 1/(μ_ij + α_i·μ_ij²) 计算：
///     h_j = w_j·(C − 2·x_j·B + x_j²·A)/det，  A=Σw, B=Σw·x, C=Σw·x², det=AC−B²
///   Cook_ij = r_ij² · h_j / (2·(1−h_j)²)     （p=2 个参数）
///
/// 返回 [n_genes][n_samples] 的 Cook 距离矩阵；det ≤ 0（设计退化）时该行为 0。
/// 教学级：官方用 NB GLM 权重矩阵全参数杠杆，此处 2×2 近似 + Pearson 残差。
pub fn cooks_distance(dds : DESeqDataSet) -> Array[Array[Double]] {
  let n_genes = dds.counts.length()
  let n_samples = dds.col_names.length()
  let normalized = normalize_counts(dds)
  let out : Array[Array[Double]] = Array(capacity=0)
  for i = 0; i < n_genes; i = i + 1 {
    let row : Array[Double] = Array::make(n_samples, 0.0)
    // 组均值（design 第 2 列 ≤ 0.5 → 对照组，> 0.5 → 处理组）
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
    let q_ctrl = if n0 > 0.0 { s0 / n0 } else { 0.0 }
    let q_treat = if n1 > 0.0 { s1 / n1 } else { 0.0 }
    let alpha = dds.dispersions[i]
    let xs : Array[Double] = Array(capacity=0)
    let mus : Array[Double] = Array(capacity=0)
    let rs : Array[Double] = Array(capacity=0)
    let ws : Array[Double] = Array(capacity=0)
    for j = 0; j < n_samples; j = j + 1 {
      let x_j = dds.design[j][1]
      xs.push(x_j)
      let q = if x_j <= 0.5 { q_ctrl } else { q_treat }
      let mu = dds.size_factors[j] * q
      let safe_mu = if mu > 0.5 { mu } else { 0.5 }
      mus.push(safe_mu)
      let diff = dds.counts[i][j].to_double() - safe_mu
      let denom = safe_mu + alpha * safe_mu * safe_mu
      rs.push(diff / denom.sqrt())
      ws.push(1.0 / denom)
    }
    let mut sa = 0.0
    let mut sb = 0.0
    let mut sc = 0.0
    for j = 0; j < n_samples; j = j + 1 {
      sa = sa + ws[j]
      sb = sb + ws[j] * xs[j]
      sc = sc + ws[j] * xs[j] * xs[j]
    }
    let det = sa * sc - sb * sb
    if det > 0.0 {
      for j = 0; j < n_samples; j = j + 1 {
        let h_raw = ws[j] * (sc - 2.0 * xs[j] * sb + xs[j] * xs[j] * sa) / det
        let h = if h_raw < 0.999 {
          if h_raw > 0.0 {
            h_raw
          } else {
            0.0
          }
        } else {
          0.999
        }
        let one_minus = 1.0 - h
        row[j] = rs[j] * rs[j] * h / (2.0 * one_minus * one_minus)
      }
    }
    out.push(row)
  }
  out
}

// ===========================================================================
// nbinomLRT（DESeq2 似然比检验对照）
// ===========================================================================

///|
/// nbinomLRT——DESeq2 官方第二检验对照（似然比检验）。
///
/// design 第 2 列解释为 2 组指示符（≤0.5 → 对照组，>0.5 → 处理组）。
/// 对每基因用 NB GLM 的 MLE 解析解（2 组指示符设计下 μ_ij = sf_j·q_g）：
///   full 模型：q_ctrl / q_treat 分别取各组 norm 计数算术均值
///   reduced 模型：q_all 取全样本 norm 计数算术均值（共同均值——full 参数
///                空间嵌套 reduced → ll_full ≥ ll_reduced 数学保证）
///   LRT = 2·(ll_full − ll_reduced) ~ χ²(1)
///   p 值 = 2·(1 − Φ(√LRT))（χ²(1) 与 N(0,1)² 等价）
///
/// NB 对数似然用 lgamma（size = 1/α 参数化）。含 0 计数样本时 NB 似然天然
/// 稳定（无需 log 域兜底——log 域 OLS 拟合在 0 计数下会把截距拉偏导致
/// LRT 退化，故本实现不用 log 域回归）。全 0 组 q=0 时 μ 兜底 1e-10。
/// log2FC = log2(q_treat/q_ctrl)（任一组全 0 → 教学级哨兵 0.0）；
/// stat = sign(Δq)·√LRT，lfc_se = |log2FC|/√LRT（LRT=0 时 0）——教学级近似。
pub fn nbinom_lrt(dds : DESeqDataSet) -> DESeqResults {
  let n_genes = dds.counts.length()
  let n_samples = dds.col_names.length()
  let normalized = normalize_counts(dds)
  let base_mean : Array[Double] = Array(capacity=0)
  let log2_fold_change : Array[Double] = Array(capacity=0)
  let lfc_se : Array[Double] = Array(capacity=0)
  let stat : Array[Double] = Array(capacity=0)
  let p_value : Array[Double] = Array(capacity=0)
  for i = 0; i < n_genes; i = i + 1 {
    // 组均值（NB 2 组 MLE 解析解）
    let mut s0 = 0.0
    let mut n0 = 0.0
    let mut s1 = 0.0
    let mut n1 = 0.0
    let mut s_all = 0.0
    for j = 0; j < n_samples; j = j + 1 {
      let norm_j = normalized[i][j]
      s_all = s_all + norm_j
      if dds.design[j][1] <= 0.5 {
        s0 = s0 + norm_j
        n0 = n0 + 1.0
      } else {
        s1 = s1 + norm_j
        n1 = n1 + 1.0
      }
    }
    let q0 = if n0 > 0.0 { s0 / n0 } else { 0.0 }
    let q1 = if n1 > 0.0 { s1 / n1 } else { 0.0 }
    let q_all = s_all / n_samples.to_double()
    let alpha = dds.dispersions[i]
    // full 模型似然（组均值 μ）
    let mut ll_full = 0.0
    let mut sum_fitted = 0.0
    for j = 0; j < n_samples; j = j + 1 {
      let q = if dds.design[j][1] <= 0.5 { q0 } else { q1 }
      let mu = dds.size_factors[j] * q
      ll_full = ll_full + ds2_nb_loglik(dds.counts[i][j].to_double(), mu, alpha)
      sum_fitted = sum_fitted +
        (if mu > 0.0000000001 { mu } else { 0.0000000001 })
    }
    // reduced 模型（共同均值，嵌套于 full → ll_full ≥ ll_reduced）
    let mut ll_reduced = 0.0
    for j = 0; j < n_samples; j = j + 1 {
      let mu = dds.size_factors[j] * q_all
      ll_reduced = ll_reduced +
        ds2_nb_loglik(dds.counts[i][j].to_double(), mu, alpha)
    }
    let lr_raw = 2.0 * (ll_full - ll_reduced)
    let lr = if lr_raw > 0.0 { lr_raw } else { 0.0 }
    // χ²(1) p 值：p = 2·(1 − Φ(√LRT))
    let p = 2.0 * (1.0 - pnorm(lr.sqrt()))
    let lfc = if q0 > 0.0 && q1 > 0.0 {
      @math.ln(q1 / q0) / @math.ln(2.0)
    } else {
      0.0
    }
    let sqrt_lr = lr.sqrt()
    let stat_v = if q1 >= q0 { sqrt_lr } else { -sqrt_lr }
    base_mean.push(sum_fitted / n_samples.to_double())
    log2_fold_change.push(lfc)
    lfc_se.push(if lr > 0.0 { lfc.abs() / sqrt_lr } else { 0.0 })
    stat.push(stat_v)
    p_value.push(p)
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

// ===========================================================================
// independent filtering（DESeq2 results 默认行为对照）
// ===========================================================================

///|
/// independent filtering——DESeq2 results(independentFiltering=TRUE) 默认行为对照。
///
/// 算法（教学级简化，官方 genefilter::filtered_p + DESeq2 independentFiltering）：
///   1. 非零 baseMean 基因按 baseMean 降序等数分 num_bins 箱
///   2. 每箱下界 baseMean 为候选阈值 θ
///   3. 对每候选 θ：子集 {baseMean ≥ θ} 重新 BH，记录显著数 #(padj_sub < alpha)
///   4. 取显著数最大的候选 θ*（并列保留先评估者 = 更小子集优先）
///   5. 保留集（≥θ*）：padj = max(子集 BH, p_thr)；被滤集（<θ*）：
///      padj = max(原 padj, p_thr)，其中 p_thr = θ* 所在箱内的最大原 p 值
///
/// 被滤基因 padj 只会上调（单调性）；低表达真显著在全集候选下自然保留。
pub fn independent_filtering(
  res : DESeqResults,
  alpha~ : Double = 0.1,
  num_bins~ : Int32 = 40,
) -> DESeqResults {
  let n = res.row_names.length()
  if n == 0 {
    return res
  }
  // 非零 baseMean 基因索引（原序收集后插入排序降序）
  let idx : Array[Int32] = Array(capacity=0)
  for i = 0; i < n; i = i + 1 {
    if res.base_mean[i] > 0.0 {
      idx.push(i)
    }
  }
  let m = idx.length()
  if m == 0 {
    return res
  }
  for a = 1; a < m; a = a + 1 {
    let key = idx[a]
    let key_v = res.base_mean[key]
    let mut b = a - 1
    while b >= 0 && res.base_mean[idx[b]] < key_v {
      idx[b + 1] = idx[b]
      b = b - 1
    }
    idx[b + 1] = key
  }
  // 等数分箱：每箱下界 baseMean 为候选阈值
  let nb = if num_bins < 1 { 1 } else { num_bins }
  let bin_size = (m + nb - 1) / nb
  if bin_size < 1 {
    return res
  }
  let thresholds : Array[Double] = Array(capacity=0)
  let mut start = 0
  while start < m {
    let end = if start + bin_size < m { start + bin_size } else { m }
    // 箱 [start, end) 按 baseMean 降序 → 最小 baseMean 在箱尾
    thresholds.push(res.base_mean[idx[end - 1]])
    start = start + bin_size
  }
  // 每候选阈值：子集 BH → 显著数；取显著数最大者（并列保留先评估者）
  let mut best_sig = -1
  let mut best_theta = 0.0
  let mut best_padj : Array[Double] = Array(capacity=0)
  let mut best_sub_max = 1.0
  let mut best_p_thr = 0.0
  for th in thresholds {
    let sub : Array[Int32] = Array(capacity=0)
    for i = 0; i < n; i = i + 1 {
      if res.base_mean[i] >= th {
        sub.push(i)
      }
    }
    let sub_p : Array[Double] = Array(capacity=0)
    for i in sub {
      sub_p.push(res.p_value[i])
    }
    let sub_padj = deseq2_adjust_p_values(sub_p)
    let mut sig = 0
    let mut sub_max = 0.0
    let mut p_max = 0.0
    for k = 0; k < sub_padj.length(); k = k + 1 {
      if sub_padj[k] < alpha {
        sig = sig + 1
      }
      if sub_padj[k] > sub_max {
        sub_max = sub_padj[k]
      }
      if sub_p[k] > p_max {
        p_max = sub_p[k]
      }
    }
    if sig > best_sig {
      best_sig = sig
      best_theta = th
      best_padj = sub_padj
      best_sub_max = sub_max
      best_p_thr = p_max
    }
  }
  // 合并：保留集 padj = max(子集 BH, p_thr)；被滤集 padj = max(原 padj, p_thr)
  let padj : Array[Double] = Array::make(n, 1.0)
  let mut k = 0
  for i = 0; i < n; i = i + 1 {
    if res.base_mean[i] >= best_theta {
      let v = if best_padj[k] > best_p_thr { best_padj[k] } else { best_p_thr }
      padj[i] = if v > 1.0 { 1.0 } else { v }
      k = k + 1
    } else {
      let v = if res.padj[i] > best_p_thr { res.padj[i] } else { best_p_thr }
      padj[i] = if v > 1.0 { 1.0 } else { v }
    }
  }
  ignore(best_sub_max)
  DESeqResults::new(
    res.row_names,
    res.base_mean,
    res.log2_fold_change,
    res.lfc_se,
    res.stat,
    res.p_value,
    padj,
  )
}

// ===========================================================================
// rlog（DESeq2 官方变换对照）
// ===========================================================================

///|
/// rlog——DESeq2 官方两个方差稳定变换之一（regularized logarithm）对照。
///
/// 教学级实现：对每基因每样本
///   log2_norm_ij = log2(norm_ij + 1)
///   prior_log_i  = log2(基因平均 norm + 1)
///   shrunk_ij    = w_ij·log2_norm_ij + (1−w_ij)·prior_log_i
///   w_ij = 1/(1 + α_i·norm_ij)    （NB 方差型收缩权重）
///
/// 低计数（方差大）权重小 → 向基因均值收缩；高计数权重大 → 保留观测。
/// 教学级近似声明：官方 rlog 用 parametric fit σ²(mean) 先验做 BLUS 型收缩，
/// 此处用 NB 方差权重收缩，性质同向（稳定低计数基因的方差）。
pub fn rlog(dds : DESeqDataSet) -> Array[Array[Double]] {
  let n_genes = dds.counts.length()
  let n_samples = dds.col_names.length()
  let normalized = normalize_counts(dds)
  let ln2 = @math.ln(2.0)
  let out : Array[Array[Double]] = Array(capacity=0)
  for i = 0; i < n_genes; i = i + 1 {
    let alpha = dds.dispersions[i]
    let mut mean_norm = 0.0
    for j = 0; j < n_samples; j = j + 1 {
      mean_norm = mean_norm + normalized[i][j]
    }
    mean_norm = mean_norm / n_samples.to_double()
    let prior_log = @math.ln(mean_norm + 1.0) / ln2
    let row : Array[Double] = Array(capacity=0)
    for j = 0; j < n_samples; j = j + 1 {
      let norm_j = normalized[i][j]
      let log2_v = @math.ln(norm_j + 1.0) / ln2
      let w = 1.0 / (1.0 + alpha * norm_j)
      row.push(w * log2_v + (1.0 - w) * prior_log)
    }
    out.push(row)
  }
  out
}

// ===========================================================================
// plotMA 数据形态
// ===========================================================================

///|
/// plotMA 数据形态——DESeq2 plotMA 对照：每基因 (gene, log10(baseMean),
/// log2FC, 是否显著 padj < alpha)。baseMean ≤ 0 时 log10 项记 0。
pub fn plot_ma_data(
  res : DESeqResults,
  alpha~ : Double = 0.1,
) -> Array[(String, Double, Double, Bool)] {
  let n = res.row_names.length()
  let ln10 = @math.ln(10.0)
  let out : Array[(String, Double, Double, Bool)] = Array(capacity=0)
  for i = 0; i < n; i = i + 1 {
    let log10_base = if res.base_mean[i] > 0.0 {
      @math.ln(res.base_mean[i]) / ln10
    } else {
      0.0
    }
    out.push(
      (
        res.row_names[i],
        log10_base,
        res.log2_fold_change[i],
        res.padj[i] < alpha,
      ),
    )
  }
  out
}

// ===========================================================================
// collapseReplicates
// ===========================================================================

///|
/// collapse_replicates——DESeq2 collapseReplicates 对照：按组索引合并重复样本列。
///
///   - 计数：同组样本列求和
///   - size factors：同组求和（官方 collapseReplicates 对 sizeFactors 求和）
///   - design：每组取组内第一个样本的 design 行
///   - dispersions / row_names 保留
///
/// groups 长度 ≠ 样本数、含负值、或 new_col_names 长度 ≠ 组数 k = max(groups)+1
/// 时原样返回 dds（教学级容错，不抛异常）。
pub fn collapse_replicates(
  dds : DESeqDataSet,
  groups~ : Array[Int32],
  new_col_names~ : Array[String],
) -> DESeqDataSet {
  let n_samples = dds.col_names.length()
  let n_genes = dds.counts.length()
  if groups.length() != n_samples || groups.length() == 0 {
    return dds
  }
  let mut k = 0
  for g in groups {
    if g < 0 {
      return dds
    }
    if g + 1 > k {
      k = g + 1
    }
  }
  if new_col_names.length() != k {
    return dds
  }
  let new_counts : Array[Array[Int32]] = Array(capacity=0)
  for i = 0; i < n_genes; i = i + 1 {
    let row : Array[Int32] = Array::make(k, 0)
    for j = 0; j < n_samples; j = j + 1 {
      let g = groups[j]
      row[g] = row[g] + dds.counts[i][j]
    }
    new_counts.push(row)
  }
  let new_sf : Array[Double] = Array::make(k, 0.0)
  for j = 0; j < n_samples; j = j + 1 {
    let g = groups[j]
    new_sf[g] = new_sf[g] + dds.size_factors[j]
  }
  let new_design : Array[Array[Double]] = Array(capacity=0)
  let seen : Array[Bool] = Array::make(k, false)
  for j = 0; j < n_samples; j = j + 1 {
    let g = groups[j]
    if seen[g] == false && j < dds.design.length() {
      new_design.push(dds.design[j])
      seen[g] = true
    }
  }
  DESeqDataSet::{
    counts: new_counts,
    row_names: dds.row_names,
    col_names: new_col_names,
    design: new_design,
    size_factors: new_sf,
    dispersions: dds.dispersions,
  }
}

// ===========================================================================
// pooled size factors（scran computeSumFactors 对照）
// ===========================================================================

///|
/// estimate_size_factors_pooled——scran computeSumFactors 教学级对照：
/// 基因按几何均值降序分组，每池 pool_size 个基因（scran cells.in.pool 惯例），
/// 每池对每样本聚合 ratio（池内 count/几何均值 比值的几何均值），样本
/// size factor = 各池 ratio 的中位数，最后归一化均值 = 1（与
/// estimate_size_factors 同惯例）。
/// 池聚合动机（scran）：低计数基因的单基因 ratio 方差大，池级几何均值更稳；
/// 按表达量排序分组使池内基因表达水平相近。
/// 诚实声明：基因数 ≤ 2 时 median-of-ratios 本质不可识别（池退化为全基因，
/// 任何估计器都无法从数据本身区分 size factor 与真实组间差异——2 基因
/// 恒定锚基因被 4× 差异基因污染成假显著的探针实证，todo2 教训入档）；
/// pool_size ≥ 基因数时退化为全基因单池聚合（仍比逐基因中位数稳健）。
pub fn estimate_size_factors_pooled(
  dds : DESeqDataSet,
  pool_size~ : Int32 = 20,
) -> DESeqDataSet {
  let n_genes = dds.counts.length()
  let n_samples = dds.col_names.length()
  if n_genes == 0 || n_samples == 0 {
    return dds
  }
  let geo_means : Array[Double] = Array(capacity=0)
  for i = 0; i < n_genes; i = i + 1 {
    let gene_counts : Array[Double] = Array(capacity=0)
    for j = 0; j < n_samples; j = j + 1 {
      gene_counts.push(dds.counts[i][j].to_double())
    }
    geo_means.push(stat_geometric_mean(gene_counts))
  }
  // 按几何均值降序（插入排序稳定，与 independent_filtering 同款）
  let idx : Array[Int32] = Array(capacity=0)
  for i = 0; i < n_genes; i = i + 1 {
    idx.push(i)
  }
  for a = 1; a < n_genes; a = a + 1 {
    let key = idx[a]
    let key_v = geo_means[key]
    let mut b = a - 1
    while b >= 0 && geo_means[idx[b]] < key_v {
      idx[b + 1] = idx[b]
      b = b - 1
    }
    idx[b + 1] = key
  }
  let ps = if pool_size < 1 { 1 } else { pool_size }
  let n_pools = (n_genes + ps - 1) / ps
  // 池级 ratio 矩阵 [pool][sample]
  let pool_matrix : Array[Array[Double]] = Array(capacity=0)
  for p = 0; p < n_pools; p = p + 1 {
    pool_matrix.push(Array::make(n_samples, 1.0))
  }
  let mut start = 0
  let mut pool_idx = 0
  while start < n_genes {
    let end = if start + ps < n_genes { start + ps } else { n_genes }
    for j = 0; j < n_samples; j = j + 1 {
      let ratios : Array[Double] = Array(capacity=0)
      for k = start; k < end; k = k + 1 {
        let gi = idx[k]
        if geo_means[gi] > 0.0 && dds.counts[gi][j] > 0 {
          ratios.push(dds.counts[gi][j].to_double() / geo_means[gi])
        }
      }
      pool_matrix[pool_idx][j] = if ratios.length() > 0 {
        stat_geometric_mean(ratios)
      } else {
        1.0
      }
    }
    start = start + ps
    pool_idx = pool_idx + 1
  }
  // 样本 sf = 池维度中位数 → 归一化均值 1
  let sfs : Array[Double] = Array(capacity=0)
  for j = 0; j < n_samples; j = j + 1 {
    let col : Array[Double] = Array(capacity=0)
    for p = 0; p < n_pools; p = p + 1 {
      col.push(pool_matrix[p][j])
    }
    sfs.push(stat_median(col))
  }
  let mut mean_sf = 0.0
  for sf in sfs {
    mean_sf = mean_sf + sf
  }
  mean_sf = mean_sf / n_samples.to_double()
  let norm_sf : Array[Double] = Array(capacity=0)
  for sf in sfs {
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
