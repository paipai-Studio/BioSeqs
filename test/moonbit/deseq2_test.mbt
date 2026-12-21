///|
/// DESeq2 tests - Differential Expression Analysis tests.

///|
test "test_sample_deseq_dataset" {
  let dds = @src.sample_deseq_dataset()

  assert_eq(dds.counts.length(), 20)
  assert_eq(dds.col_names.length(), 6)
  assert_eq(dds.row_names.length(), 20)
  assert_eq(dds.design.length(), 6)
  assert_eq(dds.design[0].length(), 2)
  assert_eq(dds.size_factors.length(), 6)
  assert_eq(dds.dispersions.length(), 20)
}

///|
test "test_estimate_size_factors" {
  let dds = @src.sample_deseq_dataset()
  let dds_sf = @src.estimate_size_factors(dds)

  assert_eq(dds_sf.size_factors.length(), 6)

  let mut sum_sf = 0.0
  for sf in dds_sf.size_factors {
    assert_true(sf > 0.0)
    sum_sf = sum_sf + sf
  }

  let mean_sf = sum_sf / 6.0
  assert_true(mean_sf > 0.9 && mean_sf < 1.1)
}

///|
test "test_normalize_counts" {
  let dds = @src.sample_deseq_dataset()
  let dds_sf = @src.estimate_size_factors(dds)
  let normalized = @src.normalize_counts(dds_sf)

  assert_eq(normalized.length(), 20)
  assert_eq(normalized[0].length(), 6)
}

///|
test "test_log2_cpm" {
  let dds = @src.sample_deseq_dataset()
  let dds_sf = @src.estimate_size_factors(dds)
  let log2_cpm = @src.log2_cpm(dds_sf)

  assert_eq(log2_cpm.length(), 20)
  assert_eq(log2_cpm[0].length(), 6)
}

///|
test "test_estimate_dispersions" {
  let dds = @src.sample_deseq_dataset()
  let dds_sf = @src.estimate_size_factors(dds)
  let dds_disp = @src.estimate_dispersions(dds_sf)

  assert_eq(dds_disp.dispersions.length(), 20)

  for disp in dds_disp.dispersions {
    assert_true(disp >= 0.001)
  }
}

///|
test "test_deseq" {
  let dds = @src.sample_deseq_dataset()
  let dds_sf = @src.estimate_size_factors(dds)
  let dds_disp = @src.estimate_dispersions(dds_sf)
  let res = @src.deseq(dds_disp)

  assert_eq(res.row_names.length(), 20)
  assert_eq(res.base_mean.length(), 20)
  assert_eq(res.log2_fold_change.length(), 20)
  assert_eq(res.lfc_se.length(), 20)
  assert_eq(res.stat.length(), 20)
  assert_eq(res.p_value.length(), 20)
  assert_eq(res.padj.length(), 20)
}

///|
test "test_results" {
  let dds = @src.sample_deseq_dataset()
  let dds_sf = @src.estimate_size_factors(dds)
  let dds_disp = @src.estimate_dispersions(dds_sf)
  let res = @src.results(dds_disp)

  assert_eq(res.row_names.length(), 20)
  assert_eq(res.base_mean.length(), 20)
  assert_eq(res.log2_fold_change.length(), 20)
  assert_eq(res.lfc_se.length(), 20)
  assert_eq(res.stat.length(), 20)
  assert_eq(res.p_value.length(), 20)
  assert_eq(res.padj.length(), 20)

  for p in res.p_value {
    assert_true(p >= 0.0 && p <= 1.0)
  }

  for p in res.padj {
    assert_true(p >= 0.0 && p <= 1.0)
  }
}

///|
test "test_lfc_shrink" {
  let dds = @src.sample_deseq_dataset()
  let dds_sf = @src.estimate_size_factors(dds)
  let dds_disp = @src.estimate_dispersions(dds_sf)
  let res = @src.results(dds_disp)
  let res_shrunk = @src.lfc_shrink(dds_disp, res)

  assert_eq(res_shrunk.row_names.length(), 20)
  assert_eq(res_shrunk.log2_fold_change.length(), 20)

  for i = 0; i < 20; i = i + 1 {
    assert_true(res_shrunk.lfc_se[i] <= res.lfc_se[i])
  }
}

///|
test "test_significant_genes" {
  let dds = @src.sample_deseq_dataset()
  let dds_sf = @src.estimate_size_factors(dds)
  let dds_disp = @src.estimate_dispersions(dds_sf)
  let res = @src.results(dds_disp)

  let sig_genes = @src.significant_genes(res)
  assert_true(sig_genes.length() >= 0 && sig_genes.length() <= 20)

  let sig_genes_lfc = @src.significant_genes(res, alpha=0.05, lfc_threshold=0.5)
  assert_true(
    sig_genes_lfc.length() >= 0 && sig_genes_lfc.length() <= sig_genes.length(),
  )
}

///|
test "test_top_genes" {
  let dds = @src.sample_deseq_dataset()
  let dds_sf = @src.estimate_size_factors(dds)
  let dds_disp = @src.estimate_dispersions(dds_sf)
  let res = @src.results(dds_disp)

  let top = @src.top_genes(res, n=5)
  assert_eq(top.length(), 5)

  for i = 0; i < 4; i = i + 1 {
    assert_true(top[i].2 <= top[i + 1].2)
  }
}

///|
test "test_cooks_distance_outlier" {
  // 4 基因 6 样本：GeneA 处理组第 3 重复（S6）计数崩回对照水平 → 离群
  let counts : Array[Array[Int32]] = Array(capacity=0)
  counts.push([100, 100, 100, 1000, 1000, 100])
  counts.push([300, 300, 300, 600, 600, 600])
  counts.push([200, 200, 200, 400, 400, 400])
  counts.push([50, 60, 55, 110, 105, 108])
  let dds = @src.DESeqDataSet::new(
    counts,
    ["GeneA", "GeneB", "GeneC", "GeneD"],
    ["S1", "S2", "S3", "S4", "S5", "S6"],
    [[1.0, 0.0], [1.0, 0.0], [1.0, 0.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0]],
  )
  let dds2 = @src.estimate_dispersions(@src.estimate_size_factors(dds))
  let cooks = @src.cooks_distance(dds2)

  assert_eq(cooks.length(), 4)
  assert_eq(cooks[0].length(), 6)
  // 离群样本 S6 的 Cook 距离全基因最大
  let mut ok = true
  for g = 0; g < 4; g = g + 1 {
    if !(cooks[g][5] > 0.0) {
      ok = false
    }
  }
  assert_true(ok)
  assert_true(cooks[0][5] > cooks[0][0])
  assert_true(cooks[0][5] > cooks[0][1])
  assert_true(cooks[0][5] > cooks[0][2])
  assert_true(cooks[0][5] > cooks[0][3])
  assert_true(cooks[0][5] > cooks[0][4])
  // 非离群样本 Cook 距离应在 DESeq2 默认 cutoff 4 之下
  assert_true(cooks[0][0] < 4.0)
  assert_true(cooks[1][0] < 4.0)
}

///|
test "test_cooks_distance_zero_residual" {
  // 手算锚点：4 样本全相同计数 → geo mean=100 → sf 全 1 → norm 全 100
  // → OLS 斜率 0 → μ=100 → Pearson 残差全 0 → Cook 全 0
  let counts : Array[Array[Int32]] = Array(capacity=0)
  counts.push([100, 100, 100, 100])
  let dds = @src.DESeqDataSet::new(
    counts,
    ["GeneA"],
    ["S1", "S2", "S3", "S4"],
    [[1.0, 0.0], [1.0, 0.0], [1.0, 1.0], [1.0, 1.0]],
  )
  let cooks = @src.cooks_distance(dds)
  assert_eq(cooks.length(), 1)
  for j = 0; j < 4; j = j + 1 {
    // 手算：sf 全 1 → norm 全 100 → OLS 斜率 0 → μ=100 → Pearson 残差 ~0
    // （exp(ln(100)) 浮点噪声 → Cook ~1e-30 非精确 0）
    assert_true(cooks[0][j] < 0.000001)
  }
}

///|
test "test_nbinom_lrt" {
  let dds = @src.sample_deseq_dataset()
  let dds_sf = @src.estimate_size_factors(dds)
  let dds_disp = @src.estimate_dispersions(dds_sf)
  let res = @src.nbinom_lrt(dds_disp)

  assert_eq(res.row_names.length(), 20)
  assert_eq(res.base_mean.length(), 20)
  assert_eq(res.log2_fold_change.length(), 20)
  assert_eq(res.lfc_se.length(), 20)
  assert_eq(res.stat.length(), 20)
  assert_eq(res.p_value.length(), 20)
  assert_eq(res.padj.length(), 20)

  for p in res.p_value {
    assert_true(p >= 0.0 && p <= 1.0)
  }
  // 强上调基因（GeneA 2.5×）LRT p 值应小于中性基因（GeneK fold=1.0）
  assert_true(res.p_value[0] < res.p_value[10])
  // log2FC 与 Wald 框架同号量级（2.5× → log2FC ~1.3）
  assert_true(res.log2_fold_change[0] > 0.5)
}

///|
test "test_independent_filtering" {
  // 手工构造 res（专测 IF 分箱/子集 BH 算法语义——既有 deseq() OLS Wald 在
  // 过分散数据上 p 值虚高属既有框架特性，此处不依赖它）
  // 全集 BH₆：[2e-9, 3e-10, 6e-11, 0.7, 0.7, 0.7]
  let res = @src.DESeqResults::new(
    ["HiA", "HiB", "HiC", "LoA", "LoB", "LoC"],
    [2500.0, 3000.0, 2397.0, 1.5, 1.33, 1.5],
    [1.5, 2.0, 1.5, 0.1, 0.05, 0.1],
    [0.1, 0.1, 0.1, 0.1, 0.1, 0.1],
    [8.0, 9.0, 8.0, 0.5, 0.3, 0.5],
    [0.000000001, 0.0000000001, 0.00000000001, 0.5, 0.6, 0.7],
    [0.000000002, 0.0000000003, 0.00000000006, 0.7, 0.7, 0.7],
  )
  let if_res = @src.independent_filtering(res)

  assert_eq(if_res.padj.length(), 6)
  // 高表达基因保持显著（子集 BH₃ 后 padj 进一步缩小）
  assert_true(if_res.padj[0] < 0.1)
  assert_true(if_res.padj[1] < 0.1)
  assert_true(if_res.padj[2] < 0.1)
  // 子集 BH（仅高表达）不大于全集 BH
  assert_true(if_res.padj[0] <= res.padj[0])
  // 低表达基因被过滤：padj 只会上调
  assert_true(if_res.padj[3] >= res.padj[3])
  assert_true(if_res.padj[4] >= res.padj[4])
  assert_true(if_res.padj[5] >= res.padj[5])
  // p 值与 lfc 透传不变
  assert_true(if_res.p_value[0] == res.p_value[0])
  assert_true(if_res.log2_fold_change[1] == res.log2_fold_change[1])
}

///|
test "test_rlog" {
  let dds = @src.sample_deseq_dataset()
  let dds_sf = @src.estimate_size_factors(dds)
  let dds_disp = @src.estimate_dispersions(dds_sf)
  let rl = @src.rlog(dds_disp)

  assert_eq(rl.length(), 20)
  assert_eq(rl[0].length(), 6)
  for v in rl[0] {
    assert_true(v >= 0.0 && v < 100.0)
  }
  // 上调信号保留：GeneA 处理组均值 > 对照组均值
  let mut ctrl_sum = 0.0
  let mut treat_sum = 0.0
  for j = 0; j < 3; j = j + 1 {
    ctrl_sum = ctrl_sum + rl[0][j]
  }
  for j = 3; j < 6; j = j + 1 {
    treat_sum = treat_sum + rl[0][j]
  }
  assert_true(treat_sum / 3.0 > ctrl_sum / 3.0)
}

///|
test "test_plot_ma_data" {
  let dds = @src.sample_deseq_dataset()
  let dds_sf = @src.estimate_size_factors(dds)
  let dds_disp = @src.estimate_dispersions(dds_sf)
  let res = @src.deseq(dds_disp)
  let ma = @src.plot_ma_data(res)

  assert_eq(ma.length(), 20)
  assert_eq(ma[0].0, "GeneA")
  assert_true(ma[0].1 >= 0.0)
  // 显著标志与 padj < 0.1 一致
  for i = 0; i < 20; i = i + 1 {
    assert_true(ma[i].3 == (res.padj[i] < 0.1))
  }
}

///|
test "test_collapse_replicates" {
  // 手算锚点：counts [10,20,30,1,2,3] 按 [0,0,0,1,1,1] 合并 → [60, 6]
  // size factors 初始全 1.0 → 求和 [3.0, 3.0]
  let counts : Array[Array[Int32]] = Array(capacity=0)
  counts.push([10, 20, 30, 1, 2, 3])
  let dds = @src.DESeqDataSet::new(
    counts,
    ["GeneA"],
    ["S1", "S2", "S3", "S4", "S5", "S6"],
    [[1.0, 0.0], [1.0, 0.0], [1.0, 0.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0]],
  )
  let collapsed = @src.collapse_replicates(dds, groups=[0, 0, 0, 1, 1, 1], new_col_names=[
    "Ctrl", "Treat",
  ])
  assert_eq(collapsed.counts.length(), 1)
  assert_eq(collapsed.counts[0].length(), 2)
  assert_eq(collapsed.counts[0][0], 60)
  assert_eq(collapsed.counts[0][1], 6)
  assert_eq(collapsed.col_names.length(), 2)
  assert_eq(collapsed.size_factors[0], 3.0)
  assert_eq(collapsed.size_factors[1], 3.0)
  // design 每组取组内第一个样本行：Ctrl → [1,0]，Treat → [1,1]
  assert_eq(collapsed.design.length(), 2)
  assert_eq(collapsed.design[1][1], 1.0)
  assert_eq(collapsed.dispersions.length(), 1)
  // 容错：groups 长度 ≠ 样本数 → 原样返回
  let bad = @src.collapse_replicates(dds, groups=[0, 0, 0], new_col_names=[
    "Only",
  ])
  assert_eq(bad.col_names.length(), 6)
  // 容错：new_col_names 长度 ≠ 组数 → 原样返回
  let bad2 = @src.collapse_replicates(dds, groups=[0, 0, 0, 1, 1, 1], new_col_names=[
    "A", "B", "C",
  ])
  assert_eq(bad2.col_names.length(), 6)
}

///|
test "test_estimate_dispersions_within_group" {
  // 组间 4× + 组内恒定 → 分散度应基于组内（α 为负夹下限），不混入组间差异
  // 手算：norm 全等 2500 → 组内 var=0 → α<0 → 夹 0.001 → prior 收缩后 ~0.001
  // （修复前全样本 var_obs 把 4× 组间差异算进方差 → disp 巨大）
  let counts : Array[Array[Int32]] = Array(capacity=0)
  counts.push([1000, 1000, 1000, 4000, 4000, 4000])
  let dds = @src.DESeqDataSet::new(
    counts,
    ["GeneA"],
    ["C1", "C2", "C3", "T1", "T2", "T3"],
    [[1.0, 0.0], [1.0, 0.0], [1.0, 0.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0]],
  )
  let dds2 = @src.estimate_dispersions(@src.estimate_size_factors(dds))
  assert_true(dds2.dispersions[0] < 0.05)
}

///|
test "test_deseq_overdispersed_signal" {
  // 组内 CV~10% + 组间 4× → Wald p 应显著（修复前探针 p=0.9997 反向不显著）
  // 一上一下两个 4× 基因：对 size factor 的影响对称抵消（2 基因数据下
  // median-of-ratios 退化为均值，恒定锚基因会被污染成假显著——探针实证）
  let counts : Array[Array[Int32]] = Array(capacity=0)
  counts.push([1000, 1100, 900, 4000, 4400, 3600])
  counts.push([4000, 4400, 3600, 1000, 1100, 900])
  let dds = @src.DESeqDataSet::new(
    counts,
    ["Up", "Down"],
    ["C1", "C2", "C3", "T1", "T2", "T3"],
    [[1.0, 0.0], [1.0, 0.0], [1.0, 0.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0]],
  )
  let dds2 = @src.estimate_dispersions(@src.estimate_size_factors(dds))
  let res = @src.deseq(dds2)
  // 4× 上调显著（手算：sf 归一 [1,1.1,0.9,1,1.1,0.9] → norm 完美 →
  // disp 夹下限 → SE~0.02 → z~64 → p=0）
  assert_true(res.p_value[0] < 0.05)
  // 4× 下调同样真显著（方向相反）
  assert_true(res.p_value[1] < 0.05)
  // log2FC 方向相反且量级正确（4× → log2=2，size factor 未吃掉效应）
  assert_true(res.log2_fold_change[0] > 1.5)
  assert_true(res.log2_fold_change[1] < -1.5)
}

///|
test "test_deseq_low_count_null" {
  // 低计数无差异（1/2 交替）→ NB GLM 权重降权后应不显著
  // （修复前 log 域 OLS 无权重 → log(1) vs log(2) 被放大成假显著 p~1e-14）
  let counts : Array[Array[Int32]] = Array(capacity=0)
  counts.push([1, 2, 1, 2, 1, 2])
  counts.push([2, 1, 2, 1, 2, 1])
  let dds = @src.DESeqDataSet::new(
    counts,
    ["LoA", "LoB"],
    ["C1", "C2", "C3", "T1", "T2", "T3"],
    [[1.0, 0.0], [1.0, 0.0], [1.0, 0.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0]],
  )
  let dds2 = @src.estimate_dispersions(@src.estimate_size_factors(dds))
  let res = @src.deseq(dds2)
  // 组均值比 log(1.25)=0.22 → disp 大 → SE 大 → z~0.45 → p~0.65
  assert_true(res.p_value[0] > 0.05)
  assert_true(res.p_value[1] > 0.05)
}

///|
test "test_deseq_strong_signal_significant" {
  // sample 数据 GeneA 2.5× → 修复后应显著（修复前 Wald p=0.658）
  // GeneK（fold=1.0 恒定）应不显著
  let dds = @src.sample_deseq_dataset()
  let dds_sf = @src.estimate_size_factors(dds)
  let dds_disp = @src.estimate_dispersions(dds_sf)
  let res = @src.deseq(dds_disp)
  assert_true(res.p_value[0] < 0.05)
  assert_true(res.p_value[10] > 0.05)
  // log2FC 方向与量级（2.5× → log2 ~1.3，含 0 计数样本组均值比更陡）
  assert_true(res.log2_fold_change[0] > 0.5)
}

///|
test "test_estimate_size_factors_pooled_anchor" {
  // 手算锚点：[[100,200],[400,800]] → geo [141.42,565.69] → ratios 全 [0.7071,1.4142]
  // 单池聚合（默认 pool_size=20 ≥ 2 基因）→ pool_ratio [0.7071,1.4142]
  // → 归一 [0.6667,1.3333]
  let counts : Array[Array[Int32]] = Array(capacity=0)
  counts.push([100, 200])
  counts.push([400, 800])
  let dds = @src.DESeqDataSet::new(counts, ["A", "B"], ["S1", "S2"], [
    [1.0, 0.0],
    [1.0, 1.0],
  ])
  let pooled = @src.estimate_size_factors_pooled(dds)
  assert_eq(pooled.size_factors.length(), 2)
  let s0 = pooled.size_factors[0]
  let s1 = pooled.size_factors[1]
  let d0 = if s0 > 0.66667 { s0 - 0.66667 } else { 0.66667 - s0 }
  assert_true(d0 < 0.001)
  let d1 = if s1 > 1.33333 { s1 - 1.33333 } else { 1.33333 - s1 }
  assert_true(d1 < 0.001)
}

///|
test "test_estimate_size_factors_pooled_multi_pool" {
  // 12 基因全 2× 比例 + pool_size=7 → 2 池（ceil(12/7)）→ 池级中位数
  // → sf [0.6667,1.3333]：比值 2、归一均值 1
  let counts : Array[Array[Int32]] = Array(capacity=0)
  let rows : Array[String] = Array(capacity=0)
  for g = 0; g < 12; g = g + 1 {
    counts.push([(g + 1) * 10, (g + 1) * 20])
    rows.push("G\{g}")
  }
  let dds = @src.DESeqDataSet::new(counts, rows, ["S1", "S2"], [
    [1.0, 0.0],
    [1.0, 1.0],
  ])
  let pooled = @src.estimate_size_factors_pooled(dds, pool_size=7)
  assert_eq(pooled.size_factors.length(), 2)
  let s0 = pooled.size_factors[0]
  let s1 = pooled.size_factors[1]
  let ratio_err = if s1 > 2.0 * s0 { s1 - 2.0 * s0 } else { 2.0 * s0 - s1 }
  assert_true(ratio_err < 0.001)
  let sum_err = if s0 + s1 > 2.0 { s0 + s1 - 2.0 } else { 2.0 - s0 - s1 }
  assert_true(sum_err < 0.001)
  // 容错：空 counts 原样返回
  let empty = @src.DESeqDataSet::new([], [], [], [])
  let same = @src.estimate_size_factors_pooled(empty)
  assert_eq(same.counts.length(), 0)
}

///|
/// Issue #110 regression：log2 换算是换底公式 log2(x) = ln(x)/ln(2)——
/// b1 在 ln 域，log2FC = b1/ln2、lfc_se = SE/ln2（旧版误乘 ln2，本用例
/// 数值锚下错误值 ≈ 0.960906 而非 2）。手算锚：counts [1,1,4,4]、单位
/// size factors、默认 α=0.1 → NB GLM MLE 精确收敛 μ=(1,4)（score 方程
/// Σx(y−μ)/(1+αμ)=0 → μ_B=4 精确、再推 μ_A=1），β1=ln4 → log2FC=2；
/// Fisher 信息 w=μ/(1+αμ)：w_A=1/1.1=10/11、w_B=4/1.4=20/7 →
/// (XᵀWX)⁻¹[1][1] = (580/77)/(5600/539) = 580·7/5600 = 0.725（539/77=7）
/// 精确 → lfc_se = √0.725/ln2。
test "deseq2_log2fc_base_conversion_official" {
  let dds = @src.DESeqDataSet::new(
    [[1, 1, 4, 4]],
    ["gene"],
    ["A1", "A2", "B1", "B2"],
    [[1.0, 0.0], [1.0, 0.0], [1.0, 1.0], [1.0, 1.0]],
  )
  let res = @src.deseq(dds)
  // 4× 表达倍增 → log2FC = 2（换底除法；IRLS 容差 1e-9 内精确）
  assert_true((res.log2_fold_change[0] - 2.0).abs() < 1.0e-9)
  // 标准误差同款换算：lfc_se = SE_ln/ln2 = √0.725/ln2（手算精确值）
  let expected_se = 0.725.sqrt() / @math.ln(2.0)
  assert_true((res.lfc_se[0] - expected_se).abs() < 1.0e-12)
  // 负向：counts 反转 → log2FC = −2
  let neg = @src.DESeqDataSet::new(
    [[4, 4, 1, 1]],
    ["gene"],
    ["A1", "A2", "B1", "B2"],
    [[1.0, 0.0], [1.0, 0.0], [1.0, 1.0], [1.0, 1.0]],
  )
  let res_neg = @src.deseq(neg)
  assert_true((res_neg.log2_fold_change[0] + 2.0).abs() < 1.0e-9)
  assert_true((res_neg.lfc_se[0] - expected_se).abs() < 1.0e-12)
  // 零效应：组间恒等 → β1=0 → log2FC 精确 0（非近似零）
  let zero = @src.DESeqDataSet::new(
    [[2, 2, 2, 2]],
    ["gene"],
    ["A1", "A2", "B1", "B2"],
    [[1.0, 0.0], [1.0, 0.0], [1.0, 1.0], [1.0, 1.0]],
  )
  let res_zero = @src.deseq(zero)
  assert_true(res_zero.log2_fold_change[0] == 0.0)
}
