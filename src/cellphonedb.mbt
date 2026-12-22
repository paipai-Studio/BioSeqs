///|
/// CellPhoneDB (Teichlab) cluster statistical analysis — 教学级移植。
/// 官方语义源码核对（master 分支）：
/// cellphonedb/src/core/methods/cpdb_statistical_analysis_method.py +
/// cpdb_statistical_analysis_helper.py + cpdb_analysis_method.py。
/// 移植的核心规则：
///   - cluster mean = 该 cluster 全部细胞的平均表达（含零，官方
///     count.mean()）；complex（多亚基最小分量均值）不支持，教学版只
///     处理简单基因对（官方 prefilters 会先按 counts 过滤 complex）
///   - LR pair mean = (mean_receptor + mean_ligand)/2，任一端为 0 → 0
///     （官方 cluster_interaction_mean）
///   - 低表达标志（官方 counts_percent，编码反直觉）：cluster 内
///     positive(>0) 比例 < threshold → 1（"低"），否则 0（"高"）
///   - pair 过阈（官方 cluster_interaction_percent）：两端都为 0（都高）
///     → 1，任一端为 1（低）→ 0
///   - 置换检验（官方 shuffle_meta + _statistical_analysis +
///     build_percent_result）：每轮打乱 cell_type 标签（保持 cluster
///     大小）重建 cluster 均值；p = #{shuffled mean > real mean（严格
///     大于）}/iterations；pair 不过阈或 real mean = 0 → p = 1.0
///   - significant means（官方 get_significant_means）：p >
///     min_significant_mean → 空（官方 NaN，教学版编码 0.0），否则保留
///     real mean
///   - rank（官方 build_significant_means + call 层）= 非 NaN 计数 /
///     总 pair 列数（round 3）；rank = 0 → 1 + max_rank
/// 官方 iterations 默认 1000、threshold 默认 0.1、min_significant_mean
/// 默认 0.05；分隔符官方 '|'、interacting_pair 官方格式
/// '{receptor}_{ligand}'（_1 端为 receptor、_2 端为 ligand）。
/// 教学简化：cluster pair 排序按 'c1|c2' 字符串字典序（官方为元组序，
/// cluster 名互为前缀时二者有差异）；结果保持输入 interaction 序不
/// 重排（官方按 rank 升序 sort）；iterations <= 0 返回全 p = 1（官方
/// 会除零）；counts 中缺失的基因按全零向量处理（官方 prefilters 直接
/// 删除含缺失组件的 interaction）。

///|
/// 一条受体-配体相互作用（官方 interaction 表的 _1=receptor、_2=ligand）。
pub(all) struct CpdbInteraction {
  receptor : String
  ligand : String
}

///|
/// 统计分析输出：per interacting pair × per cluster pair 的
/// means / pvalues / significant_means 三表与 rank 列。
pub struct CpdbAnalysis {
  interacting_pairs : Array[String]
  cluster_pairs : Array[String]
  means : Array[Array[Double]]
  pvalues : Array[Array[Double]]
  significant_means : Array[Array[Double]]
  ranks : Array[Double]
}

///|
/// 标签数组按出现序去重（官方 meta['cell_type'].drop_duplicates()）。
fn cpdb_cluster_names(labels : Array[String]) -> Array[String] {
  let names : Array[String] = []
  let seen : Map[String, Bool] = Map([], capacity=0)
  for lab in labels {
    match seen.get(lab) {
      Some(_) => ()
      None => {
        seen[lab] = true
        names.push(lab)
      }
    }
  }
  names
}

///|
/// CellPhoneDB 置换统计主入口。
pub fn cellphonedb_statistical_analysis(
  genes : Array[String],
  counts : Array[Array[Double]],
  cell_labels : Array[String],
  interactions : Array[CpdbInteraction],
  threshold~ : Double = 0.1,
  iterations~ : Int32 = 1000,
  min_significant_mean~ : Double = 0.05,
  seed~ : UInt64 = 1UL,
) -> CpdbAnalysis {
  let n_genes = genes.length()
  let n_cells = cell_labels.length()
  // gene -> row index；缺失基因按全零向量处理
  let gene_idx : Map[String, Int32] = Map([], capacity=0)
  for g = 0; g < n_genes; g = g + 1 {
    gene_idx[genes[g]] = g
  }
  // cluster 名单出现序 + label -> cluster 下标
  let clusters = cpdb_cluster_names(cell_labels)
  let k = clusters.length()
  let cidx : Map[String, Int32] = Map([], capacity=0)
  for c = 0; c < k; c = c + 1 {
    cidx[clusters[c]] = c
  }
  let sizes : Array[Int32] = Array::make(k, 0)
  for j = 0; j < n_cells; j = j + 1 {
    match cidx.get(cell_labels[j]) {
      Some(c) => sizes[c] += 1
      None => ()
    }
  }
  // 置换共用：给定一组标签重建 cluster 均值（官方 build_clusters 的
  // 简单基因部分，count.mean() 含零均值）
  fn means_from_labels(labs : Array[String]) -> Array[Array[Double]] {
    // 逐行 new 避免 Array::make 共享行
    let sums : Array[Array[Double]] = []
    for _c = 0; _c < k; _c = _c + 1 {
      sums.push(Array::make(n_genes, 0.0))
    }
    let cnt : Array[Int32] = Array::make(k, 0)
    for j = 0; j < labs.length(); j = j + 1 {
      match cidx.get(labs[j]) {
        Some(c) => {
          cnt[c] += 1
          for g = 0; g < n_genes; g = g + 1 {
            sums[c][g] += counts[g][j]
          }
        }
        None => ()
      }
    }
    for c = 0; c < k; c = c + 1 {
      let n = cnt[c]
      for g = 0; g < n_genes; g = g + 1 {
        sums[c][g] = if n > 0 { sums[c][g] / n.to_double() } else { 0.0 }
      }
    }
    sums
  }
  let real_means = means_from_labels(cell_labels)
  // 低表达标志：positive(>0) 比例 < threshold → 1（官方 counts_percent）
  let low_flags : Array[Array[Int32]] = []
  for _c = 0; _c < k; _c = _c + 1 {
    low_flags.push(Array::make(n_genes, 0))
  }
  let positives : Array[Array[Int32]] = []
  for _c = 0; _c < k; _c = _c + 1 {
    positives.push(Array::make(n_genes, 0))
  }
  for j = 0; j < n_cells; j = j + 1 {
    match cidx.get(cell_labels[j]) {
      Some(c) =>
        for g = 0; g < n_genes; g = g + 1 {
          if counts[g][j] > 0.0 {
            positives[c][g] += 1
          }
        }
      None => ()
    }
  }
  for c = 0; c < k; c = c + 1 {
    let n = sizes[c]
    for g = 0; g < n_genes; g = g + 1 {
      let ratio = if n > 0 {
        positives[c][g].to_double() / n.to_double()
      } else {
        0.0
      }
      low_flags[c][g] = if ratio < threshold { 1 } else { 0 }
    }
  }
  // cluster pair 全排列（官方 get_cluster_combinations = sorted product
  // 含自身；教学版按 'c1|c2' 字符串字典序）
  let cluster_pairs : Array[(String, String)] = []
  for a in clusters {
    for b in clusters {
      cluster_pairs.push((a, b))
    }
  }
  cluster_pairs.sort_by(fn(x, y) {
    let sx = x.0 + "|" + x.1
    let sy = y.0 + "|" + y.1
    if sx < sy {
      -1
    } else if sx > sy {
      1
    } else {
      0
    }
  })
  let n_pairs = cluster_pairs.length()
  let n_int = interactions.length()
  let cluster_idx : Array[Int32] = Array::make(n_pairs, 0)
  for q = 0; q < n_pairs; q = q + 1 {
    match cidx.get(cluster_pairs[q].0) {
      Some(c) => cluster_idx[q] = c
      None => cluster_idx[q] = 0
    }
  }
  let cluster_idx2 : Array[Int32] = Array::make(n_pairs, 0)
  for q = 0; q < n_pairs; q = q + 1 {
    match cidx.get(cluster_pairs[q].1) {
      Some(c) => cluster_idx2[q] = c
      None => cluster_idx2[q] = 0
    }
  }
  let interacting_pairs : Array[String] = []
  let rows_r : Array[Int32] = Array::make(n_int, -1)
  let rows_l : Array[Int32] = Array::make(n_int, -1)
  for p = 0; p < n_int; p = p + 1 {
    interacting_pairs.push(
      interactions[p].receptor + "_" + interactions[p].ligand,
    )
    match gene_idx.get(interactions[p].receptor) {
      Some(r) => rows_r[p] = r
      None => rows_r[p] = -1
    }
    match gene_idx.get(interactions[p].ligand) {
      Some(r) => rows_l[p] = r
      None => rows_l[p] = -1
    }
  }
  // real means 与 pair 过阈标志（官方 mean_analysis + percent_analysis）
  let means : Array[Array[Double]] = []
  let pair_ok : Array[Array[Int32]] = []
  for p = 0; p < n_int; p = p + 1 {
    let rm : Array[Double] = Array::make(n_pairs, 0.0)
    let ro : Array[Int32] = Array::make(n_pairs, 0)
    let ri = rows_r[p]
    let li = rows_l[p]
    for q = 0; q < n_pairs; q = q + 1 {
      let mr = if ri >= 0 { real_means[cluster_idx[q]][ri] } else { 0.0 }
      let ml = if li >= 0 { real_means[cluster_idx2[q]][li] } else { 0.0 }
      rm[q] = if mr == 0.0 || ml == 0.0 { 0.0 } else { (mr + ml) / 2.0 }
      let lr = if ri >= 0 { low_flags[cluster_idx[q]][ri] } else { 1 }
      let ll = if li >= 0 { low_flags[cluster_idx2[q]][li] } else { 1 }
      ro[q] = if lr == 1 || ll == 1 { 0 } else { 1 }
    }
    means.push(rm)
    pair_ok.push(ro)
  }
  // 置换检验（官方 shuffled_analysis：每轮 shuffle 一次标签后对全部
  // interaction/pair 重算均值；p = 严格大于 real 的次数/iterations）
  let iter_n = if iterations < 0 { 0 } else { iterations }
  let bigger : Array[Array[Int32]] = []
  for _p = 0; _p < n_int; _p = _p + 1 {
    bigger.push(Array::make(n_pairs, 0))
  }
  let perm : Array[Int32] = Array::make(
    if n_cells > 0 {
      n_cells
    } else {
      1
    },
    0,
  )
  let rng = Rng::new(seed)
  for _t = 0; _t < iter_n; _t = _t + 1 {
    for j = 0; j < n_cells; j = j + 1 {
      perm[j] = j
    }
    let mut i = n_cells - 1
    while i >= 1 {
      let j = rng.randint(i + 1)
      let tmp = perm[i]
      perm[i] = perm[j]
      perm[j] = tmp
      i -= 1
    }
    let labs : Array[String] = Array::make(n_cells, "")
    for j = 0; j < n_cells; j = j + 1 {
      labs[j] = cell_labels[perm[j]]
    }
    let sm = means_from_labels(labs)
    for p = 0; p < n_int; p = p + 1 {
      let ri = rows_r[p]
      let li = rows_l[p]
      for q = 0; q < n_pairs; q = q + 1 {
        if pair_ok[p][q] == 1 && means[p][q] > 0.0 {
          let mr = if ri >= 0 { sm[cluster_idx[q]][ri] } else { 0.0 }
          let ml = if li >= 0 { sm[cluster_idx2[q]][li] } else { 0.0 }
          let m = if mr == 0.0 || ml == 0.0 { 0.0 } else { (mr + ml) / 2.0 }
          if m > means[p][q] {
            bigger[p][q] += 1
          }
        }
      }
    }
  }
  // p 值 + significant + rank（官方 build_percent_result /
  // get_significant_means / build_significant_means）
  let pvalues : Array[Array[Double]] = []
  let significant : Array[Array[Double]] = []
  let ranks : Array[Double] = []
  for p = 0; p < n_int; p = p + 1 {
    let pv : Array[Double] = Array::make(n_pairs, 1.0)
    let sg : Array[Double] = Array::make(n_pairs, 0.0)
    let mut sig_count = 0
    for q = 0; q < n_pairs; q = q + 1 {
      if pair_ok[p][q] == 1 && means[p][q] > 0.0 && iter_n > 0 {
        let v = bigger[p][q].to_double() / iter_n.to_double()
        pv[q] = v
        if v <= min_significant_mean {
          sg[q] = means[p][q]
          sig_count += 1
        }
      }
    }
    pvalues.push(pv)
    significant.push(sg)
    let rank = (sig_count.to_double() / n_pairs.to_double() * 1000.0).round() /
      1000.0
    ranks.push(rank)
  }
  // rank = 0 → 1 + max_rank（官方 call 层）
  let mut max_rank = 0.0
  for r in ranks {
    if r > max_rank {
      max_rank = r
    }
  }
  for p = 0; p < n_int; p = p + 1 {
    if ranks[p] == 0.0 {
      ranks[p] = 1.0 + max_rank
    }
  }
  let pair_labels : Array[String] = []
  for q = 0; q < n_pairs; q = q + 1 {
    pair_labels.push(cluster_pairs[q].0 + "|" + cluster_pairs[q].1)
  }
  {
    interacting_pairs,
    cluster_pairs: pair_labels,
    means,
    pvalues,
    significant_means: significant,
    ranks,
  }
}
