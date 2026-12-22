///|
/// scanpy.pp.hashsolo 哈希去多重对照（第 51 项交付）——
/// HTO（Hashtag Oligonucleotide）哈希标签的细胞分配（demultiplexing）：
/// 每细胞对 {negative, singlet, doublet} 三类模型做负二项似然评分 +
/// 先验加权，取后验最大类。
///
/// 官方算法（scanpy.pp.hashsolo, Bernstein 2020）：对每个细胞的 HTO 计数
/// 向量，比较三类模型的负二项对数似然——negative（全部来自背景）、
/// singlet（一个 HTO 为信号其余背景）、doublet（两个 HTO 为信号），
/// 结合 priors（negative/singlet/doublet 先验）做分类。
///
/// 教学级诚实声明：
///   - 官方用拟合的负二项分布参数（背景/信号 μ、θ 从数据 EM/矩估计）；
///     本实现用固定参数（background_mu/theta、signal_theta 显式传入）+
///     全局最大计数作信号均值
///   - signal_min 绝对下限（教学级）：计数低于该值的通道不作信号候选——
///     保证低计数背景细胞稳定判 negative（官方靠分布分离而非硬阈值）
///   - 分类结构对齐官方三类（negative/singlet/doublet），评分框架用负
///     二项似然 + 先验（结构对照，非官方完整贝叶斯流程）

// ===========================================================================
// 负二项对数似然（size=θ 参数化，与 DESeq2/HMM 同式）
// ===========================================================================

///|
/// ln NB(x; μ, θ) = lgamma(x+θ) − lgamma(θ) − lgamma(x+1)
///   + θ·ln(θ/(θ+μ)) + x·ln(μ/(θ+μ))
fn hashsolo_nb_loglik(x : Double, mu : Double, theta : Double) -> Double {
  let safe_mu = if mu > 0.0000000001 { mu } else { 0.0000000001 }
  let safe_theta = if theta > 0.000001 { theta } else { 0.000001 }
  let safe_x = if x > 0.0 { x } else { 0.0 }
  lgamma(safe_x + safe_theta) -
  lgamma(safe_theta) -
  lgamma(safe_x + 1.0) +
  safe_theta * @math.ln(safe_theta / (safe_theta + safe_mu)) +
  safe_x * @math.ln(safe_mu / (safe_theta + safe_mu))
}

///|
/// 负无穷哨兵（不可行模型）。
const HASHSOLO_NEG_INF : Double = -1000000000000000000.0

// ===========================================================================
// 分类结果类型
// ===========================================================================

///|
pub(all) enum HashsoloClass {
  HashsoloNegative
  /// 单细胞：信号 hashtag 索引。
  HashsoloSinglet(Int32)
  /// 双细胞：两个信号 hashtag 索引（升序）。
  HashsoloDoublet(Int32, Int32)
}

///|
pub(all) struct HashsoloResult {
  /// 每细胞分类（枚举）。
  classes : Array[HashsoloClass]
  /// 每细胞分类标签文本（"negative"/"singlet_HTO0"/"doublet_HTO0_HTO1"）。
  assignments : Array[String]
}

// ===========================================================================
// 分类主函数
// ===========================================================================

///|
/// hashsolo 分类——每细胞三类模型负二项似然 + 先验 argmax：
///   - negative：全部通道按背景 NB(background_mu, background_theta)
///   - singlet k：通道 k 用信号 NB(global_max, signal_theta)，其余背景
///     （仅当 counts[k] ≥ signal_min 才作候选项）
///   - doublet k,l：两通道信号、其余背景（两者均 ≥ signal_min）
/// priors 默认 [0.01, 0.8, 0.19]（negative/singlet/doublet）。
/// 返回分类结果；counts 空/维度不一致/负计数/priors 非法/参数非正 → None。
pub fn hashsolo_classify(
  counts~ : Array[Array[Double]],
  priors~ : Array[Double] = [0.01, 0.8, 0.19],
  background_mu~ : Double = 1.0,
  background_theta~ : Double = 1.0,
  signal_theta~ : Double = 10.0,
  signal_min~ : Double = 10.0,
) -> HashsoloResult? {
  let n_cells = counts.length()
  if n_cells == 0 {
    return None
  }
  let n_hto = counts[0].length()
  if n_hto == 0 {
    return None
  }
  for row in counts {
    if row.length() != n_hto {
      return None
    }
    for v in row {
      if v < 0.0 {
        return None
      }
    }
  }
  // priors 校验：长度 3、非负、和 ≈ 1
  if priors.length() != 3 {
    return None
  }
  for p in priors {
    if p < 0.0 {
      return None
    }
  }
  let mut prior_sum = 0.0
  for p in priors {
    prior_sum = prior_sum + p
  }
  let pd = if prior_sum > 1.0 { prior_sum - 1.0 } else { 1.0 - prior_sum }
  if pd > 0.001 {
    return None
  }
  if background_mu <= 0.0 || background_theta <= 0.0 || signal_theta <= 0.0 {
    return None
  }
  // 全局最大计数作信号均值
  let mut signal_mu = 0.0
  for row in counts {
    for v in row {
      if v > signal_mu {
        signal_mu = v
      }
    }
  }
  if signal_mu <= 0.0 {
    return None
  }
  let classes : Array[HashsoloClass] = []
  let assignments : Array[String] = []
  for c = 0; c < n_cells; c = c + 1 {
    let row = counts[c]
    // negative 模型
    let mut neg_ll = 0.0
    for j = 0; j < n_hto; j = j + 1 {
      neg_ll = neg_ll +
        hashsolo_nb_loglik(row[j], background_mu, background_theta)
    }
    let neg_score = neg_ll + @math.ln(priors[0])
    // singlet 模型（遍历信号通道候选）
    let mut best_singlet = HASHSOLO_NEG_INF
    let mut best_singlet_k = -1
    for k = 0; k < n_hto; k = k + 1 {
      if row[k] >= signal_min {
        let mut ll = 0.0
        for j = 0; j < n_hto; j = j + 1 {
          let mu = if j == k { signal_mu } else { background_mu }
          let theta = if j == k { signal_theta } else { background_theta }
          ll = ll + hashsolo_nb_loglik(row[j], mu, theta)
        }
        if ll > best_singlet {
          best_singlet = ll
          best_singlet_k = k
        }
      }
    }
    let singlet_score = best_singlet + @math.ln(priors[1])
    // doublet 模型（遍历信号通道对）
    let mut best_doublet = HASHSOLO_NEG_INF
    let mut best_d0 = -1
    let mut best_d1 = -1
    for k = 0; k < n_hto; k = k + 1 {
      for l = k + 1; l < n_hto; l = l + 1 {
        if row[k] >= signal_min && row[l] >= signal_min {
          let mut ll = 0.0
          for j = 0; j < n_hto; j = j + 1 {
            let is_signal = j == k || j == l
            let mu = if is_signal { signal_mu } else { background_mu }
            let theta = if is_signal { signal_theta } else { background_theta }
            ll = ll + hashsolo_nb_loglik(row[j], mu, theta)
          }
          if ll > best_doublet {
            best_doublet = ll
            best_d0 = k
            best_d1 = l
          }
        }
      }
    }
    let doublet_score = best_doublet + @math.ln(priors[2])
    // argmax
    let mut best = neg_score
    let mut cls = HashsoloNegative
    let mut label = "negative"
    if singlet_score > best {
      best = singlet_score
      cls = HashsoloSinglet(best_singlet_k)
      label = "singlet_HTO\{best_singlet_k}"
    }
    if doublet_score > best {
      cls = HashsoloDoublet(best_d0, best_d1)
      label = "doublet_HTO\{best_d0}_HTO\{best_d1}"
    }
    classes.push(cls)
    assignments.push(label)
  }
  Some(HashsoloResult::{ classes, assignments, })
}

///|
/// 结果中 negative 细胞数。
pub fn HashsoloResult::count_negative(self : HashsoloResult) -> Int32 {
  let mut n = 0
  for c in self.classes {
    match c {
      HashsoloNegative => n = n + 1
      _ => ()
    }
  }
  n
}

///|
/// 结果中 singlet 细胞数。
pub fn HashsoloResult::count_singlet(self : HashsoloResult) -> Int32 {
  let mut n = 0
  for c in self.classes {
    match c {
      HashsoloSinglet(_) => n = n + 1
      _ => ()
    }
  }
  n
}

///|
/// 结果中 doublet 细胞数。
pub fn HashsoloResult::count_doublet(self : HashsoloResult) -> Int32 {
  let mut n = 0
  for c in self.classes {
    match c {
      HashsoloDoublet(_, _) => n = n + 1
      _ => ()
    }
  }
  n
}
