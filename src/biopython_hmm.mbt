///|
/// Biopython Bio.HMM 隐马尔可夫模型算法对照（第 47 项交付）——
/// 库内 HMMER 域此前仅有 infernal_io/hhr 格式 I/O，Bio.HMM 的模型类与
/// 解码算法零对照，本模块补齐。
///
/// **与库内既有 HMM 模块的互补关系（第六轮全量审计补注交叉引用）**：
///   - src/hmm.mbt：概率域实现（α/β 累乘）——含 Baum-Welch 训练、基因
///     预测应用；长序列概率连乘有下溢风险
///   - src/profile_hmm.mbt：Profile HMM（HMMER hmmbuild 对照域）
///   - src/hmm_markov_model.mbt：MarkovModelBuilder 全家（转移/发射
///     score/pseudocount/随机化七方法）
///   - 本模块（biopython_hmm.mbt）：对数域数值稳定版（logsumexp 防
///     下溢，Bio.HMM.viterbi 返回形态对照）+ 校验构造器六路拒绝 +
///     posterior（forward-backward γ 合并）——真差异为数值域与后验，
///     与概率域实现互补而非重复
///
/// 官方面：
///   - Bio.HMM.MarkovModel（状态/符号/初始/转移/发射概率容器）→ BioHmm
///   - Bio.HMM.viterbi(sequence, ...) → (log_likelihood, states)
///   - forward 似然与状态后验（官方仅内部训练用，教学级公开 API 化）
///
/// 教学级诚实声明：
///   - 全部 DP 在对数域（ln 概率，零概率用 -1e18 哨兵防 -inf NaN）
///   - logsumexp 数值稳定求和；Baum-Welch 训练在本模块未实现（官方
///     Bio.HMM 无公开导出，库内概率域实现见 src/hmm.mbt），本面覆盖
///     模型构造 + Viterbi 解码 + forward 似然 + 后验
///   - 经典 CpG 岛例（Durbin 书参数）为测试锚点

// ===========================================================================
// BioHmm 模型类（Bio.HMM.MarkovModel 对照）
// ===========================================================================

///|
pub(all) struct BioHmm {
  /// 状态名序列（行索引基准）。
  states : Array[String]
  /// 发射符号序列（列索引基准）。
  symbols : Array[String]
  /// 初始概率（长度 = 状态数）。
  initial : Array[Double]
  /// 转移概率矩阵 [n_states][n_states]，行和 ≈ 1。
  transitions : Array[Array[Double]]
  /// 发射概率矩阵 [n_states][n_symbols]，每行和 ≈ 1。
  emissions : Array[Array[Double]]
}

///|
/// 校验构造 BioHmm（对齐既有校验构造模式）：
///   - initial/transitions/emissions 全部概率非负
///   - initial 行和、transitions 每行和、emissions 每行和 |Σ−1| ≤ 0.001
///   - 维度匹配：initial 长度 = 状态数 = transitions 行数 = emissions 行数，
///     transitions 列数 = 状态数，emissions 列数 = 符号数
/// 任一违反 → None。允许 0 概率（DP 用哨兵处理）。
pub fn bio_hmm_new(
  states~ : Array[String],
  symbols~ : Array[String],
  initial~ : Array[Double],
  transitions~ : Array[Array[Double]],
  emissions~ : Array[Array[Double]],
) -> BioHmm? {
  let n = states.length()
  let m = symbols.length()
  if n == 0 || m == 0 {
    return None
  }
  if initial.length() != n {
    return None
  }
  if transitions.length() != n || emissions.length() != n {
    return None
  }
  for p in initial {
    if p < 0.0 {
      return None
    }
  }
  let mut init_sum = 0.0
  for p in initial {
    init_sum = init_sum + p
  }
  let d_init = if init_sum > 1.0 { init_sum - 1.0 } else { 1.0 - init_sum }
  if d_init > 0.001 {
    return None
  }
  for row in transitions {
    if row.length() != n {
      return None
    }
    let mut s = 0.0
    for p in row {
      if p < 0.0 {
        return None
      }
      s = s + p
    }
    let d = if s > 1.0 { s - 1.0 } else { 1.0 - s }
    if d > 0.001 {
      return None
    }
  }
  for row in emissions {
    if row.length() != m {
      return None
    }
    let mut s = 0.0
    for p in row {
      if p < 0.0 {
        return None
      }
      s = s + p
    }
    let d = if s > 1.0 { s - 1.0 } else { 1.0 - s }
    if d > 0.001 {
      return None
    }
  }
  Some(BioHmm::{ states, symbols, initial, transitions, emissions, })
}

///|
/// 状态数。
pub fn BioHmm::num_states(self : BioHmm) -> Int32 {
  self.states.length()
}

///|
/// 发射符号数。
pub fn BioHmm::num_symbols(self : BioHmm) -> Int32 {
  self.symbols.length()
}

// ===========================================================================
// 内部 helper：观测索引与对数域工具
// ===========================================================================

///|
/// 观测序列 → 符号索引序列（含未知符号 → None）。
fn bio_hmm_obs_indices(hmm : BioHmm, obs : String) -> Array[Int32]? {
  let idx : Array[Int32] = []
  for i = 0; i < obs.length(); i = i + 1 {
    let code = obs.unsafe_get(i).to_int()
    let mut found = -1
    for s = 0; s < hmm.symbols.length(); s = s + 1 {
      if hmm.symbols[s].unsafe_get(0).to_int() == code {
        found = s
        break
      }
    }
    if found < 0 {
      return None
    }
    idx.push(found)
  }
  if idx.length() == 0 {
    return None
  }
  Some(idx)
}

///|
/// 对数域概率哨兵（ln(0) 的教学级替代——防 -inf 运算 NaN）。
const BIO_HMM_NEG_INF : Double = -1000000000000000000.0

///|
/// 概率 → 对数（0 → 哨兵）。
fn bio_hmm_ln(p : Double) -> Double {
  if p <= 0.0 {
    BIO_HMM_NEG_INF
  } else {
    @math.ln(p)
  }
}

///|
/// logsumexp 数值稳定求和：ln Σ exp(x_i) = mx + ln Σ exp(x_i − mx)。
fn bio_hmm_logsumexp(xs : Array[Double]) -> Double {
  let mut mx = xs[0]
  for x in xs {
    if x > mx {
      mx = x
    }
  }
  if mx <= BIO_HMM_NEG_INF + 1.0 {
    return BIO_HMM_NEG_INF
  }
  let mut s = 0.0
  for x in xs {
    s = s + @math.exp(x - mx)
  }
  mx + @math.ln(s)
}

// ===========================================================================
// Viterbi——最优状态路径解码
// ===========================================================================

///|
/// Viterbi 解码——Bio.HMM.viterbi 对照：
///   δ_0(i) = ln(init_i) + ln(emis_i(o_0))
///   δ_t(j) = max_i [δ_(t-1)(i) + ln(trans_ij)] + ln(emis_j(o_t))
/// 回溯指针记录前驱状态，终止于 argmax δ_(T-1)。
/// 返回 (对数似然, 最优状态名序列)；观测含未知符号或空序列 → None。
pub fn bio_hmm_viterbi(hmm : BioHmm, obs : String) -> (Double, Array[String])? {
  let obs_idx = match bio_hmm_obs_indices(hmm, obs) {
    Some(idx) => idx
    None => return None
  }
  let n = hmm.num_states()
  let t_len = obs_idx.length()
  // δ[t][i] 与回溯指针 psi[t][i]
  let delta : Array[Array[Double]] = []
  let psi : Array[Array[Int32]] = []
  for t = 0; t < t_len; t = t + 1 {
    delta.push(Array::make(n, BIO_HMM_NEG_INF))
    psi.push(Array::make(n, -1))
  }
  for i = 0; i < n; i = i + 1 {
    delta[0][i] = bio_hmm_ln(hmm.initial[i]) +
      bio_hmm_ln(hmm.emissions[i][obs_idx[0]])
  }
  for t = 1; t < t_len; t = t + 1 {
    for j = 0; j < n; j = j + 1 {
      let mut best = BIO_HMM_NEG_INF
      let mut best_i = -1
      for i = 0; i < n; i = i + 1 {
        let cand = delta[t - 1][i] + bio_hmm_ln(hmm.transitions[i][j])
        if cand > best {
          best = cand
          best_i = i
        }
      }
      delta[t][j] = best + bio_hmm_ln(hmm.emissions[j][obs_idx[t]])
      psi[t][j] = best_i
    }
  }
  // 终止：argmax δ_(T-1) 与回溯
  let mut best_j = 0
  let mut best_v = delta[t_len - 1][0]
  for j = 1; j < n; j = j + 1 {
    if delta[t_len - 1][j] > best_v {
      best_v = delta[t_len - 1][j]
      best_j = j
    }
  }
  let path_idx : Array[Int32] = Array::make(t_len, 0)
  path_idx[t_len - 1] = best_j
  for t = t_len - 1; t > 0; t = t - 1 {
    path_idx[t - 1] = psi[t][path_idx[t]]
  }
  let path : Array[String] = []
  for i in path_idx {
    path.push(hmm.states[i])
  }
  Some((best_v, path))
}

// ===========================================================================
// Forward——观测序列总似然
// ===========================================================================

///|
/// Forward 算法——观测序列总似然 log P(obs)（官方内部训练用，教学级公开）：
///   α_0(i) = init_i · emis_i(o_0)
///   α_t(j) = Σ_i α_(t-1)(i) · trans_ij · emis_j(o_t)  （logsumexp）
///   log P(obs) = logsumexp_i α_(T-1)(i)
pub fn bio_hmm_forward(hmm : BioHmm, obs : String) -> Double? {
  let obs_idx = match bio_hmm_obs_indices(hmm, obs) {
    Some(idx) => idx
    None => return None
  }
  let n = hmm.num_states()
  let t_len = obs_idx.length()
  let alpha : Array[Array[Double]] = []
  for t = 0; t < t_len; t = t + 1 {
    alpha.push(Array::make(n, BIO_HMM_NEG_INF))
  }
  for i = 0; i < n; i = i + 1 {
    alpha[0][i] = bio_hmm_ln(hmm.initial[i]) +
      bio_hmm_ln(hmm.emissions[i][obs_idx[0]])
  }
  for t = 1; t < t_len; t = t + 1 {
    for j = 0; j < n; j = j + 1 {
      let terms : Array[Double] = []
      for i = 0; i < n; i = i + 1 {
        terms.push(
          alpha[t - 1][i] +
          bio_hmm_ln(hmm.transitions[i][j]) +
          bio_hmm_ln(hmm.emissions[j][obs_idx[t]]),
        )
      }
      alpha[t][j] = bio_hmm_logsumexp(terms)
    }
  }
  let last : Array[Double] = []
  for i = 0; i < n; i = i + 1 {
    last.push(alpha[t_len - 1][i])
  }
  Some(bio_hmm_logsumexp(last))
}

// ===========================================================================
// Posterior——状态后验（forward-backward 合并）
// ===========================================================================

///|
/// 状态后验——forward-backward 算法 γ_t(i) = P(state_t = i | obs)：
///   β_(T-1)(i) = 0（ln 1）；β_t(i) = logsumexp_j [ln(trans_ij) +
///     ln(emis_j(o_(t+1))) + β_(t+1)(j)]
///   γ_t(i) = exp(α_t(i) + β_t(i) − log P(obs))
/// 返回 [T][n_states] 后验表（每时刻行和 ≈ 1）；未知符号/空序列 → None。
pub fn bio_hmm_posterior(hmm : BioHmm, obs : String) -> Array[Array[Double]]? {
  let obs_idx = match bio_hmm_obs_indices(hmm, obs) {
    Some(idx) => idx
    None => return None
  }
  let n = hmm.num_states()
  let t_len = obs_idx.length()
  // alpha（同 forward）
  let alpha : Array[Array[Double]] = []
  for t = 0; t < t_len; t = t + 1 {
    alpha.push(Array::make(n, BIO_HMM_NEG_INF))
  }
  for i = 0; i < n; i = i + 1 {
    alpha[0][i] = bio_hmm_ln(hmm.initial[i]) +
      bio_hmm_ln(hmm.emissions[i][obs_idx[0]])
  }
  for t = 1; t < t_len; t = t + 1 {
    for j = 0; j < n; j = j + 1 {
      let terms : Array[Double] = []
      for i = 0; i < n; i = i + 1 {
        terms.push(
          alpha[t - 1][i] +
          bio_hmm_ln(hmm.transitions[i][j]) +
          bio_hmm_ln(hmm.emissions[j][obs_idx[t]]),
        )
      }
      alpha[t][j] = bio_hmm_logsumexp(terms)
    }
  }
  // beta
  let beta : Array[Array[Double]] = []
  for t = 0; t < t_len; t = t + 1 {
    beta.push(Array::make(n, 0.0))
  }
  for t = t_len - 2; t >= 0; t = t - 1 {
    for i = 0; i < n; i = i + 1 {
      let terms : Array[Double] = []
      for j = 0; j < n; j = j + 1 {
        terms.push(
          bio_hmm_ln(hmm.transitions[i][j]) +
          bio_hmm_ln(hmm.emissions[j][obs_idx[t + 1]]) +
          beta[t + 1][j],
        )
      }
      beta[t][i] = bio_hmm_logsumexp(terms)
    }
  }
  // 总似然
  let last : Array[Double] = []
  for i = 0; i < n; i = i + 1 {
    last.push(alpha[t_len - 1][i])
  }
  let log_total = bio_hmm_logsumexp(last)
  // gamma_t(i) = exp(alpha_t(i) + beta_t(i) − log_total)
  let gamma : Array[Array[Double]] = []
  for t = 0; t < t_len; t = t + 1 {
    let row : Array[Double] = []
    for i = 0; i < n; i = i + 1 {
      let lg = alpha[t][i] + beta[t][i] - log_total
      row.push(if lg <= BIO_HMM_NEG_INF + 1.0 { 0.0 } else { @math.exp(lg) })
    }
    gamma.push(row)
  }
  Some(gamma)
}
