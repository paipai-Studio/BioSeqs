///|
/// MDAnalysis analysis.hydrogenbonds.hbond_autocorrel 对照（第 50 项交付）——
/// 氢键存在指示函数的时间自相关 C_x(t) 与氢键寿命 τ_x：
///   C_x(t) = ⟨h_ij(t₀)·h_ij(t₀+t) / h_ij(t₀)²⟩
///   τ_x = ∫₀^∞ C_x(t) dt
///
/// 官方双定义（MDAnalysis 2.11.0 hbond_autocorrel）：
///   - continuous：氢键从 t₀ 起连续保持（断裂即不再计）——τ 衡量连续驻留
///   - intermittent：只要求 h(t₀)=1 且 h(t₀+t)=1（中间可断裂后重组）
///
/// 教学级诚实声明：
///   - 数据层简化：官方从 Universe 轨迹按几何判据（dist_crit/angle_crit）
///     实时判定氢键；本模块接受**已判定的氢键存在矩阵**
///     states[frame][hbond] ∈ {0,1}（frame 行、hbond 列）
///   - 寿命计算用梯形数值积分 τ = Σ (C(t)+C(t+1))/2·dt（官方用 scipy
///     leastsq 多指数拟合后积分：continuous 2 指数/intermittent 3 指数——
///     教学级不实现最小二乘拟合）
///   - 无有效氢键（分母 0）→ None（官方 ValueError 语义）

// ===========================================================================
// 输入校验
// ===========================================================================

///|
/// 校验氢键状态矩阵：非空、行列一致、值 ∈ {0,1}。
fn mda_hbac_validate(states : Array[Array[Int32]]) -> Bool {
  let n = states.length()
  if n == 0 {
    return false
  }
  let m = states[0].length()
  if m == 0 {
    return false
  }
  for row in states {
    if row.length() != m {
      return false
    }
    for v in row {
      if v != 0 && v != 1 {
        return false
      }
    }
  }
  true
}

///|
/// 分母 Σ_{t₀,i} h_i(t₀)（全部时刻全部氢键存在计数）。
fn mda_hbac_denominator(states : Array[Array[Int32]]) -> Double {
  let mut d = 0.0
  for row in states {
    for v in row {
      d = d + v.to_double()
    }
  }
  d
}

// ===========================================================================
// Continuous 定义
// ===========================================================================

///|
/// 连续定义氢键自相关——C_cont(t) = Σ_{t₀,i} h_i(t₀)·∏_{k=t₀}^{t₀+t} h_i(k) / D
/// （D = Σ h_i(t₀)；氢键从 t₀ 起连续保持到 t₀+t 才计 1）。
/// 返回 C(t) 数组（t = 0 .. n_frames−1，C(0) 恒 1）；无有效氢键/非法输入 → None。
pub fn mda_hbond_autocorrelation_continuous(
  states~ : Array[Array[Int32]],
) -> Array[Double]? {
  if !mda_hbac_validate(states) {
    return None
  }
  let n = states.length()
  let m = states[0].length()
  let denom = mda_hbac_denominator(states)
  if denom == 0.0 {
    return None
  }
  let out : Array[Double] = []
  for t = 0; t < n; t = t + 1 {
    let mut sum = 0.0
    for t0 = 0; t0 + t < n; t0 = t0 + 1 {
      for i = 0; i < m; i = i + 1 {
        if states[t0][i] == 1 {
          // 连续保持窗口 t0 .. t0+t 全 1
          let mut all_one = true
          for k = t0; k <= t0 + t; k = k + 1 {
            if states[k][i] != 1 {
              all_one = false
              break
            }
          }
          if all_one {
            sum = sum + 1.0
          }
        }
      }
    }
    out.push(sum / denom)
  }
  Some(out)
}

// ===========================================================================
// Intermittent 定义
// ===========================================================================

///|
/// 间歇定义氢键自相关——C_int(t) = Σ_{t₀,i} h_i(t₀)·h_i(t₀+t) / D
/// （只要求两端时刻存在，中间断裂后重组仍计——官方 intermittent 语义）。
/// 返回 C(t) 数组（t = 0 .. n_frames−1）；无有效氢键/非法输入 → None。
pub fn mda_hbond_autocorrelation_intermittent(
  states~ : Array[Array[Int32]],
) -> Array[Double]? {
  if !mda_hbac_validate(states) {
    return None
  }
  let n = states.length()
  let m = states[0].length()
  let denom = mda_hbac_denominator(states)
  if denom == 0.0 {
    return None
  }
  let out : Array[Double] = []
  for t = 0; t < n; t = t + 1 {
    let mut sum = 0.0
    for t0 = 0; t0 + t < n; t0 = t0 + 1 {
      for i = 0; i < m; i = i + 1 {
        if states[t0][i] == 1 && states[t0 + t][i] == 1 {
          sum = sum + 1.0
        }
      }
    }
    out.push(sum / denom)
  }
  Some(out)
}

// ===========================================================================
// 寿命积分
// ===========================================================================

///|
/// 氢键寿命 τ_x = ∫₀^∞ C_x(t) dt——梯形数值积分：
///   τ = Σ_{t=0}^{T−2} (C(t) + C(t+1))/2 · dt
/// 教学级声明：官方对 C(t) 做多指数最小二乘拟合（continuous 2 指数 /
/// intermittent 3 指数）后解析积分；本实现直接用观测 C(t) 的梯形积分。
/// autocorr 长度 < 2 → 0。
pub fn mda_hbond_lifetime_tau(
  autocorr~ : Array[Double],
  dt~ : Double,
) -> Double {
  if autocorr.length() < 2 {
    return 0.0
  }
  let mut tau = 0.0
  for t = 0; t < autocorr.length() - 1; t = t + 1 {
    tau = tau + (autocorr[t] + autocorr[t + 1]) / 2.0 * dt
  }
  tau
}

///|
/// 氢键数（列数）。
pub fn mda_hbac_num_hbonds(states : Array[Array[Int32]]) -> Int32 {
  if states.length() == 0 {
    0
  } else {
    states[0].length()
  }
}

///|
/// 帧数（行数）。
pub fn mda_hbac_num_frames(states : Array[Array[Int32]]) -> Int32 {
  states.length()
}
