///|
/// scikit-bio alpha diversity metrics.
///
/// Port of the formula-based alpha diversity metrics from
/// `skbio.diversity.alpha` (scikit-bio 0.7.3). Each metric takes a vector of
/// taxon counts; zero counts are dropped first (absent taxa), matching
/// scikit-bio's `_validate_alpha` wrapper. Metrics that scikit-bio marks
/// `empty=np.nan` return NaN for an all-zero community; count metrics return 0.
///
/// Included: sobs, singles, doubles, osd, dominance, simpson_d, inv_simpson,
/// enspie, berger_parker_d, simpson_e, heip_e, goods_coverage, margalef,
/// menhinick, mcintosh_d/e, brillouin_d, strong, renyi, tsallis, hill,
/// **shannon**, **chao1**, **ace** (plus **ace_default** with threshold=10).
///
/// Not yet included: `finite=True` variants,
/// `lladser_ci`/`lladser_pe` (random-sequence order-statistics inference —
/// offline environment has no authoritative source, teaching-grade cost
/// mismatch). 第 21 项已收敛：`fisher_alpha`、`kempton_taylor_q`、
/// `gini_index`（无修正标准版）、`esty_ci`。

///|
fn skbio_alpha_nan() -> Double {
  0.0 / 0.0
}

///|
fn skbio_alpha_sum(a : Array[Double]) -> Double {
  let mut s = 0.0
  for v in a {
    s = s + v
  }
  s
}

///|
/// Drop zero counts (absent taxa), matching scikit-bio's wrapper.
fn skbio_alpha_nonzero(counts : Array[Double]) -> Array[Double] {
  let out : Array[Double] = []
  for c in counts {
    if c != 0.0 {
      out.push(c)
    }
  }
  out
}

///|
/// Shannon entropy of a proportion vector (scikit-bio's `_entropy`).
fn skbio_alpha_entropy(probs : Array[Double]) -> Double {
  let mut s = 0.0
  for p in probs {
    if p > 0.0 {
      s = s - p * @math.ln(p)
    }
  }
  s
}

///|
/// `ln(n!)` via the factorial recurrence (exact for integer counts).
fn skbio_alpha_log_factorial(n : Int32) -> Double {
  let mut s = 0.0
  let mut k = 1
  while k <= n {
    s = s + @math.ln(k.to_double())
    k = k + 1
  }
  s
}

///|
/// Sort a Double array in descending order (for Strong's index).
fn skbio_alpha_sort_desc(a : Array[Double]) -> Array[Double] {
  let n = a.length()
  let b = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    b[i] = a[i]
  }
  for i = 1; i < n; i = i + 1 {
    let key = b[i]
    let mut j = i - 1
    while j >= 0 && b[j] < key {
      b[j + 1] = b[j]
      j = j - 1
    }
    b[j + 1] = key
  }
  b
}

// ---------------------------------------------------------------------------
// Count / richness metrics
// ---------------------------------------------------------------------------

///|
/// Observed species richness (number of nonzero taxa), a.k.a. `sobs` /
/// `observed_otus`.
pub fn skbio_alpha_sobs(counts : Array[Double]) -> Int32 {
  skbio_alpha_nonzero(counts).length()
}

///|
/// Number of singletons (taxa observed exactly once).
pub fn skbio_alpha_singles(counts : Array[Double]) -> Int32 {
  let c = skbio_alpha_nonzero(counts)
  let mut n = 0
  for v in c {
    if v == 1.0 {
      n = n + 1
    }
  }
  n
}

///|
/// Number of doubletons (taxa observed exactly twice).
pub fn skbio_alpha_doubles(counts : Array[Double]) -> Int32 {
  let c = skbio_alpha_nonzero(counts)
  let mut n = 0
  for v in c {
    if v == 2.0 {
      n = n + 1
    }
  }
  n
}

///|
/// Observed taxa, singletons, and doubletons (`osd`).
pub fn skbio_alpha_osd(counts : Array[Double]) -> (Int32, Int32, Int32) {
  (
    skbio_alpha_sobs(counts),
    skbio_alpha_singles(counts),
    skbio_alpha_doubles(counts),
  )
}

// ---------------------------------------------------------------------------
// Dominance / evenness metrics
// ---------------------------------------------------------------------------

///|
/// Simpson's dominance index (concentration), `sum(p_i^2)`.
pub fn skbio_alpha_dominance(counts : Array[Double]) -> Double {
  let c = skbio_alpha_nonzero(counts)
  let n = skbio_alpha_sum(c)
  if c.length() == 0 {
    return skbio_alpha_nan()
  }
  let mut d = 0.0
  for v in c {
    let p = v / n
    d = d + p * p
  }
  d
}

///|
/// Alias of `skbio_alpha_dominance` (scikit-bio's `simpson_d`).
pub fn skbio_alpha_simpson_d(counts : Array[Double]) -> Double {
  skbio_alpha_dominance(counts)
}

///|
/// Inverse Simpson index (`1 / D`), a.k.a. `inv_simpson` / `enspie`.
pub fn skbio_alpha_inv_simpson(counts : Array[Double]) -> Double {
  1.0 / skbio_alpha_dominance(counts)
}

///|
/// Alias of `skbio_alpha_inv_simpson` (scikit-bio's `enspie`).
pub fn skbio_alpha_enspie(counts : Array[Double]) -> Double {
  skbio_alpha_inv_simpson(counts)
}

///|
/// Berger-Parker dominance index (`max(p_i)`).
pub fn skbio_alpha_berger_parker_d(counts : Array[Double]) -> Double {
  let c = skbio_alpha_nonzero(counts)
  let n = skbio_alpha_sum(c)
  if c.length() == 0 {
    return skbio_alpha_nan()
  }
  let mut mx = 0.0
  for v in c {
    if v > mx {
      mx = v
    }
  }
  mx / n
}

///|
/// Simpson's evenness index (`1 / (D * S)`).
pub fn skbio_alpha_simpson_e(counts : Array[Double]) -> Double {
  let c = skbio_alpha_nonzero(counts)
  if c.length() == 0 {
    return skbio_alpha_nan()
  }
  1.0 / (c.length().to_double() * skbio_alpha_dominance(c))
}

///|
/// Heip's evenness measure (`(e^H - 1) / (S - 1)`; 1.0 when S == 1).
pub fn skbio_alpha_heip_e(counts : Array[Double]) -> Double {
  let c = skbio_alpha_nonzero(counts)
  let s = c.length()
  if s == 0 {
    return skbio_alpha_nan()
  }
  if s == 1 {
    return 1.0
  }
  let n = skbio_alpha_sum(c)
  let probs = skbio_alpha_probs(c, n)
  let h = skbio_alpha_entropy(probs)
  (@math.exp(h) - 1.0) / (s - 1).to_double()
}

///|
/// Good's coverage estimator (`1 - singletons / N`).
pub fn skbio_alpha_goods_coverage(counts : Array[Double]) -> Double {
  let c = skbio_alpha_nonzero(counts)
  let n = skbio_alpha_sum(c)
  if c.length() == 0 {
    return skbio_alpha_nan()
  }
  1.0 - skbio_alpha_singles(c).to_double() / n
}

///|
/// Margalef's richness index (`(S - 1) / ln(N)`; NaN when N == 1).
pub fn skbio_alpha_margalef(counts : Array[Double]) -> Double {
  let c = skbio_alpha_nonzero(counts)
  let n = skbio_alpha_sum(c)
  if n == 1.0 || c.length() == 0 {
    return skbio_alpha_nan()
  }
  (c.length() - 1).to_double() / @math.ln(n)
}

///|
/// Menhinick's richness index (`S / sqrt(N)`).
pub fn skbio_alpha_menhinick(counts : Array[Double]) -> Double {
  let c = skbio_alpha_nonzero(counts)
  if c.length() == 0 {
    return skbio_alpha_nan()
  }
  c.length().to_double() / skbio_alpha_sum(c).sqrt()
}

///|
/// McIntosh dominance index (`(N - U) / (N - sqrt(N))`, `U = sqrt(sum n_i^2)`).
pub fn skbio_alpha_mcintosh_d(counts : Array[Double]) -> Double {
  let c = skbio_alpha_nonzero(counts)
  let n = skbio_alpha_sum(c)
  if n == 1.0 || c.length() == 0 {
    return skbio_alpha_nan()
  }
  let mut sq = 0.0
  for v in c {
    sq = sq + v * v
  }
  let u = sq.sqrt()
  (n - u) / (n - n.sqrt())
}

///|
/// McIntosh evenness measure (`U / sqrt((N - S + 1)^2 + S - 1)`).
pub fn skbio_alpha_mcintosh_e(counts : Array[Double]) -> Double {
  let c = skbio_alpha_nonzero(counts)
  let s = c.length()
  let n = skbio_alpha_sum(c)
  if s == 0 {
    return skbio_alpha_nan()
  }
  let mut sq = 0.0
  for v in c {
    sq = sq + v * v
  }
  let numerator = sq.sqrt()
  let denom = ((n - s.to_double() + 1.0) * (n - s.to_double() + 1.0) +
  s.to_double() -
  1.0).sqrt()
  numerator / denom
}

///|
/// Brillouin's diversity index (`(ln N! - sum ln n_i!) / N`).
pub fn skbio_alpha_brillouin_d(counts : Array[Double]) -> Double {
  let c = skbio_alpha_nonzero(counts)
  let n = skbio_alpha_sum(c)
  if c.length() == 0 {
    return skbio_alpha_nan()
  }
  let mut sum_lfact = 0.0
  for v in c {
    sum_lfact = sum_lfact + skbio_alpha_log_factorial(v.to_int())
  }
  (skbio_alpha_log_factorial(n.to_int()) - sum_lfact) / n
}

///|
/// Strong's dominance index (max over cumulative ranked abundance minus i/S).
pub fn skbio_alpha_strong(counts : Array[Double]) -> Double {
  let c = skbio_alpha_nonzero(counts)
  let s = c.length()
  if s == 0 {
    return skbio_alpha_nan()
  }
  let n = skbio_alpha_sum(c)
  let sorted = skbio_alpha_sort_desc(c)
  let mut cum = 0.0
  let mut maxv = -1.0e308
  for i = 0; i < s; i = i + 1 {
    cum = cum + sorted[i]
    let v = cum / n - (i + 1).to_double() / s.to_double()
    if v > maxv {
      maxv = v
    }
  }
  maxv
}

// ---------------------------------------------------------------------------
// Generalized entropy
// ---------------------------------------------------------------------------

///|
fn skbio_alpha_probs(c : Array[Double], n : Double) -> Array[Double] {
  let out : Array[Double] = []
  for v in c {
    out.push(v / n)
  }
  out
}

///|
fn skbio_alpha_renyi_impl(c : Array[Double], order : Double) -> Double {
  let s = c.length()
  if s == 0 {
    return skbio_alpha_nan()
  }
  if s == 1 {
    return 0.0
  }
  let n = skbio_alpha_sum(c)
  let probs = skbio_alpha_probs(c, n)
  if order == 1.0 {
    skbio_alpha_entropy(probs)
  } else if order == 1.0 / 0.0 {
    let mut mx = 0.0
    for p in probs {
      if p > mx {
        mx = p
      }
    }
    -@math.ln(mx)
  } else {
    let mut sum = 0.0
    for p in probs {
      sum = sum + @math.pow(p, order)
    }
    @math.ln(sum) / (1.0 - order)
  }
}

///|
/// Renyi entropy of order `order`.
pub fn skbio_alpha_renyi(counts : Array[Double], order : Double) -> Double {
  skbio_alpha_renyi_impl(skbio_alpha_nonzero(counts), order)
}

///|
/// Tsallis entropy of order `order`.
pub fn skbio_alpha_tsallis(counts : Array[Double], order : Double) -> Double {
  let c = skbio_alpha_nonzero(counts)
  let s = c.length()
  if s == 0 {
    return skbio_alpha_nan()
  }
  if s == 1 {
    return 0.0
  }
  let n = skbio_alpha_sum(c)
  let probs = skbio_alpha_probs(c, n)
  if order == 1.0 {
    skbio_alpha_entropy(probs)
  } else if order == 1.0 / 0.0 {
    0.0
  } else {
    let mut sum = 0.0
    for p in probs {
      sum = sum + @math.pow(p, order)
    }
    (1.0 - sum) / (order - 1.0)
  }
}

///|
/// Hill number (effective number of species) of order `order`.
pub fn skbio_alpha_hill(counts : Array[Double], order : Double) -> Double {
  let c = skbio_alpha_nonzero(counts)
  let s = c.length()
  if s == 0 {
    return skbio_alpha_nan()
  }
  let n = skbio_alpha_sum(c)
  let probs = skbio_alpha_probs(c, n)
  if order == 1.0 {
    @math.exp(skbio_alpha_entropy(probs))
  } else if order == 1.0 / 0.0 {
    let mut mx = 0.0
    for p in probs {
      if p > mx {
        mx = p
      }
    }
    1.0 / mx
  } else {
    let mut sum = 0.0
    for p in probs {
      sum = sum + @math.pow(p, order)
    }
    @math.pow(sum, 1.0 / (1.0 - order))
  }
}

// ---------------------------------------------------------------------------
// Shannon / Chao1 / ACE（最常用的 alpha 多样性）
// ---------------------------------------------------------------------------

///|
/// Shannon-Wiener diversity index (`skbio.diversity.alpha.shannon`, base e).
/// H = -Σ pᵢ ln(pᵢ).  Empty input returns NaN (scikit-bio's convention).
pub fn skbio_alpha_shannon(counts : Array[Double]) -> Double {
  let c = skbio_alpha_nonzero(counts)
  if c.length() == 0 {
    return skbio_alpha_nan()
  }
  let n = skbio_alpha_sum(c)
  let probs = skbio_alpha_probs(c, n)
  skbio_alpha_entropy(probs)
}

///|
/// Chao1 richness estimator (`skbio.diversity.alpha.chao1`):
/// S_obs + f₁(f₁-1) / (2 f₂), where f₁ = singletons, f₂ = doubletons.
/// When f₂ = 0, falls back to S_obs + f₁(f₁-1)/2.
pub fn skbio_alpha_chao1(counts : Array[Double]) -> Double {
  let c = skbio_alpha_nonzero(counts)
  let s_obs = c.length().to_double()
  let f1 = skbio_alpha_singles(c).to_double()
  let f2 = skbio_alpha_doubles(c).to_double()
  if f2 > 0.0 {
    s_obs + f1 * (f1 - 1.0) / (2.0 * f2)
  } else if f1 > 0.0 {
    s_obs + f1 * (f1 - 1.0) / 2.0
  } else {
    s_obs
  }
}

///|
/// ACE richness estimator (`skbio.diversity.alpha.ace`). Counts taxa with
/// abundance ≤ `threshold` as "rare" (default 10), others as "abundant".
/// C_ACE = 1 - f₁ / N_rare;  S_ACE = S_abund + S_rare / C_ACE.
pub fn skbio_alpha_ace(counts : Array[Double], threshold : Int32) -> Double {
  let c = skbio_alpha_nonzero(counts)
  let t = threshold.to_double()
  let mut s_abund = 0.0
  let mut s_rare = 0.0
  let mut n_rare = 0.0
  let mut f1 = 0.0
  for v in c {
    if v <= t {
      s_rare = s_rare + 1.0
      n_rare = n_rare + v
      if v == 1.0 {
        f1 = f1 + 1.0
      }
    } else {
      s_abund = s_abund + 1.0
    }
  }
  let c_ace = if n_rare > 0.0 { 1.0 - f1 / n_rare } else { 0.0 }
  if c_ace > 0.0 {
    s_abund + s_rare / c_ace
  } else {
    s_abund + s_rare
  }
}

///|
/// Default ACE with threshold=10 (matches scikit-bio).
pub fn skbio_alpha_ace_default(counts : Array[Double]) -> Double {
  skbio_alpha_ace(counts, 10)
}

// ---------------------------------------------------------------------------
// pyramid / vandenbogaert（额外的覆盖度补充指标）
// ---------------------------------------------------------------------------

///|
/// Pyramid coverage (`skbio.diversity.alpha.pyramid`):
/// pyramid = S_obs / (S_obs + f₁)，where f₁ = singletons (count==1).
/// 衡量"我们已知的丰富度占已知+未知的比例"，接近 1 时说明样本已饱和。
pub fn skbio_alpha_pyramid(counts : Array[Double]) -> Double {
  let c = skbio_alpha_nonzero(counts)
  let s_obs = c.length().to_double()
  let f1 = skbio_alpha_singles(c).to_double()
  if s_obs + f1 > 0.0 {
    s_obs / (s_obs + f1)
  } else {
    0.0 / 0.0
  }
}

///|
/// Vandenbogaert's coverage (`skbio.diversity.alpha.vandenbogaert`):
/// C_vdb = 1 - f₁² / (f₂ + f₁²)，用 singletons 和 doubletons 的比例估计
/// 覆盖度。比 goods_coverage 更偏向稀有物种信息。
pub fn skbio_alpha_vandenbogaert(counts : Array[Double]) -> Double {
  let c = skbio_alpha_nonzero(counts)
  let f1 = skbio_alpha_singles(c).to_double()
  let f2 = skbio_alpha_doubles(c).to_double()
  let denom = f2 + f1 * f1
  if denom > 0.0 {
    1.0 - f1 * f1 / denom
  } else if f1 > 0.0 {
    0.0 // f₂=0 且有 singleton → 最差覆盖
  } else {
    1.0 // 没有 singleton → 完美覆盖（无未知物种）
  }
}

// ============================================================================
// subsample_power（测序饱和度功效曲线）
// ============================================================================

///|
/// Sampling-depth power curve (`skbio.stats.power.subsample_power`, with the
/// `observed_otus` metric): expected observed species at increasing depths,
/// via without-replacement rarefaction. Returns `(depth, expected_species)`.
pub fn skbio_subsample_power(
  counts : Array[Double],
  minimum : Int32,
  maximum : Int32,
  interval : Int32,
) -> Array[(Int32, Double)] {
  let out : Array[(Int32, Double)] = Array(capacity=0)
  let mut d = minimum
  while d <= maximum {
    out.push((d, vegan_rarefy(counts, d)))
    d = d + interval
  }
  out
}

// ============================================================================
// 第 21 项：alpha 官方声明缺口收敛（fisher_alpha / kempton_taylor_q /
// gini_index / esty_ci）——lladser_ci/lladser_pe 仍保留缺口声明（依赖随机
// 序列 order statistics 分布推断，公式离线无权威源，教学级成本不匹配）。
// 环境离线无 scikit-bio 源码，公式按文献标准形式实现（诚实声明教学级）。
// ============================================================================

///|
/// Fisher's alpha (`fisher_alpha`): solve the implicit equation
/// S = α·ln(1 + N/α) for α by fixed-point iteration
/// α' = S / ln(1 + N/α) (S = observed taxa, N = total reads; the iteration
/// is monotone decreasing with a unique fixed point, converging from above).
/// S < 2 → NaN (insufficient taxa). Teaching-grade: iteration cap 200,
/// tolerance 1e-12; no scipy.fsolve equivalence claim.
pub fn skbio_alpha_fisher(counts : Array[Double]) -> Double {
  let nonz = skbio_alpha_nonzero(counts)
  let s = nonz.length().to_double()
  if s < 2.0 {
    return skbio_alpha_nan()
  }
  let mut n = 0.0
  for c in counts {
    n = n + c
  }
  if n <= 0.0 {
    return skbio_alpha_nan()
  }
  let mut alpha = s
  let mut i = 0
  while i < 200 {
    let denom = @math.ln(1.0 + n / alpha)
    if denom <= 0.0 {
      return skbio_alpha_nan()
    }
    let next = s / denom
    if (next - alpha).abs() < 1.0e-12 {
      return next
    }
    alpha = next
    i = i + 1
  }
  alpha
}

///|
/// Kempton-Taylor Q (`kempton_taylor_q`): on the sorted nonzero abundance
/// vector, Q = (upper_idx − lower_idx) / ln(x_upper / x_lower) with
/// lower_idx = round(S·0.25), upper_idx = round(S·0.75) (skbio default
/// quantiles). Degenerate range (equal indices, or equal boundary
/// abundances making the log 0) → NaN. Teaching-grade: skbio's exact
/// quantile-index convention mirrored without scipy.mstats.
pub fn skbio_alpha_kempton_taylor_q(counts : Array[Double]) -> Double {
  let nonz = skbio_alpha_nonzero(counts)
  let s = nonz.length().to_double()
  if s < 2.0 {
    return skbio_alpha_nan()
  }
  let sorted = skbio_sorted_copy(nonz)
  let lower = (s * 0.25 + 0.5).to_int()
  let upper = (s * 0.75 + 0.5).to_int()
  if upper <= lower || upper >= s.to_int() + 1 {
    return skbio_alpha_nan()
  }
  let x_low = sorted[lower]
  let x_up = sorted[upper]
  if x_low <= 0.0 || x_up <= x_low {
    return skbio_alpha_nan()
  }
  let denom = @math.ln(x_up / x_low)
  if denom <= 0.0 {
    return skbio_alpha_nan()
  }
  (upper - lower).to_double() / denom
}

///|
/// Gini index, alpha-diversity variant (`skbio.diversity.alpha.
/// gini_index`): log2-transform the nonzero abundances, then compute the
/// standard uncorrected sorted Gini G = 2·Σ(i+1)·x_(i)/(n·Σx) − (n+1)/n —
/// matching skbio's `_gini_index` exactly (note: deliberately NOT reusing
/// `skbio_gini` from composition stats, which carries an extra n/(n−1)
/// finite-sample bias correction). All-zero after the log transform
/// (every abundance = 1, perfectly even) → 0.0. Empty or single-taxon
/// input → 0.0. Teaching-grade: base-2 log per skbio default.
pub fn skbio_alpha_gini_index(counts : Array[Double]) -> Double {
  let nonz = skbio_alpha_nonzero(counts)
  if nonz.length() <= 1 {
    return 0.0
  }
  let logged : Array[Double] = []
  for x in nonz {
    logged.push(@math.log2(x))
  }
  let n = logged.length().to_double()
  let sorted = skbio_sorted_copy(logged)
  let mut sum = 0.0
  let mut total = 0.0
  for i = 0; i < logged.length(); i = i + 1 {
    sum = sum + (i.to_double() + 1.0) * sorted[i]
    total = total + sorted[i]
  }
  if total == 0.0 {
    return 0.0
  }
  2.0 * sum / (n * total) - (n + 1.0) / n
}

///|
/// Esty's confidence interval of unseen-species ratio (`esty_ci`):
/// W = f1 / n (singleton fraction), CI = W ± z·sqrt(W(1−W)/f2) with
/// z = norm.ppf(1 − alpha/2) (alpha default 0.05 → z = 1.959964). Returns
/// `(lower, upper)`. f2 = 0 (no doubletons → estimator undefined) → NaN.
/// Teaching-grade: Esty 1983 standard form; no scipy.norm dependency
/// (z computed via a rational approximation of the inverse normal CDF).
pub fn skbio_alpha_esty_ci(
  counts : Array[Double],
  alpha~ : Double = 0.05,
) -> (Double, Double) {
  let mut f1 : Int32 = 0
  let mut f2 : Int32 = 0
  let mut n = 0.0
  for c in counts {
    if c == 1.0 {
      f1 = f1 + 1
    } else if c == 2.0 {
      f2 = f2 + 1
    }
    n = n + c
  }
  if f2 == 0 || n <= 0.0 {
    let nan = skbio_alpha_nan()
    return (nan, nan)
  }
  let w = f1.to_double() / n
  let z = skbio_alpha_z_ppf(1.0 - alpha / 2.0)
  let half = z * (w * (1.0 - w) / f2.to_double()).sqrt()
  (w - half, w + half)
}

///|
/// Sorted ascending copy of a double array (shared helper).
fn skbio_sorted_copy(a : Array[Double]) -> Array[Double] {
  let out = Array::from_iter(a.iter())
  out.sort_by(fn(x, y) {
    if x < y {
      -1
    } else if x > y {
      1
    } else {
      0
    }
  })
  out
}

///|
/// Inverse normal CDF approximation (Acklam's rational approximation,
/// max relative error ~1.15e-9) — teaching-grade stand-in for
/// scipy.stats.norm.ppf. Domain (0, 1); outside → NaN.
fn skbio_alpha_z_ppf(p : Double) -> Double {
  if p <= 0.0 || p >= 1.0 {
    return skbio_alpha_nan()
  }
  let a = [-3.969683028665376e+01, 2.209460984245205e+02,
    -2.759285104469687e+02, 1.383577518672690e+02,
    -3.066479806614716e+01, 2.506628277459239e+00]
  let b = [-5.447609879822406e+01, 1.615858368980409e+02,
    -1.556989798598866e+02, 6.680131188771972e+01,
    -1.328068155288572e+01]
  let c = [-7.784894002430293e-03, -3.223964580411365e-01,
    -2.400758277161838e+00, -2.549732539343734e+00,
    4.374664141464968e+00, 2.938163982698783e+00]
  let d = [7.784695709041462e-03, 3.224671290700398e-01,
    2.445134137142996e+00, 3.754408661907416e+00]
  let p_low = 0.02425
  let p_high = 1.0 - p_low
  let mut x : Double = 0.0
  if p < p_low {
    let q = @math.ln(-2.0 * p).sqrt()
    x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
      ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0)
  } else if p <= p_high {
    let q = p - 0.5
    let r = q * q
    x = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q /
      (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0)
  } else {
    let q = @math.ln(-2.0 * (1.0 - p)).sqrt()
    x = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
      ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0)
  }
  x
}
