///|
/// Squidpy global spatial autocorrelation (`sq.gr.spatial_autocorr`
/// alignment).
///
/// Official semantics (squidpy 1.8 `gr/_ppatterns.py`, source-aligned):
///
/// - Moran's I via scanpy.metrics: `I = (n / S0) * sum_ij w_ij z_i z_j /
///   sum_i z_i^2` with `z = v - mean(v)`, `S0 = sum(w)`.
/// - Geary's C via scanpy.metrics: `C = ((n-1) / (2 S0)) * sum_ij w_ij
///   (v_i - v_j)^2 / sum_i z_i^2`.
/// - `transformation=True` row-normalizes the weight matrix (L1, official
///   `normalize(g, norm="l1", axis=1)`).
/// - analytic p-values (Cliff & Ord 1981, official `_analytic_pval`):
///   moments `s0 = sum(w)`, `s1 = sum_ij (w_ij + w_ji)^2 / 2`,
///   `s2 = sum_i (row_i + col_i)^2`;
///   Moran variance `(n^2 s1 - n s2 + 3 s0^2) / ((n-1)(n+1) s0^2) -
///   (1/(n-1))^2`; Geary variance `((2 s1 + s2)(n-1) - 4 s0^2) /
///   (2 (n+1) s0^2)`; expected values `-1/(n-1)` (Moran) and `1` (Geary);
///   one-tailed p from the normal CDF, doubled when `two_tailed`.
/// - permutation p-values: labels (rows of the weight matrix) are permuted
///   `n_perms` times, `pval_sim = (#{sims >= score} + 1) / (n_perms + 1)`
///   with the official tail folding (when `n_perms - large < large`, take
///   the other tail), `pval_z_sim` from the normal approximation of the
///   permutation distribution, `var_sim` their variance.
/// - `fdr_bh` multiple-testing correction over genes (Benjamini-Hochberg).
///
/// Teaching port: normal CDF via the Abramowitz-Stegun erf approximation
/// (7.1.26); permutation via a deterministic LCG. Dense weight matrix.

///|
pub struct SqAutocorrResult {
  /// The statistic per gene (Moran's I or Geary's C).
  score : Array[Double]
  /// Analytic p-value per gene (normality assumption).
  pval_norm : Array[Double]
  /// Analytic variance per gene.
  var_norm : Array[Double]
  /// Permutation p-value per gene (only when n_perms > 0).
  pval_sim : Array[Double]
  /// z-approximation p-value per gene (only when n_perms > 0).
  pval_z_sim : Array[Double]
  /// Permutation variance per gene (only when n_perms > 0).
  var_sim : Array[Double]
  /// BH-corrected `pval_norm` per gene (only when corr_method is true).
  pval_norm_bh : Array[Double]
  /// The mode used ("moran" or "geary").
  mode : String
}

///|
fn sq_erf(x : Double) -> Double {
  // Abramowitz & Stegun 7.1.26, |eps| < 1.5e-7
  let t = 1.0 / (1.0 + 0.3275911 * x.abs())
  let y = 1.0 -
    (
      (((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) *
      t +
      0.254829592
    ) *
    t *
    @math.exp(-x * x)
  if x >= 0.0 {
    y
  } else {
    -y
  }
}

///|
fn sq_norm_cdf(z : Double) -> Double {
  0.5 * (1.0 + sq_erf(z / 1.4142135623730951))
}

///|
fn sq_mean(vals : Array[Double]) -> Double {
  let mut s = 0.0
  for v in vals {
    s += v
  }
  s / vals.length().to_double()
}

///|
/// Moran's I for dense weights and one variable (scanpy.metrics.morans_i
/// semantics).
pub fn sq_gr_morans_i(
  weights : Array[Array[Double]],
  vals : Array[Double],
) -> Double {
  let n = vals.length()
  let mu = sq_mean(vals)
  let mut s0 = 0.0
  let mut num = 0.0
  let mut den = 0.0
  for i in 0..<n {
    let zi = vals[i] - mu
    den += zi * zi
    for j in 0..<n {
      let w = weights[i][j]
      s0 += w
      num += w * zi * (vals[j] - mu)
    }
  }
  if den <= 0.0 || s0 <= 0.0 {
    0.0
  } else {
    n.to_double() / s0 * num / den
  }
}

///|
/// Geary's C for dense weights and one variable (scanpy.metrics.gearys_c
/// semantics).
pub fn sq_gr_gearys_c(
  weights : Array[Array[Double]],
  vals : Array[Double],
) -> Double {
  let n = vals.length()
  let mu = sq_mean(vals)
  let mut s0 = 0.0
  let mut num = 0.0
  let mut den = 0.0
  for i in 0..<n {
    den += (vals[i] - mu) * (vals[i] - mu)
    for j in 0..<n {
      let w = weights[i][j]
      s0 += w
      let diff = vals[i] - vals[j]
      num += w * diff * diff
    }
  }
  if den <= 0.0 || s0 <= 0.0 {
    0.0
  } else {
    (n - 1).to_double() / (2.0 * s0) * num / den
  }
}

///|
/// Row L1-normalize the weight matrix (official `transformation=True`).
pub fn sq_gr_row_normalize(
  weights : Array[Array[Double]],
) -> Array[Array[Double]] {
  let n = weights.length()
  let out = []
  for i in 0..<n {
    let mut s = 0.0
    for j in 0..<n {
      s += weights[i][j]
    }
    let row = Array::make(n, 0.0)
    if s > 0.0 {
      for j in 0..<n {
        row[j] = weights[i][j] / s
      }
    }
    out.push(row)
  }
  out
}

///|
/// Weight-matrix moments for the analytic p-values (official `_g_moments`):
/// returns (s0, s1, s2).
fn sq_g_moments(w : Array[Array[Double]]) -> (Double, Double, Double) {
  let n = w.length()
  let mut s0 = 0.0
  let mut s1 = 0.0
  let mut s2 = 0.0
  for i in 0..<n {
    let mut row = 0.0
    let mut col = 0.0
    for j in 0..<n {
      s0 += w[i][j]
      s1 += (w[i][j] + w[j][i]) * (w[i][j] + w[j][i])
      row += w[i][j]
      col += w[j][i]
    }
    s2 += (row + col) * (row + col)
  }
  (s0, s1 / 2.0, s2)
}

///|
/// Analytic variance per mode (official `_analytic_pval`, Cliff & Ord).
fn sq_analytic_variance(
  mode : String,
  n : Int32,
  s0 : Double,
  s1 : Double,
  s2 : Double,
) -> Double {
  let nd = n.to_double()
  let s02 = s0 * s0
  if mode == "geary" {
    ((2.0 * s1 + s2) * (nd - 1.0) - 4.0 * s02) / (2.0 * (nd + 1.0) * s02)
  } else {
    let v_num = nd * nd * s1 - nd * s2 + 3.0 * s02
    let v_den = (nd - 1.0) * (nd + 1.0) * s02
    v_num / v_den - 1.0 / (nd - 1.0) * (1.0 / (nd - 1.0))
  }
}

///|
/// Deterministic LCG row permutation of 0..n-1.
fn sq_permute_rows(n : Int32, seed : UInt64) -> Array[Int32] {
  let idx : Array[Int32] = []
  for i in 0..<n {
    idx.push(i)
  }
  let mut s : UInt64 = seed
  for i in 1..<n {
    s = s * 6364136223846793005UL + 1442695040888963407UL
    let j = (s >> 33).to_int() % (i + 1)
    if j >= 0 && j <= i {
      let tmp = idx[i]
      idx[i] = idx[j]
      idx[j] = tmp
    }
  }
  idx
}

///|
/// Benjamini-Hochberg adjusted p-values (statsmodels multipletests
/// fdr_bh semantics, monotone step-up).
pub fn sq_gr_fdr_bh(pvals : Array[Double]) -> Array[Double] {
  let m = pvals.length()
  let order : Array[(Double, Int32)] = []
  for i in 0..<m {
    order.push((pvals[i], i))
  }
  // insertion sort ascending by p, tie-break by index
  for a in 1..<m {
    let key = order[a]
    let mut pos = a - 1
    while pos >= 0 {
      let (pd, pj) = order[pos]
      if pd < key.0 || (pd == key.0 && pj < key.1) {
        break
      }
      order[pos + 1] = order[pos]
      pos -= 1
    }
    order[pos + 1] = key
  }
  let adj = Array::make(m, 1.0)
  let mut prev = 1.0
  for r in 1..<=m {
    let i = m - r // descending rank m..1
    let (p, orig) = order[i]
    let raw = p * m.to_double() / (m - i).to_double()
    let v = if raw < prev { raw } else { prev }
    let vv = if v < 1.0 { v } else { 1.0 }
    adj[orig] = vv
    prev = vv
  }
  adj
}

///|
/// Squidpy `sq.gr.spatial_autocorr` (teaching port): computes the Moran's I
/// or Geary's C statistic for each column of `vals` against the dense
/// spatial weights `weights`. `transformation` row-normalizes the weights;
/// `n_perms > 0` adds permutation p-values; `two_tailed` doubles the
/// analytic p-value; `corr_method` adds BH correction of `pval_norm`.
/// Returns `None` for an unknown mode, an empty matrix, or shape mismatch.
pub fn sq_gr_spatial_autocorr(
  weights : Array[Array[Double]],
  vals : Array[Array[Double]],
  mode~ : String = "moran",
  transformation~ : Bool = true,
  n_perms~ : Int32 = 0,
  two_tailed~ : Bool = false,
  corr_method~ : Bool = true,
  seed~ : UInt64 = 42,
) -> SqAutocorrResult? {
  let n = weights.length()
  if n == 0 || n != weights[0].length() || n != vals.length() {
    return None
  }
  if mode != "moran" && mode != "geary" {
    return None
  }
  let ng = vals[0].length()
  for row in vals {
    if row.length() != ng {
      return None
    }
  }
  let w = if transformation { sq_gr_row_normalize(weights) } else { weights }
  let score = Array::make(ng, 0.0)
  for g in 0..<ng {
    let col = []
    for i in 0..<n {
      col.push(vals[i][g])
    }
    score[g] = if mode == "moran" {
      sq_gr_morans_i(w, col)
    } else {
      sq_gr_gearys_c(w, col)
    }
  }
  // analytic p-values
  let (s0, s1, s2) = sq_g_moments(w)
  let vnorm = sq_analytic_variance(mode, n, s0, s1, s2)
  let expected = if mode == "moran" { -1.0 / (n - 1).to_double() } else { 1.0 }
  let se = @math.pow(vnorm, 0.5)
  let pval_norm = Array::make(ng, 0.0)
  for g in 0..<ng {
    let z = (score[g] - expected) / se
    let p = if z > 0.0 { 1.0 - sq_norm_cdf(z) } else { sq_norm_cdf(z) }
    pval_norm[g] = if two_tailed { p * 2.0 } else { p }
  }
  // permutations
  let pval_sim = Array::make(ng, 0.0)
  let pval_z_sim = Array::make(ng, 0.0)
  let var_sim = Array::make(ng, 0.0)
  let mut sims : Array[Array[Double]] = []
  if n_perms > 0 {
    let sum = Array::make(ng, 0.0)
    let sum2 = Array::make(ng, 0.0)
    let large = Array::make(ng, 0)
    for p in 0..<n_perms {
      let idx = sq_permute_rows(n, seed + p.to_uint64())
      // permuted weight rows: w_perm[i] = w[idx[i]]
      let w_perm = []
      for i in 0..<n {
        w_perm.push(w[idx[i]])
      }
      for g in 0..<ng {
        let col = []
        for i in 0..<n {
          col.push(vals[i][g])
        }
        let s = if mode == "moran" {
          sq_gr_morans_i(w_perm, col)
        } else {
          sq_gr_gearys_c(w_perm, col)
        }
        if s >= score[g] {
          large[g] += 1
        }
        sum[g] += s
        sum2[g] += s * s
      }
    }
    let np = n_perms.to_double()
    for g in 0..<ng {
      // official tail folding
      let mut lp = large[g]
      if n_perms - lp < lp {
        lp = n_perms - lp
      }
      pval_sim[g] = (lp + 1).to_double() / (n_perms + 1).to_double()
      let e = sum[g] / np
      let vv = sum2[g] / np - e * e
      var_sim[g] = if vv > 0.0 { vv } else { 0.0 }
      let sd = @math.pow(var_sim[g], 0.5)
      if sd > 0.0 {
        let z = (score[g] - e) / sd
        pval_z_sim[g] = if z > 0.0 {
          1.0 - sq_norm_cdf(z)
        } else {
          sq_norm_cdf(z)
        }
      } else {
        pval_z_sim[g] = 1.0
      }
    }
  } else {
    sims = []
    let _ = sims
  }
  let pval_norm_bh = if corr_method {
    sq_gr_fdr_bh(pval_norm)
  } else {
    pval_norm.copy()
  }
  Some({
    score,
    pval_norm,
    var_norm: Array::make(ng, vnorm),
    pval_sim,
    pval_z_sim,
    var_sim,
    pval_norm_bh,
    mode,
  })
}
