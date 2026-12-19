///|
/// Muon protein normalization (`muon.prot.pp.dsb` and `muon.prot.pp.clr`
/// alignment, source-aligned against muon main `src/muon/prot/pp.py`).
///
/// Official `clr` semantics (dense port):
/// - `seurat` (default): `x = log1p(x / exp(mean(log1p(x), axis)))` —
///   non-negative, sparse-preserving in the official code.
/// - `stoeckius`: pseudocount 1 first, then the standard CLR
///   `x = log((x+1) / geomean(x+1, axis))` (original CITE-seq paper).
/// - `standard`: `x = log(x / geomean(x, axis))` without pseudocounts
///   (may yield infinite values for zero inputs).
/// `axis=0` aggregates over the observation axis (per variable/column),
/// `axis=1` over the variable axis (per observation/row).
///
/// Official `dsb` semantics (teaching port):
/// 1. `cells_scaled = log(cells + pseudocount)` (natural log),
///    `empty_scaled = log(empty + pseudocount)`.
/// 2. Subtract the per-protein mean of the empty (background) droplets.
/// 3. With `scale_factor="standardize"` divide by the per-protein sample
///    standard deviation (`ddof=1`) of the empty droplets.
/// 4. `denoise_counts=True`: per cell (row) fit a 2-component 1-D
///    Gaussian mixture with tied (shared) vs full (separate) covariance,
///    pick by BIC, and take the smaller component mean as the background
///    estimate `bgmean` (official uses sklearn GaussianMixture with random
///    init; the teaching port uses a deterministic percentile init).
/// 5. Optional isotype controls: PCA(n_components=1, whiten=True) over the
///    stacked [control columns, bgmean] matrix (teaching port: power-
///    iteration whitened scores).
/// 6. Per-protein OLS of `cells_scaled` on the covariate; subtract the
///    slope prediction but keep the intercept
///    (`cells_scaled -= reg.predict(covar) - reg.intercept_`).
/// 7. Optional quantile clipping.

///|
/// CLR transform (official `muon.prot.pp.clr`, dense port). Returns `None`
/// for an empty matrix or an invalid axis/flavor.
pub fn muon_clr(
  counts : Array[Array[Double]],
  axis~ : Int32 = 0,
  flavor~ : String = "seurat",
) -> Array[Array[Double]]? {
  let n = counts.length()
  if n == 0 {
    return None
  }
  let p = counts[0].length()
  if p == 0 || axis > 1 || axis < 0 {
    return None
  }
  for row in counts {
    if row.length() != p {
      return None
    }
  }
  let x = []
  for row in counts {
    x.push(row.copy())
  }
  if flavor == "seurat" {
    // logmean per aggregation axis
    let logmean = if axis == 0 {
      Array::make(p, 0.0)
    } else {
      Array::make(n, 0.0)
    }
    if axis == 0 {
      for j in 0..<p {
        let col = []
        for i in 0..<n {
          col.push(@math.ln(x[i][j] + 1.0))
        }
        logmean[j] = sq_mean(col)
      }
    } else {
      for i in 0..<n {
        let rowv = []
        for j in 0..<p {
          rowv.push(@math.ln(x[i][j] + 1.0))
        }
        logmean[i] = sq_mean(rowv)
      }
    }
    for i in 0..<n {
      for j in 0..<p {
        let lm = if axis == 0 { logmean[j] } else { logmean[i] }
        x[i][j] = @math.ln(x[i][j] / @math.exp(lm) + 1.0)
      }
    }
    Some(x)
  } else if flavor == "stoeckius" || flavor == "standard" {
    // geomean of (x + 1) or x per aggregation axis
    let gmean = if axis == 0 {
      Array::make(p, 1.0)
    } else {
      Array::make(n, 1.0)
    }
    // compute geomeans
    if axis == 0 {
      for j in 0..<p {
        let mut s = 0.0
        for i in 0..<n {
          let v = if flavor == "stoeckius" { x[i][j] + 1.0 } else { x[i][j] }
          if v <= 0.0 {
            s = -1.0e300
          } else if s > -1.0e299 {
            s += @math.ln(v)
          }
        }
        gmean[j] = @math.exp(s / n.to_double())
      }
    } else {
      for i in 0..<n {
        let mut s = 0.0
        for j in 0..<p {
          let v = if flavor == "stoeckius" { x[i][j] + 1.0 } else { x[i][j] }
          if v <= 0.0 {
            s = -1.0e300
          } else if s > -1.0e299 {
            s += @math.ln(v)
          }
        }
        gmean[i] = @math.exp(s / p.to_double())
      }
    }
    for i in 0..<n {
      for j in 0..<p {
        let add = if flavor == "stoeckius" { 1.0 } else { 0.0 }
        let gm = if axis == 0 { gmean[j] } else { gmean[i] }
        x[i][j] = @math.ln((x[i][j] + add) / gm)
      }
    }
    Some(x)
  } else {
    None
  }
}

///|
/// 2-component 1-D Gaussian mixture via EM (teaching port of the sklearn
/// GaussianMixture used by official dsb): deterministic percentile init,
/// up to `max_iter` steps, tolerance on the log-likelihood change.
/// Returns (means sorted ascending, shared sigma, log-likelihood).
fn muon_gmm_1d(
  xs : Array[Double],
  max_iter~ : Int32 = 100,
  tol~ : Double = 1.0e-8,
  shared_variance~ : Bool = true,
) -> ((Double, Double, Double), Double)? {
  let n = xs.length()
  if n < 2 {
    return None
  }
  let sorted = xs.copy()
  sorted.sort()
  let mut mu1 = sq_percentile(sorted, 0.25)
  let mut mu2 = sq_percentile(sorted, 0.75)
  if mu1 == mu2 {
    mu1 = sorted[0]
    mu2 = sorted[n - 1]
    if mu1 == mu2 {
      return None
    }
  }
  // overall variance
  let mu_all = sq_mean(xs)
  let mut vv = 0.0
  for v in xs {
    let d = v - mu_all
    vv += d * d
  }
  let sigma = @math.pow(vv / n.to_double(), 0.5)
  let mut sig1 = sigma
  let mut sig2 = sigma
  let mut pi1 = 0.5
  let mut ll_prev = -1.0e300
  for _it in 0..<max_iter {
    let mut ll = 0.0
    let mut n1 = 0.0
    let mut n2 = 0.0
    let mut s1 = 0.0
    let mut s2 = 0.0
    let mut q1 = 0.0
    let mut q2 = 0.0
    for x in xs {
      let d1 = @math.exp(-((x - mu1) * (x - mu1)) / (2.0 * sig1 * sig1)) /
        (sig1 * 2.5066282746310002)
      let d2 = @math.exp(-((x - mu2) * (x - mu2)) / (2.0 * sig2 * sig2)) /
        (sig2 * 2.5066282746310002)
      let w1 = pi1 * d1
      let w2 = (1.0 - pi1) * d2
      let tot = w1 + w2
      if tot <= 0.0 {
        continue
      }
      let r1 = w1 / tot
      n1 += r1
      s1 += r1 * x
      q1 += r1 * x * x
      n2 += 1.0 - r1
      s2 += (1.0 - r1) * x
      q2 += (1.0 - r1) * x * x
      ll += @math.ln(tot)
    }
    if n1 <= 0.0 || n2 <= 0.0 {
      // degenerate: one component swallowed the data
      return Some(
        (if mu1 < mu2 { (mu1, mu2, sigma) } else { (mu2, mu1, sigma) }, ll),
      )
    }
    mu1 = s1 / n1
    mu2 = s2 / n2
    pi1 = n1 / n.to_double()
    if shared_variance {
      // tied variance: pooled from both responsibilities
      let v1 = q1 - n1 * mu1 * mu1 + q2 - n2 * mu2 * mu2
      let pooled = v1 / n.to_double()
      let sig = if pooled > 1.0e-12 { @math.pow(pooled, 0.5) } else { 1.0e-6 }
      sig1 = sig
      sig2 = sig
    } else {
      let v1 = q1 - n1 * mu1 * mu1
      let v2 = q2 - n2 * mu2 * mu2
      sig1 = if v1 / n1 > 1.0e-12 { @math.pow(v1 / n1, 0.5) } else { 1.0e-6 }
      sig2 = if v2 / n2 > 1.0e-12 { @math.pow(v2 / n2, 0.5) } else { 1.0e-6 }
    }
    if (ll - ll_prev).abs() < tol {
      break
    }
    ll_prev = ll
  }
  let (mlo, mhi, s) = if mu1 < mu2 {
    (mu1, mu2, sig1)
  } else {
    (mu2, mu1, sig2)
  }
  let mut ll = 0.0
  for x in xs {
    let d1 = @math.exp(-((x - mlo) * (x - mlo)) / (2.0 * s * s)) /
      (s * 2.5066282746310002)
    let d2 = @math.exp(-((x - mhi) * (x - mhi)) / (2.0 * s * s)) /
      (s * 2.5066282746310002)
    let tot = pi1 * d1 + (1.0 - pi1) * d2
    if tot > 0.0 {
      ll += @math.ln(tot)
    }
  }
  Some(((mlo, mhi, s), ll))
}

///|
/// BIC for the 1-D GMM fit (official compares `sharedvar.bic` <
/// `separatevar.bic`): k = 4 parameters for the tied model (pi, mu1, mu2,
/// sigma) and 5 for the separate-sigma model.
fn muon_gmm_bic(xs : Array[Double], ll : Double, n_params : Int32) -> Double {
  -2.0 * ll + n_params.to_double() * @math.ln(xs.length().to_double())
}

///|
/// Power-iteration first principal component of a centered matrix
/// (columns are variables); returns the loading vector. Teaching port of
/// `PCA(n_components=1, whiten=True)`'s direction.
fn muon_pca1_loadings(x : Array[Array[Double]]) -> (Array[Double], Double)? {
  let n = x.length()
  if n < 2 {
    return None
  }
  let p = x[0].length()
  if p < 1 {
    return None
  }
  // column means
  let means = Array::make(p, 0.0)
  for j in 0..<p {
    let col = []
    for i in 0..<n {
      col.push(x[i][j])
    }
    means[j] = sq_mean(col)
  }
  // covariance matrix (p x p)
  let cov = sq_mat(p, p, 0.0)
  for a in 0..<p {
    for b in 0..<p {
      let mut s = 0.0
      for i in 0..<n {
        s += (x[i][a] - means[a]) * (x[i][b] - means[b])
      }
      cov[a][b] = s / (n - 1).to_double()
    }
  }
  // power iteration with deflation-safe dominant eigenvector
  let v = Array::make(p, 0.0)
  for j in 0..<p {
    v[j] = 1.0 / p.to_double()
  }
  let mut lam = 0.0
  for _it in 0..<200 {
    let w = Array::make(p, 0.0)
    for a in 0..<p {
      let mut s = 0.0
      for b in 0..<p {
        s += cov[a][b] * v[b]
      }
      w[a] = s
    }
    let norm = @math.pow(sq_mean2(w, w), 0.5)
    if norm <= 1.0e-15 {
      return None
    }
    for a in 0..<p {
      v[a] = w[a] / norm
    }
    lam = norm
  }
  Some((v, lam))
}

///|
fn sq_mean2(a : Array[Double], b : Array[Double]) -> Double {
  let mut s = 0.0
  for i in 0..<a.length() {
    s += a[i] * b[i]
  }
  s
}

///|
/// Whiten the first principal component scores (official
/// `PCA(n_components=1, whiten=True)` output): scores scaled by
/// 1/sqrt(eigenvalue).
fn muon_pca1_whiten_scores(
  x : Array[Array[Double]],
  loadings : Array[Double],
  lam : Double,
) -> Array[Double] {
  let n = x.length()
  let p = x[0].length()
  let means = Array::make(p, 0.0)
  for j in 0..<p {
    let col = []
    for i in 0..<n {
      col.push(x[i][j])
    }
    means[j] = sq_mean(col)
  }
  let scale = if lam > 1.0e-12 { @math.pow(lam, 0.5) } else { 1.0 }
  let out = []
  for i in 0..<n {
    let mut s = 0.0
    for j in 0..<p {
      s += loadings[j] * (x[i][j] - means[j])
    }
    out.push(s / scale)
  }
  out
}

///|
/// DSB normalization (official `muon.prot.pp.dsb`, teaching port).
/// `cells` is the filtered cell x protein count matrix, `empty` the empty
/// droplet matrix. `isotype_controls` are protein names present in
/// `protein_names`. Returns the denoised log-scaled matrix, or `None` on
/// shape/validation mismatch (official raises).
pub fn muon_dsb_normalize(
  cells : Array[Array[Double]],
  empty : Array[Array[Double]],
  protein_names~ : Array[String] = [],
  pseudocount~ : Double = 10.0,
  denoise_counts~ : Bool = true,
  isotype_controls~ : Array[String] = [],
  scale_factor~ : String = "standardize",
  quantile_clipping~ : Bool = false,
  quantile_clip~ : (Double, Double) = (0.001, 0.9995),
) -> Array[Array[Double]]? {
  let n = cells.length()
  if n == 0 || empty.length() == 0 {
    return None
  }
  let p = cells[0].length()
  if p == 0 || empty[0].length() != p {
    return None
  }
  if scale_factor != "standardize" && scale_factor != "mean_subtract" {
    return None
  }
  if pseudocount < 0.0 {
    return None
  }
  for row in cells {
    if row.length() != p {
      return None
    }
  }
  for row in empty {
    if row.length() != p {
      return None
    }
  }
  // per-protein empty mean/std
  let emean = Array::make(p, 0.0)
  let estd = Array::make(p, 0.0)
  for j in 0..<p {
    let col : Array[Double] = []
    for i in 0..<empty.length() {
      col.push(@math.ln(empty[i][j] + pseudocount))
    }
    emean[j] = sq_mean(col)
    let mut vv = 0.0
    for v in col {
      let d = v - emean[j]
      vv += d * d
    }
    estd[j] = @math.pow(vv / (empty.length() - 1).to_double(), 0.5)
  }
  // step 2+3: background subtraction and optional standardization
  let scaled = []
  for i in 0..<n {
    let row = Array::make(p, 0.0)
    for j in 0..<p {
      let lv = @math.ln(cells[i][j] + pseudocount)
      if scale_factor == "standardize" && estd[j] > 0.0 {
        row[j] = (lv - emean[j]) / estd[j]
      } else {
        row[j] = lv - emean[j]
      }
    }
    scaled.push(row)
  }
  if denoise_counts {
    // per-cell background estimate via 1-D GMM BIC selection
    let bgmean = Array::make(n, 0.0)
    for i in 0..<n {
      let rowv = []
      for j in 0..<p {
        rowv.push(scaled[i][j])
      }
      let shared = muon_gmm_1d(rowv, shared_variance=true)
      let separate = muon_gmm_1d(rowv, shared_variance=false)
      let bg = match (shared, separate) {
        (Some(((ms1, _ms2, _ms3), ll1)), Some(((mf1, _mf2, _mf3), ll2))) => {
          let bic1 = muon_gmm_bic(rowv, ll1, 4)
          let bic2 = muon_gmm_bic(rowv, ll2, 5)
          if bic1 < bic2 {
            ms1
          } else {
            mf1
          }
        }
        (Some(((ms1, _ms2, _ms3), _ll1)), None) => ms1
        (None, Some(((mf1, _mf2, _mf3), _ll2))) => mf1
        (None, None) => 0.0
      }
      bgmean[i] = bg
    }
    // covariate
    let covar : Array[Double] = if isotype_controls.length() > 0 {
      // stack [control columns, bgmean] and whiten PC1
      let ctrl_idx : Array[Int32] = []
      for name in isotype_controls {
        let mut found = -1
        for j in 0..<p {
          if protein_names.length() > j && protein_names[j] == name {
            found = j
            break
          }
        }
        if found >= 0 {
          ctrl_idx.push(found)
        }
      }
      if ctrl_idx.length() > 0 {
        let stacked = []
        for i in 0..<n {
          let row = []
          for j in ctrl_idx {
            row.push(scaled[i][j])
          }
          row.push(bgmean[i])
          stacked.push(row)
        }
        match muon_pca1_loadings(stacked) {
          Some((loadings, lam)) =>
            muon_pca1_whiten_scores(stacked, loadings, lam)
          None => bgmean.copy()
        }
      } else {
        bgmean.copy()
      }
    } else {
      bgmean.copy()
    }
    // per-protein OLS on covar; subtract slope term, keep intercept
    let cmean = sq_mean(covar)
    let cvar = sq_mean2(covar, covar) / n.to_double() - cmean * cmean
    for j in 0..<p {
      let ymean = sq_mean_of_col(scaled, j)
      let mut sxy = 0.0
      for i in 0..<n {
        sxy += (covar[i] - cmean) * (scaled[i][j] - ymean)
      }
      let slope = if cvar > 1.0e-12 {
        sxy / (cvar * n.to_double())
      } else {
        0.0
      }
      for i in 0..<n {
        scaled[i][j] -= slope * covar[i]
      }
    }
  }
  if quantile_clipping {
    let flat : Array[Double] = []
    for row in scaled {
      for v in row {
        flat.push(v)
      }
    }
    let qlo = sq_percentile(flat, quantile_clip.0)
    let qhi = sq_percentile(flat, quantile_clip.1)
    for row in scaled {
      for j in 0..<row.length() {
        if row[j] < qlo {
          row[j] = qlo
        } else if row[j] > qhi {
          row[j] = qhi
        }
      }
    }
  }
  Some(scaled)
}

///|
fn sq_mean_of_col(x : Array[Array[Double]], j : Int32) -> Double {
  let col = []
  for row in x {
    col.push(row[j])
  }
  sq_mean(col)
}
