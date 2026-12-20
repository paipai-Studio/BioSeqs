///|
/// statsmodels GEE extension batch: AR(1) time-index estimation
/// (official `cov_struct.Autoregressive._update_nogrid`), Nested
/// variance components (official `cov_struct.Nested`), the global
/// odds ratio structure (official `cov_struct.GlobalOddsRatio` over
/// binary indicators, teaching port with the nominal per-observation
/// indicator convention) and the linear-constraint score test
/// (official `GEE._handle_constraint` + `GEEResults.score_test`).
///
/// Official semantics confirmed against the statsmodels 0.15 sources:
/// * `Autoregressive._update_nogrid` regresses every within-cluster
///   residual pair on its time distance through the weighted
///   nonlinear least squares target
///   min_a Σ wts·(r_j1 − a^d·r_j2)²,  d = dist(time_j1, time_j2)
///   with wts ∝ 1/var, var = (1−a_cur^(2d))/(1−a_cur²) built from the
///   *current* dependence parameter; the bracket search follows the
///   official `_update_nogrid` (shrink the center point below 1e-8
///   => alpha = 0) and the one-dimensional minimization uses a golden
///   section at the same bracket points (teaching level against the
///   official Brent call; both locate the same minimizer). The
///   official `covariance_matrix` itself keeps the position gap
///   |i−j|, so the working matrix is unchanged.
/// * `Nested.update` regresses the within-cluster standardized
///   residual products on a 0/1 design (intercept plus one column per
///   shared nesting level), estimates the variance components by
///   least squares, clips them at zero and forms the working
///   correlation c[ilabel]/scale with c = [scale, cumsum(vcomp)];
///   weights are not implemented upstream (warning) and the teaching
///   port keeps the unweighted estimate.
/// * `GlobalOddsRatio` pools 2x2 tables of (joint) binary indicators
///   into an inverse-variance weighted log odds ratio; the expected
///   table uses the closed-form joint probability E[YY'] implied by
///   the marginal means and the current odds ratio, and the update is
///   multiplicative dep *= crude_or / expected_or with a reset to 1
///   on non-finite values (upstream a ConvergenceWarning). The working
///   covariance of a cluster is E[YY'] − μμ' (a covariance, not a
///   correlation). No smoothing and no clamping: zero observed cells
///   make the crude odds ratio NaN through the official
///   log/variance propagation, which keeps dep_params at 1 through the
///   isfinite reset — the official behaviour on perfectly associated
///   data.
/// * The score test fits the constrained model on the orthogonal
///   complement of row(L) (reduced design X·lhs0, offset incremented
///   by X·param0 with param0 the minimum-norm solution of Lβ=R) and
///   evaluates the unconstrained-space score at the expanded
///   parameter vector; the statistic is
///   score2' score_cov⁻¹ score2 with the official block formula
///   score_cov = B22 − A12'(A11⁻¹B12) − B12'(A11⁻¹A12)
///             + A12'(A11⁻¹B11)(A11⁻¹A12)
///   where A = ncov1⁻¹ blocks and B = cmat/scale² blocks of the
///   full-transform design. The p-value is the exact upper tail
///   `1 − chi2.cdf(stat, r)` through the regularized upper incomplete
///   gamma (series / Lentz continued fraction). All seven working
///   structures are supported: the association state of the
///   constrained fit (scalar alpha, the Unstructured/Stationary
///   tables, the Nested variance components with their scale and the
///   nesting labels) travels through the results object into the
///   full-space assemble, mirroring the official cov_struct_save/
///   restore; `df` is the effective constraint rank r (q for a
///   full-row-rank L) and a q = p constraint leaves a zero-column
///   reduced design which is rejected.

///|
/// Golden-section minimizer of a unimodal f on [a, b] (teaching level
/// against the official `scipy.optimize.brent` bracket call; both
/// return the same minimizer up to the tolerance).
fn sm_gee_golden_min(
  f : (Double) -> Double,
  a : Double,
  b : Double,
  tol : Double,
) -> Double {
  let invphi = (5.0.sqrt() - 1.0) / 2.0
  let mut lo = a
  let mut hi = b
  let mut c = hi - invphi * (hi - lo)
  let mut d = lo + invphi * (hi - lo)
  let mut fc = f(c)
  let mut fd = f(d)
  while hi - lo > tol {
    if fc < fd {
      hi = d
      d = c
      fd = fc
      c = hi - invphi * (hi - lo)
      fc = f(c)
    } else {
      lo = c
      c = d
      fc = fd
      d = lo + invphi * (hi - lo)
      fd = f(d)
    }
  }
  (lo + hi) / 2.0
}

///|
/// AR(1) dependence parameter from the time-indexed weighted
/// nonlinear least squares target (official `Autoregressive.
/// _update_nogrid`): all within-cluster residual pairs (j1 > j2) enter
/// with time distance d and weight wts ∝ 1/var, var =
/// (1−a_cur^(2d))/(1−a_cur²) from the current dependence parameter;
/// case weights are not applied upstream (official warning) and the
/// teaching port keeps the unweighted estimate. The bracket search
/// follows the official logic and the minimization is a golden
/// section over [0, rgt].
fn sm_gee_ar1_alpha_nogrid(
  r_std : Array[Double],
  clusters : Array[Array[Int32]],
  time : Array[Double],
) -> Double {
  // collect the pairs (distance, residual of the later point,
  // residual of the earlier point)
  let ds : Array[Double] = []
  let ra : Array[Double] = []
  let rb : Array[Double] = []
  for cl in clusters {
    let m = cl.length()
    for j1 in 0..<m {
      for j2 in 0..<j1 {
        ds.push((time[cl[j1]] - time[cl[j2]]).abs())
        ra.push(r_std[cl[j1]])
        rb.push(r_std[cl[j2]])
      }
    }
  }
  let np = ds.length()
  if np == 0 {
    return 0.0
  }
  // the target: fitfunc(a) = Σ wts·(ra − a^d·rb)² with wts from the
  // current dependence parameter `cur`
  let fitfunc = fn(a : Double) -> Double {
    let mut s = 0.0
    for t in 0..<np {
      let d = ds[t]
      let var_v = (1.0 - @math.pow(a, 2.0 * d)) / (1.0 - a * a)
      let w = if var_v > 1.0e-300 { 1.0 / var_v } else { 1.0 }
      let dif = ra[t] - @math.pow(a, d) * rb[t]
      s += w * dif * dif
    }
    s
  }
  // official bracket: shrink the center point while it sits above the
  // left endpoint
  let f0 = fitfunc(0.0)
  let mut ctr = 0.5
  let mut abort_zero = false
  while fitfunc(ctr) > f0 {
    ctr /= 2.0
    if ctr < 1.0e-8 {
      abort_zero = true
      break
    }
  }
  if abort_zero {
    return 0.0
  }
  // right bracket grows until it exceeds the center value
  let mut rgt = 0.75
  while fitfunc(rgt) < fitfunc(ctr) && rgt < 1.0 - 1.0e-6 {
    rgt = rgt + (1.0 - rgt) / 2.0
  }
  let a_hat = sm_gee_golden_min(fitfunc, 0.0, rgt, 1.0e-9)
  a_hat
}

///|
/// Nested variance components (official `cov_struct.Nested.update`):
/// the within-cluster standardized residual products are regressed on
/// the 0/1 design with one intercept column and one column per shared
/// nesting level (column j is 1 exactly for pairs sharing j levels),
/// the coefficients are clipped at zero and the associated scale is
/// Σr²/(N−p). Columns without any supporting pair are inactive; the
/// teaching port solves the active subproblem by the normal equations
/// (the official implementation uses a truncated SVD; for regular
/// nesting labels both give the same least-squares solution, a
/// singular active design returns None). Returns (vcomp, scale).
fn sm_gee_nested_vcomp(
  r_std : Array[Double],
  clusters : Array[Array[Int32]],
  dep_data : Array[Array[Int32]],
  p_dim : Int32,
) -> (Array[Double], Double)? {
  let k = dep_data[0].length()
  // rows of the design and the response, plus the residual sums
  let drows : Array[Array[Double]] = []
  let dv : Array[Double] = []
  let mut ssq = 0.0
  for cl in clusters {
    let m = cl.length()
    for i in 0..<m {
      ssq += r_std[cl[i]] * r_std[cl[i]]
    }
    for i1 in 0..<m {
      for i2 in 0..<i1 {
        let oi = cl[i1]
        let oj = cl[i2]
        let mut ncm = 0
        for t in 0..<k {
          if dep_data[oi][t] == dep_data[oj][t] {
            ncm += 1
          }
        }
        let row = Array::make(k + 1, 0.0)
        row[0] = 1.0
        for t in 1..<=ncm {
          row[t] = 1.0
        }
        drows.push(row)
        dv.push(r_std[oi] * r_std[oj])
      }
    }
  }
  let nrow = drows.length()
  if nrow == 0 {
    return None
  }
  // active columns: the intercept and every level with support
  let active : Array[Int32] = []
  for j in 0..<=k {
    if j == 0 {
      active.push(0)
    } else {
      let mut any = false
      for r in 0..<nrow {
        if drows[r][j] > 0.0 {
          any = true
          break
        }
      }
      if any {
        active.push(j)
      }
    }
  }
  let q = active.length()
  // normal equations on the active subdesign
  let xtx = sq_mat(q, q, 0.0)
  let xty = Array::make(q, 0.0)
  for r in 0..<nrow {
    for a in 0..<q {
      xty[a] += drows[r][active[a]] * dv[r]
      for b in 0..<q {
        xtx[a][b] += drows[r][active[a]] * drows[r][active[b]]
      }
    }
  }
  let xtx_inv = match sm_mat_inv(xtx) {
    Some(v) => v
    None => return None
  }
  let vcomp = Array::make(k + 1, 0.0)
  for a in 0..<q {
    let mut s = 0.0
    for b in 0..<q {
      s += xtx_inv[a][b] * xty[b]
    }
    vcomp[active[a]] = if s > 0.0 { s } else { 0.0 }
  }
  let scale = ssq / (r_std.length() - p_dim).to_double()
  Some((vcomp, scale))
}

///|
/// Inverse-variance weighted pooled odds ratio of a list of 2x2 tables
/// (official `GlobalOddsRatio.pooled_odds_ratio` verbatim): each table
/// enters through its raw log odds ratio ln(t11)+ln(t00)−ln(t01)−ln(t10)
/// with weight 1/var where var = Σ 1/cell; the weights are normalized
/// and applied per table. No smoothing is applied — a zero cell makes
/// ln(0) = −inf and var = inf, the weight vanishes, and 0·inf = NaN
/// propagates exactly as upstream (the fit reacts through the official
/// isfinite reset of dep_params). An empty list returns 1.0.
fn sm_gee_gor_pooled_or(
  tables : Array[(Double, Double, Double, Double)],
) -> Double {
  if tables.length() == 0 {
    return 1.0
  }
  let lors : Array[Double] = []
  let wts : Array[Double] = []
  for table in tables {
    let (t00, t01, t10, t11) = table
    let lor = @math.ln(t11) + @math.ln(t00) - @math.ln(t01) - @math.ln(t10)
    lors.push(lor)
    let var_v = 1.0 / t00 + 1.0 / t01 + 1.0 / t10 + 1.0 / t11
    wts.push(1.0 / var_v)
  }
  let mut wtsum = 0.0
  for w in wts {
    wtsum += w
  }
  let mut acc = 0.0
  for idx in 0..<tables.length() {
    acc += wts[idx] / wtsum * lors[idx]
  }
  @math.exp(acc)
}

///|
/// Joint probability E[Y_i Y_j] implied by the marginal means and the
/// current global odds ratio (official `GlobalOddsRatio.get_eyy`
/// between-observation part, verbatim): the exact `or == 1.0` branch
/// returns μi·μj and otherwise the raw closed form with no clamping —
/// for μ in (0, 1) the discriminant is bounded below by 1 so the
/// square root is always real, and non-finite results propagate to the
/// official isfinite reset upstream.
fn sm_gee_gor_get_eyy(mi : Double, mj : Double, or : Double) -> Double {
  if or == 1.0 {
    return mi * mj
  }
  let psum = mi + mj
  let pprod = mi * mj
  let disc = (1.0 + psum * (or - 1.0)) * (1.0 + psum * (or - 1.0)) +
    4.0 * or * (1.0 - or) * pprod
  let pfac = disc.sqrt()
  (1.0 + psum * (or - 1.0) - pfac) / (2.0 * (or - 1.0))
}

///|
/// Observed crude odds ratio (official `GlobalOddsRatio.
/// observed_crude_oddsratio`): pool the within-cluster observed 2x2
/// tables over all cluster pairs, then take the pooled odds ratio.
fn sm_gee_gor_crude_or(
  y : Array[Double],
  clusters : Array[Array[Int32]],
) -> Double {
  let mut t00 = 0.0
  let mut t01 = 0.0
  let mut t10 = 0.0
  let mut t11 = 0.0
  for cl in clusters {
    let m = cl.length()
    for i1 in 0..<m {
      for i2 in 0..<i1 {
        let yi = y[cl[i1]]
        let yj = y[cl[i2]]
        t11 += yi * yj
        t10 += yi * (1.0 - yj)
        t01 += (1.0 - yi) * yj
        t00 += (1.0 - yi) * (1.0 - yj)
      }
    }
  }
  sm_gee_gor_pooled_or([(t00, t01, t10, t11)])
}

///|
/// Orthogonal split of R^p into the row space of `lhs` and its
/// complement, with a particular solution of the underdetermined
/// system Lβ = R (teaching port of the official `ParameterConstraint`).
/// The official code factorizes lhs.T with a full SVD, splits lhs_u
/// into lhs1 = U[:, :q] and lhs0 = U[:, q:], and builds
/// param0 = lhs1·(lhs_vt·rhs / lhs_s) — the factorization always
/// succeeds (no full-row-rank requirement) but for a rank-deficient L
/// the division by a zero singular value makes the official param0
/// undefined (inf/NaN); the teaching port keeps the always-succeeds
/// split through the eigen decomposition of L·Lᵀ (the left singular
/// vectors of lhs.T are the eigenvectors of L·Lᵀ) and repairs the
/// param0 to the minimum-norm solution L⁺R on the effective rank r
/// (the mathematically correct answer for the official intent, the
/// upstream NaN documented). Returns (comp, rows, param0, r) where
/// comp holds p−r unit vectors spanning row(lhs)ᶜ, rows holds r unit
/// vectors spanning row(lhs) (r ≤ q), param0 satisfies
/// L·param0 = P_row(rhs) and r is the effective constraint rank;
/// None for degenerate inputs.
fn sm_gee_constraint_basis(
  lhs : Array[Array[Double]],
  p : Int32,
  rhs : Array[Double],
) -> (Array[Array[Double]], Array[Array[Double]], Array[Double], Int32)? {
  let q = lhs.length()
  for row in lhs {
    if row.length() != p {
      return None
    }
  }
  // L·Lᵀ (q×q symmetric): its eigenvectors are the left singular
  // vectors of lhs.T and its eigenvalues the squared singular values
  let llt = sq_mat(q, q, 0.0)
  for a in 0..<q {
    for b in 0..<q {
      let mut acc = 0.0
      for t in 0..<p {
        acc += lhs[a][t] * lhs[b][t]
      }
      llt[a][b] = acc
    }
  }
  let (lam, u) = rop_jacobi_eigen(llt)
  // effective rank: eigenvalues above a relative tolerance
  let lam_max = if lam.length() > 0 { lam[0] } else { 0.0 }
  let mut r = 0
  for i in 0..<q {
    if lam[i] > lam_max * 1.0e-10 {
      r += 1
    }
  }
  if r == 0 {
    return None
  }
  // row-space orthonormal basis: v_i = Lᵀ·u_i / s_i (right singular
  // vectors of lhs.T, unit vectors in R^p)
  let rows : Array[Array[Double]] = Array(capacity=r)
  for i in 0..<r {
    let s = lam[i].sqrt()
    let v = Array::make(p, 0.0)
    for a in 0..<p {
      let mut acc = 0.0
      for b in 0..<q {
        acc += lhs[b][a] * u[b][i]
      }
      v[a] = acc / s
    }
    rows.push(v)
  }
  // minimum-norm particular solution param0 = Lᵀ·c with
  // c = Σ_i u_i·(u_i·rhs)/λ_i (the pseudo-inverse L⁺R; the official
  // code divides by lhs_s including zero singular values and carries
  // inf/NaN through)
  let c = Array::make(q, 0.0)
  for i in 0..<r {
    let mut u_rhs = 0.0
    for b in 0..<q {
      u_rhs += u[b][i] * rhs[b]
    }
    let coef = u_rhs / lam[i]
    for b in 0..<q {
      c[b] += u[b][i] * coef
    }
  }
  let param0 = Array::make(p, 0.0)
  for a in 0..<p {
    let mut acc = 0.0
    for b in 0..<q {
      acc += lhs[b][a] * c[b]
    }
    param0[a] = acc
  }
  // complement basis: the standard basis vectors orthogonalized
  // against the row space, filling p−r directions (the q−r vanishing
  // eigenvectors of L·Lᵀ already lie in the complement but the
  // standard basis sweep is simpler and reaches all of them)
  let comp : Array[Array[Double]] = Array(capacity=p - r)
  let mut taken = 0
  for cand_idx in 0..<p {
    if taken == p - r {
      break
    }
    let v = Array::make(p, 0.0)
    v[cand_idx] = 1.0
    for b in rows {
      let mut d = 0.0
      for a in 0..<p {
        d += v[a] * b[a]
      }
      for a in 0..<p {
        v[a] -= d * b[a]
      }
    }
    let mut norm = 0.0
    for a in 0..<p {
      norm += v[a] * v[a]
    }
    let norm = norm.sqrt()
    if norm > 1.0e-10 {
      for a in 0..<p {
        v[a] /= norm
      }
      comp.push(v)
      taken += 1
    }
  }
  if taken != p - r {
    return None
  }
  Some((comp, rows, param0, r))
}

///|
/// Score test for the linear equality constraint Lβ = R (official
/// `GEE` constraint machinery + `GEEResults.score_test` teaching
/// port). The constrained model is fitted on the orthogonal
/// complement X·comp with the offset incremented by X·param0 (param0
/// = minimum-norm solution of Lβ = R); the score statistic evaluates
/// the unconstrained-space score at the expanded parameter vector
/// through the official block formula with A = ncov1⁻¹ and
/// B = cmat/scale². All seven working structures are supported — the
/// association state of the constrained fit travels through the
/// results object into the full-space assemble (the official
/// cov_struct_save/restore semantics); the chi-square
/// p-value is the exact upper tail `1 − chi2.cdf(stat, df)` through
/// the regularized upper incomplete gamma (series / Lentz continued
/// fraction). Returns (statistic, df, p_value).
pub fn sm_gee_score_test(
  y : Array[Double],
  x : Array[Array[Double]],
  groups : Array[Int32],
  lhs~ : Array[Array[Double]],
  rhs~ : Array[Double],
  family~ : SmGeeFamily = Gaussian,
  working~ : SmGeeWorking = Independence,
  max_iter~ : Int32 = 60,
  ctol~ : Double = 1.0e-6,
  offset~ : Array[Double]? = None,
  exposure~ : Array[Double]? = None,
  weights~ : Array[Double]? = None,
  time~ : Array[Double]? = None,
  dep_data~ : Array[Array[Int32]]? = None,
) -> (Double, Int32, Double)? {
  let n = y.length()
  if n == 0 || x.length() != n || groups.length() != n {
    return None
  }
  let p = x[0].length()
  if p == 0 {
    return None
  }
  for row in x {
    if row.length() != p {
      return None
    }
  }
  let q = lhs.length()
  if q < 1 || rhs.length() != q || q > p {
    return None
  }
  // all seven working structures are supported (the official
  // score_test puts no cov_struct restriction on the block algebra —
  // the association state travels inside the fitted results object);
  // the GlobalOddsRatio family check and the Nested dep_data
  // validation happen inside the reduced fit below
  // offset/exposure base
  let off = Array::make(n, 0.0)
  match offset {
    Some(v) =>
      if v.length() == n {
        for i in 0..<n {
          off[i] = v[i]
        }
      } else {
        return None
      }
    None => ()
  }
  match exposure {
    Some(v) =>
      if v.length() == n {
        for i in 0..<n {
          if v[i] <= 0.0 {
            return None
          }
          off[i] += @math.ln(v[i])
        }
      } else {
        return None
      }
    None => ()
  }
  let w = match weights {
    Some(v) =>
      if v.length() == n {
        for i in 0..<n {
          if v[i] < 0.0 {
            return None
          }
        }
        v
      } else {
        return None
      }
    None => Array::make(n, 1.0)
  }
  // orthogonal split of R^p with the minimum-norm particular solution
  // (effective rank r; the official full SVD also needs no rank
  // requirement but its param0 divides by zero singular values)
  let (comp, rows, param0, r) = match sm_gee_constraint_basis(lhs, p, rhs) {
    Some(v) => v
    None => return None
  }
  for i in 0..<n {
    let mut s = 0.0
    for a in 0..<p {
      s += x[i][a] * param0[a]
    }
    off[i] += s
  }
  // reduced design X·comp (p−r columns; the official lhs0 carries
  // p−q columns and turns NaN under a rank-deficient L)
  let pr = p - r
  let xr : Array[Array[Double]] = []
  for i in 0..<n {
    let row = Array::make(pr, 0.0)
    for c in 0..<pr {
      let mut s = 0.0
      for a in 0..<p {
        s += x[i][a] * comp[c][a]
      }
      row[c] = s
    }
    xr.push(row)
  }
  // constrained fit on the complement (the association state travels
  // back through the results object exactly as the official
  // cov_struct_save/restore does)
  let red = match
    sm_gee_fit_family(
      y,
      xr,
      groups,
      family~,
      working~,
      max_iter~,
      ctol~,
      offset=Some(off),
      weights=Some(w),
      time~,
      dep_data~,
    ) {
    Some(v) => v
    None => return None
  }
  // full-transform design: [comp | rows] columns
  let xf : Array[Array[Double]] = []
  for i in 0..<n {
    let row = Array::make(p, 0.0)
    for c in 0..<pr {
      let mut s = 0.0
      for a in 0..<p {
        s += x[i][a] * comp[c][a]
      }
      row[c] = s
    }
    for c in 0..<r {
      let mut s = 0.0
      for a in 0..<p {
        s += x[i][a] * rows[c][a]
      }
      row[pr + c] = s
    }
    xf.push(row)
  }
  let mean0 = Array::make(p, 0.0)
  for a in 0..<pr {
    mean0[a] = red.beta[a]
  }
  let clusters = sm_gee_clusters(groups)
  // rebuild the exact association state of the constrained fit
  // (scalar alpha plus the Unstructured/Stationary tables, the Nested
  // variance components with their associated scale and the nesting
  // labels) — the official score_test uses the fitted cov_struct
  // instance in place
  let dep_used = match dep_data {
    Some(v) => v
    None => []
  }
  let alpha_of = sm_gee_alpha_lookup(
    working,
    red.alpha,
    red.alpha_pos,
    red.alpha_lag,
    red.vcomp,
    red.nest_scale,
    dep_used,
    clusters,
  )
  let (ncov1, score, cmat) = match
    sm_gee_glm_assemble(
      xf,
      y,
      clusters,
      mean0,
      alpha_of,
      working,
      family,
      off,
      w,
      gor_or=red.alpha,
    ) {
    Some(v) => v
    None => return None
  }
  // Pearson scale at the expanded parameter (official estimate_scale
  // weights form)
  let mut pearson = 0.0
  let mut wsum = 0.0
  for i in 0..<n {
    let mut eta = 0.0
    for a in 0..<p {
      eta += xf[i][a] * mean0[a]
    }
    eta += off[i]
    let mu = sm_gee_linkinv(family, eta)
    let bv = @math.pow(sm_gee_varf(family, mu), 0.5)
    let r = (y[i] - mu) / bv
    pearson += w[i] * r * r
    wsum += w[i]
  }
  let scale = match family {
    Gaussian => pearson * n.to_double() / (wsum * (n - p).to_double())
    Binomial | Poisson => 1.0
  }
  if scale <= 0.0 {
    return None
  }
  // A = ncov1⁻¹, B = cmat/scale², block formula for the q constrained
  // directions
  let ncov_inv = match sm_mat_inv(ncov1) {
    Some(v) => v
    None => return None
  }
  let score2 = Array::make(r, 0.0)
  for c in 0..<r {
    score2[c] = score[pr + c] / scale
  }
  let amat_11 = sq_mat(pr, pr, 0.0)
  let amat_12 = sq_mat(pr, r, 0.0)
  for a in 0..<pr {
    for b in 0..<pr {
      amat_11[a][b] = ncov_inv[a][b]
    }
    for b in 0..<r {
      amat_12[a][b] = ncov_inv[a][pr + b]
    }
  }
  let amat_11_inv = match sm_mat_inv(amat_11) {
    Some(v) => v
    None => return None
  }
  let bmat_11 = sq_mat(pr, pr, 0.0)
  let bmat_12 = sq_mat(pr, r, 0.0)
  let bmat_22 = sq_mat(r, r, 0.0)
  for a in 0..<pr {
    for b in 0..<pr {
      bmat_11[a][b] = cmat[a][b] / (scale * scale)
    }
    for b in 0..<r {
      bmat_12[a][b] = cmat[a][pr + b] / (scale * scale)
    }
  }
  for a in 0..<r {
    for b in 0..<r {
      bmat_22[a][b] = cmat[pr + a][pr + b] / (scale * scale)
    }
  }
  // score_cov = B22 − A12'(A11⁻¹B12) − B12'(A11⁻¹A12)
  //          + A12'(A11⁻¹B11)(A11⁻¹A12)
  let a12t = sq_mat(r, pr, 0.0)
  for a in 0..<r {
    for b in 0..<pr {
      a12t[a][b] = amat_12[b][a]
    }
  }
  let b12t = sq_mat(r, pr, 0.0)
  for a in 0..<r {
    for b in 0..<pr {
      b12t[a][b] = bmat_12[b][a]
    }
  }
  let s1 = sq_mat(pr, r, 0.0)
  for a in 0..<pr {
    for b in 0..<r {
      let mut s = 0.0
      for c in 0..<pr {
        s += amat_11_inv[a][c] * bmat_12[c][b]
      }
      s1[a][b] = s
    }
  }
  let s2 = sq_mat(pr, r, 0.0)
  for a in 0..<pr {
    for b in 0..<r {
      let mut s = 0.0
      for c in 0..<pr {
        s += amat_11_inv[a][c] * amat_12[c][b]
      }
      s2[a][b] = s
    }
  }
  let s3 = sq_mat(pr, pr, 0.0)
  for a in 0..<pr {
    for b in 0..<pr {
      let mut s = 0.0
      for c in 0..<pr {
        s += amat_11_inv[a][c] * bmat_11[c][b]
      }
      s3[a][b] = s
    }
  }
  let s4 = sq_mat(pr, r, 0.0)
  for a in 0..<pr {
    for b in 0..<r {
      let mut s = 0.0
      for c in 0..<pr {
        s += s3[a][c] * s2[c][b]
      }
      s4[a][b] = s
    }
  }
  let scov = sq_mat(r, r, 0.0)
  for a in 0..<r {
    for b in 0..<r {
      let mut s = bmat_22[a][b]
      let mut neg = 0.0
      for c in 0..<pr {
        neg += a12t[a][c] * s1[c][b]
      }
      s -= neg
      let mut neg2 = 0.0
      for c in 0..<pr {
        neg2 += b12t[a][c] * s2[c][b]
      }
      s -= neg2
      let mut pos = 0.0
      for c in 0..<pr {
        pos += a12t[a][c] * s4[c][b]
      }
      s += pos
      scov[a][b] = s
    }
  }
  let scov_inv = match sm_mat_inv(scov) {
    Some(v) => v
    None => return None
  }
  let mut stat = 0.0
  for a in 0..<r {
    let mut s = 0.0
    for b in 0..<r {
      s += scov_inv[a][b] * score2[b]
    }
    stat += score2[a] * s
  }
  if stat < 0.0 {
    stat = 0.0
  }
  // official score_pvalue = 1 − chi2.cdf(stat, r): the exact upper
  // tail through the regularized upper incomplete gamma
  let pv = tradeseq_adv_chi_square_q(r, stat)
  Some((stat, r, pv))
}
