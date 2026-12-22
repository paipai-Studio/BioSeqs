///|
/// statsmodels statespace alignment (`statsmodels.tsa.statespace.
/// local_level.LocalLevel` + RTS smoother + closed-form EM, teaching
/// port).
///
/// Official semantics (doc-level alignment): the local level model is
/// `y_t = μ_t + ε_t, ε ~ N(0, σ²_ε)` with latent walk
/// `μ_{t+1} = μ_t + η_t, η ~ N(0, σ²_η)`. The Kalman filter recurses
/// predict-then-correct with scalar transition/design 1. The official
/// default initialization is `approximate_diffuse` (teaching port uses
/// a large prior variance, `p0` default 1e6, documented). The smoothed
/// states come from the Rauch-Tung-Striebel recursion. The closed-form
/// EM update follows Shumway & Stoffer (teaching level): the
/// observation variance updates from squared smoothed residuals plus
/// smoothed variances and the state variance from adjacent smoothed
/// differences plus the cross-covariance terms.

///|
/// Local level filter/smoother result.
pub(all) struct SmLocalLevelResult {
  /// total log-likelihood Σ −0.5(log 2πF_t + v_t²/F_t) (no constant
  /// per-term duplication; 2π enters once per observation)
  llf : Double
  /// one-step-ahead predicted states μ_{t|t-1}
  predicted : Array[Double]
  /// filtered states μ_{t|t}
  filtered : Array[Double]
  /// innovation variances F_t
  fvar : Array[Double]
  /// filtered state variances P_{t|t}
  pvar : Array[Double]
  /// smoothed states (RTS)
  smoothed : Array[Double]
  /// smoothed state variances
  svar : Array[Double]
}

///|
/// Kalman filter + RTS smoother for the local level model. Returns None
/// for an empty series or nonpositive variances.
pub fn sm_local_level_filter(
  y : Array[Double],
  sigma2_eps~ : Double = 1.0,
  sigma2_eta~ : Double = 1.0,
  mu0~ : Double = 0.0,
  p0~ : Double = 1.0e6,
) -> SmLocalLevelResult? {
  let n = y.length()
  if n == 0 || sigma2_eps <= 0.0 || sigma2_eta < 0.0 || p0 <= 0.0 {
    return None
  }
  let mut llf = 0.0
  let predicted : Array[Double] = []
  let filtered : Array[Double] = []
  let fvar : Array[Double] = []
  let pvar : Array[Double] = []
  // initial prediction for t=0: pred = mu0, P_pred = p0 + sigma2_eta
  let mut pred = mu0
  let mut p = p0 + sigma2_eta
  for t in 0..<n {
    let f = p + sigma2_eps
    let v = y[t] - pred
    let k = p / f
    let filt = pred + k * v
    let p_filt = p * (1.0 - k)
    llf += -0.5 * (@math.ln(2.0 * 3.141592653589793 * f) + v * v / f)
    predicted.push(pred)
    filtered.push(filt)
    fvar.push(f)
    pvar.push(p_filt)
    pred = filt
    p = p_filt + sigma2_eta
  }
  // RTS smoother (backward pass)
  let smoothed = Array::make(n, 0.0)
  let svar = Array::make(n, 0.0)
  smoothed[n - 1] = filtered[n - 1]
  svar[n - 1] = pvar[n - 1]
  let mut t = n - 2
  while t >= 0 {
    let p_pred_next = pvar[t] + sigma2_eta
    let j = pvar[t] / p_pred_next
    smoothed[t] = filtered[t] + j * (smoothed[t + 1] - predicted[t + 1])
    svar[t] = pvar[t] + j * j * (svar[t + 1] - p_pred_next)
    t -= 1
  }
  Some({ llf, predicted, filtered, fvar, pvar, smoothed, svar, })
}

///|
/// Closed-form EM for the local level variances (Shumway & Stoffer
/// teaching port): iterate filter/smoother then the M-step updates
///   σ²_ε = (1/n) Σ [(y_t − m_t)² + P^s_t]
///   σ²_η = (1/(n−1)) Σ_{t≥2} [(m_t − m_{t−1})² + P^s_t + P^s_{t−1}
///          − 2 J_{t−1} P^s_{t−1}]
/// where J is the RTS gain and the cross term tracks Cov(m_t, m_{t−1}).
/// Returns (sigma2_eps, sigma2_eta, llf, n_iter) or None for degenerate
/// inputs.
pub fn sm_local_level_em(
  y : Array[Double],
  sigma2_eps0~ : Double = 1.0,
  sigma2_eta0~ : Double = 1.0,
  mu0~ : Double = 0.0,
  p0~ : Double = 1.0e6,
  max_iter~ : Int32 = 50,
  tol~ : Double = 1.0e-8,
) -> (Double, Double, Double, Int32)? {
  let n = y.length()
  if n < 3 || sigma2_eps0 <= 0.0 || sigma2_eta0 < 0.0 || p0 <= 0.0 {
    return None
  }
  let mut se = sigma2_eps0
  let mut sn = if sigma2_eta0 > 1.0e-12 { sigma2_eta0 } else { 1.0e-12 }
  let mut last_llf = -1.0e300
  let mut used = 0
  for it in 0..<max_iter {
    let res = match
      sm_local_level_filter(y, sigma2_eps=se, sigma2_eta=sn, mu0~, p0~) {
      Some(v) => v
      None => return None
    }
    used = it + 1
    last_llf = res.llf
    // M-step: observation variance
    let mut s_eps = 0.0
    for t in 0..<n {
      let d = y[t] - res.smoothed[t]
      s_eps += d * d + res.svar[t]
    }
    let new_eps = s_eps / n.to_double()
    // M-step: state variance with the cross-covariance term
    let mut s_eta = 0.0
    for t in 1..<n {
      let d = res.smoothed[t] - res.smoothed[t - 1]
      let j_prev = res.pvar[t - 1] / (res.pvar[t - 1] + sn)
      s_eta += d * d +
        res.svar[t] +
        res.svar[t - 1] -
        2.0 * j_prev * res.svar[t - 1]
    }
    let new_eta = if n > 1 { s_eta / (n - 1).to_double() } else { 0.0 }
    let new_eta_c = if new_eta < 1.0e-12 { 1.0e-12 } else { new_eta }
    let delta_eps = (new_eps - se).abs()
    let delta_eta = (new_eta_c - sn).abs()
    se = new_eps
    sn = new_eta_c
    if delta_eps < tol && delta_eta < tol {
      break
    }
  }
  Some((se, sn, last_llf, used))
}
