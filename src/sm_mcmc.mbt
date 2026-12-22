///|
/// Bayesian MCMC alignment (`pymc`/`emcee` teaching port over standard
/// samplers).
///
/// Official semantics (doc-level alignment):
/// - Metropolis-Hastings (`pm.Metropolis` / textbook MH): a symmetric
///   random-walk proposal with per-component normal steps of scale
///   `proposal_scale`; acceptance probability `min(1, p(theta') /
///   p(theta))` where `p` is an injected unnormalized target; the chain
///   keeps the current state on rejection. MoonBit has no Gaussian RNG —
///   the teaching port uses a deterministic LCG + Box-Muller transform
///   (documented; samples differ from numpy but the stationary
///   distribution semantics match).
/// - Gibbs sampling for the bivariate normal with known parameters
///   (textbook conjugate Gibbs): with correlation rho, conditionals are
///   `x | y ~ N(rho y, 1 - rho^2)` and `y | x ~ N(rho x, 1 - rho^2)`
///   for the standard-case parameters (mu 0, variances 1).
/// - A thinning/burn-in convention matching the textbook: samples are
///   recorded after `burn_in` discarded draws with `thin` spacing.

///|
/// Deterministic LCG standard normal (Box-Muller).
fn sm_randn(state : UInt64) -> (Double, UInt64) {
  let n1 = state * 6364136223846793005UL + 1442695040888963407UL
  let u1 = ((n1 >> 11) & 0x1FFFFFFFFFFFFFUL).to_double() / 9007199254740992.0
  let n2 = n1 * 6364136223846793005UL + 1442695040888963407UL
  let u2 = ((n2 >> 11) & 0x1FFFFFFFFFFFFFUL).to_double() / 9007199254740992.0
  let u1s = if u1 <= 0.0 { 1.0e-12 } else { u1 }
  let z = @math.pow(-2.0 * @math.ln(u1s), 0.5) *
    @math.cos(2.0 * 3.141592653589793 * u2)
  (z, n2)
}

///|
/// Metropolis-Hastings random walk (teaching port of `pm.Metropolis`):
/// `target(x)` returns the unnormalized log posterior. Per-component
/// normal proposals of scale `proposal_scale`; `burn_in` draws are
/// discarded and every `thin`-th draw is recorded afterwards. Returns
/// the recorded chain, or None for an empty start.
pub fn sm_metropolis_hastings(
  start : Array[Double],
  target : (Array[Double]) -> Double,
  proposal_scale~ : Double = 1.0,
  n_samples~ : Int32 = 1000,
  burn_in~ : Int32 = 200,
  thin~ : Int32 = 1,
  seed~ : UInt64 = 42,
) -> Array[Array[Double]]? {
  let n = start.length()
  if n == 0 || n_samples < 1 || thin < 1 {
    return None
  }
  let out = []
  let cur = []
  for v in start {
    cur.push(v)
  }
  let mut lp = target(cur)
  if lp.is_nan() {
    return None
  }
  let mut state : UInt64 = seed
  let total = burn_in + n_samples * thin
  for step in 0..<total {
    // per-component normal proposal
    let prop = []
    for i in 0..<n {
      let (z, s1) = sm_randn(state)
      state = s1
      prop.push(cur[i] + proposal_scale * z)
    }
    let lp_new = target(prop)
    if !lp_new.is_nan() {
      // MH acceptance on log space: ln(u) < lp_new - lp with u ~ U(0, 1)
      let n1 = state * 6364136223846793005UL + 1442695040888963407UL
      let uu = ((n1 >> 11) & 0x1FFFFFFFFFFFFFUL).to_double() /
        9007199254740992.0
      state = n1
      let uus = if uu <= 0.0 { 1.0e-12 } else { uu }
      if @math.ln(uus) < lp_new - lp {
        for i in 0..<n {
          cur[i] = prop[i]
        }
        lp = lp_new
      }
    }
    if step >= burn_in && (step - burn_in) % thin == 0 {
      let row = []
      for v in cur {
        row.push(v)
      }
      out.push(row)
    }
  }
  Some(out)
}

///|
/// Gibbs sampler for the bivariate standard normal with correlation rho
/// (textbook conjugate Gibbs): `x | y ~ N(rho y, 1 - rho^2)` and
/// `y | x ~ N(rho x, 1 - rho^2)`. `burn_in` draws are discarded.
/// Returns the recorded (x, y) pairs, or None when |rho| >= 1.
pub fn sm_gibbs_bivariate_normal(
  rho~ : Double = 0.5,
  n_samples~ : Int32 = 1000,
  burn_in~ : Int32 = 200,
  seed~ : UInt64 = 42,
) -> Array[(Double, Double)]? {
  if rho.abs() >= 1.0 {
    return None
  }
  let variance = 1.0 - rho * rho
  let sd = @math.pow(variance, 0.5)
  let out = []
  let mut x = 0.0
  let mut y = 0.0
  let mut state : UInt64 = seed
  let total = burn_in + n_samples
  for step in 0..<total {
    // x | y
    let (z1, s1) = sm_randn(state)
    state = s1
    x = rho * y + sd * z1
    // y | x
    let (z2, s2) = sm_randn(state)
    state = s2
    y = rho * x + sd * z2
    if step >= burn_in {
      out.push((x, y))
    }
  }
  Some(out)
}

///|
/// Sample mean of a chain column (teaching helper for convergence
/// checks).
pub fn sm_chain_mean(chain : Array[Array[Double]], col~ : Int32 = 0) -> Double? {
  if chain.length() == 0 || chain[0].length() <= col {
    return None
  }
  let col_vals = []
  for row in chain {
    col_vals.push(row[col])
  }
  Some(sq_mean(col_vals))
}

///|
/// Sample variance of a chain column (population, teaching helper).
pub fn sm_chain_var(chain : Array[Array[Double]], col~ : Int32 = 0) -> Double? {
  if chain.length() == 0 || chain[0].length() <= col {
    return None
  }
  let col_vals = []
  for row in chain {
    col_vals.push(row[col])
  }
  let mu = sq_mean(col_vals)
  let mut s = 0.0
  for v in col_vals {
    let d = v - mu
    s += d * d
  }
  Some(s / chain.length().to_double())
}
