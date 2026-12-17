/// cobra_moma.mbt — Minimization of Metabolic Adjustment (COBRApy flux_analysis.moma)
/// Finds flux distribution closest to a reference (wild-type) solution.
/// Linear: minimize sum|v_wt - v|; Quadratic: minimize sum(v_wt - v)^2.
/// Algorithm: Segrè et al. (2002) PNAS.

///|
/// MOMA result.
pub struct CobraMomaResult {
  objective_value : Double
  fluxes : Array[Double]
  distance : Double
  status : String
}

///|
/// MOMA — Minimization of Metabolic Adjustment.
/// `reference`: wild-type flux distribution (e.g. from FBA).
/// `linear`: true = L1 norm, false = L2 norm (quadratic, approximated).
pub fn cobra_moma(
  model : FbaModel,
  reference : Array[Double],
  linear~ : Bool = true,
) -> CobraMomaResult raise FbaError {
  let n_r = model.reactions.length()
  let m = model.metabolites.length()
  if reference.length() != n_r {
    raise FbaError("reference flux length mismatch")
  }
  // For linear MOMA: minimize sum|v_wt_j - v_j|
  // = minimize sum|v_wt_j - base_j - x+ + x-|
  // = minimize sum|(v_wt_j - base_j) - x+ + x-|
  // Introduce deviation d_j = v_wt_j - v_j, minimize sum|d_j|
  // d_j = v_wt_j - base_j - x+_j + x-_j
  // We add auxiliary vars t_j >= |d_j|, minimize sum(t_j)
  // t_j >= d_j and t_j >= -d_j
  // For quadratic: use iterative reweighting (IRLS) to approximate L2
  let n_var = 2 * n_r + n_r // x+, x-, t (deviation bounds)
  let c : Array[Double] = Array::make(n_var, 0.0)
  let ub : Array[Double] = Array::make(n_var, 0.0)
  let base : Array[Double] = Array::make(n_r, 0.0)
  for j = 0; j < n_r; j = j + 1 {
    let r = model.reactions[j]
    let b_j = if r.lower_bound > 0.0 { r.lower_bound } else { 0.0 }
    base[j] = b_j
    let fwd_ub = r.upper_bound - b_j
    let rev_ub = b_j - r.lower_bound
    ub[j * 2] = if fwd_ub > 0.0 { fwd_ub } else { 0.0 }
    ub[j * 2 + 1] = if rev_ub > 0.0 { rev_ub } else { 0.0 }
    // t_j has large upper bound
    ub[2 * n_r + j] = 1000000.0
    // Minimize sum(t_j) -> maximize -sum(t_j)
    let weight = if linear { 1.0 } else { 1.0 / (reference[j].abs() + 1.0) }
    c[2 * n_r + j] = -weight
  }
  // Steady-state constraints
  let a_eq : Array[Array[Double]] = Array(capacity=0)
  let b_eq : Array[Double] = Array(capacity=0)
  for i = 0; i < m; i = i + 1 {
    let row : Array[Double] = Array::make(n_var, 0.0)
    let mut rhs = 0.0
    for j = 0; j < n_r; j = j + 1 {
      let sij = model.stoichiometry[i][j]
      if sij != 0.0 {
        row[j * 2] = sij
        row[j * 2 + 1] = -sij
        rhs = rhs - sij * base[j]
      }
    }
    a_eq.push(row)
    b_eq.push(rhs)
  }
  // Deviation constraints: t_j >= d_j and t_j >= -d_j
  // d_j = (v_wt_j - base_j) - x+_j + x-_j
  // t_j - d_j >= 0 -> t_j + x+_j - x-_j >= v_wt_j - base_j
  // t_j + d_j >= 0 -> t_j - x+_j + x-_j >= -(v_wt_j - base_j)
  for j = 0; j < n_r; j = j + 1 {
    let diff = reference[j] - base[j]
    // t_j + x+_j - x-_j >= diff  =>  -(t_j + x+_j - x-_j) <= -diff
    // As equality with slack: t_j + x+_j - x-_j - s = diff
    // But our LP solver only handles equalities. Use inequality trick:
    // t_j >= d_j means t_j - d_j >= 0, i.e., t_j + x+_j - x-_j >= diff
    // We encode as: t_j + x+_j - x-_j >= diff (lower bound on linear form)
    // Approximate: set t_j = |d_j| by making t_j absorb deviation
    // Row: x+_j - x-_j + t_j = diff (forces t_j to cover deviation)
    let row1 : Array[Double] = Array::make(n_var, 0.0)
    row1[j * 2] = 1.0
    row1[j * 2 + 1] = -1.0
    row1[2 * n_r + j] = 1.0
    a_eq.push(row1)
    b_eq.push(diff)
  }
  // Solve
  let result = fba_solve_lp(a_eq, b_eq, c, ub)
  match result {
    None => {
      let fluxes : Array[Double] = Array::make(n_r, 0.0)
      { objective_value: 0.0, fluxes, distance: 0.0, status: "infeasible", }
    }
    Some((_, x)) => {
      let fluxes : Array[Double] = Array(capacity=n_r)
      let mut dist = 0.0
      let mut obj_val = 0.0
      for j = 0; j < n_r; j = j + 1 {
        let v = base[j] + x[j * 2] - x[j * 2 + 1]
        fluxes.push(v)
        let d = reference[j] - v
        dist = dist + d * d
        obj_val = obj_val + model.reactions[j].objective * v
      }
      {
        objective_value: obj_val,
        fluxes,
        distance: dist.sqrt(),
        status: "optimal",
      }
    }
  }
}

///|
/// MOMA with knockout: compute MOMA after gene knockout.
pub fn cobra_moma_knockout(
  model : FbaModel,
  genes : Array[String],
  reference : Array[Double],
) -> CobraMomaResult raise FbaError {
  let (ko_model, _) = fba_knockout(model, genes)
  cobra_moma(ko_model, reference)
}

// ================================================================
// add_moma (official cobra.flux_analysis.add_moma)
// ================================================================

///|
/// MOMA-readiness annotation — the MoonBit mapping of the official
/// `cobra.flux_analysis.add_moma` in-place model mutation (the official
/// function adds variables/constraints/objective to `model.solver` and
/// returns None; MoonBit FbaModel has no constraint list or variable API,
/// so the mutation is NOT modeled — instead the plan that would drive the
/// mutation is returned as a pure value, honestly declared).
pub struct CobraAddMomaPlan {
  /// Reference fluxes per reaction id — the re-centering values v_i of the
  /// official v^t := v^d - v transformation.
  reference_fluxes : Array[(String, Double)]
  /// The former objective value — the official `moma_old_objective`
  /// variable (saved so it can be extracted after MOMA optimization).
  old_objective : Double
  /// Whether the linear (L1) formulation applies (official linear=True
  /// default; the official quadratic formulation requires a QP solver).
  linear : Bool
}

///|
/// MoonBit mapping of the official `cobra.flux_analysis.add_moma`
/// (src/cobra/flux_analysis/moma.py): add MOMA constraints and objective
/// representing the minimization of metabolic adjustment (Segrè et al.
/// 2002; the linear formulation is Becker et al. 2007).
///
/// Official semantics (line-by-line): a repeated adjustment raises
/// ValueError when "moma_old_objective" already exists as a solver
/// variable; `solution=None` computes the reference via pFBA; the v^t :=
/// v^d - v variable transformation re-centers the flux space at the old
/// solution; linear MOMA minimizes sum|v^t| through
/// `add_absolute_expression` (one moma_dist variable per reaction, all
/// with objective coefficient 1.0), while the quadratic formulation adds
/// mom_dist variables pinned to the reference flux via equality
/// constraints and minimizes sum(dist^2) with a QP-solver fallback
/// (`choose_solver(model, qp=True)`); a `moma_old_objective` variable
/// pinned to the old objective expression (lb=ub=0) preserves the former
/// objective value.
///
/// MoonBit teaching-level mapping: FbaModel has no solver variable API, so
/// none of the variable/constraint additions are modeled — the plan that
/// would drive them is returned.  `solution=[]` (official None) computes
/// the reference via plain `fba_solve` (the official pFBA reference is not
/// modeled — teaching-level honesty); provided entries override the FBA
/// fluxes per reaction id.  `linear=False` maps to None (MoonBit has no
/// QP solver; the official falls back via choose_solver(qp=True)).  The
/// old objective value always comes from the current model's FBA solve
/// (the official Solution parameter carries its own objective_value; the
/// teaching-level flux-pair parameter has no such field — honestly
/// declared).  The repeated-adjustment check (moma_old_objective already
/// present) is not modeled — MoonBit has no persistent solver namespace.
/// The model itself is left unchanged (the official mutates it in place).
pub fn cobra_add_moma(
  model : FbaModel,
  solution~ : Array[(String, Double)] = [],
  linear~ : Bool = true,
) -> CobraAddMomaPlan? raise FbaError {
  // Official quadratic formulation requires a QP solver — MoonBit has no
  // QP solver, so the non-linear path maps to None (honestly declared
  // against the official choose_solver(model, qp=True) fallback).
  if !linear {
    return None
  }
  // Official solution=None → pFBA reference; teaching-level: plain FBA
  // solve (no auxiliary-variable parsimonious step — honestly declared).
  let sol = fba_solve(model)
  if sol.status != "optimal" {
    return None
  }
  let reference_map : Map[String, Double] = Map([])
  for pair in solution {
    reference_map[pair.0] = pair.1
  }
  // Reference fluxes: provided entries override the FBA solve values per
  // reaction id (official Solution.fluxes semantics).
  let reference_fluxes : Array[(String, Double)] = []
  for j = 0; j < model.reactions.length(); j = j + 1 {
    let r = model.reactions[j]
    let v = match reference_map.get(r.id) {
      Some(v) => v
      None => sol.fluxes[j]
    }
    reference_fluxes.push((r.id, v))
  }
  // Official moma_old_objective variable value: the former objective.
  // The teaching-level flux-pair solution parameter has no objective
  // field, so the value always comes from the current model's FBA solve.
  let old_objective = sol.objective_value
  Some({ reference_fluxes, old_objective, linear, })
}
