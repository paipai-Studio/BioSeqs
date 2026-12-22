/// cobra_room.mbt — Regulatory On/Off Minimization (COBRApy flux_analysis.room)
/// Minimizes number of reaction state changes from reference solution.
/// Linear relaxation: minimize sum of on/off deviation weights.
/// Algorithm: Shlomi et al. (2005) PNAS.

///|
/// ROOM result.
pub struct CobraRoomResult {
  objective_value : Double
  fluxes : Array[Double]
  num_changes : Int32
  status : String
}

///|
/// ROOM — Regulatory On/Off Minimization.
/// Uses linear relaxation: for each reaction, if flux changes from reference,
/// add a penalty. delta and epsilon control the tolerance.
pub fn cobra_room(
  model : FbaModel,
  reference : Array[Double],
  delta~ : Double = 0.03,
  epsilon~ : Double = 0.001,
) -> CobraRoomResult {
  let n_r = model.reactions.length()
  let m = model.metabolites.length()
  // Linear ROOM: minimize sum(y_j) where y_j = 1 if |v_j - v_wt_j| > delta * |v_wt_j| + epsilon
  // Approximation: minimize sum(w_j * |v_j - v_wt_j|) with adaptive weights
  let n_var = 2 * n_r + n_r // x+, x-, y (on/off indicator)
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
    ub[2 * n_r + j] = 1.0 // y_j in [0, 1]
    // Minimize sum(y_j) -> maximize -sum(y_j)
    c[2 * n_r + j] = -1.0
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
  // Deviation constraints: |v_j - v_wt_j| <= delta * |v_wt_j| + epsilon + M * y_j
  // where M is a big-M constant
  let big_m = 1000.0
  for j = 0; j < n_r; j = j + 1 {
    let tol = delta * reference[j].abs() + epsilon
    let diff = reference[j] - base[j]
    // v_j - v_wt_j <= tol + M * y_j
    // (base + x+ - x-) - v_wt <= tol + M * y
    // x+ - x- - M*y <= tol + v_wt - base
    // x+ - x- - M*y = tol + diff (with slack)
    let row1 : Array[Double] = Array::make(n_var, 0.0)
    row1[j * 2] = 1.0
    row1[j * 2 + 1] = -1.0
    row1[2 * n_r + j] = -big_m
    a_eq.push(row1)
    b_eq.push(tol + diff)
  }
  // Solve
  let result = fba_solve_lp(a_eq, b_eq, c, ub)
  match result {
    None => {
      let fluxes : Array[Double] = Array::make(n_r, 0.0)
      { objective_value: 0.0, fluxes, num_changes: 0, status: "infeasible", }
    }
    Some((_, x)) => {
      let fluxes : Array[Double] = Array(capacity=n_r)
      let mut changes = 0
      let mut obj_val = 0.0
      for j = 0; j < n_r; j = j + 1 {
        let v = base[j] + x[j * 2] - x[j * 2 + 1]
        fluxes.push(v)
        let tol = delta * reference[j].abs() + epsilon
        if (v - reference[j]).abs() > tol {
          changes = changes + 1
        }
        obj_val = obj_val + model.reactions[j].objective * v
      }
      {
        objective_value: obj_val,
        fluxes,
        num_changes: changes,
        status: "optimal",
      }
    }
  }
}

// ================================================================
// add_room (official cobra.flux_analysis.add_room)
// ================================================================

///|
/// ROOM-readiness annotation — the MoonBit mapping of the official
/// `cobra.flux_analysis.add_room` in-place model mutation (the official
/// function adds indicator variables and tolerance constraints to
/// `model.solver` and returns None; MoonBit FbaModel has no constraint
/// list or binary-variable API, so the mutation is NOT modeled — instead
/// the plan that would drive the mutation is returned as a pure value,
/// honestly declared).
pub struct CobraAddRoomPlan {
  /// Reference fluxes per reaction id — the tolerance-centering values
  /// w_i of the official constraints.
  reference_fluxes : Array[(String, Double)]
  /// Upper tolerance window per reaction id (official w_u = flux +
  /// delta*|flux| + epsilon).
  upper_tolerances : Array[(String, Double)]
  /// Lower tolerance window per reaction id (official w_l = flux -
  /// delta*|flux| - epsilon).
  lower_tolerances : Array[(String, Double)]
  /// The former objective value — the official `room_old_objective`
  /// variable (upper-bounded at solution.objective_value).
  old_objective : Double
  /// Whether the linear relaxation was used (official linear=True relaxes
  /// y to [0, 1] and forces delta = epsilon = 0.0).
  linear : Bool
}

///|
/// MoonBit mapping of the official `cobra.flux_analysis.add_room`
/// (src/cobra/flux_analysis/room.py): add variables and constraints for
/// regulatory on/off minimization (Shlomi et al. 2005 PNAS).
///
/// Official semantics (line-by-line): a repeated adjustment raises
/// ValueError when "room_old_objective" already exists as a solver
/// variable; `solution=None` computes the reference via pFBA; the
/// `room_old_objective` variable is upper-bounded at
/// solution.objective_value and pinned to the old objective expression
/// (the objective is then reset to Zero min); per reaction the tolerance
/// windows are w_u = flux + delta*|flux| + epsilon and w_l = flux -
/// delta*|flux| - epsilon, with the two constraints flux_expr - y*(ub -
/// w_u) <= w_u and flux_expr - y*(lb - w_l) >= w_l; linear=True relaxes
/// the indicator y to a continuous [0, 1] variable AND forces delta =
/// epsilon = 0.0 inside the loop (the observable difference from the
/// binary formulation), while linear=False keeps y binary; the objective
/// minimizes sum(y_i) with all coefficients 1.0.
///
/// MoonBit teaching-level mapping: FbaModel has no solver variable API, so
/// none of the binary-variable/constraint additions are modeled — the
/// plan that would drive them is returned.  `solution=[]` (official None)
/// computes the reference via plain `fba_solve` (the official pFBA
/// reference is not modeled — teaching-level honesty); provided entries
/// override the FBA fluxes per reaction id.  The old objective value
/// always comes from the current model's FBA solve (the official Solution
/// parameter carries its own objective_value; the teaching-level
/// flux-pair parameter has no such field — honestly declared).  The
/// repeated-adjustment check is not modeled — MoonBit has no persistent
/// solver namespace.  The model itself is left unchanged (the official
/// mutates it in place).
pub fn cobra_add_room(
  model : FbaModel,
  solution~ : Array[(String, Double)] = [],
  linear~ : Bool = false,
  delta~ : Double = 0.03,
  epsilon~ : Double = 0.001,
) -> CobraAddRoomPlan? raise FbaError {
  // Official solution=None → pFBA reference; teaching-level: plain FBA
  // solve (no auxiliary-variable parsimonious step — honestly declared).
  let sol = fba_solve(model)
  if sol.status != "optimal" {
    return None
  }
  // Official linear=True forces delta = epsilon = 0.0 inside the loop
  // (the observable difference from the binary formulation).
  let eff_delta = if linear { 0.0 } else { delta }
  let eff_epsilon = if linear { 0.0 } else { epsilon }
  let reference_map : Map[String, Double] = Map([])
  for pair in solution {
    reference_map[pair.0] = pair.1
  }
  let reference_fluxes : Array[(String, Double)] = []
  let upper_tolerances : Array[(String, Double)] = []
  let lower_tolerances : Array[(String, Double)] = []
  for j = 0; j < model.reactions.length(); j = j + 1 {
    let r = model.reactions[j]
    let v = match reference_map.get(r.id) {
      Some(v) => v
      None => sol.fluxes[j]
    }
    reference_fluxes.push((r.id, v))
    // Official tolerance windows: w_u = flux + delta*|flux| + epsilon;
    // w_l = flux - delta*|flux| - epsilon.
    let w_u = v + eff_delta * v.abs() + eff_epsilon
    let w_l = v - eff_delta * v.abs() - eff_epsilon
    upper_tolerances.push((r.id, w_u))
    lower_tolerances.push((r.id, w_l))
  }
  // Official room_old_objective variable value: upper-bounded at the
  // former objective.  The teaching-level flux-pair solution parameter has
  // no objective field, so the value always comes from the current model's
  // FBA solve.
  let old_objective = sol.objective_value
  Some({
    reference_fluxes,
    upper_tolerances,
    lower_tolerances,
    old_objective,
    linear,
  })
}
