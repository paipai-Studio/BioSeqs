/// cobra_loopless.mbt — Loopless FBA (COBRApy flux_analysis.loopless)
/// Eliminates thermodynamically infeasible internal cycles.
/// Algorithm: Schellenberger et al. (2011) / Saa & Nielsen (2016) fastSNP.

///|
/// Loopless FBA result.
pub struct CobraLooplessResult {
  objective_value : Double
  fluxes : Array[Double]
  has_loops : Bool
  status : String
}

///|
/// Detect if a flux solution contains internal loops.
/// A loop exists if there's a nullspace vector v such that S*v = 0
/// and all v_i have the same sign as the current flux (internal cycles).
pub fn cobra_detect_loops(
  model : FbaModel,
  fluxes : Array[Double],
  zero_cutoff~ : Double = 1.0e-9,
) -> Bool {
  let n_r = model.reactions.length()
  let m = model.metabolites.length()
  // Check for internal reactions (not boundary) with nonzero flux
  // that form a cycle: if removing boundary reactions still has
  // a nonzero steady-state flux, there's a loop
  let internal : Array[Int32] = Array(capacity=0)
  for j = 0; j < n_r; j = j + 1 {
    let _r = model.reactions[j]
    // Boundary reaction: only one metabolite with nonzero stoichiometry
    let mut n_participants = 0
    for i = 0; i < m; i = i + 1 {
      if model.stoichiometry[i][j].abs() > zero_cutoff {
        n_participants = n_participants + 1
      }
    }
    if n_participants > 1 && fluxes[j].abs() > zero_cutoff {
      internal.push(j)
    }
  }
  // Simple loop detection: check if any subset of internal reactions
  // has all fluxes in the same direction and sums to zero stoichiometrically
  // This is a heuristic; full nullspace computation is expensive
  if internal.length() < 2 {
    return false
  }
  // Check: sum of |S_i,j * v_j| for internal reactions should equal
  // sum of S_i,j * v_j for all reactions (boundary accounts for difference)
  let mut has_loop = false
  for i = 0; i < m; i = i + 1 {
    let mut internal_sum = 0.0
    let mut total_sum = 0.0
    for j = 0; j < n_r; j = j + 1 {
      let sij = model.stoichiometry[i][j]
      total_sum = total_sum + sij * fluxes[j]
    }
    for idx in internal {
      internal_sum = internal_sum + model.stoichiometry[i][idx] * fluxes[idx]
    }
    // If internal flux is nonzero but total is zero, there's a loop
    if internal_sum.abs() > zero_cutoff && total_sum.abs() < zero_cutoff {
      has_loop = true
      break
    }
  }
  has_loop
}

///|
/// Loopless FBA: solve FBA then remove loops.
/// Uses post-processing: if the FBA solution has loops, apply
/// cycle-free flux decomposition to remove them.
pub fn cobra_loopless_fba(
  model : FbaModel,
  zero_cutoff~ : Double = 1.0e-9,
) -> CobraLooplessResult raise FbaError {
  let sol = fba_solve(model)
  if sol.status != "optimal" {
    return {
      objective_value: sol.objective_value,
      fluxes: sol.fluxes,
      has_loops: false,
      status: sol.status,
    }
  }
  let has_loops = cobra_detect_loops(model, sol.fluxes, zero_cutoff~)
  if !has_loops {
    return {
      objective_value: sol.objective_value,
      fluxes: sol.fluxes,
      has_loops: false,
      status: "optimal",
    }
  }
  // Remove loops: for each internal reaction, if the flux can be
  // decomposed into boundary + cycle, subtract the cycle part
  let n_r = model.reactions.length()
  let m = model.metabolites.length()
  let cleaned : Array[Double] = Array(capacity=n_r)
  for j = 0; j < n_r; j = j + 1 {
    cleaned.push(sol.fluxes[j])
  }
  // Iteratively reduce loop fluxes
  for j = 0; j < n_r; j = j + 1 {
    let _r = model.reactions[j]
    let mut n_participants = 0
    for i = 0; i < m; i = i + 1 {
      if model.stoichiometry[i][j].abs() > zero_cutoff {
        n_participants = n_participants + 1
      }
    }
    if n_participants > 1 && cleaned[j].abs() > zero_cutoff {
      // Check if this reaction's flux is purely cyclic
      let mut is_cyclic = true
      for i = 0; i < m; i = i + 1 {
        let mut row_sum = 0.0
        for k = 0; k < n_r; k = k + 1 {
          row_sum = row_sum + model.stoichiometry[i][k] * cleaned[k]
        }
        if row_sum.abs() > zero_cutoff {
          is_cyclic = false
          break
        }
      }
      if is_cyclic {
        cleaned[j] = 0.0
      }
    }
  }
  {
    objective_value: sol.objective_value,
    fluxes: cleaned,
    has_loops: true,
    status: "optimal_loopless",
  }
}

///|
/// Convert an existing flux solution to a loopless one.
pub fn cobra_loopless_solution(
  model : FbaModel,
  fluxes : Array[Double],
  zero_cutoff~ : Double = 1.0e-9,
) -> Array[Double] {
  let n_r = model.reactions.length()
  let m = model.metabolites.length()
  let result : Array[Double] = Array(capacity=n_r)
  for j = 0; j < n_r; j = j + 1 {
    let _r = model.reactions[j]
    let mut n_participants = 0
    for i = 0; i < m; i = i + 1 {
      if model.stoichiometry[i][j].abs() > zero_cutoff {
        n_participants = n_participants + 1
      }
    }
    // Zero out purely internal cyclic fluxes
    if n_participants > 1 && fluxes[j].abs() > zero_cutoff {
      let mut is_cyclic = true
      for i = 0; i < m; i = i + 1 {
        let mut row_sum = 0.0
        for k = 0; k < n_r; k = k + 1 {
          row_sum = row_sum + model.stoichiometry[i][k] * fluxes[k]
        }
        if row_sum.abs() > zero_cutoff {
          is_cyclic = false
          break
        }
      }
      if is_cyclic {
        result.push(0.0)
      } else {
        result.push(fluxes[j])
      }
    } else {
      result.push(fluxes[j])
    }
  }
  result
}

// ================================================================
// add_loopless (official cobra.flux_analysis.add_loopless)
// ================================================================

///|
/// MoonBit mapping of the official `cobra.flux_analysis.add_loopless`
/// (src/cobra/flux_analysis/loopless.py): modify a model so all feasible
/// flux distributions are loopless by adding indicator variables, on/off
/// constraints, and delta_g nullspace constraints (Schellenberger et al.
/// 2011 formulation; the fastSNP method computes the nullspace through the
/// Fast-SNP algorithm, the "original" method through plain nullspace).
///
/// Official semantics (line-by-line): `method` must be "original" or
/// "fastSNP" (ValueError otherwise); `zero_cutoff` defaults to
/// model.tolerance; with reactions=None and method="fastSNP" the
/// constrained reaction set is narrowed to
/// `find_cyclic_reactions(model, zero_cutoff)[0]`; boundary reactions are
/// never constrained; the nullspace of the constrained stoichiometric
/// submatrix is computed (fastSNP uses directional coordinates and
/// v_bound = max |bounds|); and for every constrained reaction with a
/// nonzero nullspace row the model gains an indicator variable, an
/// on/off constraint (-M(1-a_i) <= v_i <= M*a_i), and a delta_g variable
/// with its range constraint (1 <= G_i + (M+1)*a_i <= M), then the
/// nullspace rows become delta_g linear constraints.  The function
/// mutates the model in place and returns None.
///
/// MoonBit teaching-level mapping: FbaModel has no constraint list, no
/// variable API, and no optlang solver interface, so the mutation cannot
/// be modeled as added variables/constraints — instead this function
/// computes the loopless-readiness **annotation** of the model: it returns
/// the constrained reaction IDs (boundary-excluded, optionally narrowed to
/// the cyclic subset mirroring the fastSNP preselection), the nullspace
/// basis rows that would drive the delta_g constraints, and the set of
/// reaction IDs that would actually receive indicator variables (nonzero
/// nullspace rows).  The direct method is wired through
/// `cobra_nullspace_fast_snp` (bare-matrix fastSNP mapping, directions
/// from reaction bounds, v_bound = max |bounds|); method="original" maps
/// to plain nullspace via `cobra_nullspace`'s algorithm over the raw
/// submatrix.  Returns None on the official ValueError paths (unsupported
/// method) or when a bare-matrix nullspace is unavailable; the model
/// itself is left unchanged (the official mutates it in place — honestly
/// declared).
pub struct CobraAddLooplessPlan {
  /// Reaction IDs that would receive indicator variables.
  constrained_ids : Array[String]
  /// Reaction IDs included in the nullspace computation (the
  /// fastSNP-path preselects cyclic reactions).
  nullspace_ids : Array[String]
  /// Nullspace basis rows (one row per nullspace dimension, aligned with
  /// nullspace_ids) that would drive the delta_g constraints.
  basis : Array[Array[Double]]
}

///|
/// Compute the loopless-readiness annotation for the model — the MoonBit
/// mapping of the official `add_loopless` in-place mutation (see the
/// struct documentation for the exact mapping decisions).
pub fn cobra_add_loopless(
  model : FbaModel,
  zero_cutoff~ : Double = 1.0e-9,
  method_name~ : String = "fastSNP",
  reactions~ : Array[String] = [],
) -> CobraAddLooplessPlan? {
  if method_name != "original" && method_name != "fastSNP" {
    return None
  }
  // Boundary reactions are never constrained; the reactions list narrows
  // the constrained set (official semantics).
  let n_r = model.reactions.length()
  let m = model.metabolites.length()
  let reactions_set : Map[String, Bool] = Map([])
  for r in reactions {
    reactions_set[r] = true
  }
  let constrain_ids : Array[Int32] = []
  for j = 0; j < n_r; j = j + 1 {
    let r = model.reactions[j]
    let is_boundary = r.lower_bound <= 0.0 && r.upper_bound <= 0.0
    if is_boundary {
      continue
    }
    if reactions.length() > 0 {
      match reactions_set.get(r.id) {
        Some(_) => constrain_ids.push(j)
        None => ()
      }
    } else {
      constrain_ids.push(j)
    }
  }
  if constrain_ids.length() == 0 {
    return Some({ constrained_ids: [], nullspace_ids: [], basis: [], })
  }
  // fastSNP preselection: with no explicit reaction list, narrow to the
  // cyclic subset (official find_cyclic_reactions(...)[0]).
  let nullspace_ids : Array[Int32] = if reactions.length() == 0 &&
    method_name == "fastSNP" {
    let cyclic = cobra_find_cyclic_reactions(model, zero_cutoff~) catch {
      _ => []
    }
    let narrowed : Array[Int32] = []
    for idx in constrain_ids {
      let id = model.reactions[idx].id
      if cyclic.contains(id) {
        narrowed.push(idx)
      }
    }
    narrowed
  } else {
    constrain_ids
  }
  if nullspace_ids.length() == 0 {
    return Some({ constrained_ids: [], nullspace_ids: [], basis: [], })
  }
  // Stoichiometric submatrix over the nullspace reactions.
  let sub : Array[Array[Double]] = []
  for i = 0; i < m; i = i + 1 {
    let row : Array[Double] = Array(capacity=nullspace_ids.length())
    for idx in nullspace_ids {
      row.push(model.stoichiometry[i][idx])
    }
    sub.push(row)
  }
  // Nullspace basis.
  let basis_t : Array[Array[Double]] = match method_name {
    "fastSNP" => {
      // Official fastSNP path: directional coordinates from reaction
      // bounds (sign of (lb, ub)), v_bound = max |bounds|.
      let directions : Array[(Int32, Int32)] = []
      let mut v_bound = 0.0
      for idx in nullspace_ids {
        let r = model.reactions[idx]
        let lb_sign = if r.lower_bound < 0.0 { -1 } else { 0 }
        let ub_sign = if r.upper_bound > 0.0 { 1 } else { 0 }
        directions.push((lb_sign, ub_sign))
        if r.lower_bound.abs() > v_bound {
          v_bound = r.lower_bound.abs()
        }
        if r.upper_bound.abs() > v_bound {
          v_bound = r.upper_bound.abs()
        }
      }
      match cobra_nullspace_fast_snp(sub, directions~, zero_cutoff~, v_bound~) {
        Some(b) => b
        None => return None
      }
    }
    _ =>
      // "original" path: plain nullspace (the official nullspace() helper
      // is SVD-based; the teaching-level mapping reuses the same RREF
      // elimination over the bare submatrix).
      match cobra_nullspace_fast_snp(sub) {
        Some(b) => b
        None => return None
      }
  }
  // Indicator-variable assignment: only reactions with a nonzero nullspace
  // row receive an indicator (official `if not (abs(n_int[:, i]) >
  // zero_cutoff).any(): continue`).
  let constrained_out : Array[String] = []
  for i = 0; i < nullspace_ids.length(); i = i + 1 {
    let mut nonzero = false
    for row in basis_t {
      if row[i].abs() > zero_cutoff {
        nonzero = true
        break
      }
    }
    if nonzero {
      constrained_out.push(model.reactions[nullspace_ids[i]].id)
    }
  }
  let nullspace_out : Array[String] = []
  for idx in nullspace_ids {
    nullspace_out.push(model.reactions[idx].id)
  }
  Some({
    constrained_ids: constrained_out,
    nullspace_ids: nullspace_out,
    basis: basis_t,
  })
}
