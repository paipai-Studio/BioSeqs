/// cobra_thermo.mbt — Thermodynamic constraints (COBRApy thermo)
/// Add ΔG constraints to FBA; compute nullspace of stoichiometry matrix.

///|
/// Thermodynamic FBA result.
pub struct CobraThermoResult {
  objective_value : Double
  fluxes : Array[Double]
  feasible : Bool
  status : String
}

///|
/// Compute nullspace of stoichiometry matrix S.
/// Uses Gaussian elimination to find basis vectors for nullspace.
/// Returns array of basis vectors (each of length n_reactions).
pub fn cobra_nullspace(model : FbaModel) -> Array[Array[Double]] {
  let m = model.metabolites.length()
  let n = model.reactions.length()
  if n == 0 || m == 0 {
    return []
  }
  // Copy S to working matrix
  let work : Array[Array[Double]] = Array(capacity=0)
  for i = 0; i < m; i = i + 1 {
    let row : Array[Double] = Array(capacity=0)
    for j = 0; j < n; j = j + 1 {
      row.push(model.stoichiometry[i][j])
    }
    work.push(row)
  }
  // Gaussian elimination with partial pivoting
  let pivot_cols : Array[Int32] = Array(capacity=0)
  let mut rank = 0
  for col = 0; col < n && rank < m; col = col + 1 {
    // Find pivot
    let mut max_val = 0.0
    let mut max_row = -1
    for i = rank; i < m; i = i + 1 {
      if work[i][col].abs() > max_val {
        max_val = work[i][col].abs()
        max_row = i
      }
    }
    if max_row < 0 || max_val < 1.0e-9 {
      continue
    }
    // Swap rows
    if max_row != rank {
      let tmp = work[rank]
      work[rank] = work[max_row]
      work[max_row] = tmp
    }
    // Eliminate
    let piv = work[rank][col]
    for j = 0; j < n; j = j + 1 {
      work[rank][j] = work[rank][j] / piv
    }
    for i = 0; i < m; i = i + 1 {
      if i != rank && work[i][col].abs() > 1.0e-9 {
        let factor = work[i][col]
        for j = 0; j < n; j = j + 1 {
          work[i][j] = work[i][j] - factor * work[rank][j]
        }
      }
    }
    pivot_cols.push(col)
    rank = rank + 1
  }
  // Free columns = nullspace directions
  let free_cols : Array[Int32] = Array(capacity=0)
  for j = 0; j < n; j = j + 1 {
    if !pivot_cols.contains(j) {
      free_cols.push(j)
    }
  }
  // Build nullspace basis
  let basis : Array[Array[Double]] = Array(capacity=0)
  for fc in free_cols {
    let vec : Array[Double] = Array::make(n, 0.0)
    vec[fc] = 1.0
    // For each pivot column, set vec[pivot_col] = -R[pivot_row][fc]
    for r = 0; r < rank && r < pivot_cols.length(); r = r + 1 {
      let pc = pivot_cols[r]
      vec[pc] = -work[r][fc]
    }
    basis.push(vec)
  }
  basis
}

///|
/// Thermodynamic FBA: solve FBA with additional ΔG constraints.
/// A flux vector is thermodynamically feasible if there exists a chemical
/// potential vector μ such that for each reaction j:
///   v_j > 0 => ΔG_j < 0  (forward flux requires negative ΔG)
///   v_j < 0 => ΔG_j > 0  (reverse flux requires positive ΔG)
///   ΔG_j = Σ_i S[i][j] * μ_i
///
/// This simplified version checks post-hoc: after FBA, verify that
/// the solution doesn't contain thermodynamically infeasible loops.
pub fn cobra_thermo_fba(
  model : FbaModel,
  zero_cutoff~ : Double = 1.0e-9,
) -> CobraThermoResult raise FbaError {
  // Solve standard FBA
  let sol = fba_solve(model)
  if sol.status != "optimal" {
    return {
      objective_value: sol.objective_value,
      fluxes: sol.fluxes,
      feasible: false,
      status: sol.status,
    }
  }
  // Check for thermodynamically infeasible loops
  // A loop is a nullspace vector v such that S*v = 0 and all
  // nonzero entries have the same sign pattern as the flux
  let ns = cobra_nullspace(model)
  let mut thermo_feasible = true
  for basis_vec in ns {
    // Check if this nullspace direction is active in the solution
    let mut aligned = true
    let mut has_nonzero = false
    for j = 0; j < model.reactions.length(); j = j + 1 {
      if basis_vec[j].abs() > zero_cutoff && sol.fluxes[j].abs() > zero_cutoff {
        has_nonzero = true
        // If flux and nullspace vector have same sign, it could be a loop
        if basis_vec[j] * sol.fluxes[j] < 0.0 {
          aligned = false
        }
      }
    }
    if aligned && has_nonzero {
      // This nullspace direction is a potential thermodynamic violation
      thermo_feasible = false
      break
    }
  }
  // If not thermo-feasible, apply loopless solution
  let final_fluxes = if !thermo_feasible {
    cobra_loopless_solution(model, sol.fluxes, zero_cutoff~)
  } else {
    sol.fluxes
  }
  {
    objective_value: sol.objective_value,
    fluxes: final_fluxes,
    feasible: thermo_feasible,
    status: if thermo_feasible {
      "optimal_thermo"
    } else {
      "optimal_loopless"
    },
  }
}

// ================================================================
// nullspace_fast_snp (official cobra.flux_analysis.nullspace_fast_snp)
// ================================================================

///|
/// MoonBit mapping of the official `cobra.flux_analysis.nullspace_fast_snp`
/// (src/cobra/flux_analysis/fast_snp.py): compute an approximate basis for
/// the nullspace of a stoichiometry matrix S with coordinate directions.
///
/// Official semantics (Fast-SNP, Saa & Nielsen 2016): an LP-based iterative
/// algorithm — `_create_fast_snp_problem` builds an optimization problem
/// with per-column variables bounded by `directions` (each row is [0, 0]
/// for zero-only, [0, 1] for positive-only, [-1, 0] for negative-only, or
/// [-1, 1] for bidirectional coordinates), modulo constraints, S·v = 0 row
/// constraints, and a nonzero_constraint with the given bias; the loop
/// draws random condition vectors projected onto the accumulated basis
/// rows, solves positive/negative single-null-vector LPs, stacks the
/// richer result, and stops after `required_stop_checks_num` consecutive
/// expansion failures.  The result has shape (k, n): each column is a
/// basis vector whose signs respect `directions`.
///
/// MoonBit teaching-level mapping: there is no optlang LP solver, so the
/// official LP iteration is NOT modeled — instead a Gaussian-elimination
/// nullspace basis (same algorithm as the existing `cobra_nullspace`) is
/// computed over the raw matrix S (the official signature takes a bare
/// matrix, unlike `cobra_nullspace` which reads `FbaModel.stoichiometry`).
/// The `solver`/`v_bound`/`bias`/`required_stop_checks_num` parameters are
/// recorded but not modeled (LP-solver-specific), and the direction
/// constraints are validated for shape/values only — the basis-vector
/// signs are fixed by the elimination, not forced through LP (honestly
/// declared).  Rows are returned in the basis-vector-row form of
/// `cobra_nullspace` (the official returns basis-vector columns).  Returns
/// None when S is not a non-empty 2-D matrix, when directions does not
/// match the column count, or when a direction entry is not one of the
/// four official forms.
pub fn cobra_nullspace_fast_snp(
  s_matrix : Array[Array[Double]],
  directions~ : Array[(Int32, Int32)] = [],
  zero_cutoff~ : Double = 1.0e-6,
  v_bound~ : Double = 10000.0,
  bias~ : Double = 1.0,
  required_stop_checks_num~ : Int32 = 3,
) -> Array[Array[Double]]? {
  let _ = v_bound
  let _ = bias
  let _ = required_stop_checks_num
  let _ = zero_cutoff
  // Official S shape validation (2D non-empty — ValueError → None).
  let m = s_matrix.length()
  if m == 0 {
    return None
  }
  let k = s_matrix[0].length()
  if k == 0 {
    return None
  }
  // directions validation (official (k, 2) required parameter; an empty
  // array defaults to all-bidirectional [(-1, 1)] per column at teaching
  // level — honestly declared against the official required parameter).
  let dirs : Array[(Int32, Int32)] = if directions.length() == 0 {
    let default_dirs : Array[(Int32, Int32)] = []
    for _j in 0..<k {
      default_dirs.push((-1, 1))
    }
    default_dirs
  } else {
    directions
  }
  if dirs.length() != k {
    return None
  }
  for d in dirs {
    let a = d.0
    let b = d.1
    let ok = (a == 0 && b == 0) ||
      (a == 0 && b == 1) ||
      (a == -1 && b == 0) ||
      (a == -1 && b == 1)
    if !ok {
      return None
    }
  }
  // Reduced row echelon form (same algorithm family as cobra_nullspace,
  // with full forward+backward elimination so pivot rows are clean).
  let work : Array[Array[Double]] = []
  for row in s_matrix {
    let r2 : Array[Double] = []
    for v in row {
      r2.push(v)
    }
    work.push(r2)
  }
  let pivot_cols : Array[Int32] = []
  let mut rank = 0
  for col = 0; col < k && rank < m; col = col + 1 {
    let mut max_val = 0.0
    let mut max_row = -1
    for i = rank; i < m; i = i + 1 {
      if work[i][col].abs() > max_val {
        max_val = work[i][col].abs()
        max_row = i
      }
    }
    if max_row < 0 || max_val < 1.0e-9 {
      continue
    }
    if max_row != rank {
      let tmp = work[rank]
      work[rank] = work[max_row]
      work[max_row] = tmp
    }
    let piv = work[rank][col]
    for j = 0; j < k; j = j + 1 {
      work[rank][j] = work[rank][j] / piv
    }
    for i = 0; i < m; i = i + 1 {
      if i != rank {
        let factor = work[i][col]
        if factor.abs() > 1.0e-12 {
          for j = 0; j < k; j = j + 1 {
            work[i][j] = work[i][j] - factor * work[rank][j]
          }
        }
      }
    }
    pivot_cols.push(col)
    rank = rank + 1
  }
  // Free-column parametrization: one basis vector per free column with
  // v[f] = 1 and v[pivot] = -RREF[p][f].
  let is_pivot : Map[Int32, Bool] = Map([])
  for p in pivot_cols {
    is_pivot[p] = true
  }
  let basis : Array[Array[Double]] = []
  for f = 0; f < k; f = f + 1 {
    match is_pivot.get(f) {
      Some(_) => ()
      None => {
        let v = Array(capacity=k)
        for j = 0; j < k; j = j + 1 {
          v.push(0.0)
        }
        v[f] = 1.0
        for idx = 0; idx < pivot_cols.length(); idx = idx + 1 {
          let p = pivot_cols[idx]
          v[p] = -work[idx][f]
        }
        basis.push(v)
      }
    }
  }
  Some(basis)
}
