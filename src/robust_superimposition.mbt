///|
/// Outlier-robust superimposition — official-semantics port of Biotite's
/// `superimpose_without_outliers` (superimpose.py): the mobile structure is
/// iteratively superimposed onto the fixed structure, conformational
/// outliers are removed based on the interpercentile range (IPR) of the
/// squared anchor distances —
///
///   d² > P_upper(d²) + (P_upper(d²) − P_lower(d²)) · T
///
/// with defaults quantiles (0.25, 0.75) and T = 1.5 (the usual box-plot
/// outlier fence) — and the anchors are superimposed again until no
/// outlier remains, fewer than `min_anchors` anchors would be left, or
/// `max_iterations` rounds have elapsed (1 = no removal).
///
/// Teaching deviations (documented at each site):
/// - Official returns (RigidTransformation, anchor_indices); the teaching
///   container keeps the transformed anchor coordinates, the RMSD over the
///   anchors and the anchor indices.
/// - Official raises ValueError for max_iterations < 1; the teaching port
///   clamps the value to 1.
/// - The official `superimpose_homologs` selects CA/P backbone anchors via
///   pairwise sequence alignment (positive-score residue pairs only) with
///   an all-backbone fallback; the teaching version assumes already
///   residue-corresponding (equal-length) inputs and delegates directly.

///|
/// Result of outlier-robust superimposition.
pub struct RobustSuperimpositionResult {
  transformed : Array[AtomCoordinate]
  rmsd : Double
  kept_indices : Array[Int32]
  removed_indices : Array[Int32]
  n_iterations : Int32
}

///|
/// Get the transformed coordinates (the superimposed anchor subset).
pub fn RobustSuperimpositionResult::get_transformed(
  self : RobustSuperimpositionResult,
) -> Array[AtomCoordinate] {
  self.transformed
}

///|
/// Get the final RMSD over the kept atoms.
pub fn RobustSuperimpositionResult::get_rmsd(
  self : RobustSuperimpositionResult,
) -> Double {
  self.rmsd
}

///|
/// Get indices of atoms kept in the final alignment (official
/// anchor_indices).
pub fn RobustSuperimpositionResult::get_kept_indices(
  self : RobustSuperimpositionResult,
) -> Array[Int32] {
  self.kept_indices
}

///|
/// Get indices of atoms removed as outliers.
pub fn RobustSuperimpositionResult::get_removed_indices(
  self : RobustSuperimpositionResult,
) -> Array[Int32] {
  self.removed_indices
}

///|
/// Get the number of iterations performed.
pub fn RobustSuperimpositionResult::get_n_iterations(
  self : RobustSuperimpositionResult,
) -> Int32 {
  self.n_iterations
}

///|
/// Compute per-atom squared deviation after superimposition.
fn per_atom_deviations(
  transformed : Array[AtomCoordinate],
  target : Array[AtomCoordinate],
) -> Array[Double] {
  let deviations : Array[Double] = []
  for i in 0..<transformed.length() {
    let d = transformed[i].distance(target[i])
    deviations.push(d * d)
  }
  deviations
}

///|
/// Linear-interpolation quantile of sorted values (official
/// np.quantile default method="linear": position (n−1)·q interpolated
/// between neighboring order statistics).
fn robust_linear_quantile(sorted : Array[Double], q : Double) -> Double {
  let n = sorted.length()
  if n == 0 {
    return 0.0
  }
  if n == 1 {
    return sorted[0]
  }
  let pos = (n - 1).to_double() * q
  let lo = pos.to_int()
  let hi = if lo + 1 < n { lo + 1 } else { lo }
  let frac = pos - lo.to_double()
  sorted[lo] + frac * (sorted[hi] - sorted[lo])
}

///|
/// Superimpose without outliers — official-semantics port of Biotite's
/// `superimpose_without_outliers`: iteratively superimpose the anchor
/// subset, remove anchors whose squared distance exceeds
/// P_upper + outlier_threshold · (P_upper − P_lower), repeat. The returned
/// transform and anchor set always come from the same iteration round
/// (official invariant).
pub fn superimpose_without_outliers(
  atoms1 : Array[AtomCoordinate],
  atoms2 : Array[AtomCoordinate],
  min_anchors~ : Int32 = 3,
  max_iterations~ : Int32 = 10,
  lower_quantile~ : Double = 0.25,
  upper_quantile~ : Double = 0.75,
  outlier_threshold~ : Double = 1.5,
) -> RobustSuperimpositionResult {
  let n = atoms1.length()
  // official sorted(quantiles) — ensure the lower bound is the smaller one
  let lo_q = if lower_quantile < upper_quantile {
    lower_quantile
  } else {
    upper_quantile
  }
  let hi_q = if lower_quantile < upper_quantile {
    upper_quantile
  } else {
    lower_quantile
  }
  // official ValueError for max_iterations < 1 → teaching clamp to 1
  let rounds = if max_iterations < 1 { 1 } else { max_iterations }
  let mut updated : Array[Bool] = Array::make(n, true)
  let mut inlier : Array[Bool] = Array::make(n, true)
  let mut transformed_final : Array[AtomCoordinate] = []
  let mut rmsd_final = 0.0
  let mut iterations = 0
  for _ in 0..<rounds {
    // the anchors superimposed this round are the previous inliers
    inlier = updated
    let subset1 : Array[AtomCoordinate] = []
    let subset2 : Array[AtomCoordinate] = []
    for i in 0..<n {
      if inlier[i] {
        subset1.push(atoms1[i])
        subset2.push(atoms2[i])
      }
    }
    // official: superimpose(fixed, mobile) applied to mobile — the teaching
    // superimpose(mobile, fixed) moves the first argument onto the second
    let (transformed, rmsd) = superimpose(subset1, subset2)
    transformed_final = transformed
    rmsd_final = rmsd
    iterations = iterations + 1
    // squared distances of the superimposed anchors (official
    // distance(...)² per anchor)
    let sq_dist = per_atom_deviations(transformed, subset2)
    let sorted = sq_dist.copy()
    sorted.sort()
    let upper_quantile_value = robust_linear_quantile(sorted, hi_q)
    let lower_quantile_value = robust_linear_quantile(sorted, lo_q)
    let ipr = upper_quantile_value - lower_quantile_value
    let threshold = upper_quantile_value + outlier_threshold * ipr
    // update the mask only for the atoms covered by this round's distances
    let new_updated = updated.copy()
    let mut pos = 0
    for i in 0..<n {
      if inlier[i] {
        new_updated[i] = sq_dist[pos] <= threshold
        pos = pos + 1
      }
    }
    updated = new_updated
    // no outliers anymore → early termination
    let mut all_inlier = true
    for v in updated {
      if !v {
        all_inlier = false
        break
      }
    }
    if all_inlier {
      break
    }
    // fewer than min_anchors anchors would be left → early termination
    let mut remaining = 0
    for v in updated {
      if v {
        remaining = remaining + 1
      }
    }
    if remaining < min_anchors {
      break
    }
  }
  let kept : Array[Int32] = []
  let removed : Array[Int32] = []
  for i in 0..<n {
    if inlier[i] {
      kept.push(i)
    } else {
      removed.push(i)
    }
  }
  RobustSuperimpositionResult::{
    transformed: transformed_final,
    rmsd: rmsd_final,
    kept_indices: kept,
    removed_indices: removed,
    n_iterations: iterations,
  }
}

///|
/// Superimpose homologs — official `superimpose_homologs` first matches
/// CA/P backbone anchors by pairwise sequence alignment (only positive
/// substitution-score pairs become anchors, with an all-backbone fallback)
/// and then runs the IPR-based iterative outlier removal. The teaching
/// version assumes the inputs are already residue-corresponding (equal
/// length) and delegates to `superimpose_without_outliers`.
pub fn superimpose_homologs(
  atoms1 : Array[AtomCoordinate],
  atoms2 : Array[AtomCoordinate],
  min_anchors~ : Int32 = 3,
  max_iterations~ : Int32 = 10,
  lower_quantile~ : Double = 0.25,
  upper_quantile~ : Double = 0.75,
  outlier_threshold~ : Double = 1.5,
) -> RobustSuperimpositionResult {
  superimpose_without_outliers(
    atoms1,
    atoms2,
    min_anchors~,
    max_iterations~,
    lower_quantile~,
    upper_quantile~,
    outlier_threshold~,
  )
}
