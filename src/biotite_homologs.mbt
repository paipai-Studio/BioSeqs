///|
/// Official-semantics port of `superimpose_homologs` (biotite/structure/
/// superimpose.py 301–424): anchor atoms are the CA of amino acids and the
/// P of nucleotides (official `_get_backbone_anchor_indices`), chains are
/// paired in order (official strict `chain_iter` zip), each chain pair is
/// aligned with the default substitution matrix (protein: BLOSUM62,
/// nucleotide: NUC4.4 as the teaching stand-in for the official "NUC"
/// matrix) and a linear gap penalty, only residue pairs with a positive
/// matrix score become anchors (official `score_matrix[codes] > 0`), and
/// the anchors are refined with the IPR-based iterative outlier removal.
///
/// Teaching deviations (documented at each site):
/// - Official raises ValueError for (i) too few backbone anchors, (ii) the
///   fallback with mismatched anchor counts and (iii) aligning peptides
///   with nucleic acids; the teaching port returns None for all three.
/// - Official `gap_penalty` accepts a single value (linear, default −10) or
///   an affine tuple; the teaching port supports the linear form only.
/// - The substitution matrix is fixed to the defaults (the official
///   parameter accepts any matrix); RNA letters are folded U→T for the
///   NUC4.4 alphabet lookup.
/// - Official returns a RigidTransformation; the teaching container carries
///   the transformed mobile anchor coordinates, the anchor RMSD and both
///   anchor index arrays (post-outlier-removal, official semantics).

///|
/// Result of homolog superimposition.
pub struct BiotiteHomologsResult {
  transformed : Array[AtomCoordinate]
  rmsd : Double
  fixed_anchor_indices : Array[Int32]
  mobile_anchor_indices : Array[Int32]
  n_iterations : Int32
}

///|
/// Transformed mobile anchor coordinates (official: the rigid
/// transformation applied to the mobile anchors).
pub fn BiotiteHomologsResult::get_transformed(
  self : BiotiteHomologsResult,
) -> Array[AtomCoordinate] {
  self.transformed
}

///|
/// RMSD over the surviving anchors.
pub fn BiotiteHomologsResult::get_rmsd(self : BiotiteHomologsResult) -> Double {
  self.rmsd
}

///|
/// Atom indices of the surviving anchors in the fixed structure (official
/// `fixed_anchor_indices`).
pub fn BiotiteHomologsResult::get_fixed_anchor_indices(
  self : BiotiteHomologsResult,
) -> Array[Int32] {
  self.fixed_anchor_indices
}

///|
/// Atom indices of the surviving anchors in the mobile structure (official
/// `mobile_anchor_indices`).
pub fn BiotiteHomologsResult::get_mobile_anchor_indices(
  self : BiotiteHomologsResult,
) -> Array[Int32] {
  self.mobile_anchor_indices
}

///|
/// Number of outlier-removal iterations performed.
pub fn BiotiteHomologsResult::get_n_iterations(
  self : BiotiteHomologsResult,
) -> Int32 {
  self.n_iterations
}

///|
/// Backbone anchor selection (official `_get_backbone_anchor_indices`):
/// one representative atom per amino acid (CA) and per nucleotide (P),
/// in atom order.
fn bh_backbone_anchor_indices(arr : AtomArray) -> Array[Int32] {
  let indices : Array[Int32] = []
  for i = 0; i < arr.len(); i = i + 1 {
    let name = to_uppercase(arr.names[i])
    let is_anchor = if is_amino_acid(arr.res_names[i]) {
      name == "CA"
    } else if bp_is_nucleotide(arr.res_names[i]) {
      name == "P"
    } else {
      false
    }
    if is_anchor {
      indices.push(i)
    }
  }
  indices
}

///|
/// One-letter code of an anchor residue (official `to_sequence` over the
/// anchor sub-array: amino acids via the CCD one-letter code, nucleotides
/// via the residue name's last character, e.g. DA→A, PSU→U).
fn bh_anchor_letter(res_name : String) -> String {
  let name = to_uppercase(res_name)
  if bp_is_nucleotide(name) {
    name[name.length() - 1:].to_owned()
  } else {
    let letter = one_letter_code(name)
    if letter == "" {
      "?"
    } else {
      letter
    }
  }
}

///|
/// Whether a chain's anchors are amino acids (first anchor's residue; the
/// official alphabet check operates per chain pair).
fn bh_chain_is_protein(
  arr : AtomArray,
  chain_anchor_atoms : Array[Int32],
) -> Bool {
  let first = chain_anchor_atoms[0]
  is_amino_acid(arr.res_names[first])
}

///|
/// Global Needleman–Wunsch alignment scored by a substitution matrix with
/// a linear gap penalty, returning the residue pairs (0-based positions)
/// whose matrix score is positive — the fusion of the official
/// `align_optimal` + `remove_gaps` + `get_codes` + `score > 0` chain.
/// With `terminal_penalty=false` (official default) end gaps are free:
/// boundary cells start at 0 and boundary-direction moves are unpenalized.
fn bh_align_positive_pairs(
  seq1 : String,
  seq2 : String,
  matrix : SubsMatrix,
  gap_penalty : Double,
  terminal_penalty : Bool,
) -> Array[(Int32, Int32)] {
  let n = seq1.length()
  let m = seq2.length()
  let dp : Array[Array[Double]] = Array(capacity=n + 1)
  let trace : Array[Array[Int32]] = Array(capacity=n + 1)
  for _i = 0; _i <= n; _i = _i + 1 {
    let drow : Array[Double] = Array::make(m + 1, 0.0)
    let trow : Array[Int32] = Array::make(m + 1, 0)
    dp.push(drow)
    trace.push(trow)
  }
  // boundary initialization: free end gaps (official terminal_penalty
  // default False) start at 0, penalized ends accumulate the linear gap
  for i = 1; i <= n; i = i + 1 {
    dp[i][0] = if terminal_penalty { gap_penalty * i.to_double() } else { 0.0 }
    trace[i][0] = 2
  }
  for j = 1; j <= m; j = j + 1 {
    dp[0][j] = if terminal_penalty { gap_penalty * j.to_double() } else { 0.0 }
    trace[0][j] = 1
  }
  for i = 1; i <= n; i = i + 1 {
    for j = 1; j <= m; j = j + 1 {
      let c1 = seq1.unsafe_get(i - 1).unsafe_to_char().to_string()
      let c2 = seq2.unsafe_get(j - 1).unsafe_to_char().to_string()
      let diag = dp[i - 1][j - 1] + matrix.get_score(c1, c2)
      let up = dp[i - 1][j] + gap_penalty
      let left = dp[i][j - 1] + gap_penalty
      if diag >= up && diag >= left {
        dp[i][j] = diag
        trace[i][j] = 0
      } else if up >= left {
        dp[i][j] = up
        trace[i][j] = 2
      } else {
        dp[i][j] = left
        trace[i][j] = 1
      }
    }
  }
  // traceback collecting positive-score residue pairs
  let pairs_rev : Array[(Int32, Int32)] = []
  let mut i = n
  let mut j = m
  while i > 0 || j > 0 {
    if i > 0 && j > 0 && trace[i][j] == 0 {
      let c1 = seq1.unsafe_get(i - 1).unsafe_to_char().to_string()
      let c2 = seq2.unsafe_get(j - 1).unsafe_to_char().to_string()
      if matrix.get_score(c1, c2) > 0.0 {
        pairs_rev.push((i - 1, j - 1))
      }
      i = i - 1
      j = j - 1
    } else if (j == 0 && i > 0) || (i > 0 && trace[i][j] == 2) {
      i = i - 1
    } else {
      j = j - 1
    }
  }
  let pairs : Array[(Int32, Int32)] = []
  for k = pairs_rev.length() - 1; k >= 0; k = k - 1 {
    pairs.push(pairs_rev[k])
  }
  pairs
}

///|
/// Fold a sequence letter into the nucleotide matrix alphabet (U≡T for the
/// NUC4.4 alphabet lookup).
fn bh_matrix_letter(letter : String, protein : Bool) -> String {
  if protein {
    letter
  } else if letter == "U" {
    "T"
  } else {
    letter
  }
}

///|
/// Anchor pair matching over chain pairs (official `_find_matching_anchors`):
/// chains are paired by first-appearance order (official strict zip), each
/// chain pair is scored with its own default matrix (the chains may have
/// different molecule types) and only positive-score residue pairs across
/// all chains become anchors. None when the chain counts differ (official
/// strict-zip error) or a peptide is aligned with a nucleotide chain
/// (official ValueError).
fn bh_find_matching_anchor_pairs(
  fixed : AtomArray,
  mobile : AtomArray,
  anchors_f : Array[Int32],
  anchors_m : Array[Int32],
  gap_penalty : Double,
  terminal_penalty : Bool,
) -> Array[(Int32, Int32)]? {
  // chain groups in first-appearance order: chain id → anchor positions
  // within the backbone index arrays
  let chain_ids_f : Array[Char] = []
  let chain_pos_f : Array[Array[Int32]] = []
  for k = 0; k < anchors_f.length(); k = k + 1 {
    let cid = fixed.chain_ids[anchors_f[k]]
    if chain_ids_f.length() == 0 || chain_ids_f[chain_ids_f.length() - 1] != cid {
      chain_ids_f.push(cid)
      chain_pos_f.push([])
    }
    chain_pos_f[chain_pos_f.length() - 1].push(k)
  }
  let chain_ids_m : Array[Char] = []
  let chain_pos_m : Array[Array[Int32]] = []
  for k = 0; k < anchors_m.length(); k = k + 1 {
    let cid = mobile.chain_ids[anchors_m[k]]
    if chain_ids_m.length() == 0 || chain_ids_m[chain_ids_m.length() - 1] != cid {
      chain_ids_m.push(cid)
      chain_pos_m.push([])
    }
    chain_pos_m[chain_pos_m.length() - 1].push(k)
  }
  if chain_ids_f.length() != chain_ids_m.length() {
    // official strict zip raises on unequal chain counts
    return None
  }
  let all_pairs : Array[(Int32, Int32)] = []
  for c = 0; c < chain_ids_f.length(); c = c + 1 {
    let pos_f = chain_pos_f[c]
    let pos_m = chain_pos_m[c]
    let protein_f = bh_chain_is_protein(
      fixed,
      pos_f.map(fn(k) { anchors_f[k] }),
    )
    let protein_m = bh_chain_is_protein(
      mobile,
      pos_m.map(fn(k) { anchors_m[k] }),
    )
    if protein_f != protein_m {
      // official ValueError: cannot superimpose peptides with nucleic acids
      return None
    }
    let mut seq_f = ""
    let mut seq_m = ""
    for k in pos_f {
      let letter = bh_anchor_letter(fixed.res_names[anchors_f[k]])
      seq_f = seq_f + bh_matrix_letter(letter, protein_f)
    }
    for k in pos_m {
      let letter = bh_anchor_letter(mobile.res_names[anchors_m[k]])
      seq_m = seq_m + bh_matrix_letter(letter, protein_m)
    }
    let matrix = if protein_f {
      subs_blosum62_matrix()
    } else {
      subs_nuc44_matrix()
    }
    // chain-local anchor positions → global backbone array positions
    let local_pairs = bh_align_positive_pairs(
      seq_f, seq_m, matrix, gap_penalty, terminal_penalty,
    )
    for p in local_pairs {
      all_pairs.push((pos_f[p.0], pos_m[p.1]))
    }
  }
  Some(all_pairs)
}

///|
/// Superimpose a protein or nucleotide structure onto another one,
/// considering sequence differences and conformational outliers (official
/// `superimpose_homologs`): corresponding residues are found by matrix-
/// scored pairwise alignment of the backbone anchor sequences (only
/// positive-score pairs anchor the superimposition), then the anchors are
/// iteratively superimposed while IPR-based conformational outliers are
/// removed. Returns None for the official ValueError paths (too few
/// backbone anchors, fallback with mismatched anchor counts, peptide×
/// nucleic acid chains or unequal chain counts).
pub fn AtomArray::biotite_superimpose_homologs(
  self : AtomArray,
  fixed : AtomArray,
  gap_penalty~ : Double = -10.0,
  min_anchors~ : Int32 = 3,
  terminal_penalty~ : Bool = false,
  max_iterations~ : Int32 = 10,
  lower_quantile~ : Double = 0.25,
  upper_quantile~ : Double = 0.75,
  outlier_threshold~ : Double = 1.5,
) -> BiotiteHomologsResult? {
  let anchors_f = bh_backbone_anchor_indices(fixed)
  let anchors_m = bh_backbone_anchor_indices(self)
  // official ValueError: too few backbone atoms for the required anchors
  if anchors_f.length() < min_anchors || anchors_m.length() < min_anchors {
    return None
  }
  let matched = bh_find_matching_anchor_pairs(
    fixed, self, anchors_f, anchors_m, gap_penalty, terminal_penalty,
  )
  let anchor_pairs = match matched {
    Some(pairs) => pairs
    None => return None
  }
  // official fallback: match all backbone anchors when alignment yields too
  // few anchors — the counts must match exactly
  let pairs = if anchor_pairs.length() < min_anchors {
    if anchors_f.length() != anchors_m.length() {
      return None
    }
    let fallback : Array[(Int32, Int32)] = []
    for i = 0; i < anchors_f.length(); i = i + 1 {
      fallback.push((i, i))
    }
    fallback
  } else {
    anchor_pairs
  }
  // map backbone array positions to atom indices and coordinates
  let fixed_sel : Array[Int32] = []
  let mobile_sel : Array[Int32] = []
  for p in pairs {
    fixed_sel.push(anchors_f[p.0])
    mobile_sel.push(anchors_m[p.1])
  }
  let coords_f : Array[AtomCoordinate] = []
  let coords_m : Array[AtomCoordinate] = []
  for idx in fixed_sel {
    let c = fixed.coords[idx]
    coords_f.push(AtomCoordinate::new(c.x, c.y, c.z))
  }
  for idx in mobile_sel {
    let c = self.coords[idx]
    coords_m.push(AtomCoordinate::new(c.x, c.y, c.z))
  }
  // official: superimpose_without_outliers(fixed_anchors, mobile_anchors) —
  // the mobile anchors are superimposed onto the fixed ones
  let result = superimpose_without_outliers(
    coords_m,
    coords_f,
    min_anchors~,
    max_iterations~,
    lower_quantile~,
    upper_quantile~,
    outlier_threshold~,
  )
  // official: anchor indices shrink by the surviving outlier anchors
  let kept = result.get_kept_indices()
  let fixed_out : Array[Int32] = []
  let mobile_out : Array[Int32] = []
  for k in kept {
    fixed_out.push(fixed_sel[k])
    mobile_out.push(mobile_sel[k])
  }
  Some({
    transformed: result.get_transformed(),
    rmsd: result.get_rmsd(),
    fixed_anchor_indices: fixed_out,
    mobile_anchor_indices: mobile_out,
    n_iterations: result.get_n_iterations(),
  })
}
