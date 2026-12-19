///|
/// Squidpy neighborhood enrichment and interaction matrix
/// (`sq.gr.interaction_matrix`, `sq.gr.nhood_enrichment` alignment).
///
/// Official semantics (squidpy `gr/_nhood.py`):
///
/// - interaction matrix: for the categorical `cluster_key`, count ordered
///   cell pairs (i, j) that are neighbors in the adjacency graph with
///   label_i = x and label_j = y. Symmetric adjacency yields a symmetric
///   matrix (count_matrix with `symmetrize` semantics).
/// - neighborhood enrichment: permutation test. The labels are permuted
///   `n_perms` times, the count matrix is recomputed, and the z-score
///   z[i, j] = (count[i, j] - mean_perm[i, j]) / std_perm[i, j] is returned
///   together with the observed counts (default `n_perms=1000`,
///   `seed=42`).
///
/// Teaching port: pure functions over an adjacency list and label vector
/// with a deterministic LCG permutation stream (MoonBit has no numpy RNG;
/// the observable z-score semantics match for the same permutation set).

///|
fn sq_label_codes(labels : Array[String]) -> (Array[Int32], Array[String]) {
  let codes : Map[String, Int32] = Map([], capacity=4)
  let classes : Array[String] = []
  let out = []
  for lab in labels {
    match codes.get(lab) {
      Some(c) => out.push(c)
      None => {
        let c = classes.length()
        codes[lab] = c
        classes.push(lab)
        out.push(c)
      }
    }
  }
  (out, classes)
}

///|
/// Count matrix over neighbor pairs: entry (x, y) counts ordered neighbor
/// pairs (i, j) with label_i = x, label_j = y. For a symmetric adjacency
/// (no self loops) this matches the official `count_matrix` (symmetrize
/// semantics); a diagonal self-loop pair (i, i) also contributes.
pub fn sq_gr_interaction_matrix(
  adjacency : Array[Array[Int32]],
  cluster_labels : Array[String],
) -> (Array[Array[Double]], Array[String]) {
  let (codes, classes) = sq_label_codes(cluster_labels)
  let k = classes.length()
  let counts = sq_mat(k, k, 0.0)
  let n = adjacency.length()
  for i in 0..<n {
    for j in adjacency[i] {
      counts[codes[i]][codes[j]] += 1.0
    }
  }
  (counts, classes)
}

///|
/// Deterministic LCG permutation of 0..n-1 (seeded), teaching-level
/// replacement for numpy's `permutation` under a fixed seed.
fn sq_permute(n : Int32, seed : UInt64) -> Array[Int32] {
  let idx : Array[Int32] = []
  for i in 0..<n {
    idx.push(i)
  }
  let mut s : UInt64 = seed
  // Fisher-Yates with an LCG (Numerical Recipes constants)
  for i in 1..<n {
    s = s * 6364136223846793005UL + 1442695040888963407UL
    let j = (s >> 33).to_int() % (i + 1)
    if j >= 0 && j <= i {
      let tmp = idx[i]
      idx[i] = idx[j]
      idx[j] = tmp
    }
  }
  idx
}

///|
/// Neighborhood enrichment permutation test (official `nhood_enrichment`
/// semantics): observed count matrix plus z-scores from `n_perms` random
/// permutations of the labels. Deterministic seeding keeps the teaching
/// port testable (official default seed is 42). Returns `None` for a label
/// vector of mismatched length or fewer than two distinct labels.
pub fn sq_gr_nhood_enrichment(
  adjacency : Array[Array[Int32]],
  cluster_labels : Array[String],
  n_perms~ : Int32 = 1000,
  seed~ : UInt64 = 42,
) -> (Array[Array[Double]], Array[Array[Double]], Array[String])? {
  if adjacency.length() != cluster_labels.length() {
    return None
  }
  let (codes, classes) = sq_label_codes(cluster_labels)
  let k = classes.length()
  if k < 2 {
    return None
  }
  let (counts, _classes) = sq_gr_interaction_matrix(adjacency, cluster_labels)
  let n = adjacency.length()
  // permutation sums for mean/std: permute the label assignment over the
  // cells, then map through the label codes
  let sum = sq_mat(k, k, 0.0)
  let sum2 = sq_mat(k, k, 0.0)
  for _p in 0..<n_perms {
    let perm = sq_permute(n, seed + _p.to_uint64())
    for i in 0..<n {
      for j in adjacency[i] {
        let a = codes[perm[i]]
        let b = codes[perm[j]]
        sum[a][b] += 1.0
        sum2[a][b] += 1.0
      }
    }
  }
  let zscore = sq_mat(k, k, 0.0)
  let mp = n_perms.to_double()
  for a in 0..<k {
    for b in 0..<k {
      let mean = sum[a][b] / mp
      let variance = sum2[a][b] / mp - mean * mean
      let sd = if variance > 0.0 { @math.pow(variance, 0.5) } else { 0.0 }
      zscore[a][b] = if sd > 0.0 { (counts[a][b] - mean) / sd } else { 0.0 }
    }
  }
  Some((counts, zscore, classes))
}
