///|
/// NetworkX graph algorithms alignment (`networkx.algorithms`, teaching
/// port over dense adjacency structures).
///
/// Official semantics (NetworkX 3.7 doc-level alignment):
/// - `pagerank(G, alpha=0.85, max_iter=100, tol=1e-06)`: power iteration
///   on the Google matrix; undirected graphs are treated as directed with
///   two edges per undirected edge (the caller passes an adjacency list
///   already in that form); dangling nodes (zero out-degree) distribute
///   their mass according to the personalization vector (uniform by
///   default); iteration stops when the L1 change is below `n * tol`
///   (official note), otherwise returns None (official raises
///   PowerIterationFailedConvergence).
/// - `hits`: authority/hub scores by power iteration with L2
///   normalization per step (official `hits`, `max_iter=100`,
///   `tol=1e-06`).
/// - label propagation communities: async majority update with a
///   deterministic LCG order (official `asyn_lpa_communities` semantics;
///   MoonBit has no numpy RNG — teaching port pins a seeded order).
/// - modularity of a partition: the standard Newman
///   `Q = sum_c [e_c/a] - ...` formula `Q = (1/2m) sum_ij [A_ij - k_i
///   k_j / 2m] delta(c_i, c_j)`.
/// - `topological_sort` (Kahn), `has_cycle`, `is_bipartite` (2-coloring
///   BFS) follow the official semantics.

///|
/// PageRank over a directed adjacency list (official `nx.pagerank`
/// semantics). `adjacency[i]` lists the out-neighbors of node i.
/// `personalization` defaults to uniform when empty. Returns the rank
/// vector summing to 1, or None on non-convergence / empty input.
pub fn nx_pagerank(
  adjacency : Array[Array[Int32]],
  alpha~ : Double = 0.85,
  max_iter~ : Int32 = 100,
  tol~ : Double = 1.0e-6,
  personalization~ : Array[Double] = [],
) -> Array[Double]? {
  let n = adjacency.length()
  if n == 0 {
    return None
  }
  // personalization vector p (uniform by default, official semantics)
  let p = Array::make(n, 0.0)
  if personalization.length() == n {
    let mut s = 0.0
    for v in personalization {
      s += v
    }
    if s <= 0.0 {
      return None
    }
    for i in 0..<n {
      p[i] = personalization[i] / s
    }
  } else {
    for i in 0..<n {
      p[i] = 1.0 / n.to_double()
    }
  }
  // out-degree for transition probabilities
  let outdeg = Array::make(n, 0)
  for i in 0..<n {
    outdeg[i] = adjacency[i].length()
  }
  // power iteration
  let x = Array::make(n, 1.0 / n.to_double())
  let threshold = n.to_double() * tol
  for _it in 0..<max_iter {
    // dangling mass distributed by personalization
    let mut dm = 0.0
    for i in 0..<n {
      if outdeg[i] == 0 {
        dm += x[i]
      }
    }
    let nxt = Array::make(n, 0.0)
    for j in 0..<n {
      // contributions from in-neighbors i -> j
      for i in 0..<n {
        for v in adjacency[i] {
          if v == j {
            nxt[j] += x[i] / outdeg[i].to_double()
          }
        }
      }
    }
    for j in 0..<n {
      nxt[j] = alpha * (nxt[j] + dm * p[j]) + (1.0 - alpha) * p[j]
    }
    // L1 change
    let mut diff = 0.0
    let mut norm = 0.0
    for j in 0..<n {
      let d = nxt[j] - x[j]
      diff += if d >= 0.0 { d } else { -d }
      norm += nxt[j]
    }
    for j in 0..<n {
      x[j] = nxt[j] / (if norm > 0.0 { norm } else { 1.0 })
    }
    if diff < threshold {
      return Some(x)
    }
  }
  None
}

///|
/// HITS authority/hub scores (official `nx.hits` semantics): alternating
/// power iteration with L2 normalization per step; a directed adjacency
/// list is expected. Returns (authority, hub) or None on non-convergence.
pub fn nx_hits(
  adjacency : Array[Array[Int32]],
  max_iter~ : Int32 = 100,
  tol~ : Double = 1.0e-6,
) -> (Array[Double], Array[Double])? {
  let n = adjacency.length()
  if n == 0 {
    return None
  }
  let mut auth = Array::make(n, 1.0)
  let mut hub = Array::make(n, 1.0)
  for _it in 0..<max_iter {
    // authority: sum of hubs of in-neighbors
    let a_new = Array::make(n, 0.0)
    for i in 0..<n {
      for v in adjacency[i] {
        a_new[v] += hub[i]
      }
    }
    // L2 normalize
    let mut s2 = 0.0
    for v in a_new {
      s2 += v * v
    }
    let na = @math.pow(s2, 0.5)
    if na <= 0.0 {
      return None
    }
    for j in 0..<n {
      a_new[j] = a_new[j] / na
    }
    // hub: sum of authorities of out-neighbors
    let h_new = Array::make(n, 0.0)
    for i in 0..<n {
      let mut s = 0.0
      for v in adjacency[i] {
        s += a_new[v]
      }
      h_new[i] = s
    }
    s2 = 0.0
    for v in h_new {
      s2 += v * v
    }
    let nh = @math.pow(s2, 0.5)
    if nh <= 0.0 {
      return None
    }
    for i in 0..<n {
      h_new[i] = h_new[i] / nh
    }
    // convergence
    let mut diff = 0.0
    for j in 0..<n {
      let da = a_new[j] - auth[j]
      let dh = h_new[j] - hub[j]
      diff += (if da >= 0.0 { da } else { -da }) +
        (if dh >= 0.0 { dh } else { -dh })
    }
    auth = a_new
    hub = h_new
    if diff < n.to_double() * tol {
      return Some((auth, hub))
    }
  }
  None
}

///|
/// Newman modularity of a partition (official
/// `nx.community.modularity`): `Q = (1/2m) sum_ij [A_ij - k_i k_j/2m]
/// delta(c_i, c_j)` over a symmetric 0/1 adjacency.
pub fn nx_modularity(
  adjacency : Array[Array[Int32]],
  partition : Array[Int32],
) -> Double? {
  let n = adjacency.length()
  if n == 0 || partition.length() != n {
    return None
  }
  let mut m2 = 0
  let ksum = Array::make(n, 0)
  for i in 0..<n {
    for j in 0..<n {
      if adjacency[i][j] == 1 {
        m2 += 1
        ksum[i] += 1
      }
    }
  }
  if m2 == 0 {
    return None
  }
  let m = (m2 / 2).to_double()
  let mut q = 0.0
  // the Newman formula sums over ALL ordered pairs inside each community
  // (including non-edges, which carry the degree penalty)
  for i in 0..<n {
    for j in 0..<n {
      if partition[i] == partition[j] {
        q += adjacency[i][j].to_double() -
          ksum[i].to_double() * ksum[j].to_double() / (2.0 * m)
      }
    }
  }
  Some(q / (2.0 * m))
}

///|
/// Asynchronous label propagation communities (official
/// `asyn_lpa_communities`, teaching port with a deterministic LCG node
/// order and a fixed iteration cap): each node adopts the majority label
/// of its neighbors (ties keep the current label). Returns the per-node
/// community labels, or None for an empty graph.
pub fn nx_label_propagation(
  adjacency : Array[Array[Int32]],
  max_iter~ : Int32 = 20,
  seed~ : UInt64 = 42,
) -> Array[Int32]? {
  let n = adjacency.length()
  if n == 0 {
    return None
  }
  let labels = Array::make(n, 0)
  for i in 0..<n {
    labels[i] = i
  }
  let mut s : UInt64 = seed
  for _it in 0..<max_iter {
    // random node order (LCG Fisher-Yates)
    let order : Array[Int32] = []
    for i in 0..<n {
      order.push(i)
    }
    for i in 1..<n {
      s = s * 6364136223846793005UL + 1442695040888963407UL
      let j = (s >> 33).to_int() % (i + 1)
      if j >= 0 && j <= i {
        let tmp = order[i]
        order[i] = order[j]
        order[j] = tmp
      }
    }
    let mut changed = false
    for t in 0..<n {
      let u = order[t]
      let nbrs = adjacency[u]
      if nbrs.length() == 0 {
        continue
      }
      // majority label among neighbors; ties are broken by a
      // deterministic LCG draw among the tied labels (the official async
      // LPA breaks ties randomly; the teaching port pins the randomness)
      let counts : Map[Int32, Int32] = Map([], capacity=4)
      for v in nbrs {
        match counts.get(labels[v]) {
          Some(c) => counts[labels[v]] = c + 1
          None => counts[labels[v]] = 1
        }
      }
      let mut best_lab = labels[u]
      let mut best_cnt = 0
      let tied : Array[Int32] = []
      for entry in counts {
        let lab = entry.0
        let c = entry.1
        if c > best_cnt {
          best_cnt = c
          best_lab = lab
        }
      }
      for entry in counts {
        if entry.1 == best_cnt && entry.0 != best_lab {
          tied.push(entry.0)
        }
      }
      if tied.length() > 0 {
        // include the current best among the tied set and draw
        let all = []
        for t in tied {
          all.push(t)
        }
        all.push(best_lab)
        s = s * 6364136223846793005UL + 1442695040888963407UL
        let pick = ((s >> 33).to_int() % all.length() + all.length()) %
          all.length()
        best_lab = all[pick]
      }
      if best_lab != labels[u] {
        labels[u] = best_lab
        changed = true
      }
    }
    if !changed {
      break
    }
  }
  Some(labels)
}

///|
/// Topological sort by Kahn's algorithm (official `nx.topological_sort`).
/// Returns None when the digraph contains a cycle (official raises
/// NetworkXUnfeasible).
pub fn nx_topological_sort(adjacency : Array[Array[Int32]]) -> Array[Int32]? {
  let n = adjacency.length()
  if n == 0 {
    return None
  }
  let indeg = Array::make(n, 0)
  for i in 0..<n {
    for v in adjacency[i] {
      indeg[v] += 1
    }
  }
  let queue : Array[Int32] = []
  for i in 0..<n {
    if indeg[i] == 0 {
      queue.push(i)
    }
  }
  let out : Array[Int32] = []
  let mut head = 0
  while head < queue.length() {
    let u = queue[head]
    head += 1
    out.push(u)
    for v in adjacency[u] {
      indeg[v] -= 1
      if indeg[v] == 0 {
        queue.push(v)
      }
    }
  }
  if out.length() != n {
    return None
  }
  Some(out)
}

///|
/// Cycle detection on a directed graph (official `nx.find_cycle` data
/// layer): true when the digraph has at least one directed cycle.
pub fn nx_has_cycle(adjacency : Array[Array[Int32]]) -> Bool {
  match nx_topological_sort(adjacency) {
    Some(_) => false
    None => adjacency.length() > 0
  }
}

///|
/// Bipartite check by BFS 2-coloring (official `nx.is_bipartite`): an
/// undirected graph (symmetric adjacency) is bipartite iff 2-colorable.
pub fn nx_is_bipartite(adjacency : Array[Array[Int32]]) -> Bool {
  let n = adjacency.length()
  if n == 0 {
    return true
  }
  let color = Array::make(n, -1)
  for start in 0..<n {
    if color[start] != -1 {
      continue
    }
    color[start] = 0
    let queue : Array[Int32] = [start]
    let mut head = 0
    while head < queue.length() {
      let u = queue[head]
      head += 1
      for v in adjacency[u] {
        if color[v] == -1 {
          color[v] = 1 - color[u]
          queue.push(v)
        } else if color[v] == color[u] {
          return false
        }
      }
    }
  }
  true
}
