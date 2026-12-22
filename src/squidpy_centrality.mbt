///|
/// Squidpy centrality scores (`sq.gr.centrality_scores` alignment).
///
/// Official semantics (squidpy `gr/_ppatterns.py` + networkx): centrality
/// scores are computed per cell on the spatial neighborhood graph and then
/// averaged per cluster. The scores are networkx's:
///
/// - `degree_centrality`: deg(i) / (n - 1)
/// - `closeness_centrality`: (|C|-1) / sum of shortest-path distances to
///   all reachable nodes, scaled by the Wasserman-Faust factor
///   (|C|-1)/(N-1), i.e. the default `wf_improved=True` behavior
/// - `betweenness_centrality`: Brandes accumulation, standardized for an
///   undirected graph by 1/((N-1)(N-2)) (unnormalized when N < 3)
/// - `clustering`: fraction of neighbor pairs that are adjacent
///
/// Teaching port: pure functions on an adjacency (neighbor index lists).

///|
/// Degree centrality of every node: deg(i) / (n-1), as networkx
/// `degree_centrality` on an undirected graph (self-loops count as one
/// neighbor here; the official squidpy graphs have no self-loops unless
/// `set_diag`).
pub fn sq_gr_degree_centrality(
  adjacency : Array[Array[Int32]],
) -> Array[Double] {
  let n = adjacency.length()
  let out = []
  let denom = if n > 1 { (n - 1).to_double() } else { 1.0 }
  for i in 0..<n {
    out.push(adjacency[i].length().to_double() / denom)
  }
  out
}

///|
/// Clustering coefficient per node (networkx `clustering` on an undirected
/// graph): closed triples / all triples centered at the node.
pub fn sq_gr_clustering_coefficient(
  adjacency : Array[Array[Int32]],
) -> Array[Double] {
  let n = adjacency.length()
  let in_adj = fn(a : Int32, b : Int32) -> Bool {
    let nbrs = adjacency[a]
    let mut found = false
    for v in nbrs {
      if v == b {
        found = true
        break
      }
    }
    found
  }
  let out = []
  for i in 0..<n {
    let nbrs = adjacency[i]
    let deg = nbrs.length()
    if deg < 2 {
      out.push(0.0)
      continue
    }
    let mut closed = 0
    for a in 0..<deg {
      for b in (a + 1)..<deg {
        if in_adj(nbrs[a], nbrs[b]) {
          closed += 1
        }
      }
    }
    let possible = deg * (deg - 1) / 2
    out.push(closed.to_double() / possible.to_double())
  }
  out
}

///|
/// BFS shortest-path distances from `src` (inf for unreachable).
fn sq_bfs_dists(adjacency : Array[Array[Int32]], src : Int32) -> Array[Double] {
  let n = adjacency.length()
  let dist = Array::make(n, -1)
  dist[src] = 0
  let queue : Array[Int32] = [src]
  let mut head = 0
  while head < queue.length() {
    let u = queue[head]
    head += 1
    for v in adjacency[u] {
      if dist[v] == -1 {
        dist[v] = dist[u] + 1
        queue.push(v)
      }
    }
  }
  let out = []
  for i in 0..<n {
    if dist[i] == -1 {
      out.push(1.0e300)
    } else {
      out.push(dist[i].to_double())
    }
  }
  out
}

///|
/// Closeness centrality per node with the Wasserman-Faust improved scaling
/// (networkx default `wf_improved=True`): for node v with reachable
/// component size r > 1,
/// `closeness = (r-1)/(sum of distances to the reachable nodes) * (r-1)/(N-1)`.
pub fn sq_gr_closeness_centrality(
  adjacency : Array[Array[Int32]],
) -> Array[Double] {
  let n = adjacency.length()
  let out = []
  for i in 0..<n {
    let dists = sq_bfs_dists(adjacency, i)
    let mut sum = 0.0
    let mut reachable = 0
    for j in 0..<n {
      if dists[j] < 1.0e300 {
        sum += dists[j]
        reachable += 1
      }
    }
    if reachable <= 1 || sum <= 0.0 {
      out.push(0.0)
    } else {
      let closeness = (reachable - 1).to_double() / sum
      if n > 1 {
        out.push(closeness * (reachable - 1).to_double() / (n - 1).to_double())
      } else {
        out.push(closeness)
      }
    }
  }
  out
}

///|
/// Betweenness centrality per node (Brandes' algorithm, unweighted BFS,
/// undirected graph). Standardized by 1/((n-1)(n-2)) for n >= 3, matching
/// networkx `betweenness_centrality` (`normalized=True`) semantics.
pub fn sq_gr_betweenness_centrality(
  adjacency : Array[Array[Int32]],
) -> Array[Double] {
  let n = adjacency.length()
  let bet = Array::make(n, 0.0)
  for s in 0..<n {
    // Brandes: BFS with path counts and dependency accumulation
    let sigma = Array::make(n, 0.0)
    let dist = Array::make(n, -1)
    let delta = Array::make(n, 0.0)
    let stack : Array[Int32] = []
    let queue : Array[Int32] = [s]
    let preds : Array[Array[Int32]] = []
    for _i in 0..<n {
      preds.push([])
    }
    sigma[s] = 1.0
    dist[s] = 0
    let mut head = 0
    while head < queue.length() {
      let v = queue[head]
      head += 1
      stack.push(v)
      for w in adjacency[v] {
        if dist[w] == -1 {
          dist[w] = dist[v] + 1
          queue.push(w)
        }
        if dist[w] == dist[v] + 1 {
          sigma[w] += sigma[v]
          preds[w].push(v)
        }
      }
    }
    while stack.length() > 0 {
      let w = stack[stack.length() - 1]
      let _ = stack.pop()
      for v in preds[w] {
        delta[v] += sigma[v] / sigma[w] * (1.0 + delta[w])
      }
      if w != s {
        bet[w] += delta[w]
      }
    }
  }
  // undirected standardization: each pair counted twice
  let mut scale = 1.0
  if n > 2 {
    scale = 1.0 / ((n - 1) * (n - 2)).to_double()
  } else {
    scale = 1.0
  }
  let out = []
  for i in 0..<n {
    out.push(bet[i] * scale)
  }
  out
}

///|
/// Centrality scores averaged per cluster, as `sq.gr.centrality_scores`:
/// for each cluster label, the mean of each centrality score over the cells
/// with that label. Returns a map from cluster label to
/// (degree, closeness, betweenness, clustering) means.
pub fn sq_gr_centrality_scores(
  adjacency : Array[Array[Int32]],
  cluster_labels : Array[String],
) -> Map[String, (Double, Double, Double, Double)] {
  let degree = sq_gr_degree_centrality(adjacency)
  let closeness = sq_gr_closeness_centrality(adjacency)
  let betweenness = sq_gr_betweenness_centrality(adjacency)
  let clustering = sq_gr_clustering_coefficient(adjacency)
  let sums : Map[String, (Double, Double, Double, Double, Int32)] = Map(
    [],
    capacity=4,
  )
  let n = adjacency.length()
  for i in 0..<n {
    let lab = cluster_labels[i]
    let cur = sums.get(lab)
    match cur {
      Some(t) =>
        sums[lab] = (
          t.0 + degree[i],
          t.1 + closeness[i],
          t.2 + betweenness[i],
          t.3 + clustering[i],
          t.4 + 1,
        )
      None =>
        sums[lab] = (degree[i], closeness[i], betweenness[i], clustering[i], 1)
    }
  }
  let out : Map[String, (Double, Double, Double, Double)] = Map([], capacity=4)
  for entry in sums {
    let lab = entry.0
    let t = entry.1
    let m = t.4.to_double()
    out[lab] = (t.0 / m, t.1 / m, t.2 / m, t.3 / m)
  }
  out
}
