///|
/// NetworkX flow and matching alignment (`networkx.algorithms.flow`,
/// `networkx.algorithms.bipartite`, teaching port).
///
/// Official semantics:
/// - `nx.maximum_flow` with the default `flow_func=shortest_augmenting`
///   has the same value as Edmonds-Karp (BFS augmenting paths over
///   residual capacities); this port returns (max flow value, residual
///   matrix) from which the official `minimum_cut` source-side node set
///   is recovered by a BFS over positive residuals (official
///   `minimum_cut` semantics: the source side of the residual graph).
/// - bipartite maximum matching: the teaching port implements the
///   standard augmenting-path (Kuhn's) algorithm — same optimum value as
///   the official `maximum_matching` (Hopcroft-Karp matches the value,
///   differing only in asymptotics).

///|
/// Maximum flow by Edmonds-Karp (BFS augmenting paths). `capacity[i][j]`
/// is the directed capacity matrix. Returns (flow value, residual
/// matrix) or None for an invalid source/sink.
pub fn nx_max_flow(
  capacity : Array[Array[Double]],
  source : Int32,
  sink : Int32,
) -> (Double, Array[Array[Double]])? {
  let n = capacity.length()
  if n == 0 ||
    source < 0 ||
    source >= n ||
    sink < 0 ||
    sink >= n ||
    source == sink {
    return None
  }
  let residual = sq_mat(n, n, 0.0)
  for i in 0..<n {
    for j in 0..<n {
      residual[i][j] = capacity[i][j]
    }
  }
  let mut flow = 0.0
  for _aug in 0..<(n * n + 8) {
    // BFS shortest augmenting path
    let parent = Array::make(n, -1)
    parent[source] = source
    let queue : Array[Int32] = [source]
    let mut head = 0
    while head < queue.length() && parent[sink] == -1 {
      let u = queue[head]
      head += 1
      for v in 0..<n {
        if parent[v] == -1 && residual[u][v] > 1.0e-12 {
          parent[v] = u
          queue.push(v)
        }
      }
    }
    if parent[sink] == -1 {
      break
    }
    // bottleneck
    let mut bottleneck = 1.0e300
    let mut v = sink
    while v != source {
      let u = parent[v]
      if residual[u][v] < bottleneck {
        bottleneck = residual[u][v]
      }
      v = u
    }
    // augment
    v = sink
    while v != source {
      let u = parent[v]
      residual[u][v] -= bottleneck
      residual[v][u] += bottleneck
      v = u
    }
    flow += bottleneck
  }
  Some((flow, residual))
}

///|
/// Minimum cut source-side node set (official `nx.minimum_cut` data
/// layer): BFS from `source` over positive residuals of a converged max
/// flow. Returns the set of nodes reachable from the source (the source
/// side of the cut).
pub fn nx_min_cut_source_set(
  residual : Array[Array[Double]],
  source : Int32,
) -> Array[Int32]? {
  let n = residual.length()
  if n == 0 || source < 0 || source >= n {
    return None
  }
  let visited = Array::make(n, false)
  visited[source] = true
  let queue : Array[Int32] = [source]
  let mut head = 0
  while head < queue.length() {
    let u = queue[head]
    head += 1
    for v in 0..<n {
      if !visited[v] && residual[u][v] > 1.0e-12 {
        visited[v] = true
        queue.push(v)
      }
    }
  }
  let out = []
  for i in 0..<n {
    if visited[i] {
      out.push(i)
    }
  }
  Some(out)
}

///|
/// Kuhn DFS augmenting-path search (recursive helper; MoonBit closures
/// cannot self-reference, so this is a top-level function).
fn nx_kuhn_try(
  u : Int32,
  adjacency : Array[Array[Int32]],
  match_right : Array[Int32],
  visited : Array[Bool],
) -> Bool {
  for v in adjacency[u] {
    if !visited[v] {
      visited[v] = true
      if match_right[v] == -1 ||
        nx_kuhn_try(match_right[v], adjacency, match_right, visited) {
        match_right[v] = u
        return true
      }
    }
  }
  false
}

///|
/// Maximum bipartite matching by Kuhn's augmenting paths (official
/// `maximum_matching` value). `adjacency[u]` lists the right-side nodes
/// matched-able from left-side node u. Returns the matching size, or
/// None when there are no left nodes.
pub fn nx_bipartite_max_matching(
  adjacency : Array[Array[Int32]],
  n_right~ : Int32 = 0,
) -> Int32? {
  let n_left = adjacency.length()
  if n_left == 0 {
    return None
  }
  let nr = if n_right > 0 {
    n_right
  } else {
    let mut mx = -1
    for row in adjacency {
      for v in row {
        if v > mx {
          mx = v
        }
      }
    }
    mx + 1
  }
  if nr <= 0 {
    return None
  }
  let match_right = Array::make(nr, -1)
  let mut size = 0
  for u in 0..<n_left {
    let visited = Array::make(nr, false)
    if nx_kuhn_try(u, adjacency, match_right, visited) {
      size += 1
    }
  }
  Some(size)
}
