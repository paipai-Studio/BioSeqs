///|
/// Squidpy spatial neighbors (Squidpy `sq.gr.spatial_neighbors` alignment).
///
/// Official semantics (squidpy 1.8 `gr/_build.py`, doc-level alignment):
/// builds a spatial neighborhood graph from cell/spot coordinates. The
/// adjacency is a binary neighbor list (matching the binary `obsp` matrix
/// squidpy stores), optionally with distances.
///
/// This port is a pure-function teaching port: it takes explicit 2D
/// coordinates instead of an AnnData object, and supports the three graph
/// construction modes of the official API:
///
/// - `Knn(k)`: k nearest neighbors per point (excluding self), as the
///   official generic `n_neighs` graph (union-symmetric per point).
/// - `Radius(r)`: all pairs within distance `r` (inclusive), matching the
///   official generic `radius` graph.
/// - `Delaunay`: Delaunay triangulation of the point set, matching the
///   official `delaunay=True` graph (scipy Delaunay). Teaching port uses a
///   brute-force empty-circumcircle test, O(n^4), exact for small n.
///
/// `set_diag` semantics follow the official API: when true each point is
/// connected to itself.
///
/// Squidpy itself delegates to scipy/sklearn; this is a teaching-level
/// implementation with the same observable graph semantics.

///|
/// Neighbor-graph construction mode (official `n_neighs` / `radius` /
/// `delaunay` parameters).
pub(all) enum SqNnMode {
  /// k nearest neighbors per point (official generic `n_neighs=k` graph).
  Knn(Int32)
  /// All pairs within radius `r` inclusive (official generic `radius` graph).
  Radius(Double)
  /// Delaunay triangulation graph (official `delaunay=True`).
  Delaunay
}

///|
/// Result of `sq.gr.spatial_neighbors`: neighbor lists and optional
/// distances (official `SpatialNeighborsResult` data layer).
pub struct SqSpatialNeighborsResult {
  /// For each point, the sorted indices of its graph neighbors.
  adjacency : Array[Array[Int32]]
  /// For each point, the Euclidean distances to the neighbors in
  /// `adjacency` (same order). Empty when `with_distances` is false.
  distances : Array[Array[Double]]
  /// The mode used to build the graph.
  mode : SqNnMode
}

///|
fn sq_dist2(ax : Double, ay : Double, bx : Double, by : Double) -> Double {
  let dx = ax - bx
  let dy = ay - by
  dx * dx + dy * dy
}

///|
fn sq_mat(n : Int32, m : Int32, fill : Double) -> Array[Array[Double]] {
  let out = []
  for _i in 0..<n {
    out.push(Array::make(m, fill))
  }
  out
}

///|
fn sq_dist_matrix(coords : Array[(Double, Double)]) -> Array[Array[Double]] {
  let n = coords.length()
  let d = sq_mat(n, n, 0.0)
  for i in 0..<n {
    for j in (i + 1)..<n {
      let (ax, ay) = coords[i]
      let (bx, by) = coords[j]
      let v = @math.pow(sq_dist2(ax, ay, bx, by), 0.5)
      d[i][j] = v
      d[j][i] = v
    }
  }
  d
}

///|
/// Brute-force Delaunay triangulation (teaching port of scipy Delaunay for
/// small point sets): a triangle (i, j, k) is kept when no other point lies
/// strictly inside its circumcircle. Points on the circumcircle boundary do
/// not invalidate (matching scipy's inclusive behavior for co-circular
/// inputs, which triangulates them arbitrarily). Nearly-collinear triangles
/// are skipped (zero circumradius guard).
fn sq_delaunay_edges(coords : Array[(Double, Double)]) -> Array[(Int32, Int32)] {
  let n = coords.length()
  let edges : Array[(Int32, Int32)] = []
  let seen : Map[String, Bool] = Map([], capacity=8)
  for i in 0..<n {
    for j in (i + 1)..<n {
      for k in (j + 1)..<n {
        let (xi, yi) = coords[i]
        let (xj, yj) = coords[j]
        let (xk, yk) = coords[k]
        // circumcenter via the standard determinant formula
        let det = 2.0 * (xi * (yj - yk) + xj * (yk - yi) + xk * (yi - yj))
        if det.abs() < 1.0e-12 {
          continue // (near-)collinear
        }
        let cx = (
            (xi * xi + yi * yi) * (yj - yk) +
            (xj * xj + yj * yj) * (yk - yi) +
            (xk * xk + yk * yk) * (yi - yj)
          ) /
          det
        let cy = (
            (xi * xi + yi * yi) * (xk - xj) +
            (xj * xj + yj * yj) * (xi - xk) +
            (xk * xk + yk * yk) * (xj - xi)
          ) /
          det
        let r2 = sq_dist2(xi, yi, cx, cy)
        let mut empty = true
        for l in 0..<n {
          if l != i && l != j && l != k {
            let (xl, yl) = coords[l]
            let dl = sq_dist2(xl, yl, cx, cy)
            // strictly inside invalidates; boundary (|dl - r2| small) keeps
            if dl < r2 - 1.0e-12 {
              empty = false
              break
            }
          }
        }
        if empty {
          let cand : Array[(Int32, Int32)] = [(i, j), (j, k), (i, k)]
          for e in cand {
            let key = e.0.to_string() + "," + e.1.to_string()
            if !seen.contains(key) {
              seen[key] = true
              edges.push(e)
            }
          }
        }
      }
    }
  }
  edges
}

///|
/// Squidpy `sq.gr.spatial_neighbors` (teaching port): builds the neighbor
/// graph for `coords` under `mode`. `set_diag` adds self-connections;
/// `with_distances` also returns Euclidean distances. Returns `None` when
/// the mode is infeasible for `coords` (e.g. `k < 1`, `r < 0`, or fewer
/// than 3 points for Delaunay; the official API raises for these inputs).
pub fn sq_gr_spatial_neighbors(
  coords : Array[(Double, Double)],
  mode : SqNnMode,
  set_diag~ : Bool = false,
  with_distances~ : Bool = true,
) -> SqSpatialNeighborsResult? {
  let n = coords.length()
  if n == 0 {
    return None
  }
  match mode {
    Knn(k) => if k < 1 || k >= n { return None }
    Radius(r) => if r < 0.0 { return None }
    Delaunay => if n < 3 { return None }
  }
  let d = sq_dist_matrix(coords)
  // neighbor sets as boolean masks
  let nb = sq_mat_int(n, n, 0)
  match mode {
    Knn(k) => {
      // k nearest per point (excluding self, deterministic tie-break by index)
      for i in 0..<n {
        // selection of the k smallest (distance, index) pairs via partial
        // insertion sort — avoids relying on sort_by signature details
        let sel : Array[(Double, Int32)] = []
        for j in 0..<n {
          if j != i {
            let key = (d[i][j], j)
            let mut pos = sel.length()
            while pos > 0 {
              let (pd, pj) = sel[pos - 1]
              if pd < key.0 || (pd == key.0 && pj <= key.1) {
                break
              }
              pos -= 1
            }
            sel.insert(pos, key)
            if sel.length() > k {
              let _ = sel.pop()
            }
          }
        }
        for t in 0..<k {
          nb[i][sel[t].1] = 1
        }
      }
      // union-symmetrize (official generic knn graph is symmetric)
      for i in 0..<n {
        for j in 0..<n {
          if nb[i][j] == 1 {
            nb[j][i] = 1
          }
        }
      }
    }
    Radius(r) =>
      for i in 0..<n {
        for j in 0..<n {
          if j != i && d[i][j] <= r {
            nb[i][j] = 1
          }
        }
      }
    Delaunay => {
      let edges = sq_delaunay_edges(coords)
      for edge in edges {
        let i = edge.0
        let j = edge.1
        nb[i][j] = 1
        nb[j][i] = 1
      }
    }
  }
  if set_diag {
    for i in 0..<n {
      nb[i][i] = 1
    }
  }
  let adjacency = []
  let distances = []
  for i in 0..<n {
    let row = []
    let drow = []
    for j in 0..<n {
      if nb[i][j] == 1 {
        row.push(j)
        drow.push(d[i][j])
      }
    }
    adjacency.push(row)
    distances.push(drow)
  }
  let dist = if with_distances { distances } else { sq_mat(0, 0, 0.0) }
  Some({ adjacency, distances: dist, mode, })
}

///|
fn sq_mat_int(n : Int32, m : Int32, fill : Int32) -> Array[Array[Int32]] {
  let out = []
  for _i in 0..<n {
    out.push(Array::make(m, fill))
  }
  out
}
