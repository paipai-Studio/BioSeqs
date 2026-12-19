///|
/// phytools trait-evolution alignment (`phytools.sim`/`fastAnc`/
/// `phylolm::pgls`, teaching port).
///
/// Official semantics (doc-level alignment):
/// - BM simulation: tip and node traits follow a Brownian motion over the
///   tree — child trait = parent trait + N(0, sigma^2 * branch length)
///   (official `phytools::fastBM`).
/// - OU simulation: child trait is pulled toward the optimum theta with
///   strength alpha: child = theta + (parent - theta) * exp(-alpha * bl)
///   + N(0, sigma^2 * (1 - exp(-2 alpha bl)) / (2 alpha)) (official
///   `phytools::fastBM(..., model="OU")` / `sim.corrs` semantics).
/// - ancestral state reconstruction: the teaching port iterates the
///   weighted mean of neighbors (tips fixed, internal nodes weighted by
///   inverse branch length) — a documented teaching-level approximation
///   of the official `fastAnc` ML reconstruction (which solves the full
///   BM likelihood with Felsenstein pruning).
/// - PGLS: generalized least squares with the phylogenetic covariance
///   V_ij = sigma^2 * (shared path from root to MRCA) — beta solved via
///   the GLS normal equations; sigma^2 is scaled out of beta (documented
///   teaching-level: no lambda transformation as in `phylolm`).
///
/// MoonBit has no Gaussian RNG: the teaching port uses a deterministic
/// LCG + Box-Muller transform (official uses numpy).

///|
/// A rooted binary tree over trait states (teaching-local shape,
/// matching the decipher PhyloTree conventions: left/right children with
/// branch lengths).
pub(all) struct TraitsTree {
  /// Node values; leaves fixed, internals filled by simulation/ANC.
  mut values : Array[Double]
  /// left child index (-1 for a leaf)
  left : Array[Int32]
  /// right child index (-1 for a leaf)
  right : Array[Int32]
  /// branch length to the left child
  bl_left : Array[Double]
  /// branch length to the right child
  bl_right : Array[Double]
  /// root index
  root : Int32
}

///|
/// Deterministic LCG standard normal (Box-Muller), teaching-level
/// replacement for numpy RNG.
fn traits_randn(state : UInt64) -> (Double, UInt64) {
  let next = state * 6364136223846793005UL + 1442695040888963407UL
  let u1 = ((next >> 11) & 0x1FFFFFFFFFFFFFUL).to_double() / 9007199254740992.0
  let next2 = next * 6364136223846793005UL + 1442695040888963407UL
  let u2 = ((next2 >> 11) & 0x1FFFFFFFFFFFFFUL).to_double() / 9007199254740992.0
  let u1s = if u1 <= 0.0 { 1.0e-12 } else { u1 }
  let z = @math.pow(-2.0 * @math.ln(u1s), 0.5) *
    @math.cos(2.0 * 3.141592653589793 * u2)
  (z, next2)
}

///|
/// Brownian-motion simulation over the tree (official `fastBM`): starts
/// at `root_value` at the root; each edge adds N(0, sigma^2 * bl).
/// Returns the trait values per node (tips at their leaf indices), or
/// None for an invalid tree.
pub fn phytools_sim_bm(
  tree : TraitsTree,
  root_value~ : Double = 0.0,
  sigma~ : Double = 1.0,
  seed~ : UInt64 = 42,
) -> Array[Double]? {
  let n = tree.left.length()
  if n == 0 {
    return None
  }
  let values = Array::make(n, 0.0)
  let state_cell : Array[UInt64] = [seed]
  // pre-order traversal via an explicit stack
  let stack : Array[Int32] = [tree.root]
  let mut head = 0
  values[tree.root] = root_value
  while head < stack.length() {
    let u = stack[head]
    head += 1
    let l = tree.left[u]
    let r = tree.right[u]
    if l >= 0 {
      let (z1, s1) = traits_randn(state_cell[0])
      state_cell[0] = s1
      values[l] = values[u] + sigma * @math.pow(tree.bl_left[u], 0.5) * z1
      stack.push(l)
    }
    if r >= 0 {
      let (z2, s2) = traits_randn(state_cell[0])
      state_cell[0] = s2
      values[r] = values[u] + sigma * @math.pow(tree.bl_right[u], 0.5) * z2
      stack.push(r)
    }
  }
  tree.values = values.copy()
  Some(values)
}

///|
/// Ornstein-Uhlenbeck simulation over the tree (official `fastBM`
/// OU semantics): toward optimum `theta` with strength `alpha`.
pub fn phytools_sim_ou(
  tree : TraitsTree,
  root_value~ : Double = 0.0,
  theta~ : Double = 0.0,
  sigma~ : Double = 1.0,
  alpha~ : Double = 1.0,
  seed~ : UInt64 = 42,
) -> Array[Double]? {
  let n = tree.left.length()
  if n == 0 || alpha <= 0.0 {
    return None
  }
  let values = Array::make(n, 0.0)
  let state_cell : Array[UInt64] = [seed]
  let stack : Array[Int32] = [tree.root]
  let mut head = 0
  values[tree.root] = root_value
  while head < stack.length() {
    let u = stack[head]
    head += 1
    let l = tree.left[u]
    let r = tree.right[u]
    if l >= 0 {
      let (z1, s1) = traits_randn(state_cell[0])
      state_cell[0] = s1
      let bl = tree.bl_left[u]
      let decay = @math.exp(-alpha * bl)
      let var1 = sigma * sigma * (1.0 - decay * decay) / (2.0 * alpha)
      values[l] = theta +
        (values[u] - theta) * decay +
        @math.pow(if var1 > 0.0 { var1 } else { 0.0 }, 0.5) * z1
      stack.push(l)
    }
    if r >= 0 {
      let (z2, s2) = traits_randn(state_cell[0])
      state_cell[0] = s2
      let bl = tree.bl_right[u]
      let decay = @math.exp(-alpha * bl)
      let var2 = sigma * sigma * (1.0 - decay * decay) / (2.0 * alpha)
      values[r] = theta +
        (values[u] - theta) * decay +
        @math.pow(if var2 > 0.0 { var2 } else { 0.0 }, 0.5) * z2
      stack.push(r)
    }
  }
  tree.values = values.copy()
  Some(values)
}

///|
/// Iterative weighted-mean ancestral state reconstruction (teaching
/// port of `phytools::fastAnc`, documented as an approximation): tip
/// values are fixed; each internal node's value is the average of its
/// neighbors weighted by inverse branch length, iterated to convergence.
/// `tip_traits` are the trait values of the leaves in index order.
/// Returns the full value vector (tips unchanged), or None for an empty
/// tree or a mismatched tip count.
pub fn phytools_ancestral_ml(
  tree : TraitsTree,
  tip_traits : Array[Double],
  max_iter~ : Int32 = 200,
  tol~ : Double = 1.0e-9,
) -> Array[Double]? {
  let n = tree.left.length()
  if n == 0 {
    return None
  }
  // collect the leaves in index order
  let leaf_idx : Array[Int32] = []
  for i in 0..<n {
    if tree.left[i] < 0 && tree.right[i] < 0 {
      leaf_idx.push(i)
    }
  }
  if tip_traits.length() != leaf_idx.length() {
    return None
  }
  let values = Array::make(n, 0.0)
  for t in 0..<leaf_idx.length() {
    values[leaf_idx[t]] = tip_traits[t]
  }
  // neighbor lists with inverse-length weights
  let nbrs : Array[Array[(Int32, Double)]] = []
  for i in 0..<n {
    let row : Array[(Int32, Double)] = []
    let l = tree.left[i]
    let r = tree.right[i]
    if l >= 0 {
      row.push(
        (
          l,
          1.0 / (if tree.bl_left[i] > 0.0 { tree.bl_left[i] } else { 1.0e-9 }),
        ),
      )
    }
    if r >= 0 {
      row.push(
        (
          r,
          1.0 / (if tree.bl_right[i] > 0.0 { tree.bl_right[i] } else { 1.0e-9 }),
        ),
      )
    }
    // parent connection: find nodes whose child is i
    for j in 0..<n {
      if tree.left[j] == i {
        row.push(
          (
            j,
            1.0 / (if tree.bl_left[j] > 0.0 { tree.bl_left[j] } else { 1.0e-9 }),
          ),
        )
      } else if tree.right[j] == i {
        row.push(
          (
            j,
            1.0 /
            (if tree.bl_right[j] > 0.0 { tree.bl_right[j] } else { 1.0e-9 }),
          ),
        )
      }
    }
    nbrs.push(row)
  }
  // iterate internals toward weighted neighbor means
  for _it in 0..<max_iter {
    let mut diff = 0.0
    for i in 0..<n {
      let l = tree.left[i]
      if l < 0 && tree.right[i] < 0 {
        continue // leaf: fixed
      }
      let mut wsum = 0.0
      let mut vsum = 0.0
      for entry in nbrs[i] {
        wsum += entry.1
        vsum += entry.1 * values[entry.0]
      }
      if wsum > 0.0 {
        let nv = vsum / wsum
        let d = nv - values[i]
        if d.abs() > diff {
          diff = d.abs()
        }
        values[i] = nv
      }
    }
    if diff < tol {
      break
    }
  }
  Some(values)
}

///|
/// MRCA of two nodes by climbing the ancestor chain (teaching helper,
/// brute force over small trees).
fn traits_mrca(tree : TraitsTree, a : Int32, b : Int32) -> Int32 {
  // ancestor set of a
  let anc : Array[Int32] = []
  let mut cur = a
  anc.push(cur)
  while true {
    let mut p = -1
    for j in 0..<tree.left.length() {
      if tree.left[j] == cur || tree.right[j] == cur {
        p = j
        break
      }
    }
    if p == -1 {
      break
    }
    anc.push(p)
    cur = p
  }
  // climb from b until a common ancestor is found (bounded by node count)
  let nn = tree.left.length()
  let mut cur2 = b
  for _step in 0..<=(nn + 1) {
    let mut found = false
    for a2 in anc {
      if a2 == cur2 {
        found = true
        break
      }
    }
    if found {
      return cur2
    }
    let mut p = -1
    for j in 0..<nn {
      if tree.left[j] == cur2 || tree.right[j] == cur2 {
        p = j
        break
      }
    }
    if p == -1 {
      return tree.root
    }
    cur2 = p
  }
  tree.root
}

///|
/// Phylogenetic covariance matrix V_ij = shared path from root to the
/// MRCA of i and j (teaching-level V for the GLS fit; sigma^2 scales
/// out of beta).
fn phytools_covariance(
  tree : TraitsTree,
  tips : Array[Int32],
) -> Array[Array[Double]]? {
  let k = tips.length()
  if k == 0 {
    return None
  }
  // depth of each node (root = 0)
  let depth = Array::make(tree.left.length(), -1.0)
  depth[tree.root] = 0.0
  let stack : Array[Int32] = [tree.root]
  let mut head = 0
  while head < stack.length() {
    let u = stack[head]
    head += 1
    let l = tree.left[u]
    let r = tree.right[u]
    if l >= 0 {
      depth[l] = depth[u] + tree.bl_left[u]
      stack.push(l)
    }
    if r >= 0 {
      depth[r] = depth[u] + tree.bl_right[u]
      stack.push(r)
    }
  }
  let v = sq_mat(k, k, 0.0)
  for a in 0..<k {
    for b in 0..<k {
      let m = traits_mrca(tree, tips[a], tips[b])
      if depth[m] < 0.0 {
        return None
      }
      v[a][b] = depth[m]
    }
  }
  Some(v)
}

///|
/// Gauss-Jordan inverse with ridge regularization (teaching helper, small
/// square matrices only).
fn traits_mat_inv(
  m : Array[Array[Double]],
  ridge : Double,
) -> Array[Array[Double]]? {
  let n = m.length()
  for row in m {
    if row.length() != n {
      return None
    }
  }
  let a = []
  for i in 0..<n {
    let row = []
    for j in 0..<n {
      row.push(m[i][j])
    }
    a.push(row)
  }
  for i in 0..<n {
    a[i][i] += ridge
  }
  let inv = []
  for i in 0..<n {
    let row = Array::make(n, 0.0)
    row[i] = 1.0
    inv.push(row)
  }
  for col in 0..<n {
    let mut pivot = col
    for r in col..<n {
      if a[r][col].abs() > a[pivot][col].abs() {
        pivot = r
      }
    }
    if a[pivot][col].abs() < 1.0e-14 {
      return None
    }
    let tmp = a[col]
    a[col] = a[pivot]
    a[pivot] = tmp
    let tmp2 = inv[col]
    inv[col] = inv[pivot]
    inv[pivot] = tmp2
    let pv = a[col][col]
    for j in 0..<n {
      a[col][j] /= pv
      inv[col][j] /= pv
    }
    for r in 0..<n {
      if r != col {
        let f = a[r][col]
        if f != 0.0 {
          for j in 0..<n {
            a[r][j] -= f * a[col][j]
            inv[r][j] -= f * inv[col][j]
          }
        }
      }
    }
  }
  Some(inv)
}

///|
/// PGLS fit of y on x with the phylogenetic covariance (teaching port):
/// beta = (X' V^-1 X)^-1 X' V^-1 y with an intercept column; returns
/// (intercept, slope) or None for a size mismatch.
pub fn phytools_pgls(
  tree : TraitsTree,
  x : Array[Double],
  y : Array[Double],
) -> (Double, Double)? {
  let k = x.length()
  if k == 0 || y.length() != k {
    return None
  }
  // tip indices: leaves in index order
  let tips : Array[Int32] = []
  for i in 0..<tree.left.length() {
    if tree.left[i] < 0 && tree.right[i] < 0 {
      tips.push(i)
    }
  }
  if tips.length() != k {
    return None
  }
  let v = match phytools_covariance(tree, tips) {
    Some(m) => m
    None => return None
  }
  // ridge for numerical stability, then solve the 2x2 GLS normal equations
  let mut sxx = 0.0
  let mut sxy = 0.0
  let mut sx = 0.0
  let mut sy = 0.0
  let mut wsum = 0.0
  // simplify: invert V via Gauss-Jordan on a small matrix
  let vi = match traits_mat_inv(v, 1.0e-8) {
    Some(m) => m
    None => return None
  }
  for a in 0..<k {
    for b in 0..<k {
      let w = vi[a][b]
      sxx += w * x[a] * x[b]
      sxy += w * x[a] * y[b]
      sx += w * x[a]
      sy += w * y[b]
      wsum += w
    }
  }
  // 2x2 system [[sxx, sx], [sx, wsum]] * [slope, intercept] = [sxy, sy]
  let det = sxx * wsum - sx * sx
  if det.abs() < 1.0e-12 {
    return None
  }
  let slope = (sxy * wsum - sx * sy) / det
  let intercept = (sxx * sy - sx * sxy) / det
  Some((intercept, slope))
}
