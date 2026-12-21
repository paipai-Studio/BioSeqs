// biotite_interactions.mbt - official rings.py port (Round 13 rewrite).
//
// Official semantics verified against upstream source on 2026-12-21
// (biotite-dev/biotite@main src/biotite/structure/rings.py, 479 lines):
//
// - find_aromatic_rings: keep only the four aromatic bond types
//   (AROMATIC/AROMATIC_SINGLE/AROMATIC_DOUBLE/AROMATIC_TRIPLE) and compute
//   the minimum cycle basis of that bond graph (officially
//   nx.minimum_cycle_basis). The teaching port replicates the greedy
//   basis construction: shortest-path ring candidates over every aromatic
//   bond (BFS from u to v without the u-v edge itself), deduplication,
//   ascending size order, then a GF(2) linear-independence greedy selection
//   over edge bitsets. Ring membership depends only on bond types — element
//   names / double-bond counting heuristics of the previous teaching port
//   were invented and are gone (official note: the CCD does not flag the
//   6-cycles of nucleobases as aromatic, so only bond data decides).
// - find_stacking_interactions: three conditions per ring pair (i > j):
//   (1) squared centroid distance < centroid_cutoff^2 (official default
//   6.5 — 5.0 from Wojcikowski2015 widened with 6.5 from Bouysset2021);
//   (2) plane angle via the minimum-angle form arccos(min(|dot|, 1))
//   within plane_angle_tol of 0 (parallel) or pi/2 (perpendicular);
//   (3) lateral shift: parallel stacking requires any ring normal to be
//   within shift_angle_tol of the normalized centroid difference, while
//   perpendicular stacking requires one normal at 0 and the other at
//   pi/2 (either side) — all tolerances are strict `<`.
// - find_pi_cation_interactions: cations are atoms with `charge > 0`
//   (officially a missing charge annotation raises BadStructureError —
//   the teaching port returns None instead); ring centroid to cation
//   squared distance < distance_cutoff^2 (default 5.0) and the ring
//   normal must be within angle_tol of the centroid→cation direction
//   (perfect interactions are perpendicular to the ring plane).
// - Ring plane normals are computed from the first three ring atoms
//   (officially "any three atoms" of the ring) instead of centroid-relative
//   vectors of the old teaching port.

///|
/// The type of a pi-stacking interaction (official `PiStacking` IntEnum:
/// PARALLEL = 0, PERPENDICULAR = 1).
#derive(Eq, Debug)
pub(all) enum BiotiteRingPiStacking {
  Parallel
  Perpendicular
}

///|
/// One pi-stacking interaction (official tuples of ring index arrays plus
/// the stacking type; the distance/angle/offset fields of the old teaching
/// struct are not part of the official return value).
pub(all) struct BiotitePiStacking {
  ring1 : Array[Int32]
  ring2 : Array[Int32]
  stacking_type : BiotiteRingPiStacking
}

///|
/// One pi-cation interaction (official tuple of the ring atom indices and
/// the cation atom index).
pub(all) struct BiotitePiCation {
  ring : Array[Int32]
  atom_index : Int32
}

///|
/// Whether the bond type counts as aromatic for ring detection (official
/// `np.isin(..., [AROMATIC, AROMATIC_SINGLE, AROMATIC_DOUBLE,
/// AROMATIC_TRIPLE])`).
fn biotite_is_aromatic_bond_type(bond_type : BondType) -> Bool {
  match bond_type {
    BondType::Aromatic
    | BondType::AromaticSingle
    | BondType::AromaticDouble
    | BondType::AromaticTriple => true
    _ => false
  }
}

///|
/// Find (anti-)aromatic rings (official `find_aromatic_rings`): the minimum
/// cycle basis of the aromatic-bond subgraph. Each ring is returned as its
/// atom index list; two fused rings (e.g. in tryptophan) are reported as
/// separate rings. Requires an associated `BondList` (official
/// BadStructureError when missing — the teaching container always carries
/// one, an empty list yields no rings).
pub fn AtomArray::find_aromatic_rings(self : AtomArray) -> Array[Array[Int32]] {
  let n = self.len()
  // collect aromatic bonds (official: bond_array filtered to aromatic types)
  let aromatic_edges : Array[(Int32, Int32)] = []
  for bond in self.bonds.get_bonds() {
    if bond.atom1 < 0 || bond.atom1 >= n || bond.atom2 < 0 || bond.atom2 >= n {
      continue
    }
    if biotite_is_aromatic_bond_type(bond.bond_type) {
      aromatic_edges.push((bond.atom1, bond.atom2))
    }
  }
  if aromatic_edges.length() == 0 {
    return []
  }
  biotite_minimum_cycle_basis(n, aromatic_edges)
}

///|
/// Minimum cycle basis of an undirected graph, replicating the greedy
/// construction of networkx `minimum_cycle_basis`: for every edge a ring
/// candidate is built from the shortest u→v path that does not use the
/// edge itself (breadth-first, unweighted), candidates are deduplicated,
/// sorted by ring size and greedily added while they are linearly
/// independent over GF(2) in the cycle space (edge bitsets).
fn biotite_minimum_cycle_basis(
  n : Int32,
  edges : Array[(Int32, Int32)],
) -> Array[Array[Int32]] {
  // adjacency list
  let adj : Array[Array[Int32]] = Array(capacity=n)
  for _i = 0; _i < n; _i = _i + 1 {
    adj.push([])
  }
  for (u, v) in edges {
    adj[u].push(v)
    adj[v].push(u)
  }
  // edge ordering for the GF(2) bitsets (sorted (min,max) pairs)
  let edge_keys : Array[String] = []
  let edge_index : Map[String, Int32] = Map([])
  for (u, v) in edges {
    let key = biotite_edge_key(u, v)
    if !edge_index.contains(key) {
      edge_index[key] = edge_keys.length()
      edge_keys.push(key)
    }
  }
  let n_bits = edge_keys.length()
  let words = (n_bits + 63) / 64
  // collect deduplicated ring candidates with their edge bitsets
  let seen : Map[String, Bool] = Map([])
  let candidates : Array[(Array[Int32], Array[UInt64], Int32)] = []
  for (u, v) in edges {
    let path = biotite_shortest_path_avoiding(n, adj, u, v)
    match path {
      Some(vertices) => {
        // ring = path u→v (without the edge) + edge (v, u)
        let key = biotite_ring_key(vertices)
        if seen.contains(key) {
          continue
        }
        seen[key] = true
        let bits = Array::make(words, 0UL)
        for i = 0; i < vertices.length(); i = i + 1 {
          let a = vertices[i]
          let b = vertices[(i + 1) % vertices.length()]
          let idx = edge_index[biotite_edge_key(a, b)]
          bits[idx / 64] = bits[idx / 64] | (1UL << (idx % 64))
        }
        candidates.push((vertices, bits, vertices.length()))
      }
      None => ()
    }
  }
  // ascending size order (official minimum_cycle_basis)
  let ordered = candidates.copy()
  ordered.sort_by(fn(a, b) { a.2 - b.2 })
  // greedy linear independence over GF(2): maintain a pivot→row map and
  // Gaussian-eliminate the candidate bitset — it joins the basis only when
  // it does not fully reduce to zero
  let basis_pivots : Map[Int32, Array[UInt64]] = Map([])
  let rings : Array[Array[Int32]] = []
  for candidate in ordered {
    let (vertices, bits, _size) = candidate
    let mut x = bits
    let mut independent = false
    let mut deciding = true
    while deciding {
      match biotite_bits_msb(x) {
        Some(bit) =>
          match basis_pivots.get(bit) {
            Some(row) => x = biotite_xor_bits(x, row)
            None => {
              basis_pivots[bit] = x
              rings.push(vertices)
              independent = true
              deciding = false
            }
          }
        None => deciding = false // fully reduced → linearly dependent
      }
    }
    ignore(independent)
  }
  rings
}

///|
/// Index of the most significant set bit across the bitset words, scanned
/// from the highest word downwards; None when the bitset is all zero.
fn biotite_bits_msb(bits : Array[UInt64]) -> Int32? {
  for wi = 0; wi < bits.length(); wi = wi + 1 {
    let word = bits[bits.length() - 1 - wi]
    if word != 0UL {
      let base = (bits.length() - 1 - wi) * 64
      for b = 63; b >= 0; b = b - 1 {
        if ((word >> b) & 1UL) == 1UL {
          return Some(base + b)
        }
      }
    }
  }
  None
}

///|
/// Sorted "min,max" key of an unordered atom pair.
fn biotite_edge_key(a : Int32, b : Int32) -> String {
  let sb = StringBuilder()
  if a < b {
    let _ = sb.write(a.to_string())
    let _ = sb.write(",")
    let _ = sb.write(b.to_string())
  } else {
    let _ = sb.write(b.to_string())
    let _ = sb.write(",")
    let _ = sb.write(a.to_string())
  }
  sb.to_string()
}

///|
/// Canonical ring key: sorted atom indices (membership identity).
fn biotite_ring_key(ring : Array[Int32]) -> String {
  let sorted = ring.copy()
  sorted.sort()
  let sb = StringBuilder()
  for value in sorted {
    let _ = sb.write(value.to_string())
    let _ = sb.write(",")
  }
  sb.to_string()
}

///|
/// Shortest u→v path in an unweighted graph that does not use the direct
/// u-v edge (breadth-first search with parent tracking). Returns the
/// vertex list from u to v, or None when no such path exists (a bridge
/// cannot form a ring).
fn biotite_shortest_path_avoiding(
  n : Int32,
  adj : Array[Array[Int32]],
  u : Int32,
  v : Int32,
) -> Array[Int32]? {
  let dist = Array::make(n, -1)
  let parent = Array::make(n, -1)
  let queue : Array[Int32] = [u]
  dist[u] = 0
  let mut head = 0
  let mut found = false
  while head < queue.length() && !found {
    let cur = queue[head]
    head += 1
    for w in adj[cur] {
      // skip the direct u→v edge: the path must go the long way round
      if cur == u && w == v {
        continue
      }
      if dist[w] == -1 {
        dist[w] = dist[cur] + 1
        parent[w] = cur
        if w == v {
          found = true
        }
        queue.push(w)
      }
    }
  }
  if dist[v] == -1 {
    return None
  }
  let reversed : Array[Int32] = [v]
  let mut cur = v
  while cur != u {
    cur = parent[cur]
    reversed.push(cur)
  }
  let path : Array[Int32] = []
  for i = 0; i < reversed.length(); i = i + 1 {
    path.push(reversed[reversed.length() - 1 - i])
  }
  Some(path)
}

///|
/// XOR of two bitsets of equal length.
fn biotite_xor_bits(a : Array[UInt64], b : Array[UInt64]) -> Array[UInt64] {
  let out : Array[UInt64] = Array(capacity=a.length())
  for i = 0; i < a.length(); i = i + 1 {
    let bv = if i < b.length() { b[i] } else { 0UL }
    out.push(a[i] ^ bv)
  }
  out
}

///|
/// Ring centroid and plane normal (official `_get_ring_geometry`):
/// the centroid is the mean of the ring atom coordinates and the normal is
/// the normalized cross product of the first three ring atoms (officially
/// "any three atoms" — the ring cannot be degenerate below three members).
fn biotite_ring_geometry(
  atoms : AtomArray,
  ring : Array[Int32],
) -> (Vector3, Vector3) {
  let mut centroid = Vector3::zero()
  for idx in ring {
    centroid = centroid.add(atoms.coords[idx])
  }
  centroid = centroid.scale(1.0 / ring.length().to_double())
  let first = atoms.coords[ring[0]].sub(centroid)
  let second = atoms.coords[ring[1]].sub(centroid)
  let normal = first.cross(second)
  let normalized = if normal.norm() < 1.0e-8 {
    Vector3::unit_z()
  } else {
    normal.normalize()
  }
  (centroid, normalized)
}

///|
/// Minimum angle between vectors in [0, pi/2] (official `_minimum_angle`):
/// ring plane normals have no preferred side, hence the absolute cosine,
/// clamped to 1.0 for numeric stability.
fn biotite_minimum_angle(v1 : Vector3, v2 : Vector3) -> Double {
  let dot = v1.dot(v2).abs().min(1.0)
  @math.acos(dot)
}

///|
/// Strict tolerance check (official `_is_within_tolerance`: |angle −
/// expected| < tolerance).
fn biotite_angle_within(
  angle : Double,
  expected : Double,
  tolerance : Double,
) -> Bool {
  (angle - expected).abs() < tolerance
}

///|
/// Find pi-stacking interactions between aromatic rings (official
/// `find_stacking_interactions`). Defaults: centroid_cutoff=6.5,
/// plane_angle_tol=30°, shift_angle_tol=30° (all in radians upstream —
/// the teaching port takes degrees for its angle parameters and converts
/// internally, mirroring the degree-based defaults).
pub fn AtomArray::find_stacking_interactions(
  self : AtomArray,
  centroid_cutoff~ : Double = 6.5,
  plane_angle_tol~ : Double = 30.0,
  shift_angle_tol~ : Double = 30.0,
) -> Array[BiotitePiStacking] {
  let rings = self.find_aromatic_rings()
  if rings.length() == 0 {
    return []
  }
  let plane_tol = plane_angle_tol / 180.0 * 3.14159265358979323846
  let shift_tol = shift_angle_tol / 180.0 * 3.14159265358979323846
  let result : Array[BiotitePiStacking] = []
  for i = 0; i < rings.length(); i = i + 1 {
    for j = 0; j < i; j = j + 1 {
      let (centroid_i, normal_i) = biotite_ring_geometry(self, rings[i])
      let (centroid_j, normal_j) = biotite_ring_geometry(self, rings[j])
      // condition 1: squared centroid distance below the squared cutoff
      let diff = centroid_j.sub(centroid_i)
      if diff.norm() >= centroid_cutoff {
        continue
      }
      // condition 2: planes parallel or perpendicular within tolerance
      let plane_angle = biotite_minimum_angle(normal_i, normal_j)
      let is_parallel = biotite_angle_within(plane_angle, 0.0, plane_tol)
      let is_perpendicular = biotite_angle_within(
        plane_angle,
        3.14159265358979323846 / 2.0,
        plane_tol,
      )
      if !(is_parallel || is_perpendicular) {
        continue
      }
      // condition 3: lateral shift via normal-to-centroid-difference angles
      let diff_dir = diff.normalize()
      let angle_i = biotite_minimum_angle(normal_i, diff_dir)
      let angle_j = biotite_minimum_angle(normal_j, diff_dir)
      let half_pi = 3.14159265358979323846 / 2.0
      let passes_shift = if is_parallel {
        biotite_angle_within(angle_i, 0.0, shift_tol) ||
        biotite_angle_within(angle_j, 0.0, shift_tol)
      } else {
        (
          biotite_angle_within(angle_i, 0.0, shift_tol) &&
          biotite_angle_within(angle_j, half_pi, shift_tol)
        ) ||
        (
          biotite_angle_within(angle_i, half_pi, shift_tol) &&
          biotite_angle_within(angle_j, 0.0, shift_tol)
        )
      }
      if !passes_shift {
        continue
      }
      result.push(BiotitePiStacking::{
        ring1: rings[i],
        ring2: rings[j],
        stacking_type: if is_parallel {
          BiotiteRingPiStacking::Parallel
        } else {
          BiotiteRingPiStacking::Perpendicular
        },
      })
    }
  }
  result
}

///|
/// Find pi-cation interactions between aromatic rings and cations (official
/// `find_pi_cation_interactions`). Cations are atoms with charge > 0;
/// a missing `charge` annotation returns None (official BadStructureError).
/// Defaults: distance_cutoff=5.0, angle_tol=30° (degrees, converted
/// internally).
pub fn AtomArray::find_pi_cation_interactions(
  self : AtomArray,
  distance_cutoff~ : Double = 5.0,
  angle_tol~ : Double = 30.0,
) -> Array[BiotitePiCation]? {
  // official: a missing charge annotation is a BadStructureError — the
  // teaching port returns None. The teaching container may carry charges as
  // either a float annotation (official convention) or an int annotation
  // (the SDF import path), both are accepted.
  let charge_values : Array[Double] = match
    self.get_annotation_float("charge") {
    Some(values) => values
    None =>
      match self.get_annotation_int("charge") {
        Some(values) => {
          let converted = Array::make(values.length(), 0.0)
          for i = 0; i < values.length(); i = i + 1 {
            converted[i] = values[i].to_double()
          }
          converted
        }
        None => return None
      }
  }
  let rings = self.find_aromatic_rings()
  if rings.length() == 0 {
    return Some([])
  }
  let cation_indices : Array[Int32] = []
  for i = 0; i < self.len(); i = i + 1 {
    if i < charge_values.length() && charge_values[i] > 0.0 {
      cation_indices.push(i)
    }
  }
  if cation_indices.length() == 0 {
    return Some([])
  }
  let tol = angle_tol / 180.0 * 3.14159265358979323846
  let result : Array[BiotitePiCation] = []
  for ring in rings {
    let (centroid, normal) = biotite_ring_geometry(self, ring)
    for cation_index in cation_indices {
      let diff = self.coords[cation_index].sub(centroid)
      // condition 1: squared distance below the squared cutoff
      if diff.norm() >= distance_cutoff {
        continue
      }
      // condition 2: normal within tolerance of the centroid→cation direction
      let direction = diff.normalize()
      let angle = biotite_minimum_angle(normal, direction)
      if biotite_angle_within(angle, 0.0, tol) {
        result.push(BiotitePiCation::{ ring, atom_index: cation_index, })
      }
    }
  }
  Some(result)
}
