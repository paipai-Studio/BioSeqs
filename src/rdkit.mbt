///|
/// RDKit — cheminformatics core (SMILES parsing + Morgan/ECFP fingerprints).
///
/// A self-contained molecular graph + a SMILES parser for the common core
/// grammar (elements, aromatic lowercase atoms, bonds, branches, ring
/// closures, charges) plus the Morgan (circular / ECFP) fingerprint.

///|
/// A heavy atom in a molecule graph.
pub struct MolAtom {
  symbol : String
  charge : Int32
  aromatic : Bool
}

///|
/// A bond between two atom indices.
pub struct MolBond {
  from : Int32
  to : Int32
  order : Int32 // 1 = single, 2 = double, 3 = triple
}

///|
/// A molecular graph.
pub struct Molecule {
  atoms : Array[MolAtom]
  bonds : Array[MolBond]
}

///|
/// Number of atoms.
pub fn Molecule::num_atoms(self : Molecule) -> Int32 {
  self.atoms.length()
}

///|
/// Number of bonds.
pub fn Molecule::num_bonds(self : Molecule) -> Int32 {
  self.bonds.length()
}

///|
/// Atom symbols in order.
pub fn Molecule::atom_symbols(self : Molecule) -> Array[String] {
  let out : Array[String] = Array(capacity=0)
  for a in self.atoms {
    out.push(a.symbol)
  }
  out
}

///|
/// Bonds as `(from, to, order)` triples.
pub fn Molecule::bond_triples(self : Molecule) -> Array[(Int32, Int32, Int32)] {
  let out : Array[(Int32, Int32, Int32)] = Array(capacity=0)
  for b in self.bonds {
    out.push((b.from, b.to, b.order))
  }
  out
}

///|
fn mol_is_upper(c : UInt16) -> Bool {
  c >= 65 && c <= 90
}

///|
fn mol_is_lower(c : UInt16) -> Bool {
  c >= 97 && c <= 122
}

///|
fn mol_is_digit(c : UInt16) -> Bool {
  c >= 48 && c <= 57
}

///|
/// ASCII digit ('0'..'9') to its integer value (ring-closure numbers).
fn mol_digit_value(c : UInt16) -> Int32 {
  (c - 48).to_int()
}

///|
/// Morgan circular fingerprint (`MorganGenerator` 对照): iterative atom
/// invariants hashed per radius. Variants (第 27 项):
///   - `use_chirality~` appends a potential-stereocenter marker to the
///     initial invariant. Teaching-grade: the SMILES parser does not carry
///     @/@@ tags into MolAtom, so only candidate stereocenters from
///     `rdkit_find_potential_stereocenters` are marked — no R/S assignment.
///   - `use_features~` replaces the element symbol with pharmacophore
///     feature labels (FCFP variant, `FcfpFeature` from
///     `rdkit_identify_features` via mol_to_smiles round-trip; an atom may
///     carry multiple labels joined by '+', unfeatured atoms get "NONE").
/// Defaults (both false) reproduce the legacy output bit-for-bit.
pub fn morgan_fingerprint(
  mol : Molecule,
  radius : Int32,
  use_chirality~ : Bool = false,
  use_features~ : Bool = false,
) -> Array[Int32] {
  let n = mol.atoms.length()
  if n == 0 {
    return []
  }

  // 邻接表（邻居 + 键序）
  let neighbors : Array[Array[(Int32, Int32)]] = Array(capacity=0)
  for _k = 0; _k < n; _k = _k + 1 {
    neighbors.push([])
  }
  for b in mol.bonds {
    neighbors[b.from].push((b.to, b.order))
    neighbors[b.to].push((b.from, b.order))
  }

  // feature 标签映射（use_features，FCFP 变体）
  let feat_labels : Array[String] = Array::make(n, "NONE")
  if use_features {
    let features = rdkit_identify_features(mol_to_smiles(mol))
    for (idx, feat) in features {
      let label = match feat {
        FcfpHBD => "HBD"
        FcfpHBA => "HBA"
        FcfpHydrophobic => "Hydrophobic"
        FcfpAromatic => "Aromatic"
        FcfpPos => "Pos"
        FcfpNeg => "Neg"
      }
      let prev = feat_labels[idx]
      feat_labels[idx] = if prev == "NONE" { label } else { prev + "+" + label }
    }
  }

  // stereocenter 候选标记（use_chirality，教学级）
  let chiral_set : Map[Int32, Bool] = Map([])
  if use_chirality {
    for idx in rdkit_find_potential_stereocenters(mol) {
      chiral_set.set(idx, true)
    }
  }

  // 初始 invariant 字符串
  let mut atom_inv : Array[String] = Array(capacity=0)
  for k = 0; k < n; k = k + 1 {
    let a = mol.atoms[k]
    let deg = neighbors[k].length()
    let arom = if a.aromatic { "A" } else { "S" }
    let head = if use_features { feat_labels[k] } else { a.symbol }
    let mut inv = head +
      "|" +
      deg.to_string() +
      "|" +
      a.charge.to_string() +
      "|" +
      arom
    if use_chirality && chiral_set.get(k) is Some(_) {
      inv = inv + "|chiral"
    }
    atom_inv.push(inv)
  }

  let fingerprint : Array[Int32] = Array(capacity=0)
  for k = 0; k < n; k = k + 1 {
    fingerprint.push(mol_string_hash(atom_inv[k]))
  }

  let mut r = 0
  while r < radius {
    let new_inv : Array[String] = Array(capacity=0)
    for k = 0; k < n; k = k + 1 {
      let parts : Array[String] = Array(capacity=0)
      for (nb, order) in neighbors[k] {
        parts.push(order.to_string() + ":" + atom_inv[nb])
      }
      let sorted = mol_insertion_sort_strings(parts)
      let sb = StringBuilder()
      sb.write_string(atom_inv[k])
      sb.write_char('(')
      for p in sorted {
        sb.write_string(p)
        sb.write_char(',')
      }
      sb.write_char(')')
      let sig = sb.to_string()
      new_inv.push(sig)
      fingerprint.push(mol_string_hash(sig))
    }
    atom_inv = new_inv
    r = r + 1
  }

  fingerprint
}

///|
/// Parse an element symbol starting at `i`; returns
/// (symbol, aromatic, length, charge). Lowercase letters are aromatic
/// atoms (c/n/o/s/p); uppercase starts a normal element (1 or 2
/// letters). A bracket `[...]` atom is consumed whole: the element
/// symbol inside is extracted (a lowercase symbol marks the atom
/// aromatic, `[nH]` -> aromatic N), the +/- charge grammar is parsed
/// ([N+], [O-], [N+2], [O--], [Fe+3]), and H counts, isotope digits,
/// @ stereo flags and : atom classes are consumed. The returned
/// length always spans the entire bracket group so ring-closure digits
/// after a bracket atom attach to it (official SMILES bracket
/// semantics).
fn mol_is_valid_element(s : String) -> Bool {
  match s {
    "Cl" => true
    "Br" => true
    "Si" => true
    "Na" => true
    "Ca" => true
    "Fe" => true
    "Mg" => true
    "Al" => true
    "Zn" => true
    "Cu" => true
    "Ni" => true
    "Li" => true
    "He" => true
    "Ne" => true
    "Ar" => true
    "Kr" => true
    "Xe" => true
    "Rb" => true
    "Sr" => true
    "Ag" => true
    "Cd" => true
    "Sn" => true
    "Sb" => true
    "Cs" => true
    "Ba" => true
    "Hg" => true
    "Pb" => true
    "Bi" => true
    "Se" => true
    "Te" => true
    _ => false
  }
}

///|
fn mol_parse_element(s : String, i : Int32) -> (String, Bool, Int32, Int32) {
  let n = s.length()
  let c = s.unsafe_get(i)
  if mol_is_lower(c) {
    // 芳香原子（小写）
    let sym = mol_upper_symbol(c)
    (sym, true, 1, 0)
  } else if mol_is_upper(c) {
    // 两字母元素（Cl/Br/Si...）— only if valid two-letter element
    if i + 1 < n && mol_is_lower(s.unsafe_get(i + 1)) {
      let sb = StringBuilder()
      sb.write_char(c.unsafe_to_char())
      sb.write_char(s.unsafe_get(i + 1).unsafe_to_char())
      let two = sb.to_string()
      if mol_is_valid_element(two) {
        (two, false, 2, 0)
      } else {
        let sb2 = StringBuilder()
        sb2.write_char(c.unsafe_to_char())
        (sb2.to_string(), false, 1, 0)
      }
    } else {
      let sb = StringBuilder()
      sb.write_char(c.unsafe_to_char())
      (sb.to_string(), false, 1, 0)
    }
  } else if c.to_int() == 91 {
    // '[' — bracket atom: consume the entire [...] group
    let mut end = n
    let mut k = i + 1
    while k < n && s.unsafe_get(k).to_int() != 93 {
      k = k + 1
    }
    if k < n {
      end = k
    }
    // element symbol: first uppercase letter (two-letter element
    // preferred) or first lowercase letter (aromatic)
    let mut sym = ""
    let mut aromatic = false
    let mut m = i + 1
    while m < end {
      let mc = s.unsafe_get(m)
      if mol_is_upper(mc) {
        if m + 1 < end && mol_is_lower(s.unsafe_get(m + 1)) {
          let sb = StringBuilder()
          sb.write_char(s.unsafe_get(m).unsafe_to_char())
          sb.write_char(s.unsafe_get(m + 1).unsafe_to_char())
          let two = sb.to_string()
          if mol_is_valid_element(two) {
            sym = two
            m = m + 2
          } else {
            let sb2 = StringBuilder()
            sb2.write_char(s.unsafe_get(m).unsafe_to_char())
            sym = sb2.to_string()
            m = m + 1
          }
        } else {
          let sb = StringBuilder()
          sb.write_char(s.unsafe_get(m).unsafe_to_char())
          sym = sb.to_string()
          m = m + 1
        }
        break
      }
      if mol_is_lower(mc) {
        sym = mol_upper_symbol(mc)
        aromatic = true
        m = m + 1
        break
      }
      m = m + 1
    }
    // charge: a +/- sign optionally followed by a digit count ([N+2])
    // or repeated signs ([O--], [N++]); other characters (H counts,
    // isotopes, @, :) are consumed
    let mut charge = 0
    while m < end {
      let mc = s.unsafe_get(m).to_int()
      if mc == 43 || mc == 45 {
        let sign : Int32 = if mc == 43 { 1 } else { -1 }
        charge = sign
        m = m + 1
        if m < end && mol_is_digit(s.unsafe_get(m)) {
          charge = sign * mol_digit_value(s.unsafe_get(m))
          m = m + 1
        } else {
          while m < end {
            let nc = s.unsafe_get(m).to_int()
            if nc == 43 || nc == 45 {
              charge += sign
              m = m + 1
            } else {
              break
            }
          }
        }
        break
      }
      m = m + 1
    }
    if sym == "" {
      sym = "C"
    }
    (sym, aromatic, end + 1 - i, charge)
  } else {
    ("C", false, 1, 0)
  }
}

///|
fn mol_upper_symbol(c : UInt16) -> String {
  let upper = if c >= 97 && c <= 122 { c - 32 } else { c }
  let sb = StringBuilder()
  sb.write_char(upper.unsafe_to_char())
  sb.to_string()
}

///|
/// Parse a SMILES string into a molecular graph (core grammar).
pub fn parse_smiles(smiles : String) -> Molecule {
  let atoms : Array[MolAtom] = Array(capacity=0)
  let bonds : Array[MolBond] = Array(capacity=0)
  let ring : Map[Int32, Int32] = Map([], capacity=0)
  let branch_stack : Array[Int32] = Array(capacity=0)
  let mut prev = -1
  let mut pending_order = 1

  let n = smiles.length()
  let mut i = 0
  while i < n {
    let c = smiles.unsafe_get(i)
    let ci = c.to_int()
    if mol_is_upper(c) || mol_is_lower(c) || ci == 91 {
      let (symbol, aromatic, len, atom_charge) = mol_parse_element(smiles, i)
      let atom_idx = atoms.length()
      atoms.push(MolAtom::{ symbol, charge: atom_charge, aromatic, })
      if prev >= 0 {
        bonds.push(MolBond::{ from: prev, to: atom_idx, order: pending_order, })
      }
      prev = atom_idx
      pending_order = 1
      i = i + len
    } else if ci == 40 {
      // (
      branch_stack.push(prev)
      i = i + 1
    } else if ci == 41 {
      // )
      if branch_stack.length() > 0 {
        prev = branch_stack[branch_stack.length() - 1]
        let _ = branch_stack.pop()
      }
      i = i + 1
    } else if ci == 46 {
      // '.': fragment separator — the chain, any open branch/ring
      // state ends here (official SMILES fragment scoping: ring
      // closure digits never span a dot)
      prev = -1
      pending_order = 1
      ring.clear()
      branch_stack.clear()
      i = i + 1
    } else if ci == 61 {
      // =
      pending_order = 2
      i = i + 1
    } else if ci == 35 {
      // #
      pending_order = 3
      i = i + 1
    } else if ci == 45 {
      // -
      pending_order = 1
      i = i + 1
    } else if mol_is_digit(c) {
      let rn = mol_digit_value(c)
      match ring.get(rn) {
        Some(open_atom) => {
          if prev >= 0 && prev != open_atom {
            bonds.push(MolBond::{
              from: prev,
              to: open_atom,
              order: pending_order,
            })
          }
          ring.remove(rn)
        }
        None => if prev >= 0 { ring.set(rn, prev) }
      }
      pending_order = 1
      i = i + 1
    } else {
      i = i + 1
    }
  }
  Molecule::{ atoms, bonds, }
}

///|
/// FNV-1a 32-bit hash over a string's code units, reduced to a non-negative
/// 31-bit Int (Int64 intermediate avoids overflow).
fn mol_string_hash(s : String) -> Int32 {
  let mut h : Int64 = 2166136261L
  let n = s.length()
  let mut i = 0
  while i < n {
    h = h ^ s.unsafe_get(i).to_int().to_int64()
    h = h * 16777619L
    i = i + 1
  }
  h.to_int() & 0x7fffffff
}

///|
fn mol_insertion_sort_strings(arr : Array[String]) -> Array[String] {
  let out = arr.copy()
  let mut i = 1
  while i < out.length() {
    let key = out[i]
    let mut j = i - 1
    while j >= 0 && mol_str_gt(out[j], key) {
      out[j + 1] = out[j]
      j = j - 1
    }
    out[j + 1] = key
    i = i + 1
  }
  out
}

///|
fn mol_str_gt(a : String, b : String) -> Bool {
  // 按字节序比较（短者为 MT 前缀？这里用最短优先的简单 lexicographic）
  let na = a.length()
  let nb = b.length()
  let m = if na < nb { na } else { nb }
  let mut i = 0
  while i < m {
    let ca = a.unsafe_get(i)
    let cb = b.unsafe_get(i)
    if ca > cb {
      return true
    } else if ca < cb {
      return false
    }
    i = i + 1
  }
  na > nb
}

// ============================================================================
// Adjacency list, distance matrix, ring perception
// ============================================================================

///|
/// Build an adjacency list: neighbors[i] = array of (neighbor, bond_order).
pub fn mol_adjacency(mol : Molecule) -> Array[Array[(Int32, Int32)]] {
  let n = mol.atoms.length()
  let neighbors : Array[Array[(Int32, Int32)]] = Array(capacity=0)
  for _k = 0; _k < n; _k = _k + 1 {
    neighbors.push([])
  }
  for b in mol.bonds {
    neighbors[b.from].push((b.to, b.order))
    neighbors[b.to].push((b.from, b.order))
  }
  neighbors
}

///|
/// BFS shortest path from a single source. Returns dist array (-1 = unreachable).
fn mol_bfs_single(
  neighbors : Array[Array[(Int32, Int32)]],
  src : Int32,
  n : Int32,
) -> Array[Int32] {
  let dist = Array::make(n, -1)
  dist[src] = 0
  let queue : Array[Int32] = [src]
  let mut head = 0
  while head < queue.length() {
    let u = queue[head]
    head = head + 1
    for (v, _) in neighbors[u] {
      if dist[v] == -1 {
        dist[v] = dist[u] + 1
        queue.push(v)
      }
    }
  }
  dist
}

///|
/// Topological distance matrix (all-pairs shortest path via BFS).
/// Returns n x n matrix; dist[i][j] = number of bonds between atoms i and j.
/// -1 means unreachable (disconnected graph).
pub fn mol_distance_matrix(mol : Molecule) -> Array[Array[Int32]] {
  let n = mol.atoms.length()
  let neighbors = mol_adjacency(mol)
  let matrix : Array[Array[Int32]] = Array(capacity=0)
  for i = 0; i < n; i = i + 1 {
    matrix.push(mol_bfs_single(neighbors, i, n))
  }
  matrix
}

///|
/// Get the bond order between two atoms (0 if not bonded).
pub fn mol_bond_order(mol : Molecule, a : Int32, b : Int32) -> Int32 {
  for bond in mol.bonds {
    if (bond.from == a && bond.to == b) || (bond.from == b && bond.to == a) {
      return bond.order
    }
  }
  0
}

///|
/// Degree (number of neighbors) of an atom.
pub fn mol_degree(mol : Molecule, atom : Int32) -> Int32 {
  let mut count = 0
  for b in mol.bonds {
    if b.from == atom || b.to == atom {
      count = count + 1
    }
  }
  count
}

///|
/// Find all unique rings via cycle basis (SSSR-lite).
/// For each non-tree edge, find the fundamental cycle.
/// Returns array of rings, each ring is an array of atom indices.
pub fn mol_find_rings(mol : Molecule) -> Array[Array[Int32]] {
  let n = mol.atoms.length()
  let neighbors = mol_adjacency(mol)
  let parent = Array::make(n, -1)
  let visited = Array::make(n, false)
  let tree_edges : Array[(Int32, Int32)] = Array(capacity=0)
  let non_tree_edges : Array[(Int32, Int32)] = Array(capacity=0)
  let queue : Array[Int32] = Array(capacity=0)
  for start = 0; start < n; start = start + 1 {
    if visited[start] {
      continue
    }
    visited[start] = true
    queue.push(start)
    let mut head = 0
    while head < queue.length() {
      let u = queue[head]
      head = head + 1
      for (v, _) in neighbors[u] {
        if !visited[v] {
          visited[v] = true
          parent[v] = u
          tree_edges.push((u, v))
          queue.push(v)
        } else if v > u {
          let mut is_tree = false
          for (te1, te2) in tree_edges {
            if (te1 == u && te2 == v) || (te1 == v && te2 == u) {
              is_tree = true
              break
            }
          }
          if !is_tree {
            non_tree_edges.push((u, v))
          }
        }
      }
    }
  }
  let rings : Array[Array[Int32]] = Array(capacity=0)
  for (u, v) in non_tree_edges {
    let path = mol_tree_path(parent, u, v)
    if path.length() > 2 {
      rings.push(path)
    }
  }
  rings
}

///|
/// Find path between two nodes in a tree via parent pointers.
fn mol_tree_path(parent : Array[Int32], u : Int32, v : Int32) -> Array[Int32] {
  let path_u : Array[Int32] = Array(capacity=0)
  let mut cur = u
  while cur != -1 {
    path_u.push(cur)
    cur = parent[cur]
  }
  let path_v : Array[Int32] = Array(capacity=0)
  cur = v
  while cur != -1 {
    path_v.push(cur)
    cur = parent[cur]
  }
  let set_u : Map[Int32, Bool] = Map([], capacity=0)
  for a in path_u {
    set_u[a] = true
  }
  let mut lca = -1
  let mut lca_v_idx = -1
  for i = 0; i < path_v.length(); i = i + 1 {
    match set_u.get(path_v[i]) {
      Some(_) => {
        lca = path_v[i]
        lca_v_idx = i
        break
      }
      None => ()
    }
  }
  if lca == -1 {
    return [u, v]
  }
  let result : Array[Int32] = Array(capacity=0)
  let mut idx_u = 0
  while path_u[idx_u] != lca {
    result.push(path_u[idx_u])
    idx_u = idx_u + 1
  }
  result.push(lca)
  let mut j = lca_v_idx - 1
  while j >= 0 {
    result.push(path_v[j])
    j = j - 1
  }
  result
}

///|
/// Check if an atom is in a ring.
pub fn mol_is_in_ring(mol : Molecule, atom : Int32) -> Bool {
  let rings = mol_find_rings(mol)
  for ring in rings {
    for a in ring {
      if a == atom {
        return true
      }
    }
  }
  false
}

///|
/// Count the number of rings (ring count = number of fundamental cycles).
pub fn mol_ring_count(mol : Molecule) -> Int32 {
  mol_find_rings(mol).length()
}

///|
/// Check if a ring is aromatic (all atoms aromatic or Huckel 4n+2 rule).
fn mol_is_aromatic_ring(mol : Molecule, ring : Array[Int32]) -> Bool {
  let mut all_aromatic = true
  for a in ring {
    if !mol.atoms[a].aromatic {
      all_aromatic = false
    }
  }
  if all_aromatic {
    return true
  }
  let ring_size = ring.length()
  if ring_size < 3 || ring_size > 7 {
    return false
  }
  let mut pi_electrons = 0
  for i = 0; i < ring_size; i = i + 1 {
    let atom = ring[i]
    let a = mol.atoms[atom]
    let deg = mol_degree(mol, atom)
    if a.aromatic {
      pi_electrons += 1
    } else if a.symbol == "N" && deg == 3 {
      pi_electrons += 2
    } else if a.symbol == "O" && deg == 2 {
      pi_electrons += 2
    } else if a.symbol == "S" && deg == 2 {
      pi_electrons += 2
    } else if a.symbol == "N" && deg == 2 {
      pi_electrons += 1
    } else if a.symbol == "C" {
      pi_electrons += 1
    } else {
      pi_electrons += 1
    }
  }
  let mut n = 0
  while 4 * n + 2 <= pi_electrons {
    if 4 * n + 2 == pi_electrons {
      return true
    }
    n = n + 1
  }
  false
}

///|
/// Count aromatic rings.
pub fn mol_aromatic_ring_count(mol : Molecule) -> Int32 {
  let rings = mol_find_rings(mol)
  let mut count = 0
  for ring in rings {
    if mol_is_aromatic_ring(mol, ring) {
      count = count + 1
    }
  }
  count
}

///|
/// Count saturated rings (all single bonds).
pub fn mol_saturated_ring_count(mol : Molecule) -> Int32 {
  let rings = mol_find_rings(mol)
  let mut count = 0
  for ring in rings {
    let mut all_single = true
    let rs = ring.length()
    for i = 0; i < rs; i = i + 1 {
      let j = (i + 1) % rs
      let bo = mol_bond_order(mol, ring[i], ring[j])
      if bo != 1 && bo != 0 {
        all_single = false
      }
    }
    if all_single {
      count = count + 1
    }
  }
  count
}

// ============================================================================
// Kekulization / Aromaticity perception
// ============================================================================

///|
/// Perceive aromaticity: mark atoms as aromatic if in aromatic rings (Huckel 4n+2).
pub fn mol_perceive_aromaticity(mol : Molecule) -> Molecule {
  let rings = mol_find_rings(mol)
  let new_atoms : Array[MolAtom] = Array(capacity=0)
  for a in mol.atoms {
    new_atoms.push(MolAtom::{
      symbol: a.symbol,
      charge: a.charge,
      aromatic: a.aromatic,
    })
  }
  for ring in rings {
    if mol_is_aromatic_ring(mol, ring) {
      for a_idx in ring {
        new_atoms[a_idx] = MolAtom::{
          symbol: new_atoms[a_idx].symbol,
          charge: new_atoms[a_idx].charge,
          aromatic: true,
        }
      }
    }
  }
  Molecule::{ atoms: new_atoms, bonds: mol.bonds, }
}

///|
/// Kekulize: assign alternating single/double bonds to aromatic rings.
pub fn mol_kekulize(mol : Molecule) -> Molecule {
  let rings = mol_find_rings(mol)
  let new_bonds : Array[MolBond] = Array(capacity=0)
  for b in mol.bonds {
    new_bonds.push(MolBond::{ from: b.from, to: b.to, order: b.order, })
  }
  for ring in rings {
    if !mol_is_aromatic_ring(mol, ring) {
      continue
    }
    let rs = ring.length()
    for i = 0; i < rs; i = i + 1 {
      let j = (i + 1) % rs
      let a1 = ring[i]
      let a2 = ring[j]
      for bi = 0; bi < new_bonds.length(); bi = bi + 1 {
        let b = new_bonds[bi]
        if (b.from == a1 && b.to == a2) || (b.from == a2 && b.to == a1) {
          if i % 2 == 0 {
            new_bonds[bi] = MolBond::{ from: b.from, to: b.to, order: 2, }
          } else {
            new_bonds[bi] = MolBond::{ from: b.from, to: b.to, order: 1, }
          }
          break
        }
      }
    }
  }
  let new_atoms : Array[MolAtom] = Array(capacity=0)
  for a in mol.atoms {
    new_atoms.push(MolAtom::{
      symbol: a.symbol,
      charge: a.charge,
      aromatic: false,
    })
  }
  Molecule::{ atoms: new_atoms, bonds: new_bonds, }
}

// ============================================================================
// Canonical SMILES generation
// ============================================================================

///|
/// Compute Morgan canonical ranks for atoms.
fn mol_canonical_ranks(mol : Molecule) -> Array[Int32] {
  let n = mol.atoms.length()
  let neighbors = mol_adjacency(mol)
  let mut invariants : Array[Int32] = Array(capacity=0)
  for k = 0; k < n; k = k + 1 {
    let a = mol.atoms[k]
    let deg = neighbors[k].length()
    let arom_bit = if a.aromatic { 1 } else { 0 }
    let elem_val = match a.symbol {
      "C" => 6
      "N" => 7
      "O" => 8
      "S" => 16
      "P" => 15
      "F" => 9
      "Cl" => 17
      "Br" => 35
      "I" => 53
      "H" => 1
      "B" => 5
      _ => 99
    }
    invariants.push(elem_val * 1000 + deg * 10 + a.charge * 100 + arom_bit)
  }
  let mut changed = true
  let mut iter = 0
  while changed && iter < n + 10 {
    changed = false
    let new_inv : Array[Int32] = Array(capacity=0)
    for k = 0; k < n; k = k + 1 {
      let neighbor_invs : Array[Int32] = Array(capacity=0)
      for (nb, order) in neighbors[k] {
        neighbor_invs.push(invariants[nb] * 10 + order)
      }
      for i = 0; i < neighbor_invs.length(); i = i + 1 {
        for j = i + 1; j < neighbor_invs.length(); j = j + 1 {
          if neighbor_invs[j] < neighbor_invs[i] {
            let tmp = neighbor_invs[i]
            neighbor_invs[i] = neighbor_invs[j]
            neighbor_invs[j] = tmp
          }
        }
      }
      let mut combined = invariants[k] * 31
      for ni in neighbor_invs {
        combined = combined * 17 + ni
      }
      new_inv.push(combined)
    }
    for k = 0; k < n; k = k + 1 {
      if new_inv[k] != invariants[k] {
        changed = true
      }
    }
    invariants = new_inv
    iter = iter + 1
  }
  let indices : Array[Int32] = Array(capacity=0)
  for k = 0; k < n; k = k + 1 {
    indices.push(k)
  }
  for i = 0; i < n; i = i + 1 {
    for j = i + 1; j < n; j = j + 1 {
      if invariants[indices[j]] > invariants[indices[i]] {
        let tmp = indices[i]
        indices[i] = indices[j]
        indices[j] = tmp
      }
    }
  }
  let ranks = Array::make(n, 0)
  for i = 0; i < n; i = i + 1 {
    ranks[indices[i]] = i
  }
  ranks
}

///|
/// SMILES symbol for an atom (lowercase if aromatic).
fn mol_smiles_symbol(a : MolAtom) -> String {
  if a.aromatic {
    let mut s = a.symbol
    if s.length() == 1 {
      let c = s[0].unsafe_to_char().to_int()
      if c >= 65 && c <= 90 {
        let lower = (c + 32).unsafe_to_char()
        s = lower.to_string()
      }
    }
    s
  } else {
    a.symbol
  }
}

///|
/// Bond symbol for SMILES output.
fn mol_bond_symbol(order : Int32, aromatic : Bool) -> String {
  if aromatic {
    ""
  } else {
    match order {
      1 => ""
      2 => "="
      3 => "#"
      _ => ""
    }
  }
}

///|
/// Recursive DFS helper for SMILES generation.
fn mol_smiles_dfs(
  mol : Molecule,
  atom : Int32,
  parent : Int32,
  visited : Array[Bool],
  neighbors : Array[Array[(Int32, Int32)]],
  ranks : Array[Int32],
  ring_map : Map[Int32, Array[Int32]],
  result : StringBuilder,
) -> Unit {
  if visited[atom] {
    return
  }
  visited[atom] = true
  if parent >= 0 {
    let bo = mol_bond_order(mol, parent, atom)
    let arom = mol.atoms[parent].aromatic && mol.atoms[atom].aromatic
    result.write_string(mol_bond_symbol(bo, arom))
  }
  result.write_string(mol_smiles_symbol(mol.atoms[atom]))
  // Ring closure digits touching this atom (emitted once per endpoint so
  // the round trip through the parser restores the bond)
  match ring_map.get(atom) {
    Some(nums) =>
      for rn in nums {
        result.write_string(rn.to_string())
      }
    None => ()
  }
  // Collect unvisited neighbors
  let unvisited : Array[Int32] = Array(capacity=0)
  for (nb, _) in neighbors[atom] {
    if !visited[nb] {
      unvisited.push(nb)
    }
  }
  // Sort unvisited by rank (ascending = best first)
  for i = 0; i < unvisited.length(); i = i + 1 {
    for j = i + 1; j < unvisited.length(); j = j + 1 {
      if ranks[unvisited[j]] < ranks[unvisited[i]] {
        let tmp = unvisited[i]
        unvisited[i] = unvisited[j]
        unvisited[j] = tmp
      }
    }
  }
  // Visit first child inline, rest as branches. Children visited by
  // an earlier sibling's recursion (closures in cyclic molecules) are
  // skipped entirely — the empty branches they would otherwise
  // produce render as invalid "()" in the SMILES output.
  let mut emitted = 0
  for i = 0; i < unvisited.length(); i = i + 1 {
    if visited[unvisited[i]] {
      continue
    }
    if emitted > 0 {
      result.write_string("(")
    }
    mol_smiles_dfs(
      mol,
      unvisited[i],
      atom,
      visited,
      neighbors,
      ranks,
      ring_map,
      result,
    )
    if emitted > 0 {
      result.write_string(")")
    }
    emitted += 1
  }
}

///|
/// Mark the DFS tree (parent links) rooted at `atom`.
fn mol_smiles_mark(
  atom : Int32,
  visited : Array[Bool],
  neighbors : Array[Array[(Int32, Int32)]],
  parent_of : Array[Int32],
) -> Unit {
  if visited[atom] {
    return
  }
  visited[atom] = true
  for (nb, _) in neighbors[atom] {
    if !visited[nb] {
      parent_of[nb] = atom
      mol_smiles_mark(nb, visited, neighbors, parent_of)
    }
  }
}

///|
/// Build the ring-closure digit map: every non-tree bond (w.r.t. the DFS
/// tree rooted at `start`) gets a digit that is emitted once at each
/// endpoint, so parsing the SMILES restores the bond.
fn mol_ring_digit_map(
  mol : Molecule,
  neighbors : Array[Array[(Int32, Int32)]],
  start : Int32,
) -> Map[Int32, Array[Int32]] {
  let n = mol.atoms.length()
  let visited : Array[Bool] = Array::make(n, false)
  let parent_of : Array[Int32] = Array::make(n, -2)
  mol_smiles_mark(start, visited, neighbors, parent_of)
  let ring_map : Map[Int32, Array[Int32]] = Map([], capacity=0)
  let counter = Ref(1)
  for b in mol.bonds {
    if !visited[b.from] || !visited[b.to] || b.from == b.to {
      continue
    }
    let is_tree = parent_of[b.to] == b.from || parent_of[b.from] == b.to
    if !is_tree {
      let num = counter.val
      for endpoint in [b.from, b.to] {
        match ring_map.get(endpoint) {
          Some(arr) => arr.push(num)
          None => {
            let arr : Array[Int32] = []
            arr.push(num)
            ring_map[endpoint] = arr
          }
        }
      }
      counter.val = counter.val + 1
    }
  }
  ring_map
}

///|
/// Generate canonical SMILES from a Molecule.
/// Uses Morgan invariant-based atom ordering + DFS traversal.
pub fn mol_to_smiles(mol : Molecule) -> String {
  let n = mol.atoms.length()
  if n == 0 {
    return ""
  }
  if n == 1 {
    return mol_smiles_symbol(mol.atoms[0])
  }
  let neighbors = mol_adjacency(mol)
  let ranks = mol_canonical_ranks(mol)
  let mut start = 0
  for k = 1; k < n; k = k + 1 {
    if ranks[k] < ranks[start] {
      start = k
    }
  }
  let ring_map = mol_ring_digit_map(mol, neighbors, start)
  let visited = Array::make(n, false)
  let result : StringBuilder = StringBuilder()
  mol_smiles_dfs(mol, start, -1, visited, neighbors, ranks, ring_map, result)
  result.to_string()
}

// ============================================================================
// Canonical SMARTS（MolToSmarts 等价物）
// ============================================================================

///|
/// 元素符号 → 原子序数（SMARTS 用 [#N] 表示）。
fn mol_atomic_num(symbol : String) -> Int32 {
  match symbol {
    "H" => 1
    "He" => 2
    "Li" => 3
    "Be" => 4
    "B" => 5
    "C" => 6
    "N" => 7
    "O" => 8
    "F" => 9
    "Ne" => 10
    "Na" => 11
    "Mg" => 12
    "Al" => 13
    "Si" => 14
    "P" => 15
    "S" => 16
    "Cl" => 17
    "Ar" => 18
    "K" => 19
    "Ca" => 20
    "Br" => 35
    "I" => 53
    _ => 6
  }
}

///|
/// 生成 canonical SMARTS 字符串。
///
/// 与 canonical SMILES 的区别：对芳香原子用 [#N;H0] 显式表示（更精确的
/// 模式匹配），对电荷、显式 H 等属性用 SMARTS 方括号语法。
///
/// 算法：先对 MolAtom 做 Morgan rank canonical 排序得到全局唯一 atom
/// 顺序，然后输出 SMARTS 模式串。等价于 RDKit `Chem.MolToSmarts(mol)`.
///
/// 注：BioSeqs 当前 Molecule 没有 isotope/radical 字段，因此不支持
/// 同位素标记 SMARTS（如 `[13C]`）。charge 和 aromatic 已支持。
pub fn mol_to_smarts(mol : Molecule) -> String {
  let n = mol.atoms.length()
  if n == 0 {
    return ""
  }
  let neighbors = mol_adjacency(mol)
  let ranks = mol_canonical_ranks(mol)
  // 找最小 rank 原子作起点
  let mut start = 0
  for k = 1; k < n; k = k + 1 {
    if ranks[k] < ranks[start] {
      start = k
    }
  }
  // 构建 SMARTS：对每个原子根据属性选表达形式
  let atom_exprs : Array[String] = Array(capacity=n)
  for k = 0; k < n; k = k + 1 {
    let a = mol.atoms[k]
    let sym_up = a.symbol.to_upper()
    let z = mol_atomic_num(sym_up)
    let has_implicit_h = mol_has_implicit_h(mol, k)
    let mut need_bracket = a.aromatic ||
      a.charge != 0 ||
      has_implicit_h ||
      neighbors[k].length() > mol_typical_degree(sym_up)
    // H 原子总是显式写
    if sym_up == "H" {
      need_bracket = true
    }
    if need_bracket {
      let sb = StringBuilder()
      sb.write_string("[#")
      sb.write_string(z.to_string())
      if a.aromatic {
        sb.write_string(";H0")
      }
      if a.charge > 0 {
        sb.write_string(";+")
        sb.write_string(a.charge.to_string())
      } else if a.charge < 0 {
        sb.write_string(";-")
        sb.write_string((-a.charge).to_string())
      }
      sb.write_string("]")
      atom_exprs.push(sb.to_string())
      // 普通原子：芳香用小写
    } else if a.aromatic {
      atom_exprs.push(sym_up.to_lower())
    } else {
      atom_exprs.push(sym_up)
    }
  }
  // 用 atom_exprs 替换 mol_to_smiles 的 atom symbol，重新走一遍 DFS
  let ring_map = mol_ring_digit_map(mol, neighbors, start)
  let visited = Array::make(n, false)
  let result : StringBuilder = StringBuilder()
  mol_smarts_dfs(
    mol, start, -1, visited, neighbors, ranks, ring_map, atom_exprs, result,
  )
  result.to_string()
}

///|
/// DFS 生成 SMARTS 字符串（和 smiles DFS 逻辑类似，但用 atom_exprs 代替 symbol）。
fn mol_smarts_dfs(
  mol : Molecule,
  node : Int32,
  parent : Int32,
  visited : Array[Bool],
  neighbors : Array[Array[(Int32, Int32)]],
  ranks : Array[Int32],
  ring_map : Map[Int32, Array[Int32]],
  atom_exprs : Array[String],
  out : StringBuilder,
) -> Unit {
  if visited[node] {
    return
  }
  visited[node] = true
  // Bond symbol before this atom (if not first atom)
  if parent >= 0 {
    let bo = mol_bond_order_between(mol, parent, node)
    let arom = mol.atoms[parent].aromatic && mol.atoms[node].aromatic
    out.write_string(mol_bond_symbol(bo, arom))
  }
  out.write_string(atom_exprs[node])
  // Ring closure digits
  match ring_map.get(node) {
    Some(nums) =>
      for rn in nums {
        out.write_string(rn.to_string())
      }
    None => ()
  }
  // Collect unvisited neighbors
  let unvisited : Array[(Int32, Int32)] = Array(
    capacity=neighbors[node].length(),
  )
  for (nb, order) in neighbors[node] {
    if !visited[nb] {
      unvisited.push((nb, order))
    }
  }
  // Sort by canonical rank
  unvisited.sort_by(fn(a, b) { ranks[a.0].compare(ranks[b.0]) })
  for (nb, _) in unvisited {
    mol_smarts_dfs(
      mol, nb, node, visited, neighbors, ranks, ring_map, atom_exprs, out,
    )
  }
}

///|
/// 原子是否有 implicit H（需要显式出现在 SMARTS 里）。
fn mol_has_implicit_h(mol : Molecule, atom_idx : Int32) -> Bool {
  let a = mol.atoms[atom_idx]
  let sym = a.symbol.to_upper()
  let neighbors = mol_adjacency(mol)
  let degree = neighbors[atom_idx].length()
  let tv = mol_atomic_typical_valence(sym)
  let implicit = tv - degree + a.charge
  implicit > 0
}

///|
/// 原子的 typical degree（用于判断是否有显式 H）。
fn mol_typical_degree(symbol : String) -> Int32 {
  match symbol {
    "C" => 4
    "N" => 3
    "O" => 2
    "F" => 1
    "P" => 3
    "S" => 2
    "Cl" => 1
    "Br" => 1
    "I" => 1
    "B" => 3
    "Si" => 4
    _ => 4
  }
}

///|
/// 原子的 typical valence（用于 implicit H 估计）。
fn mol_atomic_typical_valence(symbol : String) -> Int32 {
  mol_typical_degree(symbol)
}

///|
/// 两个原子之间的 bond order。
fn mol_bond_order_between(mol : Molecule, a : Int32, b : Int32) -> Int32 {
  for bond in mol.bonds {
    if (bond.from == a && bond.to == b) || (bond.from == b && bond.to == a) {
      return bond.order
    }
  }
  1
}
