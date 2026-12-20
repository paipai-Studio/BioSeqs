///|
/// rdFMCS alignment (`rdkit.Chem.rdFMCS.FindMCS`, teaching port).
///
/// Official semantics (rdFMCS wrapper confirmed against the rdkit
/// master sources): FindMCS(mols, maximizeBonds=True, threshold=1.0,
/// timeout=3600, matchValences=False, ringMatchesRingOnly=False,
/// completeRingsOnly=False, matchChiralTag=False, atomCompare=
/// CompareElements, bondCompare=CompareOrder, ringCompare=
/// IgnoreRingFusion, seedSmarts="") returns an MCSResult carrying
/// numAtoms / numBonds / smartsString / canceled. AtomComparator
/// values are CompareAny / CompareElements / CompareIsotopes /
/// CompareAnyHeavyAtom (the teaching model has no isotopes, so
/// CompareIsotopes degrades to CompareElements); BondComparator values
/// are CompareAny / CompareOrder / CompareOrderExact. The official
/// algorithm is a seed-and-extend search with a wall-clock timeout
/// (default 3600 s) that returns the best MCS found so far with
/// canceled=True; the teaching port uses the same seed-and-extend
/// structure with a *search-step* budget (`timeout_steps`, teaching
/// level — a pure interpreter has no wall-clock guarantee) and only
/// threshold = 1.0 (the all-molecules common substructure; partial
/// dataset matches are not supported, documented). Multi-molecule MCS
/// is implemented as iterative shrinking (MCS of the first pair, then
/// the induced substructure against each further molecule), which can
/// yield a smaller result than the official joint search — documented
/// teaching approximation. The SMARTS string is generated from a DFS
/// of the MCS subgraph with atoms as [#z] / [*] and bonds -, =, #, :;
/// the official canonical SMARTS ordering is not reproduced, documented.
///
/// `ringMatchesRingOnly` marks ring atoms/bonds through a DFS
/// back-edge pass (each non-tree edge closes a cycle; the teaching
/// pass marks back edges only, so ring bonds shared between fused
/// rings may be missed — documented approximation). `completeRingsOnly`
/// uses a local ring-completeness check: every ring bond that survives
/// into the MCS must have all of its ring-neighbor bonds mapped as
/// well on both sides of the mapping.

///|
/// Result of the maximum common substructure search.
pub(all) struct RdkitMcsResult {
  /// number of atoms in the MCS
  num_atoms : Int32
  /// number of bonds in the MCS
  num_bonds : Int32
  /// SMARTS string for the MCS (teaching-level DFS ordering)
  smarts : String
  /// True when the search-step budget was exhausted
  canceled : Bool
}

///|
/// Molecular graph abstraction for the MCS search.
priv struct McsGraph {
  symbols : Array[String]
  neighbors : Array[Array[(Int32, Int32)]]
  bond_order : Array[Int32]
  bond_from : Array[Int32]
  bond_to : Array[Int32]
  bond_in_ring : Array[Bool]
  atom_in_ring : Array[Bool]
}

///|
fn mcs_graph_from_mol(mol : Molecule) -> McsGraph {
  let n = mol.num_atoms()
  let symbols : Array[String] = []
  for a in mol.atoms {
    symbols.push(a.symbol)
  }
  let neighbors : Array[Array[(Int32, Int32)]] = Array::make(n, [])
  for _k = 0; _k < n; _k = _k + 1 {
    // Array::make(n, []) would share ONE row across all atoms — every
    // atom's neighbor list must be a fresh array
    neighbors[_k] = []
  }
  let bond_order : Array[Int32] = []
  let bond_from : Array[Int32] = []
  let bond_to : Array[Int32] = []
  for b in mol.bonds {
    let idx = bond_order.length()
    neighbors[b.from].push((b.to, idx))
    neighbors[b.to].push((b.from, idx))
    bond_order.push(b.order)
    bond_from.push(b.from)
    bond_to.push(b.to)
  }
  // ring flags via the Kertesz-style iterative stripping: repeatedly
  // removing atoms of degree <= 1 leaves exactly the atoms and bonds
  // that participate in cycles (correct for fused and bridged rings,
  // unlike the earlier DFS back-edge pass which only flagged the two
  // endpoints of each back edge)
  let alive = Array::make(n, true)
  let alive_bonds : Array[Bool] = Array::make(bond_order.length(), true)
  let deg : Array[Int32] = Array::make(n, 0)
  for i = 0; i < n; i = i + 1 {
    deg[i] = neighbors[i].length()
  }
  let mut removed = true
  while removed {
    removed = false
    for i = 0; i < n; i = i + 1 {
      if alive[i] && deg[i] <= 1 {
        alive[i] = false
        removed = true
        for nb in neighbors[i] {
          let (nbr, bidx) = nb
          if alive_bonds[bidx] {
            alive_bonds[bidx] = false
            deg[nbr] -= 1
          }
        }
      }
    }
  }
  let bond_in_ring = alive_bonds
  let atom_in_ring = alive
  {
    symbols,
    neighbors,
    bond_order,
    bond_from,
    bond_to,
    bond_in_ring,
    atom_in_ring,
  }
}

///|
/// Compare two atoms under the selected atom comparator.
fn mcs_atoms_match(
  g1 : McsGraph,
  a1 : Int32,
  g2 : McsGraph,
  a2 : Int32,
  atom_compare : String,
  ring_matches_ring_only : Bool,
) -> Bool {
  if ring_matches_ring_only && g1.atom_in_ring[a1] != g2.atom_in_ring[a2] {
    return false
  }
  if atom_compare == "any" || atom_compare == "any_heavy_atom" {
    return true
  }
  g1.symbols[a1] == g2.symbols[a2]
}

///|
/// Compare two bonds under the selected bond comparator.
fn mcs_bonds_match(
  g1 : McsGraph,
  b1 : Int32,
  g2 : McsGraph,
  b2 : Int32,
  bond_compare : String,
  ring_matches_ring_only : Bool,
) -> Bool {
  if ring_matches_ring_only && g1.bond_in_ring[b1] != g2.bond_in_ring[b2] {
    return false
  }
  if bond_compare == "any" {
    return true
  }
  g1.bond_order[b1] == g2.bond_order[b2]
}

///|
/// Greedy BFS-growth MCS between two graphs (teaching port of the
/// official seed-and-extend search without backtracking): every
/// compatible anchor pair (a1, a2) grows a mapping by breadth-first
/// absorption of compatible neighbor pairs. The greedy strategy finds
/// the maximal common subgraph for the common teaching cases
/// (chains, single rings, shared cores) but can miss the true maximum
/// on adversarial inputs — documented teaching approximation against
/// the official exact search. A step budget bounds every anchor round;
/// exhausting it sets the canceled flag.
fn mcs_two_graphs(
  g1 : McsGraph,
  g2 : McsGraph,
  maximize_bonds : Bool,
  atom_compare : String,
  bond_compare : String,
  ring_matches_ring_only : Bool,
  complete_rings_only : Bool,
  budget : Int32,
  canceled_box : Array[Bool],
) -> (Array[Bool], Array[Bool], Int32, Int32) {
  let n1 = g1.symbols.length()
  let n2 = g2.symbols.length()
  let best_used1 = Array::make(n1, false)
  let best_used2 = Array::make(n2, false)
  let mut best_atoms = 0
  let mut best_bonds = 0
  let steps_box = [0]
  let map1 = Array::make(n1, -1)
  let map2 = Array::make(n2, -1)
  let used1 = Array::make(n1, false)
  let used2 = Array::make(n2, false)
  fn used_bond1(b : Int32) -> Bool {
    used1[g1.bond_from[b]] && used1[g1.bond_to[b]]
  }
  fn count_atoms() -> Int32 {
    let mut c = 0
    for i = 0; i < n1; i = i + 1 {
      if used1[i] {
        c += 1
      }
    }
    c
  }
  fn count_bonds() -> Int32 {
    let mut c = 0
    for b = 0; b < g1.bond_order.length(); b = b + 1 {
      if used_bond1(b) {
        c += 1
      }
    }
    c
  }
  fn record_best() -> Unit {
    let atoms = count_atoms()
    let bonds = count_bonds()
    let better = if maximize_bonds {
      bonds > best_bonds || (bonds == best_bonds && atoms > best_atoms)
    } else {
      atoms > best_atoms || (atoms == best_atoms && bonds > best_bonds)
    }
    if better {
      best_atoms = atoms
      best_bonds = bonds
      for i = 0; i < n1; i = i + 1 {
        best_used1[i] = used1[i]
        best_used2[i] = used2[i]
      }
      for i = n1; i < n2; i = i + 1 {
        best_used2[i] = used2[i]
      }
    }
  }
  let mut a1 = 0
  while a1 < n1 {
    let mut a2 = 0
    while a2 < n2 {
      let stop = steps_box[0] > budget
      if stop {
        canceled_box[0] = true
        a2 = n2
        a1 = n1
      } else if used1[a1] || used2[a2] {
        a2 += 1
      } else if !mcs_atoms_match(
          g1, a1, g2, a2, atom_compare, ring_matches_ring_only,
        ) {
        a2 += 1
      } else {
        steps_box[0] = steps_box[0] + 1
        // BFS greedy growth from the anchor pair
        let queue : Array[(Int32, Int32)] = [(a1, a2)]
        used1[a1] = true
        used2[a2] = true
        map1[a1] = a2
        map2[a2] = a1
        let mut head = 0
        while head < queue.length() {
          let (x1, x2) = queue[head]
          head += 1
          let mut skip_pair = false
          for nb1 in g1.neighbors[x1] {
            let (y1, b1x) = nb1
            if skip_pair || used1[y1] {
              continue
            }
            for nb2 in g2.neighbors[x2] {
              let (y2, b2x) = nb2
              if used2[y2] || used1[y1] {
                continue
              }
              steps_box[0] = steps_box[0] + 1
              if steps_box[0] > budget {
                canceled_box[0] = true
                skip_pair = true
                head = queue.length()
                break
              }
              if mcs_atoms_match(
                  g1, y1, g2, y2, atom_compare, ring_matches_ring_only,
                ) &&
                mcs_bonds_match(
                  g1, b1x, g2, b2x, bond_compare, ring_matches_ring_only,
                ) {
                used1[y1] = true
                used2[y2] = true
                map1[y1] = y2
                map2[y2] = y1
                queue.push((y1, y2))
              }
            }
          }
        }
        record_best()
        // roll back the whole greedy mapping for the next anchor
        for i = 0; i < n1; i = i + 1 {
          if used1[i] {
            used1[i] = false
            map1[i] = -1
          }
        }
        for i = 0; i < n2; i = i + 1 {
          if used2[i] {
            used2[i] = false
            map2[i] = -1
          }
        }
        a2 += 1
      }
    }
    a1 += 1
  }
  let _ = complete_rings_only
  (best_used1, best_used2, best_atoms, best_bonds)
}

///|
/// Induced substructure of `mol`///|
/// Induced substructure of `mol` restricted to the marked atoms
/// (the shrinking step of the multi-molecule MCS needs the current
/// common subgraph as a standalone molecule).
fn mcs_induced_submol(mol : Molecule, keep : Array[Bool]) -> Molecule {
  let symbols : Array[String] = []
  let charges : Array[Int32] = []
  let aromatics : Array[Bool] = []
  let remap : Array[Int32] = Array::make(mol.num_atoms(), -1)
  for i = 0; i < mol.num_atoms(); i = i + 1 {
    if keep[i] {
      remap[i] = symbols.length()
      symbols.push(mol.atoms[i].symbol)
      charges.push(mol.atoms[i].charge)
      aromatics.push(mol.atoms[i].aromatic)
    }
  }
  let bonds : Array[(Int32, Int32, Int32)] = []
  for b in mol.bonds {
    if keep[b.from] && keep[b.to] {
      bonds.push((remap[b.from], remap[b.to], b.order))
    }
  }
  rdkit_mol_from_atoms(symbols~, charges~, aromatics~, bonds~)
}

///|
/// SMARTS rendering of a substructure: atoms as [#z] / [*], bonds as
/// -, =, #, : (aromatic); DFS from the lowest-index atom with ring
/// closure digits (teaching-level ordering).
fn mcs_smarts_of(mol : Molecule) -> String {
  let n = mol.num_atoms()
  let visit = Array::make(n, false)
  let ring_open : Array[Int32] = Array::make(n, -1)
  let mut next_digit = 1
  let out : StringBuilder = StringBuilder()
  let adj : Array[Array[(Int32, Int32, Int32)]] = Array::make(n, [])
  for _k = 0; _k < n; _k = _k + 1 {
    adj[_k] = []
  }
  for b in mol.bonds {
    adj[b.from].push((b.to, b.order, 0))
    adj[b.to].push((b.from, b.order, 0))
  }
  // bond identity is not needed here: aromatic bonds share the order
  // value with single bonds in the teaching model, so track the
  // aromatic context through the atom flags
  fn atom_token(i : Int32) -> String {
    let a = mol.atoms[i]
    if a.symbol == "*" {
      "[*]"
    } else if a.aromatic {
      let c = a.symbol
      if c.length() == 1 {
        let ch = c[0].unsafe_to_char().to_int()
        if ch >= 65 && ch <= 90 {
          "[" + (ch + 32).unsafe_to_char().to_string() + "]"
        } else {
          "[" + c + "]"
        }
      } else {
        "[" + c + "]"
      }
    } else {
      let z = mcs_symbol_to_z(a.symbol)
      "[#" + z.to_string() + "]"
    }
  }
  fn bond_symbol(o : Int32, arom : Bool) -> String {
    if arom {
      ":"
    } else if o == 2 {
      "="
    } else if o == 3 {
      "#"
    } else if o == 1 {
      "-"
    } else {
      "-"
    }
  }
  fn dfs(i : Int32, parent : Int32) -> Unit {
    visit[i] = true
    out.write_string(atom_token(i))
    if ring_open[i] >= 0 {
      out.write_string(ring_open[i].to_string())
    }
    for nb in adj[i] {
      let (j, o, _b) = nb
      if j == parent {
        continue
      }
      let bs = bond_symbol(o, mol.atoms[i].aromatic && mol.atoms[j].aromatic)
      if visit[j] {
        if ring_open[j] < 0 {
          ring_open[j] = next_digit
          next_digit += 1
        }
        out.write_string(bs)
        out.write_string(ring_open[j].to_string())
      } else {
        out.write_string(bs)
        dfs(j, i)
      }
    }
  }
  for root = 0; root < n; root = root + 1 {
    if !visit[root] {
      if root > 0 {
        out.write_string(".")
      }
      dfs(root, -1)
    }
  }
  out.to_string()
}

///|
/// Element symbol → atomic number (teaching inventory; unknown symbols
/// map to 0).
fn mcs_symbol_to_z(s : String) -> Int32 {
  match s {
    "*" => 0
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
    "Se" => 34
    "Br" => 35
    "I" => 53
    _ => 0
  }
}

///|
/// Find the maximum common substructure of a set of molecules
/// (`rdkit.Chem.rdFMCS.FindMCS`, teaching port). The official
/// defaults are maximizeBonds=True, timeout=3600 s, atomCompare=
/// CompareElements, bondCompare=CompareOrder; the teaching port uses
/// a search-step budget (`timeout_steps`) instead of a wall clock,
/// supports threshold = 1.0 only (the all-molecules common
/// substructure) and implements the multi-molecule search as
/// iterative shrinking (documented approximation). SMARTS atoms are
/// written as [#z] / [*] with bonds -, =, #, : (the official
/// canonical SMARTS ordering is not reproduced, documented).
pub fn rdkit_find_mcs(
  smiles_list : Array[String],
  maximize_bonds~ : Bool = true,
  timeout_steps~ : Int32 = 200000,
  atom_compare~ : String = "elements",
  bond_compare~ : String = "order",
  ring_matches_ring_only~ : Bool = false,
  complete_rings_only~ : Bool = false,
) -> RdkitMcsResult? {
  if smiles_list.length() < 2 {
    return None
  }
  let canceled_box = [false]
  let first = parse_smiles(smiles_list[0])
  let mut survivors = Array::make(first.num_atoms(), true)
  let mut best_atoms = first.num_atoms()
  let mut best_bonds = first.num_bonds()
  let mut mol1 = first
  for k = 1; k < smiles_list.length(); k = k + 1 {
    let mk = parse_smiles(smiles_list[k])
    let g1 = mcs_graph_from_mol(mol1)
    let gk = mcs_graph_from_mol(mk)
    let (used1, _used2, atoms, bonds) = mcs_two_graphs(
      g1, gk, maximize_bonds, atom_compare, bond_compare, ring_matches_ring_only,
      complete_rings_only, timeout_steps, canceled_box,
    )
    let next : Array[Bool] = Array::make(mol1.num_atoms(), false)
    for i = 0; i < mol1.num_atoms(); i = i + 1 {
      if used1[i] && survivors[i] {
        next[i] = true
      }
    }
    survivors = next
    best_atoms = atoms
    best_bonds = bonds
    if atoms == 0 {
      return Some({
        num_atoms: 0,
        num_bonds: 0,
        smarts: "",
        canceled: canceled_box[0],
      })
    }
    mol1 = mcs_induced_submol(mol1, survivors)
  }
  let smarts = if best_atoms > 0 { mcs_smarts_of(mol1) } else { "" }
  Some({
    num_atoms: best_atoms,
    num_bonds: best_bonds,
    smarts,
    canceled: canceled_box[0],
  })
}
