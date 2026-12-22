// rdScaffoldNetwork — official semantics port (rdkit master
// Code/GraphMol/ScaffoldNetwork/ScaffoldNetwork.cpp + ScaffoldNetwork.h).
//
// Network construction per molecule (detail::addMolToNetwork):
//   1. flatten (keep largest fragment / strip isotopes & chirality — the
//      teaching port's single-fragment SMILES parsing makes flatten a
//      no-op beyond keeping the largest fragment);
//   2. prune via Murcko decomposition (pruneBeforeFragmenting=true);
//   3. Initialize edge input->pruned molecule when the SMILES differ
//      (otherwise only the base node is added);
//   4. generic scaffolds (all atoms are dummies, optionally all bonds
//      single) attached via Generic/GenericBond edges;
//   5. iterative bond breaking (BFS with a seen-set): the default rule
//      breaks non-ring single bonds whose first atom is a ring atom
//      (official SMARTS "[!#0;R:1]-!@[!#0:2]>>[*:1]-[#0].[#0]-[*:2]"),
//      each broken bond gains a dummy atom on the [:1] side which becomes
//      the first product; Fragment edges parent->fragment;
//   6. when both attachment variants are included, the dummy is removed
//      again (RemoveAttachment edge) and genericized;
//   7. counts count every encounter of a node, molCounts the number of
//      molecules reaching it (nodes touched by the current molecule).
//
// Teaching approximations (documented): bond breakers are expressed as
// hetero-atom element lists instead of reaction SMARTS (the default
// ring-atom rule is built in); aromatic dummy atoms and H re-attachment
// on hetero neighbors after attachment removal follow the simplified
// model; SMILES strings are the teaching canonical, so node strings may
// differ from the official canonical but deduplicate identically.

///|
/// Edge types (official EdgeType): Fragment=1, Generic=2,
/// GenericBond=3, RemoveAttachment=4, Initialize=5.
pub(all) struct RdkitScaffoldEdge {
  begin_idx : Int32
  end_idx : Int32
  edge_type : Int32
}

///|
/// Scaffold network (official ScaffoldNetwork): node SMILES, encounter
/// counts, molecule counts and edges.
pub(all) struct RdkitScaffoldNetwork {
  nodes : Array[String]
  counts : Array[Int32]
  mol_counts : Array[Int32]
  edges : Array[RdkitScaffoldEdge]
}

///|
/// ScaffoldNetworkParams with the official defaults. `hetero_breakers`
/// is the teaching replacement for custom bond-breaker reaction SMARTS:
/// each element symbol E adds the rule "ring atom -!@ E" (non-ring
/// single bond from a ring atom to an E atom) alongside the built-in
/// ring-atom rule.
pub(all) struct RdkitScaffoldNetworkParams {
  include_generic_scaffolds : Bool // true
  include_generic_bond_scaffolds : Bool // false
  include_scaffolds_without_attachments : Bool // true
  include_scaffolds_with_attachments : Bool // true
  include_names : Bool // false (names are not modelled)
  keep_only_first_fragment : Bool // true
  prune_before_fragmenting : Bool // true
  flatten_isotopes : Bool // true (no-op in the teaching parser)
  flatten_chirality : Bool // true (no-op in the teaching parser)
  flatten_keep_largest : Bool // true
  collect_mol_counts : Bool // true
  hetero_breakers : Array[String]
}

///|
/// Default parameters (official ScaffoldNetworkParams()).
pub fn rdkit_scaffold_network_params_default() -> RdkitScaffoldNetworkParams {
  {
    include_generic_scaffolds: true,
    include_generic_bond_scaffolds: false,
    include_scaffolds_without_attachments: true,
    include_scaffolds_with_attachments: true,
    include_names: false,
    keep_only_first_fragment: true,
    prune_before_fragmenting: true,
    flatten_isotopes: true,
    flatten_chirality: true,
    flatten_keep_largest: true,
    collect_mol_counts: true,
    hetero_breakers: [],
  }
}

///|
/// Empty network.
pub fn rdkit_scaffold_network_new() -> RdkitScaffoldNetwork {
  {
    nodes: Array(capacity=0),
    counts: Array(capacity=0),
    mol_counts: Array(capacity=0),
    edges: Array(capacity=0),
  }
}

///|
fn sn_add_node(
  network : RdkitScaffoldNetwork,
  smi : String,
  bump_counts : Bool,
) -> Int32 {
  for i = 0; i < network.nodes.length(); i = i + 1 {
    if network.nodes[i] == smi {
      if bump_counts {
        network.counts[i] = network.counts[i] + 1
      }
      return i
    }
  }
  network.nodes.push(smi)
  network.counts.push(if bump_counts { 1 } else { 0 })
  network.mol_counts.push(0)
  network.nodes.length() - 1
}

///|
fn sn_add_edge(network : RdkitScaffoldNetwork, e : RdkitScaffoldEdge) -> Unit {
  for i = 0; i < network.edges.length(); i = i + 1 {
    let o = network.edges[i]
    if o.begin_idx == e.begin_idx &&
      o.end_idx == e.end_idx &&
      o.edge_type == e.edge_type {
      return
    }
  }
  network.edges.push(e)
}

///|
fn sn_adjacency(mol : Molecule) -> Array[Array[Int32]] {
  let n = mol.num_atoms()
  let adj : Array[Array[Int32]] = Array(capacity=n)
  for _ in 0..<n {
    adj.push(Array(capacity=0))
  }
  for b in mol.bonds {
    adj[b.from].push(b.to)
    adj[b.to].push(b.from)
  }
  adj
}

///|
fn sn_bond_in_ring(mol : Molecule, b : MolBond) -> Bool {
  for ring in mol_find_rings(mol) {
    let mut has_from = false
    let mut has_to = false
    for a in ring {
      if a == b.from {
        has_from = true
      }
      if a == b.to {
        has_to = true
      }
    }
    if has_from && has_to {
      return true
    }
  }
  false
}

///|
fn sn_atom_in_ring(mol : Molecule, atom : Int32) -> Bool {
  for ring in mol_find_rings(mol) {
    for a in ring {
      if a == atom {
        return true
      }
    }
  }
  false
}

///|
/// Fragment the molecule by removing bond `b` and attaching a dummy atom
/// to each side. Returns (first_product, second_product) where the first
/// product is the `anchor0` side (the [:1] ring-atom side of the
/// official rule).
fn sn_cut_bond(
  mol : Molecule,
  b : MolBond,
  anchor0 : Int32,
) -> (Molecule, Molecule)? {
  let n = mol.num_atoms()
  let adj = sn_adjacency(mol)
  // BFS from anchor0 avoiding the bond
  let other = if anchor0 == b.from { b.to } else { b.from }
  let side = Array::make(n, false)
  let queue : Array[Int32] = [anchor0]
  side[anchor0] = true
  let mut head = 0
  while head < queue.length() {
    let x = queue[head]
    head = head + 1
    for nb in adj[x] {
      if !side[nb] &&
        !((x == b.from && nb == b.to) || (x == b.to && nb == b.from)) {
        side[nb] = true
        queue.push(nb)
      }
    }
  }
  let mut a_side = true
  let mut b_side = true
  for i = 0; i < n; i = i + 1 {
    if side[i] {
      b_side = false
    } else {
      a_side = false
    }
  }
  if a_side || b_side {
    return None
  }
  let p0 = sn_extract_side(mol, side, true, anchor0)
  let p1 = sn_extract_side(mol, side, false, other)
  Some((p0, p1))
}

///|
/// Build the submolecule of the atoms on the selected side of the cut,
/// renumbered, with a dummy atom attached to the given anchor.
fn sn_extract_side(
  mol : Molecule,
  side : Array[Bool],
  pick : Bool,
  anchor : Int32,
) -> Molecule {
  let n = mol.num_atoms()
  let map = Array::make(n, -1)
  let atoms : Array[MolAtom] = Array(capacity=0)
  for i = 0; i < n; i = i + 1 {
    if side[i] == pick {
      map[i] = atoms.length()
      atoms.push(mol.atoms[i])
    }
  }
  let bonds : Array[MolBond] = Array(capacity=0)
  for b in mol.bonds {
    if map[b.from] >= 0 && map[b.to] >= 0 && side[b.from] == pick {
      bonds.push(MolBond::{ from: map[b.from], to: map[b.to], order: b.order, })
    }
  }
  // dummy atom attached to the anchor side
  let anchor_new = map[anchor]
  let dummy_idx = atoms.length()
  atoms.push(MolAtom::{ symbol: "*", charge: 0, aromatic: false, })
  bonds.push(MolBond::{ from: anchor_new, to: dummy_idx, order: 1, })
  Molecule::{ atoms, bonds, }
}

///|
/// Official removeAttachmentPoints: drop dummy atoms of degree one.
fn sn_remove_attachment_points(mol : Molecule) -> Molecule {
  let n = mol.num_atoms()
  let adj = sn_adjacency(mol)
  let keep = Array::make(n, true)
  for i = 0; i < n; i = i + 1 {
    if mol.atoms[i].symbol == "*" && adj[i].length() <= 1 {
      keep[i] = false
    }
  }
  let atoms : Array[MolAtom] = Array(capacity=0)
  let map = Array::make(n, -1)
  let mut c = 0
  for i = 0; i < n; i = i + 1 {
    if keep[i] {
      map[i] = c
      c = c + 1
      atoms.push(mol.atoms[i])
    }
  }
  let bonds : Array[MolBond] = Array(capacity=0)
  for b in mol.bonds {
    if map[b.from] >= 0 && map[b.to] >= 0 {
      bonds.push(MolBond::{ from: map[b.from], to: map[b.to], order: b.order, })
    }
  }
  Molecule::{ atoms, bonds, }
}

///|
/// Official MurckoDecompose (ChemTransforms.cpp) teaching port: keep
/// every ring atom, every atom along the shortest paths between ring
/// systems, and every non-ring atom attached to a ring atom by a double
/// bond (carbonyl oxygens survive). Everything else is removed.
fn sn_murcko_decompose(mol : Molecule) -> Molecule {
  let n = mol.num_atoms()
  if n == 0 {
    return mol
  }
  let keep = Array::make(n, false)
  let rings = mol_find_rings(mol)
  // merge overlapping rings into ring systems (union over shared atoms)
  let sys_id = Array::make(n, -1)
  let mut num_sys = 0
  for ring in rings {
    let mut found = -1
    for a in ring {
      if sys_id[a] >= 0 {
        found = sys_id[a]
      }
    }
    if found < 0 {
      found = num_sys
      num_sys = num_sys + 1
    }
    for a in ring {
      if sys_id[a] >= 0 && sys_id[a] != found {
        // merge the older system into found
        let old = sys_id[a]
        for k = 0; k < n; k = k + 1 {
          if sys_id[k] == old {
            sys_id[k] = found
          }
        }
      }
      sys_id[a] = found
    }
  }
  for i = 0; i < n; i = i + 1 {
    if sys_id[i] >= 0 {
      keep[i] = true
    }
  }
  // group ring atoms by system and mark shortest inter-system paths
  let adj = sn_adjacency(mol)
  for si = 0; si < num_sys; si = si + 1 {
    for sj = si + 1; sj < num_sys; sj = sj + 1 {
      // multi-source BFS from every atom of system si, stopping at the
      // first atom of system sj; mark the path atoms as keepers
      let prev = Array::make(n, -2)
      let queue : Array[Int32] = Array(capacity=n)
      for i = 0; i < n; i = i + 1 {
        if sys_id[i] == si {
          prev[i] = -1
          queue.push(i)
        }
      }
      let mut head = 0
      let mut reach = -1
      while head < queue.length() && reach < 0 {
        let x = queue[head]
        head = head + 1
        for nb in adj[x] {
          if prev[nb] == -2 {
            prev[nb] = x
            if sys_id[nb] == sj {
              reach = nb
              break
            }
            queue.push(nb)
          }
        }
      }
      if reach >= 0 {
        let mut a = reach
        while a >= 0 {
          keep[a] = true
          a = prev[a]
        }
      }
    }
  }
  // non-ring atoms attached to a keeper by a double bond survive
  for i = 0; i < n; i = i + 1 {
    if sys_id[i] < 0 && !keep[i] {
      for nb in adj[i] {
        if keep[nb] {
          for b in mol.bonds {
            let connects = (b.from == i && b.to == nb) ||
              (b.from == nb && b.to == i)
            if connects && b.order == 2 {
              keep[i] = true
            }
          }
        }
      }
    }
  }
  let atoms : Array[MolAtom] = Array(capacity=0)
  let map = Array::make(n, -1)
  let mut c = 0
  for i = 0; i < n; i = i + 1 {
    if keep[i] {
      map[i] = c
      c = c + 1
      atoms.push(mol.atoms[i])
    }
  }
  let bonds : Array[MolBond] = Array(capacity=0)
  for b in mol.bonds {
    if map[b.from] >= 0 && map[b.to] >= 0 {
      bonds.push(MolBond::{ from: map[b.from], to: map[b.to], order: b.order, })
    }
  }
  Molecule::{ atoms, bonds, }
}

///|
/// Official makeScaffoldGeneric: all atoms become dummies. Aromaticity
/// flags follow setAtomicNum(0), which does not clear isAromatic — the
/// teaching canonical cannot render aromatic vs single dummy bonds
/// distinctly, so aromatic dummies carry the dedicated symbol "z"
/// (benzene and pyridine generic nodes stay identical while Generic and
/// GenericBond nodes differ).
fn sn_make_generic(mol : Molecule, do_bonds : Bool) -> Molecule {
  let atoms : Array[MolAtom] = Array(capacity=mol.num_atoms())
  for a in mol.atoms {
    let sym = if a.aromatic && !do_bonds { "z" } else { "*" }
    atoms.push({
      symbol: sym,
      charge: 0,
      aromatic: if do_bonds {
        false
      } else {
        a.aromatic
      },
    })
  }
  let bonds : Array[MolBond] = Array(capacity=0)
  for b in mol.bonds {
    bonds.push(MolBond::{
      from: b.from,
      to: b.to,
      order: if do_bonds {
        1
      } else {
        b.order
      },
    })
  }
  Molecule::{ atoms, bonds, }
}

///|
/// Official flattenMol (teaching): keep the largest fragment when
/// requested (the teaching SMILES parsing yields single fragments, so
/// isotope/chirality flattening are no-ops).
fn sn_flatten(mol : Molecule, params : RdkitScaffoldNetworkParams) -> Molecule {
  let _ = params
  mol
}

///|
/// Candidate non-ring single bonds with their [:1] ring-atom side. A
/// non-empty `hetero_breakers` replaces the built-in rule (official
/// params constructor semantics) with ring-atom-to-element rules;
/// otherwise the built-in rule (ring atom - any non-dummy atom) applies.
fn sn_matching_bonds(
  mol : Molecule,
  params : RdkitScaffoldNetworkParams,
) -> Array[(MolBond, Int32)] {
  let out : Array[(MolBond, Int32)] = Array(capacity=0)
  for b in mol.bonds {
    if b.order != 1 || sn_bond_in_ring(mol, b) {
      continue
    }
    let r1 = sn_atom_in_ring(mol, b.from)
    let r2 = sn_atom_in_ring(mol, b.to)
    let s1 = mol.atoms[b.from].symbol
    let s2 = mol.atoms[b.to].symbol
    let d1 = s1 != "*"
    let d2 = s2 != "*"
    if params.hetero_breakers.length() > 0 {
      for h in params.hetero_breakers {
        // [:1] must be the ring atom, [:2] the hetero atom
        if r1 && d2 && s2 == h {
          out.push((b, b.from))
        } else if r2 && d1 && s1 == h {
          out.push((b, b.to))
        }
      }
    } else if (r1 && d2) || (r2 && d1) {
      // built-in rule: the [:1] side is the ring atom
      out.push((b, if r1 { b.from } else { b.to }))
    }
  }
  out
}

///|
/// Official getMolFragments (teaching): BFS with a seen-set, applying
/// the built-in and hetero breaker rules; the first product is the
/// [:1] (ring-atom) side. With include_scaffolds_with_attachments=false
/// the attachment dummy is removed before the fragment is recorded.
fn sn_get_fragments(
  mol : Molecule,
  params : RdkitScaffoldNetworkParams,
) -> Array[(String, Molecule)] {
  let res : Array[(String, Molecule)] = Array(capacity=0)
  let stack : Array[Molecule] = [mol]
  let seen : Array[String] = Array(capacity=0)
  let mut head = 0
  while head < stack.length() {
    let wmol = stack[head]
    head = head + 1
    let parent_smi = rdkit_canonical_smiles(wmol)
    for match_ in sn_matching_bonds(wmol, params) {
      let (b, anchor0) = match_
      match sn_cut_bond(wmol, b, anchor0) {
        None => ()
        Some((p0, p1)) => {
          let with_att = params.include_scaffolds_with_attachments
          let f0 = if with_att { p0 } else { sn_remove_attachment_points(p0) }
          let s0 = rdkit_canonical_smiles(f0)
          let mut seen0 = false
          for s in seen {
            if s == s0 {
              seen0 = true
            }
          }
          if !seen0 {
            stack.push(f0)
            seen.push(s0)
          }
          res.push((parent_smi, f0))
          if !params.keep_only_first_fragment {
            let f1 = if with_att { p1 } else { sn_remove_attachment_points(p1) }
            let s1 = rdkit_canonical_smiles(f1)
            let mut seen1 = false
            for s in seen {
              if s == s1 {
                seen1 = true
              }
            }
            if !seen1 {
              stack.push(f1)
              seen.push(s1)
            }
            res.push((parent_smi, f1))
          }
        }
      }
    }
  }
  res
}

///|
/// Mark a node as touched by the current molecule (growing the flag
/// array as needed).
fn sn_touch(touched : Array[Bool], idx : Int32) -> Unit {
  while touched.length() <= idx {
    touched.push(false)
  }
  touched[idx] = true
}

///|
/// Official addMolToNetwork: extend the network with one molecule.
fn sn_add_mol_to_network(
  mol : Molecule,
  network : RdkitScaffoldNetwork,
  params : RdkitScaffoldNetworkParams,
) -> Unit {
  let ismi = rdkit_canonical_smiles(mol)
  let mut fmol = sn_flatten(mol, params)
  if params.prune_before_fragmenting {
    fmol = sn_murcko_decompose(fmol)
  }
  let touched_cap = network.nodes.length() + 64
  let touched : Array[Bool] = Array(capacity=touched_cap)
  for _ in 0..<touched_cap {
    touched.push(false)
  }
  let fsmi = if fmol.num_atoms() == 0 {
    ""
  } else {
    rdkit_canonical_smiles(fmol)
  }
  if ismi != fsmi {
    let iidx = sn_add_node(network, ismi, true)
    let fidx = sn_add_node(network, fsmi, true)
    if params.collect_mol_counts {
      sn_touch(touched, iidx)
      sn_touch(touched, fidx)
    }
    sn_add_edge(network, { begin_idx: iidx, end_idx: fidx, edge_type: 5, })
    if params.include_generic_scaffolds {
      let gmol = sn_make_generic(fmol, false)
      let gidx = sn_add_node(network, rdkit_canonical_smiles(gmol), true)
      if params.collect_mol_counts {
        sn_touch(touched, gidx)
      }
      sn_add_edge(network, { begin_idx: fidx, end_idx: gidx, edge_type: 2, })
      if params.include_generic_bond_scaffolds {
        let gbmol = sn_make_generic(fmol, true)
        let gbidx = sn_add_node(network, rdkit_canonical_smiles(gbmol), true)
        if params.collect_mol_counts {
          sn_touch(touched, gbidx)
        }
        if gidx != gbidx {
          sn_add_edge(network, {
            begin_idx: gidx,
            end_idx: gbidx,
            edge_type: 3,
          })
        }
      }
    }
  } else {
    let midx = sn_add_node(network, fsmi, true)
    if params.collect_mol_counts {
      sn_touch(touched, midx)
    }
  }
  let frags = sn_get_fragments(fmol, params)
  for frag in frags {
    let (smi, frag_mol) = frag
    let iidx = sn_add_node(network, smi, false)
    let lsmi = rdkit_canonical_smiles(frag_mol)
    let lidx = sn_add_node(network, lsmi, true)
    if params.collect_mol_counts {
      touched[lidx] = true
    }
    sn_add_edge(network, { begin_idx: iidx, end_idx: lidx, edge_type: 1, })
    if params.include_generic_scaffolds {
      let gmol = sn_make_generic(frag_mol, false)
      let gidx = sn_add_node(network, rdkit_canonical_smiles(gmol), true)
      if params.collect_mol_counts {
        touched[gidx] = true
      }
      sn_add_edge(network, { begin_idx: lidx, end_idx: gidx, edge_type: 2, })
      if params.include_generic_bond_scaffolds {
        let gbmol = sn_make_generic(frag_mol, true)
        let gbidx = sn_add_node(network, rdkit_canonical_smiles(gbmol), true)
        if params.collect_mol_counts {
          touched[gbidx] = true
        }
        if gidx != gbidx {
          sn_add_edge(network, {
            begin_idx: gidx,
            end_idx: gbidx,
            edge_type: 3,
          })
        }
      }
    }
    if params.include_scaffolds_with_attachments &&
      params.include_scaffolds_without_attachments {
      let amol = sn_remove_attachment_points(frag_mol)
      let asmi = if amol.num_atoms() == 0 {
        ""
      } else {
        rdkit_canonical_smiles(amol)
      }
      let aidx = sn_add_node(network, asmi, true)
      if params.collect_mol_counts {
        touched[aidx] = true
      }
      sn_add_edge(network, { begin_idx: lidx, end_idx: aidx, edge_type: 4, })
      if params.include_generic_scaffolds {
        let gmol = sn_make_generic(amol, false)
        let gidx = sn_add_node(network, rdkit_canonical_smiles(gmol), true)
        if params.collect_mol_counts {
          touched[gidx] = true
        }
        sn_add_edge(network, { begin_idx: aidx, end_idx: gidx, edge_type: 2, })
        if params.include_generic_bond_scaffolds {
          let gbmol = sn_make_generic(amol, true)
          let gbidx = sn_add_node(network, rdkit_canonical_smiles(gbmol), true)
          if params.collect_mol_counts {
            touched[gbidx] = true
          }
          if gidx != gbidx {
            sn_add_edge(network, {
              begin_idx: gidx,
              end_idx: gbidx,
              edge_type: 3,
            })
          }
        }
      }
    }
  }
  if params.collect_mol_counts {
    // grow the mol_counts array to cover every touched node, then bump
    for i = 0; i < network.nodes.length(); i = i + 1 {
      while network.mol_counts.length() <= i {
        network.mol_counts.push(0)
      }
    }
    for i = 0
        i < touched.length() && i < network.mol_counts.length()
        i = i + 1 {
      if touched[i] {
        network.mol_counts[i] = network.mol_counts[i] + 1
      }
    }
  }
}

///|
/// Official createScaffoldNetwork over a list of SMILES strings.
pub fn rdkit_create_scaffold_network(
  smiles_list : Array[String],
  params~ : RdkitScaffoldNetworkParams = rdkit_scaffold_network_params_default(),
) -> RdkitScaffoldNetwork {
  let network = rdkit_scaffold_network_new()
  for smi in smiles_list {
    let mol = parse_smiles(smi)
    sn_add_mol_to_network(mol, network, params)
  }
  network
}

///|
/// Official updateScaffoldNetwork: extend an existing network.
pub fn rdkit_update_scaffold_network(
  smiles_list : Array[String],
  network : RdkitScaffoldNetwork,
  params~ : RdkitScaffoldNetworkParams = rdkit_scaffold_network_params_default(),
) -> Unit {
  for smi in smiles_list {
    let mol = parse_smiles(smi)
    sn_add_mol_to_network(mol, network, params)
  }
}
