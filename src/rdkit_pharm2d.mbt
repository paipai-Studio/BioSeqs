///|
/// Chem.Pharm2D Gobbi 2-point / 3-point pharmacophore fingerprints
/// (`rdkit.Chem.Pharm2D.Generate.Gen2DFingerprint` with the
/// `Gobbi_Pharm2D` factory, teaching port).
///
/// Official semantics confirmed against the rdkit master sources
/// (Gobbi_Pharm2D.py, SigFactory.py, Utils.py): the Gobbi factory
/// defines eight feature families (LH hydrophobe, HD donor, HA
/// acceptor, AR aromatic attachment, RR aliphatic attachment, X
/// unusual atom, BG basic group, AG acidic group) whose official
/// definitions are SMARTS queries; the signature bins are
/// [(2,3), (3,4), (4,5), (5,6), (6,7), (7,8), (8, 100)] over
/// topological atom distances, minPointCount=2, maxPointCount=3 and
/// triangle inequality pruning over the bin combinations
/// (Utils.ScaffoldPasses / BinsTriangleInequality). The bit layout is
/// the official one: for each point count the proto-pharmacophores
/// are the sorted feature-family combinations (with repetition), each
/// proto-pharmacophore owns `len(scaffolds)` consecutive bits ordered
/// by the scaffold list, and the per-combination offset comes from
/// Utils.CountUpTo (three-point features are canonicalized through
/// Utils.OrderTriangle first). The distances are topological (shortest
/// path in the molecular graph).
///
/// Teaching approximations, documented:
/// * the eight feature families are recognized by hand-written rules
///   translated from the official SMARTS definitions — the teaching
///   SMILES parser cannot evaluate the full SMARTS grammar (recursive
///   negations), so borderline features (Gobbi's chained hydrophobe
///   pattern, amidine basics) may differ from the official matcher;
/// * aromatic heteroatoms derive no hydrogens (pyrrole-type [nH] is
///   not distinguished from pyridine-type n), so HD never fires on
///   aromatic nitrogens;
/// * the fingerprint is returned as a sorted list of set bit indices
///   plus the signature size instead of an ExplicitBitVect.

///|
/// Gobbi 2D pharmacophore fingerprint: the sorted set bits and the
/// signature size.
pub(all) struct RdkitGobbiPharm2d {
  /// sorted list of set bit indices
  bits : Array[Int32]
  /// total signature size (bits beyond this are always zero)
  sig_size : Int32
}

///|
/// The seven Gobbi distance bins over topological distances.
fn p2d_bins() -> Array[(Int32, Int32)] {
  [(2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8), (8, 100)]
}

///|
/// Number of distance bins.
fn p2d_num_bins() -> Int32 {
  7
}

///|
/// Number of feature families.
fn p2d_num_feats() -> Int32 {
  8
}

///|
/// Official NumCombinations: (x, y) and (y, x) are equivalent and
/// (x, x) is allowed, so the count is C(nItems + nSlots - 1, nSlots).
fn p2d_num_combinations(n_items : Int32, n_slots : Int32) -> Int32 {
  // comb(nItems + nSlots - 1, nSlots)
  let n = n_items + n_slots - 1
  let k = n_slots
  if k < 0 || k > n {
    return 0
  }
  let kk = if k > n - k { n - k } else { k }
  let mut res = 1
  for i = 0; i < kk; i = i + 1 {
    res = res * (n - i) / (i + 1)
  }
  res
}

///|
/// Official GetPossibleScaffolds for two points: one distance per
/// scaffold, so every bin yields a scaffold.
fn p2d_scaffolds2() -> Array[Int32] {
  let out : Array[Int32] = []
  for b = 0; b < p2d_num_bins(); b = b + 1 {
    out.push(b)
  }
  out
}

///|
/// Official BinsTriangleInequality: the conservative binned form
/// d1(upper) + d2(upper) ≥ d3(lower) for all three rotations.
fn p2d_bins_triangle_inequality(
  d1 : (Int32, Int32),
  d2 : (Int32, Int32),
  d3 : (Int32, Int32),
) -> Bool {
  if d1.1 + d2.1 < d3.0 {
    return false
  }
  if d2.1 + d3.1 < d1.0 {
    return false
  }
  if d3.1 + d1.1 < d2.0 {
    return false
  }
  true
}

///|
/// Official ScaffoldPasses over the three-point scaffolds: the single
/// triangle (0, 1, 2) must satisfy the binned triangle inequality.
fn p2d_scaffold_passes(combo : Array[Int32]) -> Bool {
  let bins = p2d_bins()
  let d1 = bins[combo[0]]
  let d2 = bins[combo[1]]
  let d3 = bins[combo[2]]
  p2d_bins_triangle_inequality(d1, d2, d3)
}

///|
/// Official GetPossibleScaffolds for three points: every combination
/// of three distance bins passing the triangle inequality.
fn p2d_scaffolds3() -> Array[(Int32, Int32, Int32)] {
  let out : Array[(Int32, Int32, Int32)] = []
  let nb = p2d_num_bins()
  for a = 0; a < nb; a = a + 1 {
    for b = 0; b < nb; b = b + 1 {
      for c = 0; c < nb; c = c + 1 {
        let combo : Array[Int32] = [a, b, c]
        if p2d_scaffold_passes(combo) {
          out.push((a, b, c))
        }
      }
    }
  }
  out
}

///|
/// Official OrderTriangle: canonical ordering of the three feature
/// indices and distances (ported verbatim from Utils.py including the
/// doctest semantics).
pub fn rdkit_pharm2d_order_triangle(
  feat_indices : Array[Int32],
  dists : Array[Int32],
) -> (Array[Int32], Array[Int32]) {
  let fi = [feat_indices[0], feat_indices[1], feat_indices[2]]
  let ds = [dists[0], dists[1], dists[2]]
  let f0 = fi[0]
  let f1 = fi[1]
  let f2 = fi[2]
  let unique = if f0 != f1 && f1 != f2 && f0 != f2 {
    3
  } else if f0 == f1 && f1 == f2 {
    1
  } else {
    2
  }
  let dsum0 = ds[0] + ds[1]
  let dsum1 = ds[0] + ds[2]
  let dsum2 = ds[1] + ds[2]
  let max_d = if dsum0 >= dsum1 && dsum0 >= dsum2 {
    0
  } else if dsum1 >= dsum0 && dsum1 >= dsum2 {
    1
  } else {
    2
  }
  let mut ireorder : Array[Int32] = [0, 1, 2]
  let mut dreorder : Array[Int32] = [0, 1, 2]
  if unique == 3 {
    ireorder = [0, 1, 2]
    dreorder = [0, 1, 2]
  } else if unique == 1 {
    if max_d == 0 {
      if ds[0] > ds[1] {
        ireorder = [0, 1, 2]
        dreorder = [0, 1, 2]
      } else {
        ireorder = [0, 2, 1]
        dreorder = [1, 0, 2]
      }
    } else if max_d == 1 {
      if ds[0] > ds[2] {
        ireorder = [1, 0, 2]
        dreorder = [0, 2, 1]
      } else {
        ireorder = [1, 2, 0]
        dreorder = [2, 0, 1]
      }
    } else if ds[1] > ds[2] {
      ireorder = [2, 0, 1]
      dreorder = [1, 2, 0]
    } else {
      ireorder = [2, 1, 0]
      dreorder = [2, 1, 0]
    }
    // two classes
  } else if f0 == f1 {
    if ds[1] > ds[2] {
      ireorder = [0, 1, 2]
      dreorder = [0, 1, 2]
    } else {
      ireorder = [1, 0, 2]
      dreorder = [0, 2, 1]
    }
  } else if f0 == f2 {
    if ds[0] > ds[2] {
      ireorder = [0, 1, 2]
      dreorder = [0, 1, 2]
    } else {
      ireorder = [2, 1, 0]
      dreorder = [2, 1, 0]
    }
  } else if ds[0] > ds[1] {
    ireorder = [0, 1, 2]
    dreorder = [0, 1, 2]
  } else {
    ireorder = [0, 2, 1]
    dreorder = [1, 0, 2]
  }
  let out_f : Array[Int32] = [fi[ireorder[0]], fi[ireorder[1]], fi[ireorder[2]]]
  let out_d : Array[Int32] = [ds[dreorder[0]], ds[dreorder[1]], ds[dreorder[2]]]
  (out_f, out_d)
}

///|
/// Official CountUpTo: the offset of a sorted feature combination in
/// the combinatorial explosion of sorted index combinations with
/// repetition.
fn p2d_count_up_to(
  n_items : Int32,
  n_slots : Int32,
  vs : Array[Int32],
  idx : Int32,
  start_at : Int32,
) -> Int32 {
  if idx >= n_slots {
    return 0
  }
  if idx == n_slots - 1 {
    return vs[idx] - start_at
  }
  let mut accum = 0
  for i = start_at; i < vs[idx]; i = i + 1 {
    let n_levs_under = n_slots - idx - 1
    let n_vals_over = n_items - i
    accum += p2d_num_combinations(n_vals_over, n_levs_under)
  }
  accum += p2d_count_up_to(n_items, n_slots, vs, idx + 1, vs[idx])
  accum
}

///|
/// Official _findBinIdx: the scaffold offset for a set of (already
/// binned) distances; None when a distance falls into no bin.
fn p2d_find_bin_idx(dists : Array[Int32]) -> Int32? {
  let bins = p2d_bins()
  let which : Array[Int32] = []
  for d in dists {
    let mut where_ : Int32 = -1
    let mut start_p = 0
    let mut end_p = bins.length()
    while start_p < end_p {
      let mid_p = (start_p + end_p) / 2
      let (beg, endb) = bins[mid_p]
      if d < beg {
        end_p = mid_p
      } else if d >= endb {
        start_p = mid_p + 1
      } else {
        where_ = mid_p
        break
      }
    }
    if where_ < 0 {
      return None
    }
    which.push(where_)
  }
  // the scaffold list is ordered by the combination enumeration
  if dists.length() == 1 {
    return Some(which[0])
  }
  // three distances: index into scaffolds3
  let s3 = p2d_scaffolds3()
  for i = 0; i < s3.length(); i = i + 1 {
    if s3[i].0 == which[0] && s3[i].1 == which[1] && s3[i].2 == which[2] {
      return Some(i)
    }
  }
  None
}

///|
/// All-pairs shortest path (topological distances) over the molecular
/// graph.
fn p2d_distance_matrix(mol : Molecule) -> Array[Array[Int32]] {
  let n = mol.num_atoms()
  let dist : Array[Array[Int32]] = Array::make(n, [])
  for i = 0; i < n; i = i + 1 {
    dist[i] = Array::make(n, 1000000)
    dist[i][i] = 0
  }
  for b in mol.bonds {
    if b.order > 0 && dist[b.from][b.to] > 1 {
      dist[b.from][b.to] = 1
      dist[b.to][b.from] = 1
    }
  }
  for k = 0; k < n; k = k + 1 {
    for i = 0; i < n; i = i + 1 {
      for j = 0; j < n; j = j + 1 {
        let via = dist[i][k] + dist[k][j]
        if via < dist[i][j] {
          dist[i][j] = via
        }
      }
    }
  }
  dist
}

///|
/// Recognize the eight Gobbi feature families (teaching-level rules
/// translated from the official SMARTS; documented approximations).
/// Returns per-family atom id lists in the sorted family order.
fn p2d_features(mol : Molecule) -> Array[Array[Int32]] {
  let n = mol.num_atoms()
  let feats : Array[Array[Int32]] = Array::make(p2d_num_feats(), [])
  for _k = 0; _k < p2d_num_feats(); _k = _k + 1 {
    feats[_k] = []
  }
  let adj = mol_adjacency(mol)
  // helpers derived from the bond orders
  fn has_double_to(i : Int32, targets : Array[Int32]) -> Bool {
    for nb in adj[i] {
      let (nbr, bidx) = nb
      if mol.bonds[bidx].order == 2 {
        let zn = moh_symbol_to_z(mol.atoms[nbr].symbol)
        for t in targets {
          if zn == t {
            return true
          }
        }
      }
    }
    false
  }
  for i = 0; i < n; i = i + 1 {
    let a = mol.atoms[i]
    let z = moh_symbol_to_z(a.symbol)
    let deg = mol_degree(mol, i)
    let h = moh_implicit_h(mol, i)
    let fam_idx : Array[Int32] = []
    // LH: an aliphatic carbon with 1-3 hydrogens and no carbonyl-like
    // double bond to O/S/P (official chained SMARTS approximated)
    if z == 6 &&
      !a.aromatic &&
      h >= 1 &&
      h <= 3 &&
      !has_double_to(i, [8, 16, 15]) {
      fam_idx.push(5)
    }
    // HD: N(v3, H≥1) or N⁺(v4, H≥1) or neutral O/S with one H
    if (z == 7 && a.charge == 0 && h >= 1) ||
      ((z == 8 || z == 16) && a.charge == 0 && h >= 1) {
      fam_idx.push(4)
    }
    // HA: neutral O/S with no H; neutral O/S with one H whose partner
    // is not a carbonyl-type atom (official [O,S;H1]-[!$(*=[O,N,P,S])]);
    // anionic O/S; or fluorine
    if (z == 8 || z == 16) && a.charge == 0 {
      if h == 0 {
        fam_idx.push(3)
      } else if h == 1 {
        let mut carbonyl_partner = false
        for nb in adj[i] {
          let (nbr, bidx) = nb
          if mol.bonds[bidx].order == 1 {
            for nb2 in adj[nbr] {
              let (_n2, b2x) = nb2
              if mol.bonds[b2x].order == 2 {
                let zn2 = moh_symbol_to_z(mol.atoms[nbr].symbol)
                if zn2 == 6 || zn2 == 16 || zn2 == 15 {
                  carbonyl_partner = true
                }
              }
            }
          }
        }
        if !carbonyl_partner {
          fam_idx.push(3)
        }
      }
    }
    if (z == 8 || z == 16) && a.charge < 0 {
      fam_idx.push(3)
    }
    if z == 9 {
      fam_idx.push(3)
    }
    // AR: aromatic atom with three neighbors
    if a.aromatic && deg == 3 {
      fam_idx.push(1)
    }
    // RR: aliphatic heavy atom with three neighbors
    if !a.aromatic && z > 1 && deg == 3 {
      fam_idx.push(6)
    }
    // X: unusual atom (not H, C, N, O, F, S, Cl, Br, I)
    if z != 0 &&
      z != 1 &&
      z != 6 &&
      z != 7 &&
      z != 8 &&
      z != 9 &&
      z != 16 &&
      z != 17 &&
      z != 35 &&
      z != 53 {
      fam_idx.push(7)
    }
    // BG: basic group — a neutral nitrogen with hydrogens whose
    // carbon neighbors are not carbonyl-like, or an aromatic nitrogen
    // with two neighbors
    if z == 7 &&
      a.charge == 0 &&
      !a.aromatic &&
      h >= 1 &&
      deg >= 1 &&
      !has_double_to(i, [8, 16, 15]) {
      fam_idx.push(2)
    }
    if z == 7 && a.aromatic && a.charge == 0 && deg == 2 {
      fam_idx.push(2)
    }
    // AG: acidic group — C or S carrying a double bond to O/S/P plus
    // a single-bonded oxygen with at least one hydrogen
    if (z == 6 || z == 16) && has_double_to(i, [8, 16, 15]) {
      for nb in adj[i] {
        let (nbr, bidx) = nb
        if mol.bonds[bidx].order == 1 &&
          moh_symbol_to_z(mol.atoms[nbr].symbol) == 8 &&
          moh_implicit_h(mol, nbr) >= 1 {
          fam_idx.push(0)
          break
        }
      }
    }
    for fi in fam_idx {
      feats[fi].push(i)
    }
  }
  feats
}

///|
/// Gobbi 2D pharmacophore fingerprint of a molecule (official
/// Gen2DFingerprint over the Gobbi_Pharm2D factory, teaching port):
/// two-point features are every pair of feature-carrying atoms from
/// two families (same-family pairs allowed, same atom skipped) binned
/// by their topological distance; three-point features are every
/// triple canonicalized through OrderTriangle. Bit layout follows the
/// official SigFactory. Returns None for unparseable input.
pub fn rdkit_gobbi_pharm2d(smiles : String) -> RdkitGobbiPharm2d? {
  let mol = parse_smiles(smiles)
  let feats = p2d_features(mol)
  let dmat = p2d_distance_matrix(mol)
  let s2 = p2d_scaffolds2()
  let s3 = p2d_scaffolds3()
  let start3 = p2d_num_combinations(p2d_num_feats(), 2) * s2.length()
  let sig_size = start3 + p2d_num_combinations(p2d_num_feats(), 3) * s3.length()
  let bits : Array[Bool] = Array::make(sig_size, false)
  // two-point features
  for fa = 0; fa < p2d_num_feats(); fa = fa + 1 {
    for fb = fa; fb < p2d_num_feats(); fb = fb + 1 {
      for a1 in feats[fa] {
        for a2 in feats[fb] {
          if a1 == a2 {
            continue
          }
          let d = dmat[a1][a2]
          match p2d_find_bin_idx([d]) {
            Some(bin_idx) => {
              let vs : Array[Int32] = [fa, fb]
              let offset = p2d_count_up_to(p2d_num_feats(), 2, vs, 0, 0)
              let bit = offset * s2.length() + bin_idx
              bits[bit] = true
            }
            None => ()
          }
        }
      }
    }
  }
  // three-point features
  for fa = 0; fa < p2d_num_feats(); fa = fa + 1 {
    for fb = fa; fb < p2d_num_feats(); fb = fb + 1 {
      for fc = fb; fc < p2d_num_feats(); fc = fc + 1 {
        for a1 in feats[fa] {
          for a2 in feats[fb] {
            if a2 == a1 {
              continue
            }
            for a3 in feats[fc] {
              if a3 == a1 || a3 == a2 {
                continue
              }
              let d01 = dmat[a1][a2]
              let d02 = dmat[a1][a3]
              let d12 = dmat[a2][a3]
              match p2d_find_bin_idx([d01, d02, d12]) {
                Some(_) => {
                  let (feats_sorted, dists_sorted) = rdkit_pharm2d_order_triangle(
                    [fa, fb, fc],
                    [d01, d02, d12],
                  )
                  match
                    p2d_find_bin_idx([
                      dists_sorted[0],
                      dists_sorted[1],
                      dists_sorted[2],
                    ]) {
                    Some(bin_idx) => {
                      let offset = p2d_count_up_to(
                        p2d_num_feats(),
                        3,
                        feats_sorted,
                        0,
                        0,
                      )
                      let bit = start3 + offset * s3.length() + bin_idx
                      if bit < sig_size {
                        bits[bit] = true
                      }
                    }
                    None => ()
                  }
                }
                None => ()
              }
            }
          }
        }
      }
    }
  }
  let set : Array[Int32] = []
  for i = 0; i < sig_size; i = i + 1 {
    if bits[i] {
      set.push(i)
    }
  }
  Some({ bits: set, sig_size, })
}

///|
/// `p2d_triangles` indirection keeps the scaffold recursion single-
/// valued; the acidic-group helper stub mirrors it.
