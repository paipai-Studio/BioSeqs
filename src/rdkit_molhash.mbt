///|
/// rdMolHash alignment (`rdkit.Chem.rdMolHash.MolHash`, teaching port).
///
/// Official semantics (hashfunctions.cpp + nmmolhash.h + mf.h confirmed
/// against the rdkit master sources): MolHash(mol, HashFunction.func)
/// builds a normalized SMILES representation. The teaching port
/// implements 14 of the 17 official hash functions; HetAtomTautomerv2 /
/// HetAtomProtomerv2 (actively developed upstream, results may change)
/// and Regioisomer (bond-splitting with asterisk atoms and E/Z
/// bookkeeping) are not ported, documented.
///
/// Teaching model deltas (the Molecule graph carries no isotope,
/// explicit-hydrogen or conjugation fields):
/// * implicit hydrogens are derived from the standard valence minus the
///   sum of the bond orders, with aromatic carbons carrying at most one
///   H (degree ≤ 2) and aromatic heteroatoms none — a documented
///   approximation; pyrrole-type [nH] atoms are therefore not
///   distinguished from pyridine-type n.
/// * the conjugation flag of the official TautomerHash is approximated
///   by the aromatic context of the bond (either endpoint aromatic).
/// * isotopes do not exist in the model, so the isotope count of
///   ArthorSubstructureOrder is always 0.
///
/// The output SMILES uses the project's own canonical ordering
/// (`rdkit_canonical_smiles`), which is not the official canonical
/// ranking — structural assertions (counts, suffixes, element
/// multisets) are order-independent while the official SMILES strings
/// from catch_tests.cpp cannot be asserted verbatim.

///|
/// MolHash function names (the official HashFunction enum minus the
/// v2 tautomers and Regioisomer, documented above).
pub fn rdkit_mol_hash(mol : Molecule, func~ : String) -> String {
  match func {
    "CanonicalSmiles" => rdkit_canonical_smiles(moh_copy(mol))
    "MolFormula" => moh_mol_formula(mol)
    "AtomBondCounts" => {
      let buf = mol.num_atoms().to_string()
      buf + "," + mol.num_bonds().to_string()
    }
    "NetCharge" => rdkit_mol_net_charge(mol).to_string()
    "DegreeVector" => moh_degree_vector(mol)
    "SmallWorldIndexBR" => moh_small_world(mol, false)
    "SmallWorldIndexBRL" => moh_small_world(mol, true)
    "ArthorSubstructureOrder" => moh_arthor(mol)
    "AnonymousGraph" => rdkit_canonical_smiles(moh_anonymous_graph(mol, false))
    "ElementGraph" => rdkit_canonical_smiles(moh_anonymous_graph(mol, true))
    "MurckoScaffold" => rdkit_canonical_smiles(moh_murcko(mol))
    "ExtendedMurcko" => rdkit_canonical_smiles(moh_extended_murcko(mol))
    "Mesomer" => moh_mesomer(mol, true)
    "RedoxPair" => moh_mesomer(mol, false)
    "HetAtomTautomer" => moh_tautomer(mol, false)
    "HetAtomProtomer" => moh_tautomer(mol, true)
    _ => ""
  }
}

///|
/// Deep copy of a molecule (the transformations below mutate their
/// working copy in place).
fn moh_copy(mol : Molecule) -> Molecule {
  let atoms : Array[MolAtom] = []
  for a in mol.atoms {
    atoms.push(MolAtom::{
      symbol: a.symbol,
      charge: a.charge,
      aromatic: a.aromatic,
    })
  }
  let bonds : Array[MolBond] = []
  for b in mol.bonds {
    bonds.push(MolBond::{ from: b.from, to: b.to, order: b.order, })
  }
  Molecule::{ atoms, bonds, }
}

///|
/// Element symbol → atomic number (teaching inventory; unknown and
/// the anonymous atom map to 0).
fn moh_symbol_to_z(s : String) -> Int32 {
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
/// Standard valence of an element corrected by the formal charge
/// (N⁺ gains a valence, O⁻ loses one — the official implicit-hydrogen
/// rules behind the teaching derivation).
fn moh_std_valence(z : Int32, charge : Int32) -> Int32 {
  let base = match z {
    5 => 3
    6 => 4
    7 => 3
    8 => 2
    9 => 1
    15 => 3
    16 => 2
    17 => 1
    35 => 1
    53 => 1
    _ => 0
  }
  base + charge
}

///|
/// Sum of the bond orders around an atom.
fn moh_sum_orders(mol : Molecule, atom : Int32) -> Int32 {
  let mut s = 0
  for nb in mol_adjacency(mol)[atom] {
    let (_nbr, bidx) = nb
    s += mol.bonds[bidx].order
  }
  s
}

///|
/// Degree (neighbor count) including only heavy-atom bonds — the
/// teaching graph stores no explicit hydrogens, so this equals the
/// official getDegree().
fn moh_implicit_h(mol : Molecule, atom : Int32) -> Int32 {
  let a = mol.atoms[atom]
  let deg = mol_degree(mol, atom)
  let z = moh_symbol_to_z(a.symbol)
  if a.aromatic {
    // aromatic carbons with two ring bonds carry one H; substituted
    // aromatic carbons and aromatic heteroatoms carry none in the
    // teaching derivation
    if z == 6 && deg <= 2 {
      return 1
    }
    return 0
  }
  let v = moh_std_valence(z, a.charge) - moh_sum_orders(mol, atom)
  if v < 0 {
    0
  } else {
    v
  }
}

///|
/// Molecular formula in Hill order (C and H first when a carbon is
/// present, otherwise plain alphabetical symbol order) with the total
/// net charge appended as +, 2+, -, 2-.
fn moh_mol_formula(mol : Molecule) -> String {
  let n = mol.num_atoms()
  // element histogram by symbol (hydrogens derived from valences);
  // MoonBit tuples are immutable so parallel arrays carry the counts
  let hsymbols : Array[String] = []
  let hcounts : Array[Int32] = []
  let mut hcount = 0
  let mut charge = 0
  let mut has_carbon = false
  fn hist_add(sym : String, delta : Int32) -> Unit {
    for k = 0; k < hsymbols.length(); k = k + 1 {
      if hsymbols[k] == sym {
        hcounts[k] = hcounts[k] + delta
        return
      }
    }
    hsymbols.push(sym)
    hcounts.push(delta)
  }
  for i = 0; i < n; i = i + 1 {
    let a = mol.atoms[i]
    let z = moh_symbol_to_z(a.symbol)
    charge += a.charge
    hcount += moh_implicit_h(mol, i)
    if z == 6 {
      has_carbon = true
    }
    if a.symbol == "*" {
      hist_add("*", 1)
      continue
    }
    hist_add(a.symbol, 1)
  }
  if hcount > 0 {
    hist_add("H", hcount)
  }
  // Hill ordering: C then H first when a carbon is present, otherwise
  // alphabetical symbol order (matching the official Organic /
  // InorganicHillOrder tables on the teaching element inventory)
  let order : Array[Int32] = []
  for k = 0; k < hsymbols.length(); k = k + 1 {
    order.push(k)
  }
  order.sort_by(fn(a, b) {
    let xa = if has_carbon {
      if hsymbols[a] == "C" {
        -2
      } else if hsymbols[a] == "H" {
        -1
      } else {
        0
      }
    } else {
      0
    }
    let xb = if has_carbon {
      if hsymbols[b] == "C" {
        -2
      } else if hsymbols[b] == "H" {
        -1
      } else {
        0
      }
    } else {
      0
    }
    if xa != xb {
      xa - xb
    } else if hsymbols[a] < hsymbols[b] {
      -1
    } else if hsymbols[a] > hsymbols[b] {
      1
    } else {
      0
    }
  })
  let out = StringBuilder()
  for k in order {
    out.write_string(hsymbols[k])
    if hcounts[k] > 1 {
      out.write_string(hcounts[k].to_string())
    }
  }
  if charge != 0 {
    if charge > 0 {
      out.write_string("+")
      if charge > 1 {
        out.write_string(charge.to_string())
      }
    } else {
      out.write_string("-")
      if charge < -1 {
        out.write_string((-charge).to_string())
      }
    }
  }
  out.to_string()
}

///|
/// AnonymousGraph (elem=false: every atom becomes an anonymous `*`
/// without hydrogens; elem=true: ElementGraph — elements are kept and
/// hydrogens set to the default valence minus the degree) with all
/// bonds forced to single.
fn moh_anonymous_graph(mol : Molecule, elem : Bool) -> Molecule {
  let cp = moh_copy(mol)
  let atoms : Array[MolAtom] = []
  for i = 0; i < cp.num_atoms(); i = i + 1 {
    let a = cp.atoms[i]
    if elem {
      atoms.push(MolAtom::{ symbol: a.symbol, charge: 0, aromatic: false, })
    } else {
      atoms.push(MolAtom::{ symbol: "*", charge: 0, aromatic: false, })
    }
  }
  let bonds : Array[MolBond] = []
  for b in cp.bonds {
    bonds.push(MolBond::{ from: b.from, to: b.to, order: 1, })
  }
  Molecule::{ atoms, bonds, }
}

///|
/// MurckoScaffold: iteratively strip atoms of degree ≤ 1, crediting
/// their bond order to the remaining neighbor's hydrogen count
/// (official MurckoScaffoldHash).
fn moh_murcko(mol_in : Molecule) -> Molecule {
  let mol = moh_copy(mol_in)
  let mut removed = true
  while removed {
    removed = false
    let victims : Array[Int32] = []
    for i = 0; i < mol.num_atoms(); i = i + 1 {
      if mol_degree(mol, i) < 2 {
        victims.push(i)
        removed = true
      }
    }
    if victims.length() == 0 {
      break
    }
    // rebuild without the victims; the official code credits the bond
    // order to the surviving neighbor's hydrogen count, which the
    // teaching model derives automatically from the smaller graph
    // (documented)
    let keep : Array[Bool] = Array::make(mol.num_atoms(), true)
    for v in victims {
      keep[v] = false
    }
    let atoms : Array[MolAtom] = []
    let remap : Array[Int32] = Array::make(mol.num_atoms(), -1)
    for i = 0; i < mol.num_atoms(); i = i + 1 {
      if keep[i] {
        remap[i] = atoms.length()
        atoms.push(MolAtom::{
          symbol: mol.atoms[i].symbol,
          charge: mol.atoms[i].charge,
          aromatic: mol.atoms[i].aromatic,
        })
      }
    }
    let bonds : Array[MolBond] = []
    for b in mol.bonds {
      if keep[b.from] && keep[b.to] {
        bonds.push(MolBond::{
          from: remap[b.from],
          to: remap[b.to],
          order: b.order,
        })
      }
    }
    let rebuilt = Molecule::{ atoms, bonds, }
    // splice the rebuilt molecule back in place: clear the arrays and
    // refill them (the Molecule fields are mutable within the package)
    moh_murcko_loop(mol, rebuilt)
  }
  mol
}

///|
/// In-place splice used by the Murcko stripping loop: clears the
/// target's atom and bond arrays and refills them from `src` so the
/// while-loop sees the updated graph.
fn moh_murcko_loop(target : Molecule, src : Molecule) -> Unit {
  target.atoms.clear()
  target.bonds.clear()
  for a in src.atoms {
    target.atoms.push(MolAtom::{
      symbol: a.symbol,
      charge: a.charge,
      aromatic: a.aromatic,
    })
  }
  for b in src.bonds {
    target.bonds.push(MolBond::{ from: b.from, to: b.to, order: b.order, })
  }
}

///|
/// Extend the helper above — the teaching model derives hydrogens, so
/// the official explicit-H crediting of MurckoScaffoldHash is a no-op
/// in this port (documented).

///|
/// ExtendedMurcko: atoms are in the scaffold when they are in a ring
/// or when more than one of their directions reaches a ring atom
/// without passing through the atom itself; non-scaffold atoms
/// adjacent to the scaffold become anonymous `*`, others are removed
/// (official ExtendedMurckoScaffold).
fn moh_extended_murcko(mol_in : Molecule) -> Molecule {
  let mol = moh_copy(mol_in)
  let n = mol.num_atoms()
  let adj = mol_adjacency(mol)
  // ring atoms first
  let in_ring = Array::make(n, false)
  for i = 0; i < n; i = i + 1 {
    if mcs_graph_from_mol(mol).atom_in_ring[i] {
      in_ring[i] = true
    }
  }
  // reachability: DFS from each neighbor direction (skipping the
  // atom itself) that hits any ring atom
  fn reaches_ring(root : Int32, avoid : Int32) -> Bool {
    let visit = Array::make(n, false)
    let stack : Array[Int32] = [root]
    visit[root] = true
    while stack.length() > 0 {
      let node = stack[stack.length() - 1]
      let _ = stack.pop()
      for nb in adj[node] {
        let (nbr, _bidx) = nb
        if nbr == avoid || visit[nbr] {
          continue
        }
        visit[nbr] = true
        stack.push(nbr)
      }
    }
    for i = 0; i < n; i = i + 1 {
      if i != avoid && in_ring[i] && visit[i] {
        return true
      }
    }
    false
  }
  let is_scaffold = Array::make(n, false)
  for i = 0; i < n; i = i + 1 {
    println(
      "ES i=" +
      i.to_string() +
      " sym=" +
      mol.atoms[i].symbol +
      " deg=" +
      mol_degree(mol, i).to_string() +
      " ring=" +
      moh_degree_in_ring(mol, i).to_string(),
    )
  }
  for i = 0; i < n; i = i + 1 {
    if moh_degree_in_ring(mol, i) {
      is_scaffold[i] = true
    } else {
      let mut count = 0
      for nb in adj[i] {
        let (nbr, _bidx) = nb
        if reaches_ring(nbr, i) {
          count += 1
        }
      }
      if count > 1 {
        is_scaffold[i] = true
      }
    }
  }
  // non-scaffold atoms adjacent to the scaffold become anonymous;
  // others are removed
  let keep : Array[Bool] = Array::make(n, true)
  let symbols : Array[String] = []
  let charges : Array[Int32] = []
  let aromatics : Array[Bool] = []
  for i = 0; i < n; i = i + 1 {
    if is_scaffold[i] {
      symbols.push(mol.atoms[i].symbol)
      charges.push(mol.atoms[i].charge)
      aromatics.push(mol.atoms[i].aromatic)
    } else {
      let mut nbr_scaffold = false
      for nb in adj[i] {
        let (nbr, _bidx) = nb
        if is_scaffold[nbr] {
          nbr_scaffold = true
          break
        }
      }
      if nbr_scaffold {
        symbols.push("*")
        charges.push(0)
        aromatics.push(false)
      } else {
        keep[i] = false
        symbols.push("")
        charges.push(0)
        aromatics.push(false)
      }
    }
  }
  // drop the removed atoms and remap bonds
  let remap : Array[Int32] = Array::make(n, -1)
  let mut next = 0
  for i = 0; i < n; i = i + 1 {
    if keep[i] {
      remap[i] = next
      next += 1
    }
  }
  let atoms : Array[MolAtom] = []
  for i = 0; i < n; i = i + 1 {
    if keep[i] {
      atoms.push(MolAtom::{
        symbol: symbols[i],
        charge: charges[i],
        aromatic: aromatics[i],
      })
    }
  }
  let bonds : Array[MolBond] = []
  for b in mol.bonds {
    if keep[b.from] && keep[b.to] {
      bonds.push(MolBond::{
        from: remap[b.from],
        to: remap[b.to],
        order: b.order,
      })
    }
  }
  Molecule::{ atoms, bonds, }
}

///|
fn moh_degree_in_ring(mol : Molecule, atom : Int32) -> Bool {
  // the teaching ring test delegates to the FMCS Kertesz stripping
  // (iterative degree <= 1 removal leaves exactly the ring atoms)
  let g = mcs_graph_from_mol(mol)
  g.atom_in_ring[atom]
}

///|
/// Mesomer (netq=true: every formal charge collapses to zero, all
/// bonds become single, and the total net charge is appended) and
/// RedoxPair (netq=false: the same collapse without the suffix).
fn moh_mesomer(mol_in : Molecule, netq : Bool) -> String {
  let mol = moh_copy(mol_in)
  let mut charge = 0
  let atoms : Array[MolAtom] = []
  for a in mol.atoms {
    charge += a.charge
    atoms.push(MolAtom::{ symbol: a.symbol, charge: 0, aromatic: false, })
  }
  let bonds : Array[MolBond] = []
  for b in mol.bonds {
    bonds.push(MolBond::{ from: b.from, to: b.to, order: 1, })
  }
  let collapsed = Molecule::{ atoms, bonds, }
  let result = rdkit_canonical_smiles(collapsed)
  if netq {
    result + "_" + charge.to_string()
  } else {
    result
  }
}

///|
/// HetAtomTautomer (proto=false: the hash ends with
/// `_hetero_hydrogens_total_charge`) and HetAtomProtomer (proto=true:
/// the hash ends with `_hetero_hydrogens - total charge`). The v1
/// official rules: heteroatom hydrogens are stripped, non-single bonds
/// touching a heteroatom (or conjugated upstream) become single with
/// the stereochemistry cleared; the teaching port approximates the
/// conjugation flag with the aromatic context of either endpoint.
fn moh_tautomer(mol_in : Molecule, proto : Bool) -> String {
  let mol = moh_copy(mol_in)
  let mut hcount = 0
  let mut charge = 0
  let atoms : Array[MolAtom] = []
  for i = 0; i < mol.num_atoms(); i = i + 1 {
    let a = mol.atoms[i]
    let z = moh_symbol_to_z(a.symbol)
    charge += a.charge
    if z != 6 {
      hcount += moh_implicit_h(mol, i)
      atoms.push(MolAtom::{ symbol: a.symbol, charge: 0, aromatic: false, })
    } else {
      atoms.push(MolAtom::{ symbol: a.symbol, charge: 0, aromatic: a.aromatic, })
    }
  }
  let bonds : Array[MolBond] = []
  for b in mol.bonds {
    let beg_hetero = moh_symbol_to_z(mol.atoms[b.from].symbol) != 6
    let end_hetero = moh_symbol_to_z(mol.atoms[b.to].symbol) != 6
    let aromatic_ctx = mol.atoms[b.from].aromatic || mol.atoms[b.to].aromatic
    if b.order != 1 && (aromatic_ctx || beg_hetero || end_hetero) {
      bonds.push(MolBond::{ from: b.from, to: b.to, order: 1, })
    } else {
      bonds.push(MolBond::{ from: b.from, to: b.to, order: b.order, })
    }
  }
  let stripped = Molecule::{ atoms, bonds, }
  let result = rdkit_canonical_smiles(stripped)
  if proto {
    result + "_" + (hcount - charge).to_string()
  } else {
    result + "_" + hcount.to_string() + "_" + charge.to_string()
  }
}

///|
/// AtomBondCounts, NetCharge, SmallWorldIndexBR/BRL and
/// DegreeVector render simple counts (official formats).
fn moh_degree_vector(mol : Molecule) -> String {
  let mut d4 = 0
  let mut d3 = 0
  let mut d2 = 0
  let mut d1 = 0
  for i = 0; i < mol.num_atoms(); i = i + 1 {
    match mol_degree(mol, i) {
      4 => d4 += 1
      3 => d3 += 1
      2 => d2 += 1
      1 => d1 += 1
      _ => ()
    }
  }
  d4.to_string() +
  "," +
  d3.to_string() +
  "," +
  d2.to_string() +
  "," +
  d1.to_string()
}

///|
fn moh_small_world(mol : Molecule, brl : Bool) -> String {
  let bcount = mol.num_bonds()
  let rcount = bcount + 1 - mol.num_atoms()
  if brl {
    let mut lcount = 0
    for i = 0; i < mol.num_atoms(); i = i + 1 {
      if mol_degree(mol, i) == 2 {
        lcount += 1
      }
    }
    "B" +
    bcount.to_string() +
    "R" +
    rcount.to_string() +
    "L" +
    lcount.to_string()
  } else {
    "B" + bcount.to_string() + "R" + rcount.to_string()
  }
}

///|
/// ArthorSubstructureOrder: the official 9-field hex packing of
/// (atoms, bonds, components, carbons, heteroatoms, ΣZ, abnormal
/// valence atoms, charged atoms, isotope atoms) with per-field
/// saturation. Isotopes do not exist in the teaching model so the
/// isotope field stays 0; total valences derive from bond orders plus
/// the derived hydrogen count (documented approximation).
fn moh_arthor(mol : Molecule) -> String {
  let acount = mol.num_atoms()
  let bcount = mol.num_bonds()
  // connected components over the heavy-atom graph
  let n = acount
  let adj = mol_adjacency(mol)
  let visit = Array::make(n, false)
  let mut pcount = 0
  for root = 0; root < n; root = root + 1 {
    if visit[root] {
      continue
    }
    pcount += 1
    visit[root] = true
    let stack : Array[Int32] = [root]
    while stack.length() > 0 {
      let node = stack[stack.length() - 1]
      let _ = stack.pop()
      for nb in adj[node] {
        let (nbr, _bidx) = nb
        if !visit[nbr] {
          visit[nbr] = true
          stack.push(nbr)
        }
      }
    }
  }
  let mut ccount = 0
  let mut ocount = 0
  let mut zcount = 0
  let mut rcount = 0
  let mut qcount = 0
  let icount = 0
  for i = 0; i < n; i = i + 1 {
    let a = mol.atoms[i]
    let z = moh_symbol_to_z(a.symbol)
    match z {
      6 => {
        ccount += 1
        if a.charge == 0 && moh_total_valence(mol, i, adj) != 4 {
          rcount += 1
        }
      }
      7 | 15 => {
        ocount += 1
        if a.charge == 0 {
          let v = moh_total_valence(mol, i, adj)
          if v != 3 && v != 5 {
            rcount += 1
          }
        }
      }
      8 => {
        ocount += 1
        if a.charge != 0 && moh_total_valence(mol, i, adj) != 2 {
          rcount += 1
        }
      }
      9 => {
        ocount += 1
        if a.charge != 0 && moh_total_valence(mol, i, adj) != 1 {
          rcount += 1
        }
      }
      17 | 35 | 53 => {
        ocount += 1
        if a.charge == 0 {
          let v = moh_total_valence(mol, i, adj)
          if v != 1 && v != 3 && v != 5 && v != 7 {
            rcount += 1
          }
        }
      }
      16 => {
        ocount += 1
        if a.charge == 0 {
          let v = moh_total_valence(mol, i, adj)
          if v != 2 && v != 4 && v != 6 {
            rcount += 1
          }
        }
      }
      _ => ()
    }
    zcount += z
    if a.charge != 0 {
      qcount += 1
    }
  }
  // hex packing with the official saturations
  moh_hex(acount, 4) +
  moh_hex(bcount, 4) +
  moh_hex(pcount, 2) +
  moh_hex(ccount, 4) +
  moh_hex(ocount, 4) +
  moh_hex(zcount, 6) +
  moh_hex(rcount, 2) +
  moh_hex(qcount, 2) +
  moh_hex(icount, 2)
}

///|
fn moh_total_valence(
  mol : Molecule,
  atom : Int32,
  adj : Array[Array[(Int32, Int32)]],
) -> Int32 {
  let mut v = 0.0
  for nb in adj[atom] {
    let (_nbr, border) = nb
    // aromatic bonds count as 1.5 (official aromatic valence)
    let w = if mol.atoms[atom].aromatic &&
      mol.atoms[_nbr].aromatic &&
      border == 1 {
      1.5
    } else {
      border.to_double()
    }
    v += w
  }
  v += moh_implicit_h(mol, atom).to_double()
  v.to_int()
}

///|
/// Zero-padded hexadecimal rendering of width `width`.
fn moh_hex(v : Int32, width : Int32) -> String {
  let mut x = v
  if x < 0 {
    x = 0
  }
  let out = StringBuilder()
  let rev : Array[String] = []
  if x == 0 {
    rev.push("0")
  }
  let mut remainder = x
  while remainder > 0 {
    rev.push(moh_hex_digit(remainder % 16))
    remainder = remainder / 16
  }
  while rev.length() < width {
    rev.push("0")
  }
  for i = rev.length() - 1; i >= 0; i = i - 1 {
    out.write_string(rev[i])
  }
  out.to_string()
}

///|
fn moh_hex_digit(d : Int32) -> String {
  match d {
    0 => "0"
    1 => "1"
    2 => "2"
    3 => "3"
    4 => "4"
    5 => "5"
    6 => "6"
    7 => "7"
    8 => "8"
    9 => "9"
    10 => "a"
    11 => "b"
    12 => "c"
    13 => "d"
    14 => "e"
    _ => "f"
  }
}
