// ============================================================================
// Murcko scaffold extraction
// ============================================================================
// The Murcko scaffold is the ring system + linkers connecting rings.
// Algorithm: (1) iteratively prune terminal (degree-1) atoms to remove side chains,
// (2) the remaining atoms form the scaffold (rings + linkers between rings).
// Reference: Bemis & Murcko, J. Med. Chem. 1996, 39, 2887.

///|
/// Result of Murcko scaffold extraction.
pub struct MurckoResult {
  scaffold_atoms : Array[Int32] // indices of scaffold atoms in original molecule
  side_chain_atoms : Array[Int32] // indices of side chain atoms
  num_rings : Int32 // number of ring systems in scaffold
}

///|
/// Extract Murcko scaffold from a molecule.
/// Returns the set of scaffold atom indices and side chain atom indices.
pub fn murcko_scaffold(mol : Molecule) -> MurckoResult {
  let n = mol.atoms.length()
  // Step 1: Iteratively prune terminal atoms (degree 1)
  let is_scaffold = Array::make(n, true)
  let neighbors = mol_adjacency(mol)
  let mut changed = true
  while changed {
    changed = false
    for k = 0; k < n; k = k + 1 {
      if !is_scaffold[k] {
        continue
      }
      // Count scaffold neighbors
      let mut deg = 0
      for (nb, _) in neighbors[k] {
        if is_scaffold[nb] {
          deg = deg + 1
        }
      }
      if deg <= 1 {
        is_scaffold[k] = false
        changed = true
      }
    }
  }
  // Collect results
  let scaffold_atoms : Array[Int32] = Array(capacity=0)
  let side_chain_atoms : Array[Int32] = Array(capacity=0)
  for k = 0; k < n; k = k + 1 {
    if is_scaffold[k] {
      scaffold_atoms.push(k)
    } else {
      side_chain_atoms.push(k)
    }
  }
  // Count ring systems in scaffold
  let rings = mol_find_rings(mol)
  let mut num_rings = 0
  for ring in rings {
    let mut all_scaffold = true
    for a in ring {
      if !is_scaffold[a] {
        all_scaffold = false
      }
    }
    if all_scaffold {
      num_rings = num_rings + 1
    }
  }
  MurckoResult::{ scaffold_atoms, side_chain_atoms, num_rings, }
}

///|
/// Build a new Molecule containing only the scaffold atoms.
pub fn murcko_scaffold_mol(mol : Molecule) -> Molecule {
  let result = murcko_scaffold(mol)
  if result.scaffold_atoms.length() == 0 {
    return Molecule::{ atoms: [], bonds: [], }
  }
  // Map old indices to new indices
  let n = mol.atoms.length()
  let old_to_new = Array::make(n, -1)
  let new_atoms : Array[MolAtom] = Array(capacity=0)
  for i = 0; i < result.scaffold_atoms.length(); i = i + 1 {
    let old_idx = result.scaffold_atoms[i]
    old_to_new[old_idx] = i
    new_atoms.push(mol.atoms[old_idx])
  }
  // Copy bonds where both endpoints are in scaffold
  let new_bonds : Array[MolBond] = Array(capacity=0)
  for b in mol.bonds {
    let nf = old_to_new[b.from]
    let nt = old_to_new[b.to]
    if nf >= 0 && nt >= 0 {
      new_bonds.push(MolBond::{ from: nf, to: nt, order: b.order, })
    }
  }
  Molecule::{ atoms: new_atoms, bonds: new_bonds, }
}

///|
/// Count side chain atoms.
pub fn murcko_side_chain_count(mol : Molecule) -> Int32 {
  let result = murcko_scaffold(mol)
  result.side_chain_atoms.length()
}

///|
/// Check if molecule is its own scaffold (no side chains).
pub fn murcko_is_pure_scaffold(mol : Molecule) -> Bool {
  let result = murcko_scaffold(mol)
  result.side_chain_atoms.length() == 0
}

///|
/// Official `MurckoScaffold.GetScaffoldForMol` + `MurckoScaffoldSmiles`
/// convenience: the canonical SMILES of the Murcko scaffold, or None for
/// an empty scaffold.
pub fn murcko_scaffold_smiles(smiles : String) -> String? {
  let mol = parse_smiles(smiles)
  let fw = murcko_scaffold_mol(mol)
  if fw.num_atoms() == 0 {
    return Option::None
  }
  Some(rdkit_canonical_smiles(fw))
}

///|
/// Official `MurckoScaffold.MakeScaffoldGeneric` (doctest-verified
/// semantics): every non-H atom becomes carbon, every bond becomes
/// single, aromaticity / charges / isotopes / chirality are cleared;
/// explicit hydrogens are removed. The teaching parser stores bracket
/// hydrogens implicitly, so the charge/H cleanup is a no-op beyond the
/// symbol and bond replacement.
pub fn murcko_make_scaffold_generic(mol : Molecule) -> Molecule {
  let n = mol.num_atoms()
  let keep = Array::make(n, true)
  for i = 0; i < n; i = i + 1 {
    if mol.atoms[i].symbol == "H" {
      keep[i] = false
    }
  }
  let map = Array::make(n, -1)
  let atoms : Array[MolAtom] = Array(capacity=0)
  let mut c = 0
  for i = 0; i < n; i = i + 1 {
    if keep[i] {
      map[i] = c
      c = c + 1
      atoms.push(MolAtom::{ symbol: "C", charge: 0, aromatic: false, })
    }
  }
  let bonds : Array[MolBond] = Array(capacity=0)
  for b in mol.bonds {
    if map[b.from] >= 0 && map[b.to] >= 0 {
      bonds.push(MolBond::{ from: map[b.from], to: map[b.to], order: 1, })
    }
  }
  Molecule::{ atoms, bonds, }
}

///|
/// Bemis-Murcko decomposition (Bemis & Murcko, J. Med. Chem. 1996, 39,
/// 2887): the framework (Murcko scaffold) SMILES and the sidechain
/// SMILES (the atoms not belonging to the framework, as a dummy-free
/// fragment set). Note: the historical RDKit API
/// `GetBemisMurckoSmiles` was removed from the master branch together
/// with ReplaceSidechains; the teaching port follows the paper
/// semantics — the sidechain rendering is the remaining fragment set
/// after deleting the framework atoms, which differs from the old
/// ReplaceSidechains dummy-replacement rendering.
pub fn bemis_murcko_smiles(mol : Molecule) -> (String?, String?) {
  let result = murcko_scaffold(mol)
  let fw = murcko_scaffold_mol(mol)
  let fw_smiles = if fw.num_atoms() == 0 {
    Option::None
  } else {
    Some(rdkit_canonical_smiles(fw))
  }
  let n = mol.num_atoms()
  let in_scaffold = Array::make(n, false)
  for a in result.scaffold_atoms {
    in_scaffold[a] = true
  }
  let map = Array::make(n, -1)
  let atoms : Array[MolAtom] = Array(capacity=0)
  let mut c = 0
  for i = 0; i < n; i = i + 1 {
    if !in_scaffold[i] {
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
  let sc = Molecule::{ atoms, bonds, }
  let sc_smiles = if sc.num_atoms() == 0 {
    Option::None
  } else {
    Some(rdkit_canonical_smiles(sc))
  }
  (fw_smiles, sc_smiles)
}
