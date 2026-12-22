// USR / USRCAT descriptors — official semantics port (rdkit master
// Code/GraphMol/Descriptors/USRDescriptor.cpp).
//
// References: Ballester & Richards, JCC (2007) 28, 1711 (USR);
// Schreyer & Blundell, J. Cheminf. (2012) 4, 27 (USRCAT).
//
// Official reference-point chain (calcUSRDistributions): p0 = centroid,
// p1 = closest atom to centroid, p2 = farthest atom from centroid,
// p3 = farthest atom from p2. The three moments per distribution are
// (mean, standard deviation, cube root of skewness). USRCAT adds four
// pharmacophore groups (hydrophobic / aromatic / acceptor / donor) whose
// 12 moments are evaluated against the whole-molecule reference points
// (calcUSRDistributionsFromPoints), giving 6 x 12 = 72 dimensions.
// The shape score is 1 / (1 + sum_k w_k * mean_i |d1-d2|) over Manhattan
// differences (calcUSRScore).
//
// Teaching approximations (documented): the pharmacophore atom grouping
// replaces the official SMARTS patterns with symbol/neighborhood rules;
// molecules with fewer than 3 atoms yield None instead of the official
// ValueErrorException; an empty group contributes zero moments.

///|
fn usr_coords_distance(
  a : (Double, Double, Double),
  b : (Double, Double, Double),
) -> Double {
  let dx = a.0 - b.0
  let dy = a.1 - b.1
  let dz = a.2 - b.2
  rdkit_sqrt(dx * dx + dy * dy + dz * dz)
}

///|
/// Official calcUSRDistributions: the four reference points and the
/// distance distributions of all atoms to each of them.
fn usr_reference_points(
  coords : Array[(Double, Double, Double)],
) -> (Array[(Double, Double, Double)], Array[Array[Double]]) {
  let n = coords.length()
  let points : Array[(Double, Double, Double)] = Array(capacity=4)
  let dists : Array[Array[Double]] = Array(capacity=4)
  // p0 = centroid
  let mut cx = 0.0
  let mut cy = 0.0
  let mut cz = 0.0
  for c in coords {
    cx = cx + c.0
    cy = cy + c.1
    cz = cz + c.2
  }
  let centroid = (cx / n.to_double(), cy / n.to_double(), cz / n.to_double())
  points.push(centroid)
  let d0 : Array[Double] = Array(capacity=n)
  for c in coords {
    d0.push(usr_coords_distance(c, centroid))
  }
  dists.push(d0)
  // p1 = closest atom to centroid
  let mut min_id = 0
  let mut max_id = 0
  for i = 0; i < n; i = i + 1 {
    if d0[i] < d0[min_id] {
      min_id = i
    }
    if d0[i] > d0[max_id] {
      max_id = i
    }
  }
  let catc = coords[min_id]
  points.push(catc)
  let d1 : Array[Double] = Array(capacity=n)
  for c in coords {
    d1.push(usr_coords_distance(c, catc))
  }
  dists.push(d1)
  // p2 = farthest atom from centroid
  let fatc = coords[max_id]
  points.push(fatc)
  let d2 : Array[Double] = Array(capacity=n)
  for c in coords {
    d2.push(usr_coords_distance(c, fatc))
  }
  dists.push(d2)
  // p3 = farthest atom from fatc
  let mut f3 = 0
  for i = 0; i < n; i = i + 1 {
    if d2[i] > d2[f3] {
      f3 = i
    }
  }
  let fatf = coords[f3]
  points.push(fatf)
  let d3 : Array[Double] = Array(capacity=n)
  for c in coords {
    d3.push(usr_coords_distance(c, fatf))
  }
  dists.push(d3)
  (points, dists)
}

///|
/// Distances of a reduced coordinate set to each of the four given
/// reference points (official calcUSRDistributionsFromPoints — the
/// whole-molecule points are reused for the pharmacophore subsets).
fn usr_dists_from_points(
  coords : Array[(Double, Double, Double)],
  points : Array[(Double, Double, Double)],
) -> Array[Array[Double]] {
  let dists : Array[Array[Double]] = Array(capacity=points.length())
  for p in points {
    let d : Array[Double] = Array(capacity=coords.length())
    for c in coords {
      d.push(usr_coords_distance(c, p))
    }
    dists.push(d)
  }
  dists
}

///|
/// Official calcMoments: (mean, standard deviation, cube root of
/// skewness) appended at `idx .. idx+2`.
fn usr_moments(
  dist : Array[Double],
  descriptor : Array[Double],
  idx : Int32,
) -> Unit {
  let n = dist.length()
  if n == 0 {
    descriptor[idx] = 0.0
    descriptor[idx + 1] = 0.0
    descriptor[idx + 2] = 0.0
    return
  }
  let mut mean = 0.0
  for d in dist {
    mean = mean + d
  }
  mean = mean / n.to_double()
  let mut m2 = 0.0
  let mut m3 = 0.0
  for d in dist {
    let diff = d - mean
    m2 = m2 + diff * diff
    m3 = m3 + diff * diff * diff
  }
  let std = rdkit_sqrt(m2 / n.to_double())
  m3 = m3 / n.to_double()
  let skew = if std == 0.0 {
    0.0
  } else {
    let q = m3 / (std * std * std)
    if q >= 0.0 {
      rdkit_pow_third(q)
    } else {
      -rdkit_pow_third(-q)
    }
  }
  descriptor[idx] = mean
  descriptor[idx + 1] = std
  descriptor[idx + 2] = skew
}

///|
/// Real cube root (official cbrt): x^(1/3) for x >= 0.
fn rdkit_pow_third(x : Double) -> Double {
  @math.pow(x, 1.0 / 3.0)
}

///|
/// Official USR 12-dimensional descriptor (Ballester & Richards 2007):
/// four reference points (centroid / closest-to-centroid /
/// farthest-from-centroid / farthest-from-farthest) with the
/// (mean, std, cbrt-skewness) moments of each distance distribution.
/// The official function raises for fewer than 3 atoms; the teaching
/// port returns None in that case.
pub fn rdkit_usr_descriptors_official(conf : RdkitConformer) -> Array[Double]? {
  let n = conf.coords.length()
  if n < 3 {
    return None
  }
  let descriptor : Array[Double] = Array::make(12, 0.0)
  let (_, dists) = usr_reference_points(conf.coords)
  for i = 0; i < 4; i = i + 1 {
    usr_moments(dists[i], descriptor, i * 3)
  }
  Some(descriptor)
}

///|
/// Official USRCAT 72-dimensional descriptor (Schreyer & Blundell 2012):
/// the first 12 entries equal the USR descriptor of the whole molecule,
/// followed by four pharmacophore groups (hydrophobic / aromatic /
/// acceptor / donor) evaluated against the whole-molecule reference
/// points. Returns the descriptor together with the atom indices of the
/// four groups (official atomIds). Pharmacophore grouping is a teaching
/// approximation of the official SMARTS patterns; molecules with fewer
/// than 3 atoms or mismatched conformer sizes return None.
pub fn rdkit_usrcat_descriptors(
  mol : Molecule,
  conf : RdkitConformer,
) -> (Array[Double], Array[Array[Int32]])? {
  let n = mol.num_atoms()
  if n < 3 || conf.coords.length() != n {
    return None
  }
  let groups = rdkit_usrcat_atom_groups(mol)
  let descriptor : Array[Double] = Array::make(12 * (groups.length() + 1), 0.0)
  let (points, dists) = usr_reference_points(conf.coords)
  for i = 0; i < 4; i = i + 1 {
    usr_moments(dists[i], descriptor, i * 3)
  }
  let mut feat_idx = 12
  for atoms_in_class in groups {
    let reduced : Array[(Double, Double, Double)] = Array(capacity=0)
    for idx in atoms_in_class {
      reduced.push(conf.coords[idx])
    }
    let gdists = usr_dists_from_points(reduced, points)
    for i = 0; i < 4; i = i + 1 {
      usr_moments(gdists[i], descriptor, feat_idx + i * 3)
    }
    feat_idx = feat_idx + 12
  }
  Some((descriptor, groups))
}

///|
/// Neighbor indices of an atom (local helper over the bond list).
fn usr_mol_neighbors(mol : Molecule, atom : Int32) -> Array[Int32] {
  let out : Array[Int32] = Array(capacity=0)
  for b in mol.bonds {
    if b.from == atom {
      out.push(b.to)
    } else if b.to == atom {
      out.push(b.from)
    }
  }
  out
}

///|
/// USRCAT pharmacophore atom groups (teaching approximation of the
/// official SMARTS): [hydrophobic, aromatic, acceptor, donor].
/// hydrophobic: aliphatic C with no N/O/F/Cl/Br/I neighbor, or Cl/Br/I.
/// aromatic: any aromatic atom. acceptor: aliphatic O/S or aromatic
/// N/O/S without a formal charge. donor: N/O/S carrying at least one H
/// (implicit or explicit).
pub fn rdkit_usrcat_atom_groups(mol : Molecule) -> Array[Array[Int32]] {
  let n = mol.num_atoms()
  let hydrophobic : Array[Int32] = Array(capacity=0)
  let aromatic : Array[Int32] = Array(capacity=0)
  let acceptor : Array[Int32] = Array(capacity=0)
  let donor : Array[Int32] = Array(capacity=0)
  for i = 0; i < n; i = i + 1 {
    let sym = mol.atoms[i].symbol
    let is_aromatic = mol.atoms[i].aromatic
    if is_aromatic {
      aromatic.push(i)
    }
    // hydrophobic: aliphatic C with no electronegative neighbor, or heavy
    // halogen
    if sym == "C" && !is_aromatic {
      let mut hetero_nb = false
      for nb in usr_mol_neighbors(mol, i) {
        let s = mol.atoms[nb].symbol
        if s == "N" ||
          s == "O" ||
          s == "F" ||
          s == "Cl" ||
          s == "Br" ||
          s == "I" {
          hetero_nb = true
        }
      }
      if !hetero_nb {
        hydrophobic.push(i)
      }
    } else if sym == "Cl" || sym == "Br" || sym == "I" {
      hydrophobic.push(i)
    }
    // acceptor: aliphatic O/S or aromatic N/O/S without a formal charge
    if mol.atoms[i].charge == 0 {
      if (sym == "O" || sym == "S") && !is_aromatic {
        acceptor.push(i)
      } else if is_aromatic && (sym == "N" || sym == "O" || sym == "S") {
        acceptor.push(i)
      }
    }
    // donor: N/O/S carrying at least one hydrogen
    if sym == "N" || sym == "O" || sym == "S" {
      if mol_has_implicit_h(mol, i) {
        donor.push(i)
      } else {
        for nb in usr_mol_neighbors(mol, i) {
          if mol.atoms[nb].symbol == "H" {
            donor.push(i)
            break
          }
        }
      }
    }
  }
  [hydrophobic, aromatic, acceptor, donor]
}

///|
/// Official calcUSRScore: 1 / (1 + sum_k w_k * mean_i |d1-d2|) where the
/// inner sum runs over the 12 entries of each subset (Manhattan
/// differences — not Euclidean). weights must have one entry per 12
/// entries of the descriptors.
pub fn rdkit_usr_score(
  d1 : Array[Double],
  d2 : Array[Double],
  weights : Array[Double],
) -> Double? {
  if d1.length() != d2.length() {
    return None
  }
  let subsets = d1.length() / 12
  if weights.length() != subsets || d1.length() == 0 {
    return None
  }
  let mut score = 1.0
  for w = 0; w < subsets; w = w + 1 {
    let mut tmp = 0.0
    for i = 0; i < 12; i = i + 1 {
      tmp = tmp + (d1[w * 12 + i] - d2[w * 12 + i]).abs()
    }
    tmp = tmp / 12.0
    score = score + weights[w] * tmp
  }
  Some(1.0 / score)
}
