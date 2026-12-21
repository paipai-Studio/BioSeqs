///|
/// Official-semantics port of biotite/structure/basepairs.py (DSSR base
/// pairing): five standard base reference frames (Olson2001 modified as in
/// the official module), `map_nucleotide`, `_match_base` standard-frame
/// superposition, the five DSSR criteria (Lu2015), base stacking (Gabb1996),
/// Leontis-Westhof edge classification via `hbond()` and the glycosidic
/// bond orientation (Yang2003).
///
/// Teaching deviations (documented at each site):
/// - Official `filter_nucleotides` identifies nucleotides from the CCD
///   ("DNA/RNA monomer" component types) at runtime; the teaching port
///   embeds the canonical set plus common modified nucleotides.
/// - Official `CellList` proximity queries are computed directly (the
///   candidate sets are small); pairwise enumeration matches the official
///   result including the two-fold counting of each atom pair.
/// - Official `_match_base`/`map_nucleotide` reorder matched atoms with
///   `standardize_order`; the teaching port arranges them in the standard
///   template order directly (the official reorder exists to obtain the
///   very same atom correspondence, which the template order defines).
/// - Official warnings (IncompleteStructureWarning / UnexpectedStructure-
///   Warning) and BadStructureError become None / INVALID return values.

///|
/// Interacting edge of a base — returned as the official `Edge` IntEnum
/// integer (INVALID=0, WATSON_CRICK=1, HOOGSTEEN=2, SUGAR=3); the
/// relative glycosidic bond orientation likewise uses the official
/// `GlycosidicBond` integers (INVALID=0, CIS=1, TRANS=2).

///|
/// One of the five standard bases in the Olson2001-derived reference frame:
/// the base atoms in the official template order plus the SCHNaP origin
/// (midpoint of two ring-shared atoms) and the aromatic ring centers.
priv struct BpStdBase {
  res_name : String
  atom_names : Array[String]
  coords : Array[Vector3]
  midpoint : Vector3
  pyrimidine_center : Vector3
  imidazole_center : Vector3?
}

///|
fn bp_std_base_from_atoms(
  res_name : String,
  names : Array[String],
  coords : Array[Vector3],
  midpoint_atoms : (Int32, Int32),
  pyrimidine : Array[Int32],
  imidazole : Array[Int32]?,
) -> BpStdBase {
  let mean = fn(idx : Array[Int32]) -> Vector3 {
    let mut acc = Vector3::zero()
    for i in idx {
      acc = acc.add(coords[i])
    }
    acc.scale(1.0 / idx.length().to_double())
  }
  BpStdBase::{
    res_name,
    atom_names: names,
    coords,
    midpoint: mean([midpoint_atoms.0, midpoint_atoms.1]),
    pyrimidine_center: mean(pyrimidine),
    imidazole_center: match imidazole {
      Some(idx) => Some(mean(idx))
      None => None
    },
  }
}

///|
/// Standard adenine (official `_get_std_adenine`, coordinates verbatim).
/// Midpoint = mean(N1, C4); pyrimidine center over C5/C6/N1/C2/N3/C4;
/// imidazole center over N9/C8/N7/C5/C4.
fn bp_std_adenine() -> BpStdBase {
  bp_std_base_from_atoms(
    "A",
    ["N9", "C8", "N7", "C5", "C6", "N6", "N1", "C2", "N3", "C4"],
    [
      Vector3::new(-1.291, 4.498, 0.0),
      Vector3::new(0.024, 4.897, 0.0),
      Vector3::new(0.877, 3.902, 0.0),
      Vector3::new(0.071, 2.771, 0.0),
      Vector3::new(0.369, 1.398, 0.0),
      Vector3::new(1.611, 0.909, 0.0),
      Vector3::new(-0.668, 0.532, 0.0),
      Vector3::new(-1.912, 1.023, 0.0),
      Vector3::new(-2.320, 2.290, 0.0),
      Vector3::new(-1.267, 3.124, 0.0),
    ],
    (6, 9),
    [3, 4, 6, 7, 8, 9],
    Some([0, 1, 2, 3, 9]),
  )
}

///|
/// Standard cytosine (official `_get_std_cytosine`, coordinates verbatim).
/// Midpoint = mean(N3, C6); pyrimidine center over N1/C2/N3/C4/C5/C6.
fn bp_std_cytosine() -> BpStdBase {
  bp_std_base_from_atoms(
    "C",
    ["N1", "C2", "O2", "N3", "C4", "N4", "C5", "C6"],
    [
      Vector3::new(-1.285, 4.542, 0.0),
      Vector3::new(-1.472, 3.158, 0.0),
      Vector3::new(-2.628, 2.709, 0.0),
      Vector3::new(-0.391, 2.344, 0.0),
      Vector3::new(0.837, 2.868, 0.0),
      Vector3::new(1.875, 2.027, 0.0),
      Vector3::new(1.056, 4.275, 0.0),
      Vector3::new(-0.023, 5.068, 0.0),
    ],
    (3, 7),
    [0, 1, 3, 4, 6, 7],
    None,
  )
}

///|
/// Standard guanine (official `_get_std_guanine`, coordinates verbatim).
/// Midpoint = mean(N1, C4); pyrimidine center over C5/C6/N1/C2/N3/C4;
/// imidazole center over N9/C8/N7/C5/C4.
fn bp_std_guanine() -> BpStdBase {
  bp_std_base_from_atoms(
    "G",
    ["N9", "C8", "N7", "C5", "C6", "O6", "N1", "C2", "N2", "N3", "C4"],
    [
      Vector3::new(-1.289, 4.551, 0.0),
      Vector3::new(0.023, 4.962, 0.0),
      Vector3::new(0.870, 3.969, 0.0),
      Vector3::new(0.071, 2.833, 0.0),
      Vector3::new(0.424, 1.460, 0.0),
      Vector3::new(1.554, 0.955, 0.0),
      Vector3::new(-0.700, 0.641, 0.0),
      Vector3::new(-1.999, 1.087, 0.0),
      Vector3::new(-2.949, 0.139, -0.001),
      Vector3::new(-2.342, 2.364, 0.001),
      Vector3::new(-1.265, 3.177, 0.0),
    ],
    (6, 10),
    [3, 4, 6, 7, 9, 10],
    Some([0, 1, 2, 3, 10]),
  )
}

///|
/// Standard thymine (official `_get_std_thymine`, coordinates verbatim).
/// Midpoint = mean(N3, C6); pyrimidine center over N1/C2/N3/C4/C5/C6.
fn bp_std_thymine() -> BpStdBase {
  bp_std_base_from_atoms(
    "T",
    ["N1", "C2", "O2", "N3", "C4", "O4", "C5", "C7", "C6"],
    [
      Vector3::new(-1.284, 4.500, 0.0),
      Vector3::new(-1.462, 3.135, 0.0),
      Vector3::new(-2.562, 2.608, 0.0),
      Vector3::new(-0.298, 2.407, 0.0),
      Vector3::new(0.994, 2.897, 0.0),
      Vector3::new(1.944, 2.119, 0.0),
      Vector3::new(1.106, 4.338, 0.0),
      Vector3::new(2.466, 4.961, 0.001),
      Vector3::new(-0.024, 5.057, 0.0),
    ],
    (3, 8),
    [0, 1, 3, 4, 6, 8],
    None,
  )
}

///|
/// Standard uracil (official `_get_std_uracil`, coordinates verbatim).
/// Midpoint = mean(N3, C6); pyrimidine center over N1/C2/N3/C4/C5/C6.
fn bp_std_uracil() -> BpStdBase {
  bp_std_base_from_atoms(
    "U",
    ["N1", "C2", "O2", "N3", "C4", "O4", "C5", "C6"],
    [
      Vector3::new(-1.284, 4.500, 0.0),
      Vector3::new(-1.462, 3.131, 0.0),
      Vector3::new(-2.563, 2.608, 0.0),
      Vector3::new(-0.302, 2.397, 0.0),
      Vector3::new(0.989, 2.884, 0.0),
      Vector3::new(1.935, 2.094, -0.001),
      Vector3::new(1.089, 4.311, 0.0),
      Vector3::new(-0.024, 5.053, 0.0),
    ],
    (3, 7),
    [0, 1, 3, 4, 6, 7],
    None,
  )
}

///|
/// Select the standard base for a one-letter code (official `_match_base`
/// dispatch). Official ValueError for unknown codes cannot occur here
/// because `map_nucleotide` only returns A/T/C/G/U.
fn bp_std_base_for(code : String) -> BpStdBase {
  if code == "A" {
    bp_std_adenine()
  } else if code == "T" {
    bp_std_thymine()
  } else if code == "C" {
    bp_std_cytosine()
  } else if code == "G" {
    bp_std_guanine()
  } else {
    bp_std_uracil()
  }
}

///|
/// Canonical nucleotide residue names (official `_REFERENCE_NUCLEOTIDE_
/// NAMES`): A/T/C/G/U with and without the deoxy prefix.
fn bp_reference_nucleotide(res_name : String) -> Bool {
  let name = to_uppercase(res_name)
  name == "A" ||
  name == "DA" ||
  name == "T" ||
  name == "DT" ||
  name == "C" ||
  name == "DC" ||
  name == "G" ||
  name == "DG" ||
  name == "U" ||
  name == "DU"
}

///|
/// Nucleotide filter (official `filter_nucleotides`): the official list is
/// extracted from the CCD at runtime ("DNA/RNA monomer" types); the
/// teaching port embeds the canonical set and common modified nucleotides.
fn bp_is_nucleotide(res_name : String) -> Bool {
  let name = to_uppercase(res_name)
  bp_reference_nucleotide(name) ||
  name == "I" ||
  name == "DI" ||
  name == "PSU" ||
  name == "5MC" ||
  name == "3MC" ||
  name == "5MU" ||
  name == "M7G" ||
  name == "OMC" ||
  name == "OMG" ||
  name == "UM" ||
  name == "OMU" ||
  name == "DHU"
}

///|
/// Atoms of the Watson-Crick edge per base (official `_WATSON_CRICK_EDGE`).
fn bp_watson_crick_edge(code : String) -> Array[String] {
  match code {
    "A" => ["N6", "N1"]
    "G" => ["O6", "N1", "N2"]
    "U" => ["O4", "N3", "O2"]
    "T" => ["O4", "N3", "O2"]
    "C" => ["N4", "N3", "O2"]
    _ => []
  }
}

///|
/// Atoms of the Hoogsteen edge per base (official `_HOOGSTEEN_EDGE`).
fn bp_hoogsteen_edge(code : String) -> Array[String] {
  match code {
    "A" => ["N6", "N7"]
    "G" => ["O6", "N7"]
    "U" => ["O4"]
    "T" => ["O4"]
    "C" => ["N4"]
    _ => []
  }
}

///|
/// Atoms of the sugar edge per base (official `_SUGAR_EDGE`).
fn bp_sugar_edge(code : String) -> Array[String] {
  match code {
    "A" => ["N3", "O2'"]
    "G" => ["N2", "N3", "O2'"]
    "U" => ["O2", "O2'"]
    "T" => ["O2", "O2'"]
    "C" => ["O2", "O2'"]
    _ => []
  }
}

///|
/// Normalize a vector in place semantics (official `norm_vector`).
fn bp_norm_vector(v : Vector3) -> Vector3 {
  let n = v.norm()
  if n < 1.0e-12 {
    v
  } else {
    v.scale(1.0 / n)
  }
}

///|
/// acos with clamped argument (the official code feeds raw dots into
/// np.arccos; clamping is a numerical guard for |dot| marginally above 1).
fn bp_acos_deg(dot : Double) -> Double {
  let d = if dot > 1.0 { 1.0 } else if dot < -1.0 { -1.0 } else { dot }
  @math.acos(d) * 180.0 / 3.14159265358979323846
}

///|
/// Filter atoms of nucleosides that belong to the base, i.e. whose name
/// does not end with a prime (official `_filter_base_atoms`).
fn bp_filter_base_atoms(arr : AtomArray) -> Array[Bool] {
  let mask : Array[Bool] = Array(capacity=arr.len())
  for i = 0; i < arr.len(); i = i + 1 {
    mask.push(!to_uppercase(arr.names[i]).has_suffix("'"))
  }
  mask
}

///|
/// Nucleotide filter mask over all atoms of the array (official
/// `filter_nucleotides` via the residue name).
fn bp_filter_nucleotides(arr : AtomArray) -> Array[Bool] {
  let mask : Array[Bool] = Array(capacity=arr.len())
  for i = 0; i < arr.len(); i = i + 1 {
    mask.push(bp_is_nucleotide(arr.res_names[i]))
  }
  mask
}

///|
/// For each given atom index, the start index of the residue it belongs to
/// (official `get_residue_starts_for` over atom indices).
fn bp_residue_starts_for_atoms(
  arr : AtomArray,
  atom_indices : Array[Int32],
) -> Array[Int32] {
  let starts = arr.get_residue_starts()
  let result : Array[Int32] = Array(capacity=atom_indices.length())
  for idx in atom_indices {
    let mut start = starts[0]
    for s in starts {
      if s <= idx {
        start = s
      } else {
        break
      }
    }
    result.push(start)
  }
  result
}

///|
/// Boolean mask over all atoms for each given atom index's residue
/// (official `get_residue_masks(atom_array, indices)`).
fn bp_residue_masks_for(
  arr : AtomArray,
  atom_indices : Array[Int32],
) -> Array[Array[Bool]] {
  let n = arr.len()
  let starts_for = bp_residue_starts_for_atoms(arr, atom_indices)
  let masks : Array[Array[Bool]] = Array(capacity=atom_indices.length())
  for start in starts_for {
    let mask = Array::make(n, false)
    let starts = arr.get_residue_starts()
    let mut end = n
    let mut pos = -1
    for k = 0; k < starts.length(); k = k + 1 {
      if starts[k] == start {
        pos = k
        break
      }
    }
    if pos >= 0 && pos + 1 < starts.length() {
      end = starts[pos + 1]
    }
    for i = start; i < end; i = i + 1 {
      mask[i] = true
    }
    masks.push(mask)
  }
  masks
}

///|
/// Concatenate two AtomArrays preserving both bond lists (official
/// `basepair[0] + basepair[1]` used before the `hbond()` call).
fn bp_concat_arrays(a : AtomArray, b : AtomArray) -> AtomArray {
  let atoms = a.to_atoms()
  let n1 = a.len()
  for atom in b.to_atoms() {
    atoms.push(atom)
  }
  let arr = AtomArray::from_atoms(atoms)
  let mut bl = BondList::new(n_atoms=arr.len())
  for bond in a.bonds.get_bonds() {
    bl = bl.add(bond.atom1, bond.atom2, bond_type=bond.bond_type)
  }
  for bond in b.bonds.get_bonds() {
    bl = bl.add(bond.atom1 + n1, bond.atom2 + n1, bond_type=bond.bond_type)
  }
  arr.set_bonds(bl)
  arr
}

///|
/// Candidate residue pairs whose selected atoms lie within `cutoff`
/// (official `_get_proximate_residues`, direct enumeration). Each atom pair
/// is counted once per direction, exactly like the official CellList query
/// that returns all neighbors per query atom. Returns residue-start pairs
/// (sorted within each pair, lexicographically ordered, deduplicated) and
/// the per-pair atom-pair counts.
fn bp_get_proximate_residues(
  arr : AtomArray,
  atom_mask : Array[Bool],
  cutoff : Double,
  required_mask : Array[Bool]?,
) -> (Array[(Int32, Int32)], Array[Int32]) {
  let masked : Array[Int32] = []
  for i = 0; i < arr.len(); i = i + 1 {
    if atom_mask[i] {
      masked.push(i)
    }
  }
  if masked.length() == 0 {
    return ([], [])
  }
  // atom pair collection (official: CellList.get_atoms over the masked
  // atoms — each unordered pair is found from both query directions)
  let atom_pairs : Array[(Int32, Int32)] = []
  for ci = 0; ci < masked.length(); ci = ci + 1 {
    let i = masked[ci]
    for cj = 0; cj < masked.length(); cj = cj + 1 {
      let j = masked[cj]
      if arr.coords[i].distance(arr.coords[j]) > cutoff {
        continue
      }
      let required_ok = match required_mask {
        None => true
        Some(req) => req[i] || req[j]
      }
      if required_ok {
        atom_pairs.push((i, j))
      }
    }
  }
  // residue starts for each atom pair, drop same-residue pairs
  let starts = bp_residue_starts_for_atoms(
    arr,
    {
      let flat : Array[Int32] = []
      for p in atom_pairs {
        flat.push(p.0)
        flat.push(p.1)
      }
      flat
    },
  )
  let res_pairs : Array[(Int32, Int32)] = []
  for k = 0; k < atom_pairs.length(); k = k + 1 {
    let s1 = starts[2 * k]
    let s2 = starts[2 * k + 1]
    if s1 != s2 {
      res_pairs.push(if s1 < s2 { (s1, s2) } else { (s2, s1) })
    }
  }
  // sort and deduplicate pairs, counting occurrences (official np.unique)
  res_pairs.sort_by(fn(a, b) {
    if a.0 != b.0 {
      a.0.compare(b.0)
    } else {
      a.1.compare(b.1)
    }
  })
  let pairs : Array[(Int32, Int32)] = []
  let counts : Array[Int32] = []
  for p in res_pairs {
    if pairs.length() > 0 {
      let last = pairs[pairs.length() - 1]
      if last.0 == p.0 && last.1 == p.1 {
        counts[counts.length() - 1] = counts[counts.length() - 1] + 1
        continue
      }
    }
    pairs.push(p)
    counts.push(1)
  }
  (pairs, counts)
}

///|
/// Transform the standard-frame vectors of one base into structure
/// coordinates (official `_match_base`). Returns the transformed origin,
/// base normal vector, SCHNaP origin and aromatic ring centers, or None if
/// the base cannot be mapped or has too few matched atoms.
priv struct BpMatchedBase {
  origin : Vector3
  normal : Vector3
  schnaap_origin : Vector3
  ring_centers : Array[Vector3]
}

///|
fn bp_match_base(
  nucleotide : AtomArray,
  min_atoms_per_base : Int32,
) -> BpMatchedBase? {
  let (code_opt, _) = biotite_map_nucleotide(nucleotide, min_atoms_per_base~)
  let code = match code_opt {
    Some(c) => c
    None => return None
  }
  let std_base = bp_std_base_for(code)
  // name → first matching atom index in the nucleotide (official
  // np.unique(..., return_index=True) keeps the first occurrence)
  let name_index : Map[String, Int32] = Map([])
  for i = 0; i < nucleotide.len(); i = i + 1 {
    let name = to_uppercase(nucleotide.names[i])
    if !name_index.contains(name) {
      name_index[name] = i
    }
  }
  // select and order the matched atoms in the standard template order so
  // that nucleotide and template atoms correspond one-to-one (official
  // reorder via standardize_order serves exactly this correspondence)
  let nuc_coords : Array[AtomCoordinate] = []
  let std_coords : Array[AtomCoordinate] = []
  for k = 0; k < std_base.atom_names.length(); k = k + 1 {
    let name = std_base.atom_names[k]
    match name_index.get(name) {
      Some(i) => {
        let c = nucleotide.coords[i]
        nuc_coords.push(AtomCoordinate::new(c.x, c.y, c.z))
        let s = std_base.coords[k]
        std_coords.push(AtomCoordinate::new(s.x, s.y, s.z))
      }
      None => ()
    }
  }
  if nuc_coords.length() < min_atoms_per_base {
    // official IncompleteStructureWarning → None
    return None
  }
  // transformation from the standard frame into structure coordinates:
  // official superimpose(nucleotide_matched, std_base_matched) returns the
  // mobile(std) → fixed(nucleotide) transformation
  let sup = SVDSuperimposer::set(std_coords, nuc_coords)
  // vectors: origin, unit base normal, SCHNaP origin, ring centers
  let vectors : Array[AtomCoordinate] = [
    AtomCoordinate::new(0.0, 0.0, 0.0),
    AtomCoordinate::new(0.0, 0.0, 1.0),
    AtomCoordinate::new(
      std_base.midpoint.x,
      std_base.midpoint.y,
      std_base.midpoint.z,
    ),
  ]
  vectors.push(
    AtomCoordinate::new(
      std_base.pyrimidine_center.x,
      std_base.pyrimidine_center.y,
      std_base.pyrimidine_center.z,
    ),
  )
  match std_base.imidazole_center {
    Some(c) => vectors.push(AtomCoordinate::new(c.x, c.y, c.z))
    None => ()
  }
  let transformed = sup.apply(vectors)
  let origin_v = transformed[0]
  let normal_tip = transformed[1]
  // normalize the base normal vector (official: vectors[1] -= vectors[0])
  let normal = bp_norm_vector(
    Vector3::new(
      normal_tip.x - origin_v.x,
      normal_tip.y - origin_v.y,
      normal_tip.z - origin_v.z,
    ),
  )
  let ring_centers : Array[Vector3] = []
  for k = 3; k < transformed.length(); k = k + 1 {
    let c = transformed[k]
    ring_centers.push(Vector3::new(c.x, c.y, c.z))
  }
  Some({
    origin: Vector3::new(origin_v.x, origin_v.y, origin_v.z),
    normal,
    schnaap_origin: Vector3::new(
      transformed[2].x,
      transformed[2].y,
      transformed[2].z,
    ),
    ring_centers,
  })
}

///|
/// Map a nucleotide residue to one of the five common bases (official
/// `map_nucleotide`): exact residue-name hits return the one-letter code
/// with `exact_match=true`; otherwise the reference bases with the maximal
/// number of matching atom names are superimposed onto the residue and the
/// best (lowest RMSD, cutoff-tightened in iteration order) wins.
pub fn biotite_map_nucleotide(
  residue : AtomArray,
  min_atoms_per_base~ : Int32 = 3,
  rmsd_cutoff~ : Double = 0.28,
) -> (String?, Bool) {
  let res_name = if residue.len() > 0 { residue.res_names[0] } else { "" }
  if bp_reference_nucleotide(res_name) {
    let name = to_uppercase(res_name)
    return (Some(name[name.length() - 1:].to_owned()), true)
  }
  if residue.len() == 0 {
    return (None, false)
  }
  // number of matched atom names for each standard base
  let res_names : Map[String, Bool] = Map([])
  for i = 0; i < residue.len(); i = i + 1 {
    res_names[to_uppercase(residue.names[i])] = true
  }
  let std_list = [
    bp_std_adenine(),
    bp_std_thymine(),
    bp_std_cytosine(),
    bp_std_guanine(),
    bp_std_uracil(),
  ]
  let matched_counts : Array[Int32] = []
  let mut max_count = 0
  for std_base in std_list {
    let mut count = 0
    for name in std_base.atom_names {
      if res_names.contains(name) {
        count = count + 1
      }
    }
    matched_counts.push(count)
    if count > max_count {
      max_count = count
    }
  }
  if max_count < min_atoms_per_base {
    // official IncompleteStructureWarning → (None, False)
    return (None, false)
  }
  let mut cutoff = rmsd_cutoff
  let mut best : String? = None
  // iterate in the official std_base_list order [A, T, C, G, U]; ties keep
  // the first reference reaching the (tightened) cutoff
  for k = 0; k < std_list.length(); k = k + 1 {
    if matched_counts[k] != max_count {
      continue
    }
    let std_base = std_list[k]
    // select matched atoms in the template order; duplicate atom names in
    // the residue make the reference ambiguous → skip it (official
    // standardize_order raises and the reference is disregarded)
    let first_index : Map[String, Int32] = Map([])
    let mut duplicate = false
    for i = 0; i < residue.len(); i = i + 1 {
      let name = to_uppercase(residue.names[i])
      if first_index.contains(name) {
        if std_base.atom_names.contains(name) {
          duplicate = true
          break
        }
        continue
      }
      first_index[name] = i
    }
    if duplicate {
      continue
    }
    let nuc_coords : Array[AtomCoordinate] = []
    let ref_coords : Array[AtomCoordinate] = []
    for k = 0; k < std_base.atom_names.length(); k = k + 1 {
      let name = std_base.atom_names[k]
      match first_index.get(name) {
        Some(i) => {
          let c = residue.coords[i]
          nuc_coords.push(AtomCoordinate::new(c.x, c.y, c.z))
          let s = std_base.coords[k]
          ref_coords.push(AtomCoordinate::new(s.x, s.y, s.z))
        }
        None => ()
      }
    }
    // official: superimpose(ref_base_matched, nuc) applied to nuc
    let sup = SVDSuperimposer::set(nuc_coords, ref_coords)
    let fitted = sup.apply(nuc_coords)
    // raw RMSD against the reference (official compare.rmsd, no alignment)
    let mut sum_sq = 0.0
    for i = 0; i < fitted.length(); i = i + 1 {
      let dx = fitted[i].x - ref_coords[i].x
      let dy = fitted[i].y - ref_coords[i].y
      let dz = fitted[i].z - ref_coords[i].z
      sum_sq = sum_sq + dx * dx + dy * dy + dz * dz
    }
    let rmsd = (sum_sq / fitted.length().to_double()).sqrt()
    if rmsd < cutoff {
      cutoff = rmsd
      best = Some(std_base.res_name)
    }
  }
  match best {
    Some(code) => (Some(code), false)
    None =>
      // official UnexpectedStructureWarning → (None, False)
      (None, false)
  }
}

///|
/// Check base stacking between two bases (official `_check_base_stacking`):
/// (i) any aromatic ring center pair within 4.5 Å; (ii) angle between the
/// base normals (or its supplement) < 23°; (iii) angle between each
/// normalized ring-center distance vector and each base normal (or its
/// supplement) < 40°.
fn bp_check_base_stacking(
  ring_centers1 : Array[Vector3],
  ring_centers2 : Array[Vector3],
  normal1 : Vector3,
  normal2 : Vector3,
) -> Bool {
  let normalized_distance_vectors : Array[Vector3] = []
  let mut wrong_distance = true
  for c1 in ring_centers1 {
    for c2 in ring_centers2 {
      if c1.distance(c2) <= 4.5 {
        wrong_distance = false
        let d = c2.sub(c1)
        let norm = d.norm()
        if norm > 1.0e-12 {
          normalized_distance_vectors.push(d.scale(1.0 / norm))
        }
      }
    }
  }
  if wrong_distance {
    return false
  }
  let normal_angle = bp_acos_deg(normal1.dot(normal2))
  if normal_angle >= 23.0 && normal_angle <= 157.0 {
    return false
  }
  for normal in [normal1, normal2] {
    for dist_vec in normalized_distance_vectors {
      let angle = bp_acos_deg(normal.dot(dist_vec))
      if angle >= 40.0 && angle <= 140.0 {
        return false
      }
    }
  }
  true
}

///|
/// Outcome of the DSSR criteria check (official `_check_dssr_criteria`
/// returns -1 / None / the hydrogen bond count).
priv enum BpDssrOutcome {
  DssrFail
  DssrNoHydrogens
  DssrFound(Int32)
}

///|
/// Check the five DSSR criteria for a potential base pair (official
/// `_check_dssr_criteria`): (i) base origin distance <= 15 Å; (ii) vertical
/// separation <= 2.5 Å; (iii) base normal angle <= 65°; (iv) absence of
/// stacking; (v) at least one hydrogen bond involving a base atom (only
/// checkable when both bases carry hydrogens — otherwise the caller falls
/// back to the N/O pair count).
fn bp_check_dssr_criteria(
  base1 : AtomArray,
  base2 : AtomArray,
  min_atoms_per_base : Int32,
) -> BpDssrOutcome {
  let matched1 = bp_match_base(base1, min_atoms_per_base)
  let matched2 = bp_match_base(base2, min_atoms_per_base)
  let (m1, m2) = match (matched1, matched2) {
    (Some(a), Some(b)) => (a, b)
    _ => return DssrFail
  }
  // criterion 1: distance between base origins <= 15 Å
  if m1.origin.distance(m2.origin) > 15.0 {
    return DssrFail
  }
  // criterion 2: vertical separation <= 2.5 Å — scalar projection of the
  // SCHNaP origin distance vector onto the averaged base normal
  let sign = if m1.normal.dot(m2.normal) < 0.0 { -1.0 } else { 1.0 }
  let mean_normal = bp_norm_vector(
    m1.normal.add(m2.normal.scale(sign)).scale(0.5),
  )
  let origin_distance_vector = m2.schnaap_origin.sub(m1.schnaap_origin)
  if origin_distance_vector.dot(mean_normal).abs() > 2.5 {
    return DssrFail
  }
  // criterion 3: angle between base normals <= 65° (direction irrelevant —
  // official np.arccos(np.abs(np.dot(...))): Watson-Crick pairs have
  // anti-parallel normals, the absolute value folds 180° down to 0°)
  if bp_acos_deg(m1.normal.dot(m2.normal).abs()) > 65.0 {
    return DssrFail
  }
  // criterion 4: absence of stacking
  if bp_check_base_stacking(
      m1.ring_centers,
      m2.ring_centers,
      m1.normal,
      m2.normal,
    ) {
    return DssrFail
  }
  // criterion 5: at least one hydrogen bond involving a base atom
  let has_h1 = {
    let mut found = false
    for i = 0; i < base1.len(); i = i + 1 {
      if to_uppercase(base1.elements[i]) == "H" {
        found = true
        break
      }
    }
    found
  }
  let has_h2 = {
    let mut found = false
    for i = 0; i < base2.len(); i = i + 1 {
      if to_uppercase(base2.elements[i]) == "H" {
        found = true
        break
      }
    }
    found
  }
  if has_h1 && has_h2 {
    let potential = bp_concat_arrays(base1, base2)
    let triplets = potential.biotite_hbond()
    let base_mask = bp_filter_base_atoms(potential)
    let mut bonds = 0
    for t in triplets {
      let (d, _, a) = t
      if base_mask[d] || base_mask[a] {
        bonds = bonds + 1
      }
    }
    if bonds > 0 {
      DssrFound(bonds)
    } else {
      DssrFail
    }
  } else {
    // official returns None → caller uses the N/O pair count / 2
    DssrNoHydrogens
  }
}

///|
/// Find base pairs with the official DSSR criteria (official `base_pairs`):
/// nucleotides minus phosphate-backbone atoms form N/O proximity candidates
/// (3.6 Å, at least one atom of a pair must be a base atom), each candidate
/// pair must satisfy the five DSSR criteria. With `unique=true` each base
/// is paired at most once — the pairing with the most hydrogen bonds wins.
/// Returns residue-start index pairs of the original array.
pub fn AtomArray::biotite_base_pairs(
  self : AtomArray,
  min_atoms_per_base~ : Int32 = 3,
  unique~ : Bool = true,
) -> Array[(Int32, Int32)] {
  // nucleotides minus the phosphate backbone
  let nucleotide_mask = bp_filter_nucleotides(self)
  let mask : Array[Bool] = Array(capacity=self.len())
  for i = 0; i < self.len(); i = i + 1 {
    let name = to_uppercase(self.names[i])
    let is_phosphate = name == "O5'" ||
      name == "P" ||
      name == "OP1" ||
      name == "OP2" ||
      name == "OP3" ||
      name == "HOP2" ||
      name == "HOP3"
    mask.push(nucleotide_mask[i] && !is_phosphate)
  }
  let nucleosides = self.filter(mask)
  // global index of each nucleosides atom (for the final remapping)
  let global_index : Array[Int32] = []
  for i = 0; i < self.len(); i = i + 1 {
    if mask[i] {
      global_index.push(i)
    }
  }
  // candidate residue pairs via N/O proximity; at least one atom of each
  // pair must be a base atom (not part of the sugar)
  let n_o_mask : Array[Bool] = Array(capacity=nucleosides.len())
  for i = 0; i < nucleosides.len(); i = i + 1 {
    let e = to_uppercase(nucleosides.elements[i])
    n_o_mask.push(e == "N" || e == "O")
  }
  let required = bp_filter_base_atoms(nucleosides)
  let (candidates, n_o_matches) = bp_get_proximate_residues(
    nucleosides,
    n_o_mask,
    3.6,
    Some(required),
  )
  let starts = nucleosides.get_residue_starts()
  let ends = nucleosides.get_residue_ends()
  // per-candidate residue masks (over the nucleosides array)
  let residue_ranges : Array[(Int32, Int32)] = []
  for k = 0; k < candidates.length(); k = k + 1 {
    for base_pos = 0; base_pos < 2; base_pos = base_pos + 1 {
      let atom_idx = if base_pos == 0 {
        candidates[k].0
      } else {
        candidates[k].1
      }
      let mut range = (starts[0], ends[0])
      for s = 0; s < starts.length(); s = s + 1 {
        if starts[s] <= atom_idx && atom_idx < ends[s] {
          range = (starts[s], ends[s])
          break
        }
      }
      residue_ranges.push(range)
    }
  }
  // evaluate the DSSR criteria per candidate pair
  let plausible : Array[(Int32, Int32)] = []
  let hbond_counts : Array[Double] = []
  for k = 0; k < candidates.length(); k = k + 1 {
    let r1 = residue_ranges[2 * k]
    let r2 = residue_ranges[2 * k + 1]
    let base1 = nucleosides.filter(
      {
        let m = Array::make(nucleosides.len(), false)
        for i = r1.0; i < r1.1; i = i + 1 {
          m[i] = true
        }
        m
      },
    )
    let base2 = nucleosides.filter(
      {
        let m = Array::make(nucleosides.len(), false)
        for i = r2.0; i < r2.1; i = i + 1 {
          m[i] = true
        }
        m
      },
    )
    let hbonds : Double = match
      bp_check_dssr_criteria(base1, base2, min_atoms_per_base) {
      DssrFail => -1.0
      DssrFound(n) => n.to_double()
      // official: hbonds = n_o_pairs / 2 (each pair counted twice)
      DssrNoHydrogens => n_o_matches[k].to_double() / 2.0
    }
    if hbonds != -1.0 {
      let (s1, s2) = candidates[k]
      plausible.push((s1, s2))
      if unique {
        hbond_counts.push(hbonds)
      }
    }
  }
  // unique: each base pairs at most once — keep the pairing with the most
  // hydrogen bonds (official np.unique_counts + dict max with insertion
  // order tie-breaking)
  if unique && plausible.length() > 0 {
    let occurrence : Map[String, Int32] = Map([])
    let remove_rows : Map[Int32, Bool] = Map([])
    for k = 0; k < plausible.length(); k = k + 1 {
      let (s1, s2) = plausible[k]
      for s in [s1, s2] {
        let key = s.to_string()
        occurrence[key] = occurrence.get(key).unwrap_or(0) + 1
      }
    }
    let pair_count = plausible.length()
    for k = 0; k < pair_count; k = k + 1 {
      let (s1, s2) = plausible[k]
      for s in [s1, s2] {
        if occurrence[s.to_string()] > 1 {
          // collect all rows involving this base
          let rows : Map[Int32, Double] = Map([])
          for j = 0; j < pair_count; j = j + 1 {
            let (t1, t2) = plausible[j]
            if t1 == s || t2 == s {
              rows[j] = hbond_counts[j]
            }
          }
          // keep the row with the most hydrogen bonds (ties keep the
          // first row in insertion order, like the official dict max)
          let mut best_row = -1
          let mut best_hbonds = -1.0e30
          for row, hb in rows {
            if hb > best_hbonds {
              best_hbonds = hb
              best_row = row
            }
          }
          for row, _ in rows {
            if row != best_row {
              remove_rows[row] = true
            }
          }
        }
      }
    }
    let kept : Array[(Int32, Int32)] = []
    for k = 0; k < pair_count; k = k + 1 {
      if !remove_rows.contains(k) {
        kept.push(plausible[k])
      }
    }
    return bp_remap_to_residue_starts(self, global_index, kept)
  }
  bp_remap_to_residue_starts(self, global_index, plausible)
}

///|
/// Range [start, end) of the residue containing the given atom index.
fn bp_residue_range(arr : AtomArray, atom_idx : Int32) -> (Int32, Int32) {
  let starts = arr.get_residue_starts()
  let ends = arr.get_residue_ends()
  for s = 0; s < starts.length(); s = s + 1 {
    if starts[s] <= atom_idx && atom_idx < ends[s] {
      return (starts[s], ends[s])
    }
  }
  (0, 0)
}

///|
/// AtomArray mask that selects one residue range.
fn bp_residue_range_mask(n : Int32, range : (Int32, Int32)) -> Array[Bool] {
  let m = Array::make(n, false)
  for i = range.0; i < range.1; i = i + 1 {
    m[i] = true
  }
  m
}

///|
/// Remap nucleosides-local residue-start pairs to residue starts of the
/// original array via the global atom index map (official:
/// np.where(boolean_mask)[0][basepair_array] followed by
/// get_residue_starts_for).
fn bp_remap_to_residue_starts(
  arr : AtomArray,
  global_index : Array[Int32],
  pairs : Array[(Int32, Int32)],
) -> Array[(Int32, Int32)] {
  let result : Array[(Int32, Int32)] = Array(capacity=pairs.length())
  for (s1, s2) in pairs {
    let g1 = global_index[s1]
    let g2 = global_index[s2]
    result.push((bp_residue_range(arr, g1).0, bp_residue_range(arr, g2).0))
  }
  result
}

///|
/// Find pi-stacking interactions between nucleic acid bases (official
/// `base_stacking`): C1' proximity candidates (15 Å) whose mapped standard
/// frames satisfy the three stacking criteria. Returns residue-start index
/// pairs of the original array.
pub fn AtomArray::biotite_base_stacking(
  self : AtomArray,
  min_atoms_per_base~ : Int32 = 3,
) -> Array[(Int32, Int32)] {
  let nucleotide_mask = bp_filter_nucleotides(self)
  let c1_mask : Array[Bool] = Array(capacity=self.len())
  for i = 0; i < self.len(); i = i + 1 {
    c1_mask.push(nucleotide_mask[i] && to_uppercase(self.names[i]) == "C1'")
  }
  let (candidates, _) = bp_get_proximate_residues(self, c1_mask, 15.0, None)
  let result : Array[(Int32, Int32)] = []
  for (s1, s2) in candidates {
    let base1 = self.filter(
      bp_residue_range_mask(self.len(), bp_residue_range(self, s1)),
    )
    let base2 = self.filter(
      bp_residue_range_mask(self.len(), bp_residue_range(self, s2)),
    )
    let matched1 = bp_match_base(base1, min_atoms_per_base)
    let matched2 = bp_match_base(base2, min_atoms_per_base)
    match (matched1, matched2) {
      (Some(m1), Some(m2)) =>
        if bp_check_base_stacking(
            m1.ring_centers,
            m2.ring_centers,
            m1.normal,
            m2.normal,
          ) {
          result.push((s1, s2))
        }
      _ => ()
    }
  }
  result
}

///|
/// Leontis-Westhof interacting edges for given base pairs (official
/// `base_pairs_edge`): hydrogen bonds restricted to the two bases are
/// tallied per edge (Watson-Crick / Hoogsteen / sugar) per base, and the
/// edge with the most hydrogen bonds wins (official Edge IntEnum values;
/// 0 = INVALID when a base is not canonical or no edge-conforming hydrogen
/// bond is found). The official BadStructureError for hydrogen-bond-free
/// pairs yields (0, 0).
pub fn biotite_base_pairs_edge(
  atom_array : AtomArray,
  base_pairs : Array[(Int32, Int32)],
) -> Array[(Int32, Int32)] {
  let result : Array[(Int32, Int32)] = Array(capacity=base_pairs.length())
  for pair in base_pairs {
    let masks = bp_residue_masks_for(atom_array, [pair.0, pair.1])
    let matrix = bp_get_edge_matrix(atom_array, masks[0], masks[1])
    match matrix {
      None => result.push((0, 0))
      Some(matrix) => {
        let edge1 = bp_argmax_edge(matrix[0])
        let edge2 = bp_argmax_edge(matrix[1])
        result.push((edge1, edge2))
      }
    }
  }
  result
}

///|
/// Number of edge-conforming hydrogen-bonded atoms per base for the two
/// bases of a pair (official `_get_edge_matrix`, shape (2,3): rows = bases,
/// columns = Watson-Crick / Hoogsteen / sugar counts). None when no
/// hydrogen bond connects the two bases (official BadStructureError).
fn bp_get_edge_matrix(
  atom_array : AtomArray,
  base_mask1 : Array[Bool],
  base_mask2 : Array[Bool],
) -> Array[Array[Int32]]? {
  // restrict the array to the two bases (official atom_array[pair_indices])
  let pair_indices : Array[Int32] = []
  for i = 0; i < atom_array.len(); i = i + 1 {
    if base_mask1[i] || base_mask2[i] {
      pair_indices.push(i)
    }
  }
  let sub = atom_array.filter(
    {
      let m = Array::make(atom_array.len(), false)
      for i in pair_indices {
        m[i] = true
      }
      m
    },
  )
  // selections over the restricted array
  let s1 : Array[Bool] = Array(capacity=pair_indices.length())
  let s2 : Array[Bool] = Array(capacity=pair_indices.length())
  for i in pair_indices {
    s1.push(base_mask1[i])
    s2.push(base_mask2[i])
  }
  let hbonds = sub.biotite_hbond(selection1=Some(s1), selection2=Some(s2))
  if hbonds.length() == 0 {
    return None
  }
  let matrix = [Array::make(3, 0), Array::make(3, 0)]
  // iterate over donor/acceptor heavy atoms of each hydrogen bond
  // (official: hbonds[:, (0, 2)].flatten() through pair_indices)
  for t in hbonds {
    let (d, _, a) = t
    for atom_sub_idx in [d, a] {
      let name = to_uppercase(sub.names[atom_sub_idx])
      let res_name = sub.res_names[atom_sub_idx]
      if !bp_reference_nucleotide(res_name) {
        continue
      }
      let code = res_name[res_name.length() - 1:].to_owned()
      let edges = [
        bp_watson_crick_edge(code),
        bp_hoogsteen_edge(code),
        bp_sugar_edge(code),
      ]
      for e = 0; e < 3; e = e + 1 {
        if !edges[e].contains(name) {
          continue
        }
        if s1[atom_sub_idx] {
          matrix[0][e] = matrix[0][e] + 1
        }
        if s2[atom_sub_idx] {
          matrix[1][e] = matrix[1][e] + 1
        }
      }
    }
  }
  Some(matrix)
}

///|
/// Official edge value with the highest hydrogen bond tally (1-based,
/// 0 when all tallies are zero — official `np.argmax(base) + 1` guarded by
/// `np.max(base) != 0`).
fn bp_argmax_edge(tallies : Array[Int32]) -> Int32 {
  let mut max = 0
  for v in tallies {
    if v > max {
      max = v
    }
  }
  if max == 0 {
    return 0
  }
  let mut arg = 0
  for k = 0; k < tallies.length(); k = k + 1 {
    if tallies[k] == max {
      arg = k
      break
    }
  }
  arg + 1
}

///|
/// Glycosidic bond orientation for given base pairs (official
/// `base_pairs_glycosidic_bond`): purine geometric centers average the
/// pyrimidine and imidazole ring centers (base atom N9), pyrimidines use
/// the pyrimidine center (base atom N1); the sign of
/// (gc_dir × gb_0) · (gc_dir × gb_1) distinguishes TRANS from CIS.
/// Official GlycosidicBond IntEnum values; missing C1' atoms (official
/// IndexError) and unmappable bases yield INVALID.
pub fn biotite_base_pairs_glycosidic_bond(
  atom_array : AtomArray,
  base_pairs : Array[(Int32, Int32)],
) -> Array[Int32] {
  let result : Array[Int32] = Array(capacity=base_pairs.length())
  for pair in base_pairs {
    result.push(0)
    let masks = bp_residue_masks_for(atom_array, [pair.0, pair.1])
    let base1 = atom_array.filter(masks[0])
    let base2 = atom_array.filter(masks[1])
    let matched1 = bp_match_base(base1, 3)
    let matched2 = bp_match_base(base2, 3)
    let m1 = match matched1 {
      Some(m) => m
      None => continue
    }
    let m2 = match matched2 {
      Some(m) => m
      None => continue
    }
    // geometric center and glycosidic bond direction per base
    let centers : Array[Vector3] = []
    let base_atoms : Array[Vector3] = []
    let sugar_atoms : Array[Vector3] = []
    let bases = [(base1, m1), (base2, m2)]
    let mut all_valid = true
    for entry in bases {
      let base = entry.0
      let rings = entry.1.ring_centers
      let res_name = to_uppercase(base.res_names[0])
      let purine = res_name == "A" ||
        res_name == "DA" ||
        res_name == "G" ||
        res_name == "DG"
      let pyrimidine = res_name == "T" ||
        res_name == "DT" ||
        res_name == "U" ||
        res_name == "DU" ||
        res_name == "C" ||
        res_name == "DC"
      if purine && rings.length() >= 2 {
        centers.push(rings[0].add(rings[1]).scale(0.5))
      } else if pyrimidine && rings.length() >= 1 {
        centers.push(rings[0])
      } else {
        all_valid = false
        break
      }
      let base_atom_name = if purine { "N9" } else { "N1" }
      let mut base_atom : Vector3? = None
      let mut sugar_atom : Vector3? = None
      for i = 0; i < base.len(); i = i + 1 {
        let name = to_uppercase(base.names[i])
        if name == base_atom_name && base_atom is None {
          base_atom = Some(base.coords[i])
        }
        if name == "C1'" && sugar_atom is None {
          sugar_atom = Some(base.coords[i])
        }
      }
      match (base_atom, sugar_atom) {
        (Some(b), Some(s)) => {
          base_atoms.push(b)
          sugar_atoms.push(s)
        }
        _ => {
          all_valid = false
          break
        }
      }
    }
    if !all_valid {
      continue
    }
    // glycosidic bond direction vectors (C1' − base atom)
    let gb0 = sugar_atoms[0].sub(base_atoms[0])
    let gb1 = sugar_atoms[1].sub(base_atoms[1])
    let gc_dir = centers[1].sub(centers[0])
    let cross0 = gc_dir.cross(gb0)
    let cross1 = gc_dir.cross(gb1)
    if cross0.dot(cross1) < 0.0 {
      result[result.length() - 1] = 2
    } else {
      result[result.length() - 1] = 1
    }
  }
  result
}

///|
/// TEMPORARY stacking diagnostics (probe only — remove before commit).
pub fn biotite_stacking_debug(
  base1 : AtomArray,
  base2 : AtomArray,
  min_atoms_per_base : Int32,
) -> String {
  let m1 = bp_match_base(base1, min_atoms_per_base)
  let m2 = bp_match_base(base2, min_atoms_per_base)
  match (m1, m2) {
    (Some(a), Some(b)) => {
      let normal_angle = bp_acos_deg(a.normal.dot(b.normal))
      let mut pair_report = ""
      for c1 in a.ring_centers {
        for c2 in b.ring_centers {
          let d = c1.distance(c2)
          let dv = bp_norm_vector(c2.sub(c1))
          let a1 = bp_acos_deg(a.normal.dot(dv))
          let a2 = bp_acos_deg(b.normal.dot(dv))
          pair_report = pair_report +
            " [d=" +
            d.to_string() +
            " a1=" +
            a1.to_string() +
            " a2=" +
            a2.to_string() +
            "]"
        }
      }
      let n1 = " n1n=(" +
        a.normal.x.to_string() +
        "," +
        a.normal.y.to_string() +
        "," +
        a.normal.z.to_string() +
        ")"
      let n2 = " n2n=(" +
        b.normal.x.to_string() +
        "," +
        b.normal.y.to_string() +
        "," +
        b.normal.z.to_string() +
        ")"
      "nangle=" + normal_angle.to_string() + pair_report + n1 + n2
    }
    _ => "match failed"
  }
}
