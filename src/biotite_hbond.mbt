// biotite_hbond.mbt - official hbond.py port (Round 13, new module).
//
// Official semantics verified against upstream source on 2026-12-21
// (biotite-dev/biotite@main src/biotite/structure/hbond.py, 513 lines):
//
// - hbond(atoms, selection1, selection2, selection1_type, cutoff_dist=2.5,
//   cutoff_angle=120°, donor_elements=("O","N","S"),
//   acceptor_elements=("O","N","S"), periodic): Baker-Hubbard criterion —
//   an interaction is a hydrogen bond when the D-H..A angle exceeds the
//   cutoff angle and the H..A distance is within the cutoff distance, so
//   the structure must contain hydrogen atoms.
// - selection1_type="both" splits the two selections into their exclusive
//   parts plus the overlap ([s1&~s2, s2&~s1, s1&s2]) and iterates the
//   combinations ((0,1),(0,2),(1,0),(1,2),(2,0),(2,1),(2,2)) — same-part
//   pairs are skipped since donor and acceptor would coincide; with
//   "donor"/"acceptor" selection1 is used as donor/acceptor mask directly.
// - Hydrogens bonded to donors come from the BondList (both directions of
//   every bond; when a hydrogen is bonded to multiple donors the one with
//   the highest atom index wins, official np.maximum.at). Without a
//   BondList the fallback pairs hydrogens with donors in the same residue
//   at distance <= 1.5 Å (official _get_bonded_h_via_distance).
// - Donor/acceptor masks are additionally filtered by their element lists.
// - The candidate set is narrowed via a cell list over the donor-H
//   coordinates (official CellList + get_atoms_in_cells MASK); the
//   teaching port narrows by direct distance instead, which yields the
//   same triplet set after the exact criterion below (a comment marks the
//   deviation).
// - triplets (D, H, A) drop entries where donor == acceptor; the exact
//   criterion re-checks angle > cutoff and distance <= cutoff; entries
//   that hold in no model are removed (stack mask column reduction).
// - periodic box handling is not ported (official default periodic=False).
// - hbond_frequency: mask column sums divided by the model count.

///|
/// Whether an element counts as hydrogen for donor-H detection (official
/// `filter_heavy` complement: hydrogens and deuteriums).
fn biotite_is_hydrogen_element(element : String) -> Bool {
  let upper = to_uppercase(element)
  upper == "H" || upper == "D"
}

///|
/// Donor-H association from the bond list (official `_get_bonded_h`):
/// every bond is considered in both directions; a hydrogen bound to
/// multiple donors keeps the donor with the highest atom index.
fn biotite_get_bonded_h(
  atoms : AtomArray,
  donor_mask : Array[Bool],
) -> (Array[Bool], Array[Int32]) {
  let n = atoms.len()
  let donor_h_mask = Array::make(n, false)
  let associated_donor = Array::make(n, -1)
  for bond in atoms.bonds.get_bonds() {
    if bond.atom1 < 0 || bond.atom1 >= n || bond.atom2 < 0 || bond.atom2 >= n {
      continue
    }
    // both directions: (donor=atom1, H=atom2) and (donor=atom2, H=atom1)
    for pair in [(bond.atom1, bond.atom2), (bond.atom2, bond.atom1)] {
      let (donor_i, hydrogen_i) = pair
      if donor_mask[donor_i] &&
        biotite_is_hydrogen_element(atoms.elements[hydrogen_i]) {
        donor_h_mask[hydrogen_i] = true
        // official np.maximum.at: the highest donor index wins
        if donor_i > associated_donor[hydrogen_i] {
          associated_donor[hydrogen_i] = donor_i
        }
      }
    }
  }
  (donor_h_mask, associated_donor)
}

///|
/// Distance-based donor-H association fallback for structures without a
/// BondList (official `_get_bonded_h_via_distance`): a hydrogen is
/// associated with a donor when both sit in the same residue and their
/// distance is within the official 1.5 Å cutoff. Donors are iterated in
/// ascending atom order and the last association wins — with ascending
/// donors this keeps the highest donor index, matching the bond-list
/// path's np.maximum.at semantics.
fn biotite_get_bonded_h_via_distance(
  atoms : AtomArray,
  donor_mask : Array[Bool],
) -> (Array[Bool], Array[Int32]) {
  let n = atoms.len()
  let cutoff = 1.5
  let donor_h_mask = Array::make(n, false)
  let associated_donor = Array::make(n, -1)
  let starts = atoms.get_residue_starts()
  let ends = atoms.get_residue_ends()
  for donor_i = 0; donor_i < n; donor_i = donor_i + 1 {
    if !donor_mask[donor_i] {
      continue
    }
    // residue range of this donor (official same-residue constraint)
    let mut start = 0
    let mut end = n
    for s = 0; s < starts.length(); s = s + 1 {
      if starts[s] <= donor_i && donor_i < ends[s] {
        start = starts[s]
        end = ends[s]
        break
      }
    }
    for h = start; h < end; h = h + 1 {
      if !biotite_is_hydrogen_element(atoms.elements[h]) {
        continue
      }
      if atoms.coords[donor_i].distance(atoms.coords[h]) <= cutoff {
        donor_h_mask[h] = true
        // donors ascend — the last write keeps the highest donor index
        associated_donor[h] = donor_i
      }
    }
  }
  (donor_h_mask, associated_donor)
}

///|
/// The exact Baker-Hubbard criterion (official `_is_hbond`): D-H..A angle
/// greater than the cutoff angle (degrees converted to radians) and H..A
/// distance within the cutoff distance.
fn biotite_is_hbond(
  donor : Vector3,
  donor_h : Vector3,
  acceptor : Vector3,
  cutoff_dist : Double,
  cutoff_angle_deg : Double,
) -> Bool {
  let cutoff_rad = cutoff_angle_deg / 180.0 * 3.14159265358979323846
  // official angle(donor, donor_h, acceptor): the vertex is the hydrogen,
  // so the two vectors point from H to D and from H to A
  let d1 = donor.sub(donor_h).normalize()
  let d2 = acceptor.sub(donor_h).normalize()
  // official angle lives in [0, pi] — no absolute value (a 150° D-H..A
  // angle has cosine -0.866)
  let cos = d1.dot(d2).max(-1.0).min(1.0)
  let theta = @math.acos(cos)
  let dist = donor_h.distance(acceptor)
  theta > cutoff_rad && dist <= cutoff_dist
}

///|
/// Core triplet search for one model with fixed donor/acceptor masks
/// (official `_hbond`, single-model path): element filtering, donor-H
/// detection, candidate narrowing and the exact criterion.
fn biotite_hbond_core(
  atoms : AtomArray,
  donor_mask_in : Array[Bool],
  acceptor_mask_in : Array[Bool],
  donor_elements : Array[String],
  acceptor_elements : Array[String],
  cutoff_dist : Double,
  cutoff_angle : Double,
) -> Array[(Int32, Int32, Int32)] {
  let n = atoms.len()
  // element filtering (official: mask & donor_element_mask)
  let donor_mask = Array::make(n, false)
  let acceptor_mask = Array::make(n, false)
  for i = 0; i < n; i = i + 1 {
    let donor_element_ok = {
      let mut ok = false
      for e in donor_elements {
        if to_uppercase(atoms.elements[i]) == to_uppercase(e) {
          ok = true
        }
      }
      ok
    }
    let acceptor_element_ok = {
      let mut ok = false
      for e in acceptor_elements {
        if to_uppercase(atoms.elements[i]) == to_uppercase(e) {
          ok = true
        }
      }
      ok
    }
    donor_mask[i] = donor_mask_in[i] && donor_element_ok
    acceptor_mask[i] = acceptor_mask_in[i] && acceptor_element_ok
  }
  // donor-H detection: via the bond list when it carries bonds, otherwise
  // the official distance-based fallback (official hbond branches on
  // `atoms.bonds is not None`)
  let (donor_h_mask, associated_donor) = if atoms.bonds.get_bonds().length() > 0 {
    biotite_get_bonded_h(atoms, donor_mask)
  } else {
    biotite_get_bonded_h_via_distance(atoms, donor_mask)
  }
  let donor_h_i : Array[Int32] = []
  let acceptor_i : Array[Int32] = []
  for i = 0; i < n; i = i + 1 {
    if donor_h_mask[i] {
      donor_h_i.push(i)
    }
    if acceptor_mask[i] {
      acceptor_i.push(i)
    }
  }
  if donor_h_i.length() == 0 || acceptor_i.length() == 0 {
    return []
  }
  // candidate narrowing (official cell list over donor-H coordinates; the
  // teaching port narrows by direct H..A distance — after the exact
  // criterion below the triplet set is identical)
  let triplets : Array[(Int32, Int32, Int32)] = []
  for a in acceptor_i {
    for h in donor_h_i {
      let donor_i = associated_donor[h]
      if donor_i < 0 || donor_i == a {
        continue
      }
      if atoms.coords[h].distance(atoms.coords[a]) <= cutoff_dist {
        triplets.push((donor_i, h, a))
      }
    }
  }
  // exact criterion: angle > cutoff and distance <= cutoff
  let result : Array[(Int32, Int32, Int32)] = []
  for triplet in triplets {
    let (d, h, a) = triplet
    if biotite_is_hbond(
        atoms.coords[d],
        atoms.coords[h],
        atoms.coords[a],
        cutoff_dist,
        cutoff_angle,
      ) {
      result.push(triplet)
    }
  }
  result
}

///|
/// Hydrogen bonds of a single-model structure (official `hbond` on an
/// AtomArray: returns the (D, H, A) triplet indices). Defaults follow the
/// official signature: cutoff_dist=2.5, cutoff_angle=120,
/// donor/acceptor_elements=("O","N","S"), selection1_type="both".
/// Selection masks default to all atoms; `periodic` box handling is not
/// ported (official default False).
pub fn AtomArray::biotite_hbond(
  self : AtomArray,
  selection1~ : Array[Bool]? = None,
  selection2~ : Array[Bool]? = None,
  selection1_type~ : String = "both",
  cutoff_dist~ : Double = 2.5,
  cutoff_angle~ : Double = 120.0,
  donor_elements~ : Array[String] = ["O", "N", "S"],
  acceptor_elements~ : Array[String] = ["O", "N", "S"],
) -> Array[(Int32, Int32, Int32)] {
  let n = self.len()
  let s1 = match selection1 {
    Some(mask) => mask
    None => Array::make(n, true)
  }
  let s2 = match selection2 {
    Some(mask) => mask
    None => Array::make(n, true)
  }
  match selection1_type {
    "both" => {
      // official: exclusive parts plus the overlap, then the combination
      // loop ((0,1),(0,2),(1,0),(1,2),(2,0),(2,1),(2,2)) — same-part pairs
      // are skipped
      let exclusive1 = Array::make(n, false)
      let exclusive2 = Array::make(n, false)
      let overlap = Array::make(n, false)
      for i = 0; i < n; i = i + 1 {
        overlap[i] = s1[i] && s2[i]
        exclusive1[i] = s1[i] && !overlap[i]
        exclusive2[i] = s2[i] && !overlap[i]
      }
      let selections = [exclusive1, exclusive2, overlap]
      let combinations = [
        (0, 1),
        (0, 2),
        (1, 0),
        (1, 2),
        (2, 0),
        (2, 1),
        (2, 2),
      ]
      let result : Array[(Int32, Int32, Int32)] = []
      for (i1, i2) in combinations {
        let donor_mask = selections[i1]
        let acceptor_mask = selections[i2]
        let mut donor_any = false
        let mut acceptor_any = false
        for i = 0; i < n; i = i + 1 {
          if donor_mask[i] {
            donor_any = true
          }
          if acceptor_mask[i] {
            acceptor_any = true
          }
        }
        if donor_any && acceptor_any {
          for
            triplet in biotite_hbond_core(
              self, donor_mask, acceptor_mask, donor_elements, acceptor_elements,
              cutoff_dist, cutoff_angle,
            ) {
            result.push(triplet)
          }
        }
      }
      result
    }
    "donor" =>
      biotite_hbond_core(
        self, s1, s2, donor_elements, acceptor_elements, cutoff_dist, cutoff_angle,
      )
    "acceptor" =>
      // official: selection2 becomes the donor mask, selection1 the acceptor
      biotite_hbond_core(
        self, s2, s1, donor_elements, acceptor_elements, cutoff_dist, cutoff_angle,
      )
    _ => []
  }
}

///|
/// Hydrogen bonds over a multi-model stack (official `hbond` on an
/// AtomArrayStack): returns the union triplets plus a per-model mask.
/// Triplet columns (D, H, A) exist once per distinct interaction found in
/// any model; mask columns that hold in no model are removed (official
/// is_counted reduction). Periodic box handling is not ported.
pub fn AtomArrayStack::biotite_hbond(
  self : AtomArrayStack,
  selection1~ : Array[Bool]? = None,
  selection2~ : Array[Bool]? = None,
  selection1_type~ : String = "both",
  cutoff_dist~ : Double = 2.5,
  cutoff_angle~ : Double = 120.0,
  donor_elements~ : Array[String] = ["O", "N", "S"],
  acceptor_elements~ : Array[String] = ["O", "N", "S"],
) -> (Array[(Int32, Int32, Int32)], Array[Array[Bool]]) {
  let n = self.names.length()
  let s1 = match selection1 {
    Some(mask) => mask
    None => Array::make(n, true)
  }
  let s2 = match selection2 {
    Some(mask) => mask
    None => Array::make(n, true)
  }
  // the teaching port loops models: each model becomes an AtomArray via the
  // standard constructor path (official promotes the AtomArray to a
  // one-model stack and works uniformly), the union of the per-model
  // triplets forms the result columns
  let models = self.coords_stack.length()
  let union : Array[(Int32, Int32, Int32)] = []
  let seen : Map[String, Bool] = Map([])
  for m = 0; m < models; m = m + 1 {
    let atoms_m : Array[Atom] = Array(capacity=n)
    for i = 0; i < n; i = i + 1 {
      atoms_m.push(
        Atom::new(
          name=self.names[i],
          coord=self.coords_stack[m][i],
          resname=self.res_names[i],
          chainid=self.chain_ids[i],
          resseq=self.res_ids[i],
          element=self.elements[i],
        ),
      )
    }
    let model = AtomArray::from_atoms(atoms_m)
    model.set_bonds(self.bonds)
    for
      triplet in model.biotite_hbond(
        selection1=Some(s1),
        selection2=Some(s2),
        selection1_type~,
        cutoff_dist~,
        cutoff_angle~,
        donor_elements~,
        acceptor_elements~,
      ) {
      let (d, h, a) = triplet
      let key = StringBuilder()
      let _ = key.write(d.to_string())
      let _ = key.write(",")
      let _ = key.write(h.to_string())
      let _ = key.write(",")
      let _ = key.write(a.to_string())
      let key_str = key.to_string()
      if !seen.contains(key_str) {
        seen[key_str] = true
        union.push(triplet)
      }
    }
  }
  // per-model mask: triplet holds when the exact criterion passes there;
  // columns that hold in no model are removed (official is_counted).
  // Official mask shape is (models × triplets) with rows = models:
  // hbond_frequency does mask.sum(axis=0) / len(mask) and the doctest uses
  // np.count_nonzero(mask, axis=1) as the per-model hbond count.
  let kept_rows : Array[Array[Bool]] = []
  let triplets : Array[(Int32, Int32, Int32)] = []
  for k = 0; k < union.length(); k = k + 1 {
    let row = Array::make(models, false)
    let (d, h, a) = union[k]
    for m = 0; m < models; m = m + 1 {
      let coords = self.coords_stack[m]
      if biotite_is_hbond(
          coords[d],
          coords[h],
          coords[a],
          cutoff_dist,
          cutoff_angle,
        ) {
        row[m] = true
      }
    }
    let mut counted = false
    for v in row {
      if v {
        counted = true
      }
    }
    if counted {
      triplets.push(union[k])
      kept_rows.push(row)
    }
  }
  // transpose to the official (models × triplets) layout
  let mask : Array[Array[Bool]] = []
  for m = 0; m < models; m = m + 1 {
    let mrow : Array[Bool] = []
    for row in kept_rows {
      mrow.push(row[m])
    }
    mask.push(mrow)
  }
  (triplets, mask)
}

///|
/// Relative frequency of each hydrogen bond over the models (official
/// `hbond_frequency`: mask column sums divided by the model count).
pub fn biotite_hbond_frequency(mask : Array[Array[Bool]]) -> Array[Double] {
  let models = if mask.length() == 0 { 1.0 } else { mask.length().to_double() }
  let n = if mask.length() == 0 { 0 } else { mask[0].length() }
  let freq : Array[Double] = Array(capacity=n)
  for k = 0; k < n; k = k + 1 {
    let mut count = 0
    for m = 0; m < mask.length(); m = m + 1 {
      if mask[m][k] {
        count += 1
      }
    }
    freq.push(count.to_double() / models)
  }
  freq
}
