// ============================================================================
// structure_compare_ext — `within` and an all-atom lDDT variant.
//
// `within` is O(N*M); `lddt_all_atom` is O(N^2) over atoms within a cutoff and
// scores distances with the 0.5/1/2/4 Å thresholds (inclusion mask = all
// atoms, no residue-level restriction). Documented as a simplified variant.
// ============================================================================

///|
/// For each atom in `self`, whether any atom in `other` lies within `cutoff`.
pub fn AtomArray::within(
  self : AtomArray,
  other : AtomArray,
  cutoff : Double,
) -> Array[Bool] {
  let out : Array[Bool] = Array::make(self.len(), false)
  let c2 = cutoff * cutoff
  for i = 0; i < self.len(); i = i + 1 {
    let p = self.coords[i]
    for j = 0; j < other.len(); j = j + 1 {
      let q = other.coords[j]
      let dx = p.x - q.x
      let dy = p.y - q.y
      let dz = p.z - q.z
      if dx * dx + dy * dy + dz * dz <= c2 {
        out[i] = true
        break
      }
    }
  }
  out
}

///|
/// All-atom lDDT: returns (per_atom scores, global average). Atoms without
/// reference neighbours get -1.0 and are excluded from the global average.
pub fn lddt_all_atom(
  reference : AtomArray,
  model : AtomArray,
  cutoff~ : Double = 15.0,
) -> (Array[Double], Double) {
  let n = if reference.len() < model.len() {
    reference.len()
  } else {
    model.len()
  }
  let per : Array[Double] = Array::make(n, -1.0)
  let thresholds : Array[Double] = [0.5, 1.0, 2.0, 4.0]
  let mut total = 0.0
  let mut count = 0
  for i = 0; i < n; i = i + 1 {
    let ri = reference.coords[i]
    let mi = model.coords[i]
    let mut hits = 0
    let mut pairs = 0
    for j = 0; j < n; j = j + 1 {
      if i == j {
        continue
      }
      let rj = reference.coords[j]
      let drx = ri.x - rj.x
      let dry = ri.y - rj.y
      let drz = ri.z - rj.z
      let dr2 = drx * drx + dry * dry + drz * drz
      if dr2 > cutoff * cutoff {
        continue
      }
      let dref = dr2.sqrt()
      let mj = model.coords[j]
      let dmx = mi.x - mj.x
      let dmy = mi.y - mj.y
      let dmz = mi.z - mj.z
      let dmod = (dmx * dmx + dmy * dmy + dmz * dmz).sqrt()
      let raw = dmod - dref
      let diff = if raw < 0.0 { -raw } else { raw }
      pairs = pairs + 1
      for t in thresholds {
        if diff < t {
          hits = hits + 1
        }
      }
    }
    if pairs > 0 {
      let score = hits.to_double() / (pairs.to_double() * 4.0)
      per[i] = score
      total = total + score
      count = count + 1
    }
  }
  let global = if count > 0 { total / count.to_double() } else { 0.0 }
  (per, global)
}
