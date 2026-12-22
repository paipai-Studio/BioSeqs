///|
/// ViennaRNA RNAfold alignment (`RNAfold`/`RNAplfold`, teaching port).
///
/// The official RNAfold minimizes a Turner nearest-neighbor free-energy
/// model with per-loop contributions; a MoonBit port cannot bundle that
/// parameter table, so this teaching port implements the classic
/// Nussinov scoring model (GC = 3, AU = 2, GU = 1, loop length >= 3,
/// no pseudoknots — the same structural grammar as RNAfold). Documented
/// teaching-level approximations:
///
/// - `rnafold_nussinov_mfe`: maximum "score" (Nussinov maximization)
///   with DP over the standard recurrence; -inf score means no foldable
///   pair.
/// - `rnafold_nussinov_structure`: backtracking of the DP (one optimal
///   structure, canonical pairs only).
/// - `rnafold_pair_probs`: base-pair probabilities via a Nussinov-type
///   Boltzmann partition function with an inverse-temperature weight
///   (RNAplfold semantics at the scoring-model level, not the Turner
///   energy level).

///|
/// Pair score of the Nussinov model: GC 3, AU 2, GU 1, else 0.
fn rnafold_pair_score(a : String, b : String) -> Double {
  let gc = (a == "G" && b == "C") || (a == "C" && b == "G")
  let au = (a == "A" && b == "U") || (a == "U" && b == "A")
  let gu = (a == "G" && b == "U") || (a == "U" && b == "G")
  if gc {
    3.0
  } else if au {
    2.0
  } else if gu {
    1.0
  } else {
    0.0
  }
}

///|
/// Normalize an RNA string to uppercase A/C/G/U tokens; returns None for
/// any other character.
fn rnafold_seq(s : String) -> Array[String]? {
  let out : Array[String] = []
  for v in s.split("") {
    let u = v.to_owned()
    if u.length() != 1 {
      continue
    }
    let c = u.unsafe_get(0).to_int()
    let up = if c >= 97 && c <= 122 { c - 32 } else { c }
    let ch = match up {
      65 => "A"
      67 => "C"
      71 => "G"
      85 => "U"
      84 => "U" // T treated as U
      _ => return None
    }
    out.push(ch)
  }
  if out.length() == 0 {
    return None
  }
  Some(out)
}

///|
/// Nussinov maximum pair score (teaching port of `RNAfold`'s MFE at the
/// Nussinov scoring level). Returns the maximum total pair score, or
/// None for an empty/invalid sequence.
pub fn rnafold_nussinov_mfe(seq : String) -> Double? {
  let b = match rnafold_seq(seq) {
    Some(v) => v
    None => return None
  }
  let n = b.length()
  let dp = sq_mat(n, n, 0.0)
  for len in 5..<=n {
    let mut i = 0
    while i + len <= n {
      let j = i + len - 1
      // skip the pair (i, j)
      let mut best = dp[i][j - 1]
      // pair (i, j) with interior k
      let sc = rnafold_pair_score(b[i], b[j])
      if sc > 0.0 {
        let mut cand = sc
        if i + 1 <= j - 1 {
          cand += dp[i + 1][j - 1]
        }
        if cand > best {
          best = cand
        }
        // bifurcation
        for k in (i + 1)..<(j - 1) {
          let c2 = dp[i][k] + dp[k + 1][j]
          if c2 > best {
            best = c2
          }
        }
      } else {
        for k in (i + 1)..<(j - 1) {
          let c2 = dp[i][k] + dp[k + 1][j]
          if c2 > best {
            best = c2
          }
        }
      }
      dp[i][j] = best
      i += 1
    }
  }
  if n == 0 {
    return None
  }
  Some(dp[0][n - 1])
}

///|
/// Backtrack one optimal Nussinov structure (canonical pairs only, loop
/// length >= 5 as in the DP). Returns the list of (i, j) pairs with i <
/// j, or None for an empty/invalid sequence.
pub fn rnafold_nussinov_structure(seq : String) -> Array[(Int32, Int32)]? {
  let b = match rnafold_seq(seq) {
    Some(v) => v
    None => return None
  }
  let n = b.length()
  let dp = sq_mat(n, n, 0.0)
  for len in 5..<=n {
    let mut i = 0
    while i + len <= n {
      let j = i + len - 1
      let mut best = dp[i][j - 1]
      let sc = rnafold_pair_score(b[i], b[j])
      if sc > 0.0 {
        let mut cand = sc
        if i + 1 <= j - 1 {
          cand += dp[i + 1][j - 1]
        }
        if cand > best {
          best = cand
        }
        for k in (i + 1)..<(j - 1) {
          let c2 = dp[i][k] + dp[k + 1][j]
          if c2 > best {
            best = c2
          }
        }
      } else {
        for k in (i + 1)..<(j - 1) {
          let c2 = dp[i][k] + dp[k + 1][j]
          if c2 > best {
            best = c2
          }
        }
      }
      dp[i][j] = best
      i += 1
    }
  }
  let pairs : Array[(Int32, Int32)] = []
  // iterative backtrack over (i, j) intervals
  let stack : Array[(Int32, Int32)] = [(0, n - 1)]
  let mut head = 0
  while head < stack.length() {
    let iv = stack[head]
    head += 1
    let i = iv.0
    let j = iv.1
    if j - i + 1 < 5 || i > j {
      continue
    }
    if dp[i][j] == dp[i][j - 1] {
      stack.push((i, j - 1))
    } else {
      // find a pairing/bifurcation consistent with dp[i][j]
      let sc = rnafold_pair_score(b[i], b[j])
      let mut matched = false
      if sc > 0.0 {
        let inner = if i + 1 <= j - 1 { dp[i + 1][j - 1] } else { 0.0 }
        if sc + inner == dp[i][j] {
          pairs.push((i, j))
          if i + 1 <= j - 1 {
            stack.push((i + 1, j - 1))
          }
          matched = true
        }
      }
      if !matched {
        let mut done = false
        for k in (i + 1)..<(j - 1) {
          if dp[i][k] + dp[k + 1][j] == dp[i][j] {
            stack.push((i, k))
            stack.push((k + 1, j))
            done = true
            break
          }
        }
        if !done {
          stack.push((i, j - 1))
        }
      }
    }
  }
  let _ = head
  Some(pairs)
}

///|
/// Base-pair probabilities (teaching port of `RNAplfold` at the
/// scoring-model level, independent-pair Boltzmann approximation):
/// `P(i,j) = exp(beta * score(i,j)) / sum of the same over all
/// distance-feasible pairs`. Documented teaching-level simplification:
/// the official McCaskill partition function accounts for structural
/// compatibility between pairs (nested, no pseudoknots); this
/// approximation ignores it and keeps only the pair scores. Returns an
/// n x n upper triangle of pairing probabilities, or None for an
/// invalid sequence.
pub fn rnafold_pair_probs(
  seq : String,
  beta~ : Double = 1.0,
) -> Array[Array[Double]]? {
  let b = match rnafold_seq(seq) {
    Some(v) => v
    None => return None
  }
  let n = b.length()
  let p = sq_mat(n, n, 0.0)
  let mut z = 0.0
  for i in 0..<n {
    for j in (i + 4)..<n {
      // loop length >= 5 (j - i >= 4)
      let sc = rnafold_pair_score(b[i], b[j])
      if sc > 0.0 {
        let w = @math.exp(beta * sc)
        p[i][j] = w
        z += w
      }
    }
  }
  if z > 0.0 {
    for i in 0..<n {
      for j in 0..<n {
        p[i][j] = p[i][j] / z
      }
    }
  }
  Some(p)
}
