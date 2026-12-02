///|
pub fn Alignment::score(self : Alignment) -> Double {
  self.score
}

///|
pub fn Alignment::get_gapped_sequences(
  self : Alignment,
) -> Array[(String, String)] {
  self.sequences
}

///|
pub fn Alignment::length(self : Alignment) -> Int32 {
  alignment_length(self)
}

///|
pub fn Alignment::sequence_count(self : Alignment) -> Int32 {
  self.sequences.length()
}

///|
pub fn Alignment::identity(self : Alignment) -> Double {
  if self.sequences.length() < 2 {
    return 1.0
  }
  sequence_identity(self.sequences[0].1, self.sequences[1].1) / 100.0
}

///|
pub fn get_sequence_identity(align : Alignment) -> Double {
  align.identity()
}

///|
pub fn get_pairwise_sequence_identity(
  align : Alignment,
) -> Array[Array[Double]] {
  let n = align.sequences.length()
  let matrix : Array[Array[Double]] = Array(capacity=n)
  for i = 0; i < n; i = i + 1 {
    let row : Array[Double] = Array(capacity=n)
    for j = 0; j < n; j = j + 1 {
      if i == j {
        row.push(1.0)
      } else {
        row.push(
          sequence_identity(align.sequences[i].1, align.sequences[j].1) / 100.0,
        )
      }
    }
    matrix.push(row)
  }
  matrix
}

///|
fn biotite_align_config(
  mode : String,
  match_score : Double,
  mismatch_score : Double,
  gap_open : Double,
  gap_extend : Double,
  protein : Bool,
) -> PairwiseAlignerConfig {
  let base = if protein {
    PairwiseAlignerConfig::default_protein()
  } else {
    PairwiseAlignerConfig::default_dna()
  }
  let alignment_mode = if mode == "local" {
    pairaligner_local()
  } else {
    pairaligner_global()
  }
  base
  .set_mode(alignment_mode)
  .set_match_score(match_score)
  .set_mismatch_score(mismatch_score)
  .set_gap_open(gap_open)
  .set_gap_extend(gap_extend)
}

///|
pub fn align_optimal(
  seq1 : String,
  seq2 : String,
  mode~ : String = "global",
  match_score~ : Double = 1.0,
  mismatch_score~ : Double = -1.0,
  gap_open~ : Double = -1.0,
  gap_extend~ : Double = -0.5,
  protein~ : Bool = false,
) -> Alignment {
  let config = biotite_align_config(
    mode, match_score, mismatch_score, gap_open, gap_extend, protein,
  )
  let result = pairaligner_align(seq1, seq2, config~)
  alignment_with_score(
    [("target", result.aligned_target), ("query", result.aligned_query)],
    if protein {
      "PROTEIN"
    } else {
      "DNA"
    },
    "optimal alignment",
    result.score,
  )
}

///|
pub fn align_ungapped(
  seq1 : String,
  seq2 : String,
  match_score~ : Double = 1.0,
  mismatch_score~ : Double = -1.0,
) -> Alignment {
  let len1 = seq1.length()
  let len2 = seq2.length()
  let n = if len1 > len2 { len1 } else { len2 }
  let mut score = 0.0
  let first = StringBuilder()
  let second = StringBuilder()
  for i = 0; i < n; i = i + 1 {
    let in_first = i < len1
    let in_second = i < len2
    let a = if in_first { seq1.unsafe_get(i).unsafe_to_char() } else { '-' }
    let b = if in_second { seq2.unsafe_get(i).unsafe_to_char() } else { '-' }
    first.write_char(a)
    second.write_char(b)
    if in_first && in_second {
      if a == b {
        score = score + match_score
      } else {
        score = score + mismatch_score
      }
    }
  }
  alignment_with_score(
    [("target", first.to_string()), ("query", second.to_string())],
    "DNA",
    "ungapped alignment",
    score,
  )
}

///|
priv struct BiotiteStarProfile {
  matches : Array[Char]
  insertions : Array[String]
}

///|
fn biotite_star_profile(
  first : String,
  sequence : String,
  protein : Bool,
) -> BiotiteStarProfile {
  let n = first.length()
  let matches : Array[Char] = Array::make(n, '-')
  let insertions : Array[String] = Array::make(n + 1, "")
  if sequence == first {
    for i = 0; i < n; i = i + 1 {
      matches[i] = first.unsafe_get(i).unsafe_to_char()
    }
    return { matches, insertions, }
  }
  let config = biotite_align_config("global", 1.0, -1.0, -1.0, -0.5, protein)
  let pair = pairaligner_align(first, sequence, config~)
  let target = pair.aligned_target
  let query = pair.aligned_query
  let mut p = 0
  for i = 0; i < target.length(); i = i + 1 {
    let tc = target.unsafe_get(i).unsafe_to_char()
    let qc = query.unsafe_get(i).unsafe_to_char()
    if tc == '-' {
      if qc != '-' && qc != '.' {
        insertions[p] = insertions[p] + qc.to_string()
      }
    } else {
      if qc == '-' || qc == '.' {
        matches[p] = '-'
      } else {
        matches[p] = qc
      }
      p = p + 1
    }
  }
  { matches, insertions, }
}

///|
pub fn align_multiple_sequences(
  sequences : Array[String],
  ids~ : Array[String] = [],
  protein~ : Bool = false,
) -> Alignment {
  if sequences.length() == 0 {
    return alignment_with_score([], "DNA", "multiple alignment", 0.0)
  }
  let first = sequences[0]
  let profiles : Array[BiotiteStarProfile] = Array(capacity=sequences.length())
  for sequence in sequences {
    profiles.push(biotite_star_profile(first, sequence, protein))
  }
  let widths : Array[Int32] = Array::make(first.length() + 1, 0)
  for profile_value in profiles {
    for i = 0; i < profile_value.insertions.length(); i = i + 1 {
      let width = profile_value.insertions[i].length()
      if width > widths[i] {
        widths[i] = width
      }
    }
  }
  let rows : Array[(String, String)] = Array(capacity=sequences.length())
  for i = 0; i < profiles.length(); i = i + 1 {
    let profile_value = profiles[i]
    let sb = StringBuilder()
    for p = 0; p <= first.length(); p = p + 1 {
      let insertion = profile_value.insertions[p]
      sb.write_string(insertion)
      for _pad = insertion.length(); _pad < widths[p]; _pad = _pad + 1 {
        sb.write_char('-')
      }
      if p < first.length() {
        sb.write_char(profile_value.matches[p])
      }
    }
    let id = if i < ids.length() { ids[i] } else { "seq" + i.to_string() }
    rows.push((id, sb.to_string()))
  }
  alignment_with_score(
    rows,
    if protein {
      "PROTEIN"
    } else {
      "DNA"
    },
    "progressive star alignment",
    0.0,
  )
}

///|
pub fn biotite_align_multiple(
  sequences : Array[String],
  ids~ : Array[String] = [],
  protein~ : Bool = false,
) -> Alignment {
  align_multiple_sequences(sequences, ids~, protein~)
}

///|
pub struct SeedExtension {
  x_drop : Double
  match_reward : Double
  mismatch_penalty : Double
}

///|
pub fn SeedExtension::new(
  x_drop~ : Double = 20.0,
  match_reward~ : Double = 2.0,
  mismatch_penalty~ : Double = -1.0,
) -> SeedExtension {
  { x_drop, match_reward, mismatch_penalty, }
}

///|
pub fn SeedExtension::align(
  self : SeedExtension,
  query : String,
  target : String,
  seed : Seed,
) -> Alignment {
  let result = extend_seed(
    query,
    target,
    seed,
    x_drop=self.x_drop,
    match_reward=self.match_reward,
    mismatch_penalty=self.mismatch_penalty,
  )
  alignment_with_score(
    [("target", result.aligned_target), ("query", result.aligned_query)],
    "DNA",
    "seed extension",
    result.score,
  )
}

///|
pub struct KmerAligner {
  k : Int32
  target : String
  index : Map[String, Array[Int32]]
}

///|
fn biotite_kmer_index(target : String, k : Int32) -> Map[String, Array[Int32]] {
  let result : Map[String, Array[Int32]] = Map([])
  if k <= 0 {
    return result
  }
  for i = 0; i + k <= target.length(); i = i + 1 {
    let kmer = target[i:i + k].to_owned()
    match result.get(kmer) {
      Some(positions) => positions.push(i)
      None => result[kmer] = [i]
    }
  }
  result
}

///|
pub fn KmerAligner::new(k~ : Int32 = 15) -> KmerAligner {
  { k, target: "", index: Map([]), }
}

///|
pub fn KmerAligner::build(target : String, k~ : Int32 = 15) -> KmerAligner {
  { k, target, index: biotite_kmer_index(target, k), }
}

///|
pub fn KmerAligner::get_k(self : KmerAligner) -> Int32 {
  self.k
}

///|
pub fn KmerAligner::get_target(self : KmerAligner) -> String {
  self.target
}

///|
fn biotite_kmer_alignment_fallback(
  target : String,
  query : String,
  target_name : String,
  query_name : String,
) -> Alignment {
  let pair = align_optimal(target, query)
  alignment_with_score(
    [(target_name, pair.sequences[0].1), (query_name, pair.sequences[1].1)],
    pair.alphabet,
    "k-mer alignment fallback",
    pair.score,
  )
}

///|
fn biotite_kmer_compress_seeds(
  seeds : Array[(Int32, Int32)],
  limit : Int32,
) -> Array[(Int32, Int32)] {
  if seeds.length() <= limit || limit <= 0 {
    return seeds
  }
  let groups : Map[Int32, Array[(Int32, Int32)]] = Map([])
  for seed in seeds {
    let diagonal = seed.0 - seed.1
    match groups.get(diagonal) {
      Some(list) => list.push(seed)
      None => groups[diagonal] = [seed]
    }
  }
  let diagonals = groups.keys().to_array()
  if diagonals.length() == 0 {
    return []
  }
  let per_group = if diagonals.length() >= limit {
    1
  } else {
    limit / diagonals.length()
  }
  let result : Array[(Int32, Int32)] = Array(capacity=limit)
  let mut d = 0
  while d < diagonals.length() && result.length() < limit {
    let list = groups[diagonals[d]]
    let group_limit = if per_group < 1 { 1 } else { per_group }
    if group_limit >= list.length() {
      for seed in list {
        if result.length() < limit {
          result.push(seed)
        }
      }
    } else {
      let step = list.length() / group_limit
      let stride = if step <= 0 { 1 } else { step }
      let mut taken = 0
      let mut i = 0
      while i < list.length() && taken < group_limit && result.length() < limit {
        result.push(list[i])
        taken = taken + 1
        i = i + stride
      }
    }
    d = d + 1
  }
  result
}

///|
fn biotite_kmer_seed_chain(
  _target : String,
  query : String,
  index : Map[String, Array[Int32]],
  k : Int32,
) -> Array[(Int32, Int32)] {
  let seeds : Array[(Int32, Int32)] = []
  let mut overflow = false
  for qpos = 0; qpos + k <= query.length() && !overflow; qpos = qpos + 1 {
    let kmer = query[qpos:qpos + k].to_owned()
    match index.get(kmer) {
      Some(positions) =>
        for tpos in positions {
          seeds.push((tpos, qpos))
          if seeds.length() >= 200000 {
            overflow = true
            break
          }
        }
      None => ()
    }
  }
  if seeds.length() == 0 {
    return []
  }
  let compact = biotite_kmer_compress_seeds(seeds, 4000)
  compact.sort_by(fn(a, b) {
    if a.0 < b.0 {
      -1
    } else if a.0 > b.0 {
      1
    } else if a.1 < b.1 {
      -1
    } else if a.1 > b.1 {
      1
    } else {
      0
    }
  })
  let n = compact.length()
  let score : Array[Int32] = Array::make(n, 1)
  let prev : Array[Int32] = Array::make(n, -1)
  // Anchor each chain to the diagonal of its first seed. Without this,
  // successive seeds could drift by k per link and push the window far
  // off the diagonal, which inflates the surrounding padding.
  let anchor : Array[Int32] = Array::make(n, 0)
  for i = 0; i < n; i = i + 1 {
    anchor[i] = compact[i].0 - compact[i].1
  }
  let mut best = 0
  for i = 1; i < n; i = i + 1 {
    let (ti, qi) = compact[i]
    for j = 0; j < i; j = j + 1 {
      let (tj, qj) = compact[j]
      let dt = ti - tj
      let dq = qi - qj
      if dt < k || dq < k {
        continue
      }
      let diff = dt - dq
      let abs_diff = if diff < 0 { -diff } else { diff }
      let drift = ti - qi - anchor[j]
      let abs_drift = if drift < 0 { -drift } else { drift }
      if abs_diff <= k && abs_drift <= k && score[j] + 1 > score[i] {
        score[i] = score[j] + 1
        prev[i] = j
        anchor[i] = anchor[j]
      }
    }
    if score[i] > score[best] {
      best = i
    }
  }
  let chain : Array[(Int32, Int32)] = []
  let mut cursor = best
  while cursor >= 0 {
    chain.push(compact[cursor])
    cursor = prev[cursor]
  }
  chain
}

///|
fn biotite_kmer_pad_prefix(target : String, query : String) -> (String, String) {
  let n = if target.length() > query.length() {
    target.length()
  } else {
    query.length()
  }
  let target_sb = StringBuilder()
  target_sb.write_string(target)
  for _i = target.length(); _i < n; _i = _i + 1 {
    target_sb.write_char('-')
  }
  let query_sb = StringBuilder()
  query_sb.write_string(query)
  for _i = query.length(); _i < n; _i = _i + 1 {
    query_sb.write_char('-')
  }
  (target_sb.to_string(), query_sb.to_string())
}

///|
fn biotite_kmer_pad_suffix(target : String, query : String) -> (String, String) {
  let n = if target.length() > query.length() {
    target.length()
  } else {
    query.length()
  }
  let target_sb = StringBuilder()
  for _i = target.length(); _i < n; _i = _i + 1 {
    target_sb.write_char('-')
  }
  target_sb.write_string(target)
  let query_sb = StringBuilder()
  for _i = query.length(); _i < n; _i = _i + 1 {
    query_sb.write_char('-')
  }
  query_sb.write_string(query)
  (target_sb.to_string(), query_sb.to_string())
}

///|
/// Align the seed-chain window.
///
/// Small windows keep the affine-gap optimal DP so results stay identical
/// to the previous implementation. Large windows switch to a banded
/// Needleman-Wunsch pass, whose linear gap model keeps the DP at O(m*k)
/// instead of O(m*n).
fn biotite_kmer_window_align(
  target : String,
  query : String,
  k : Int32,
) -> Alignment {
  let t_len = target.length()
  let q_len = query.length()
  let product = t_len.to_double() * q_len.to_double()
  if product <= 250000.0 {
    return align_optimal(target, query)
  }
  let diff = if t_len > q_len { t_len - q_len } else { q_len - t_len }
  let scaled = k * 8
  let band = if scaled > diff + k { scaled } else { diff + k }
  let result = banded_needleman_wunsch(target, query, band, 1.0, -1.0, -1.0)
  alignment_with_score(
    [("target", result.aligned_seq1), ("query", result.aligned_seq2)],
    "DNA",
    "banded k-mer alignment",
    result.score,
  )
}

///|
pub fn KmerAligner::align(
  self : KmerAligner,
  query : String,
  target_name~ : String = "target",
  query_name~ : String = "query",
) -> Alignment {
  let k = self.k
  if k <= 0 || self.target.length() < k || query.length() < k {
    return biotite_kmer_alignment_fallback(
      self.target,
      query,
      target_name,
      query_name,
    )
  }
  let chain = biotite_kmer_seed_chain(self.target, query, self.index, k)
  if chain.length() == 0 {
    return biotite_kmer_alignment_fallback(
      self.target,
      query,
      target_name,
      query_name,
    )
  }
  let mut t_min = self.target.length()
  let mut q_min = query.length()
  let mut t_max = 0
  let mut q_max = 0
  for seed in chain {
    let (tpos, qpos) = seed
    if tpos < t_min {
      t_min = tpos
    }
    if qpos < q_min {
      q_min = qpos
    }
    if tpos + k > t_max {
      t_max = tpos + k
    }
    if qpos + k > q_max {
      q_max = qpos + k
    }
  }
  if t_max <= t_min || q_max <= q_min {
    return biotite_kmer_alignment_fallback(
      self.target,
      query,
      target_name,
      query_name,
    )
  }
  let target_window = self.target[t_min:t_max].to_owned()
  let query_window = query[q_min:q_max].to_owned()
  let pair = biotite_kmer_window_align(target_window, query_window, k)
  let left = biotite_kmer_pad_prefix(
    self.target[0:t_min].to_owned(),
    query[0:q_min].to_owned(),
  )
  let right = biotite_kmer_pad_suffix(
    self.target[t_max:self.target.length()].to_owned(),
    query[q_max:query.length()].to_owned(),
  )
  let aligned_target = left.0 + pair.sequences[0].1 + right.0
  let aligned_query = left.1 + pair.sequences[1].1 + right.1
  alignment_with_score(
    [(target_name, aligned_target), (query_name, aligned_query)],
    pair.alphabet,
    "k-mer alignment",
    pair.score,
  )
}

///|
pub struct CachedSyncmerSelector {
  inner : BiotiteSyncmerSelector
  cache : Map[String, Array[Int32]]
}

///|
pub fn CachedSyncmerSelector::new(
  k~ : Int32 = 15,
  s~ : Int32 = 10,
  t~ : Int32 = 0,
) -> CachedSyncmerSelector {
  { inner: BiotiteSyncmerSelector::new(k~, s~, t~), cache: Map([]), }
}

///|
pub fn CachedSyncmerSelector::select(
  self : CachedSyncmerSelector,
  sequence : String,
) -> Array[Int32] {
  match self.cache.get(sequence) {
    Some(value) => value
    None => {
      let value = self.inner.select(sequence)
      self.cache[sequence] = value
      value
    }
  }
}

///|
pub struct Permutation {
  values : Array[Int32]
}

///|
pub fn Permutation::new(values : Array[Int32]) -> Permutation {
  { values, }
}

///|
pub fn Permutation::len(self : Permutation) -> Int32 {
  self.values.length()
}

///|
pub fn Permutation::apply(self : Permutation, index : Int32) -> Int32 {
  if index < 0 || index >= self.values.length() {
    -1
  } else {
    self.values[index]
  }
}

///|
pub fn Permutation::invert(self : Permutation) -> Permutation {
  let inverse : Array[Int32] = Array::make(self.values.length(), -1)
  for i = 0; i < self.values.length(); i = i + 1 {
    let value = self.values[i]
    if value >= 0 && value < inverse.length() {
      inverse[value] = i
    }
  }
  { values: inverse, }
}

///|
pub fn Permutation::to_array(self : Permutation) -> Array[Int32] {
  self.values
}

///|
pub struct RandomPermutation {
  values : Array[Int32]
}

///|
pub fn RandomPermutation::new(
  size : Int32,
  seed~ : Int32 = 0,
) -> RandomPermutation {
  let values : Array[Int32] = Array(capacity=size)
  for i = 0; i < size; i = i + 1 {
    values.push(i)
  }
  let mut state = seed.to_int64()
  for i = 0; i < size; i = i + 1 {
    state = (state * 1103515245L + 12345L) % 2147483647L
    let j = i + state.to_int() % (size - i)
    let tmp = values[i]
    values[i] = values[j]
    values[j] = tmp
  }
  { values, }
}

///|
pub fn RandomPermutation::len(self : RandomPermutation) -> Int32 {
  self.values.length()
}

///|
pub fn RandomPermutation::apply(
  self : RandomPermutation,
  index : Int32,
) -> Int32 {
  if index < 0 || index >= self.values.length() {
    -1
  } else {
    self.values[index]
  }
}

///|
pub fn RandomPermutation::invert(self : RandomPermutation) -> Permutation {
  Permutation::new(self.values).invert()
}

///|
pub fn RandomPermutation::to_array(self : RandomPermutation) -> Array[Int32] {
  self.values
}
