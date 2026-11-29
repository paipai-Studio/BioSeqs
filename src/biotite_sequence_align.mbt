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
  let n = if seq1.length() < seq2.length() {
    seq1.length()
  } else {
    seq2.length()
  }
  let mut score = 0.0
  let mut first = ""
  let mut second = ""
  for i = 0; i < n; i = i + 1 {
    let a = seq1.unsafe_get(i).unsafe_to_char()
    let b = seq2.unsafe_get(i).unsafe_to_char()
    first = first + a.to_string()
    second = second + b.to_string()
    if a == b {
      score = score + match_score
    } else {
      score = score + mismatch_score
    }
  }
  alignment_with_score(
    [("target", first), ("query", second)],
    "DNA",
    "ungapped alignment",
    score,
  )
}

///|
struct BiotiteStarProfile {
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
pub fn KmerAligner::align(
  self : KmerAligner,
  query : String,
  target_name~ : String = "target",
  query_name~ : String = "query",
) -> Alignment {
  let k = self.k
  if k <= 0 || self.target.length() < k || query.length() < k {
    let fallback = align_optimal(self.target, query)
    return alignment_with_score(
      [
        (target_name, fallback.sequences[0].1),
        (query_name, fallback.sequences[1].1),
      ],
      fallback.alphabet,
      "k-mer alignment fallback",
      fallback.score,
    )
  }
  let counts : Map[Int32, Int32] = Map([])
  let mut best_diagonal = 0
  let mut best_count = 0
  for qpos = 0; qpos + k <= query.length(); qpos = qpos + 1 {
    let kmer = query[qpos:qpos + k].to_owned()
    match self.index.get(kmer) {
      Some(positions) =>
        for tpos in positions {
          let diagonal = tpos - qpos
          let count = counts.get(diagonal).unwrap_or(0) + 1
          counts[diagonal] = count
          if count > best_count {
            best_count = count
            best_diagonal = diagonal
          }
        }
      None => ()
    }
  }
  if best_count == 0 {
    let fallback = align_optimal(self.target, query)
    return alignment_with_score(
      [
        (target_name, fallback.sequences[0].1),
        (query_name, fallback.sequences[1].1),
      ],
      fallback.alphabet,
      "k-mer alignment fallback",
      fallback.score,
    )
  }
  let q_start = if best_diagonal < 0 { -best_diagonal } else { 0 }
  let t_start = q_start + best_diagonal
  let available = if query.length() - q_start < self.target.length() - t_start {
    query.length() - q_start
  } else {
    self.target.length() - t_start
  }
  if available <= 0 {
    let fallback = align_optimal(self.target, query)
    return alignment_with_score(
      [
        (target_name, fallback.sequences[0].1),
        (query_name, fallback.sequences[1].1),
      ],
      fallback.alphabet,
      "k-mer alignment fallback",
      fallback.score,
    )
  }
  let target_window = self.target[t_start:t_start + available].to_owned()
  let query_window = query[q_start:q_start + available].to_owned()
  let pair = align_optimal(target_window, query_window)
  alignment_with_score(
    [(target_name, pair.sequences[0].1), (query_name, pair.sequences[1].1)],
    pair.alphabet,
    "k-mer alignment",
    pair.score + best_count.to_double(),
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
