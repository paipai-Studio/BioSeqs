///|
/// Biotite-style sequence alignment helpers.
///
/// Complements the existing alignment implementation with the small
/// utility API from `biotite.sequence.align` and `biotite.sequence`:
/// identity calculation, CIGAR conversion entry points, and symbol search.

///|
/// Sequence identity between two aligned sequences.
///
/// Columns where both symbols are gaps are ignored. The result is in [0, 1].
pub fn alignment_identity(aligned1 : String, aligned2 : String) -> Double {
  let n = if aligned1.length() < aligned2.length() {
    aligned1.length()
  } else {
    aligned2.length()
  }
  let mut matches = 0
  let mut columns = 0
  for i in 0..<n {
    let a = aligned1.get_char(i)
    let b = aligned2.get_char(i)
    match (a, b) {
      (Some(ca), Some(cb)) => {
        if ca == '-' && cb == '-' {
          continue
        }
        columns = columns + 1
        if ca == cb {
          matches = matches + 1
        }
      }
      _ => ()
    }
  }
  if columns == 0 {
    0.0
  } else {
    matches.to_double() / columns.to_double()
  }
}

///|
/// Pairwise identity matrix for an alignment represented as rows.
/// Row and column order follow the input order.
pub fn alignment_identity_matrix(
  aligned : Array[String],
) -> Array[Array[Double]] {
  let n = aligned.length()
  let result : Array[Array[Double]] = Array(capacity=n)
  for _i in 0..<n {
    let row : Array[Double] = Array::make(n, 0.0)
    result.push(row)
  }
  for i in 0..<n {
    result[i][i] = 1.0
    let start_j = i + 1
    for j in start_j..<n {
      let identity = alignment_identity(aligned[i], aligned[j])
      result[i][j] = identity
      result[j][i] = identity
    }
  }
  result
}

///|
/// All 0-based start positions of `subsequence` in `sequence`, including
/// overlapping occurrences.
pub fn find_subsequence(
  sequence : String,
  subsequence : String,
) -> Array[Int32] {
  let result : Array[Int32] = Array(capacity=0)
  let m = subsequence.length()
  if m == 0 {
    return result
  }
  let n = sequence.length()
  let mut start = 0
  while start + m <= n {
    match sequence[start:].find(subsequence) {
      Some(offset) => {
        let pos = start + offset
        result.push(pos)
        start = pos + 1
      }
      None => break
    }
  }
  result
}

///|
/// All 0-based positions where `sequence` contains `symbol`.
pub fn find_symbol(sequence : String, symbol : Char) -> Array[Int32] {
  let result : Array[Int32] = Array(capacity=0)
  for i in 0..<sequence.length() {
    if sequence.get_char(i) == Some(symbol) {
      result.push(i)
    }
  }
  result
}

///|
/// First 0-based position of `symbol`, or `None`.
pub fn find_symbol_first(sequence : String, symbol : Char) -> Int32? {
  for i in 0..<sequence.length() {
    if sequence.get_char(i) == Some(symbol) {
      return Some(i)
    }
  }
  None
}

///|
/// Last 0-based position of `symbol`, or `None`.
pub fn find_symbol_last(sequence : String, symbol : Char) -> Int32? {
  let mut result : Int32? = None
  for i in 0..<sequence.length() {
    if sequence.get_char(i) == Some(symbol) {
      result = Some(i)
    }
  }
  result
}

///|
/// Reconstruct a gapped alignment from a CIGAR string and ungapped sequences.
pub fn read_alignment_from_cigar(
  cigar : String,
  reference : String,
  query : String,
) -> (String, String) {
  BiotiteCigar::from_string(cigar).to_alignment(reference, query)
}

///|
/// Encode a gapped pairwise alignment as a CIGAR string.
pub fn write_alignment_to_cigar(reference : String, query : String) -> String {
  biotite_alignment_to_cigar(reference, query).to_string()
}
