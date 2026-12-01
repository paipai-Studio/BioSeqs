// ============================================================================
// alignment_ext — Alignment column access, matrix-based rescoring and an
// `align_optimal` variant accepting an arbitrary `SubstitutionMatrix`.
//
// The matrix variant implements Needleman-Wunsch (global) with a linear gap
// penalty; local mode falls back to global. Documented as a simplification.
// ============================================================================

///|
pub fn Alignment::get_column(self : Alignment, index : Int32) -> Array[String] {
  let out : Array[String] = Array(capacity=self.sequences.length())
  for item in self.sequences {
    let seq = item.1
    if index >= 0 && index < seq.length() {
      out.push(seq[index:index + 1].to_owned())
    } else {
      out.push("-")
    }
  }
  out
}

///|
/// Rescore an alignment from its gapped sequences with linear gap penalties.
pub fn alignment_recompute_score(
  align : Alignment,
  match_score~ : Double = 1.0,
  mismatch~ : Double = -1.0,
  gap_open~ : Double = -1.0,
  gap_extend~ : Double = -0.5,
) -> Double {
  if align.sequences.length() < 2 {
    return 0.0
  }
  let a = align.sequences[0].1
  let b = align.sequences[1].1
  let n = if a.length() < b.length() { a.length() } else { b.length() }
  let mut score = 0.0
  let mut in_gap = false
  for i = 0; i < n; i = i + 1 {
    let ca = a.unsafe_get(i).to_int()
    let cb = b.unsafe_get(i).to_int()
    if ca == '-'.to_int() || cb == '-'.to_int() {
      score = score + (if in_gap { gap_extend } else { gap_open })
      in_gap = true
    } else {
      in_gap = false
      score = score + (if ca == cb { match_score } else { mismatch })
    }
  }
  score
}

///|
fn align_ext_char_str(c : Int32) -> String {
  let sb = StringBuilder()
  sb.write_char(c.to_uint16().unsafe_to_char())
  sb.to_string()
}

///|
fn align_ext_reverse(s : String) -> String {
  let sb = StringBuilder()
  let mut i = s.length() - 1
  while i >= 0 {
    sb.write_char(s.unsafe_get(i).unsafe_to_char())
    i = i - 1
  }
  sb.to_string()
}

///|
fn align_ext_score(
  matrix : @data.SubstitutionMatrix,
  a : Int32,
  b : Int32,
) -> Double {
  let row : Map[String, Int32] = matrix.data
    .get(align_ext_char_str(a))
    .unwrap_or(Map([]))
  row.get(align_ext_char_str(b)).unwrap_or(0).to_double()
}

///|
fn align_ext_feq(a : Double, b : Double) -> Bool {
  let d = a - b
  let abs = if d < 0.0 { -d } else { d }
  abs < 0.000000001
}

///|
pub fn align_optimal_matrix(
  seq1 : String,
  seq2 : String,
  matrix : @data.SubstitutionMatrix,
  gap_open~ : Double = -1.0,
) -> Alignment {
  let n = seq1.length()
  let m = seq2.length()
  let dp : Array[Array[Double]] = Array(capacity=n + 1)
  for i = 0; i <= n; i = i + 1 {
    dp.push(Array::make(m + 1, 0.0))
  }
  for i = 1; i <= n; i = i + 1 {
    dp[i][0] = i.to_double() * gap_open
  }
  for j = 1; j <= m; j = j + 1 {
    dp[0][j] = j.to_double() * gap_open
  }
  for i = 1; i <= n; i = i + 1 {
    for j = 1; j <= m; j = j + 1 {
      let s = align_ext_score(
        matrix,
        seq1.unsafe_get(i - 1).to_int(),
        seq2.unsafe_get(j - 1).to_int(),
      )
      let diag = dp[i - 1][j - 1] + s
      let up = dp[i - 1][j] + gap_open
      let left = dp[i][j - 1] + gap_open
      let best = if diag >= up {
        if diag >= left {
          diag
        } else {
          left
        }
      } else if up >= left {
        up
      } else {
        left
      }
      dp[i][j] = best
    }
  }
  let mut i = n
  let mut j = m
  let a = StringBuilder()
  let b = StringBuilder()
  while i > 0 || j > 0 {
    if i > 0 && j > 0 {
      let s = align_ext_score(
        matrix,
        seq1.unsafe_get(i - 1).to_int(),
        seq2.unsafe_get(j - 1).to_int(),
      )
      if align_ext_feq(dp[i][j], dp[i - 1][j - 1] + s) {
        a.write_char(seq1.unsafe_get(i - 1).unsafe_to_char())
        b.write_char(seq2.unsafe_get(j - 1).unsafe_to_char())
        i = i - 1
        j = j - 1
        continue
      }
    }
    if i > 0 && (j == 0 || align_ext_feq(dp[i][j], dp[i - 1][j] + gap_open)) {
      a.write_char(seq1.unsafe_get(i - 1).unsafe_to_char())
      b.write_char('-')
      i = i - 1
    } else {
      a.write_char('-')
      b.write_char(seq2.unsafe_get(j - 1).unsafe_to_char())
      j = j - 1
    }
  }
  alignment_with_score(
    [
      ("target", align_ext_reverse(a.to_string())),
      ("query", align_ext_reverse(b.to_string())),
    ],
    if matrix.alphabet.length() > 0 {
      "PROTEIN"
    } else {
      "GENERAL"
    },
    "optimal alignment (matrix)",
    dp[n][m],
  )
}
