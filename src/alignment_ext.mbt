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

///|
fn align_ext_max3_state(m : Double, x : Double, y : Double) -> (Double, Int32) {
  if m >= x {
    if m >= y {
      (m, 0)
    } else {
      (y, 2)
    }
  } else if x >= y {
    (x, 1)
  } else {
    (y, 2)
  }
}

///|
/// Optimal alignment with affine gap penalties (Gotoh), in global or local mode.
///
/// A gap of length L costs `gap_open + (L - 1) * gap_extend`.
/// `mode = "global"` runs Needleman-Wunsch affine (default); `mode = "local"`
/// runs Smith-Waterman affine and reports the best matching sub-alignment.
pub fn align_optimal_affine(
  seq1 : String,
  seq2 : String,
  matrix : @data.SubstitutionMatrix,
  gap_open~ : Double = -1.0,
  gap_extend~ : Double = -0.5,
  mode~ : String = "global",
) -> Alignment {
  let n = seq1.length()
  let m = seq2.length()
  let is_local = mode == "local"
  let neg_inf = -1.0e18
  let init = if is_local { 0.0 } else { neg_inf }
  let mm : Array[Array[Double]] = Array(capacity=n + 1)
  let xx : Array[Array[Double]] = Array(capacity=n + 1)
  let yy : Array[Array[Double]] = Array(capacity=n + 1)
  let tm : Array[Array[Int32]] = Array(capacity=n + 1)
  let tx : Array[Array[Int32]] = Array(capacity=n + 1)
  let ty : Array[Array[Int32]] = Array(capacity=n + 1)
  for _i = 0; _i <= n; _i = _i + 1 {
    mm.push(Array::make(m + 1, init))
    xx.push(Array::make(m + 1, init))
    yy.push(Array::make(m + 1, init))
    tm.push(Array::make(m + 1, -1))
    tx.push(Array::make(m + 1, -1))
    ty.push(Array::make(m + 1, -1))
  }
  if !is_local {
    mm[0][0] = 0.0
    for i = 1; i <= n; i = i + 1 {
      xx[i][0] = gap_open + (i - 1).to_double() * gap_extend
      tx[i][0] = if i == 1 { 0 } else { 1 }
    }
    for j = 1; j <= m; j = j + 1 {
      yy[0][j] = gap_open + (j - 1).to_double() * gap_extend
      ty[0][j] = if j == 1 { 0 } else { 2 }
    }
  }
  for i = 1; i <= n; i = i + 1 {
    for j = 1; j <= m; j = j + 1 {
      let s = align_ext_score(
        matrix,
        seq1.unsafe_get(i - 1).to_int(),
        seq2.unsafe_get(j - 1).to_int(),
      )
      let (diag_value, diag_state) = align_ext_max3_state(
        mm[i - 1][j - 1],
        xx[i - 1][j - 1],
        yy[i - 1][j - 1],
      )
      let candidate = diag_value + s
      if is_local && candidate < 0.0 {
        mm[i][j] = 0.0
        tm[i][j] = -1
      } else {
        mm[i][j] = candidate
        tm[i][j] = diag_state
      }
      let x_open = mm[i - 1][j] + gap_open
      let x_extend = xx[i - 1][j] + gap_extend
      if x_open >= x_extend {
        if is_local && x_open < 0.0 {
          xx[i][j] = 0.0
          tx[i][j] = -1
        } else {
          xx[i][j] = x_open
          tx[i][j] = 0
        }
      } else if is_local && x_extend < 0.0 {
        xx[i][j] = 0.0
        tx[i][j] = -1
      } else {
        xx[i][j] = x_extend
        tx[i][j] = 1
      }
      let y_open = mm[i][j - 1] + gap_open
      let y_extend = yy[i][j - 1] + gap_extend
      if y_open >= y_extend {
        if is_local && y_open < 0.0 {
          yy[i][j] = 0.0
          ty[i][j] = -1
        } else {
          yy[i][j] = y_open
          ty[i][j] = 0
        }
      } else if is_local && y_extend < 0.0 {
        yy[i][j] = 0.0
        ty[i][j] = -1
      } else {
        yy[i][j] = y_extend
        ty[i][j] = 2
      }
    }
  }
  let mut best_score = 0.0
  let mut i = 0
  let mut j = 0
  let mut state = 0
  if is_local {
    for a = 0; a <= n; a = a + 1 {
      for b = 0; b <= m; b = b + 1 {
        if mm[a][b] > best_score {
          best_score = mm[a][b]
          i = a
          j = b
          state = 0
        }
        if xx[a][b] > best_score {
          best_score = xx[a][b]
          i = a
          j = b
          state = 1
        }
        if yy[a][b] > best_score {
          best_score = yy[a][b]
          i = a
          j = b
          state = 2
        }
      }
    }
  } else {
    let (score, final_state) = align_ext_max3_state(
      mm[n][m],
      xx[n][m],
      yy[n][m],
    )
    best_score = score
    i = n
    j = m
    state = final_state
  }
  let a_buf = StringBuilder()
  let b_buf = StringBuilder()
  while true {
    if state == 0 {
      if i == 0 || j == 0 {
        break
      }
      a_buf.write_char(seq1.unsafe_get(i - 1).unsafe_to_char())
      b_buf.write_char(seq2.unsafe_get(j - 1).unsafe_to_char())
      let prev = tm[i][j]
      i = i - 1
      j = j - 1
      if prev < 0 {
        break
      }
      state = prev
    } else if state == 1 {
      if i == 0 {
        break
      }
      a_buf.write_char(seq1.unsafe_get(i - 1).unsafe_to_char())
      b_buf.write_char('-')
      let prev = tx[i][j]
      i = i - 1
      if prev < 0 {
        break
      }
      state = prev
    } else {
      if j == 0 {
        break
      }
      a_buf.write_char('-')
      b_buf.write_char(seq2.unsafe_get(j - 1).unsafe_to_char())
      let prev = ty[i][j]
      j = j - 1
      if prev < 0 {
        break
      }
      state = prev
    }
  }
  alignment_with_score(
    [
      ("target", align_ext_reverse(a_buf.to_string())),
      ("query", align_ext_reverse(b_buf.to_string())),
    ],
    if matrix.alphabet.length() > 0 {
      "PROTEIN"
    } else {
      "GENERAL"
    },
    if is_local {
      "local affine alignment (matrix)"
    } else {
      "global affine alignment (matrix)"
    },
    best_score,
  )
}

///|
/// Enumerate every optimal global alignment (Biotite's `align_optimal` with
/// `max_number_of_alignments`): all backtracking paths that tie with the DP
/// optimum are collected, up to `max_alignments` results — there can be
/// exponentially many ties, so the enumeration order is arbitrary
/// ("unordered").
pub fn align_optimal_all(
  seq1 : String,
  seq2 : String,
  matrix : @data.SubstitutionMatrix,
  gap_open~ : Double = -1.0,
  max_alignments~ : Int32 = 100,
) -> Array[Alignment] {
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
      let sc = align_ext_score(
        matrix,
        seq1.unsafe_get(i - 1).to_int(),
        seq2.unsafe_get(j - 1).to_int(),
      )
      let diag = dp[i - 1][j - 1] + sc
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
  // 0 = diagonal, 1 = gap in seq2 (up), 2 = gap in seq1 (left).
  let ops : Array[Int32] = Array(capacity=n + m)
  let results : Array[Alignment] = Array(capacity=0)
  fn build_alignment(ops : Array[Int32]) -> Alignment {
    // ops were recorded walking from (n, m) to (0, 0); replay them reversed
    // from (0, 0) to build the gapped strings.
    let a = StringBuilder()
    let b = StringBuilder()
    let mut i = 0
    let mut j = 0
    let mut k = ops.length()
    while k > 0 {
      let op = ops[k - 1]
      if op == 0 {
        a.write_char(seq1.unsafe_get(i).unsafe_to_char())
        b.write_char(seq2.unsafe_get(j).unsafe_to_char())
        i = i + 1
        j = j + 1
      } else if op == 1 {
        a.write_char(seq1.unsafe_get(i).unsafe_to_char())
        b.write_char('-')
        i = i + 1
      } else {
        a.write_char('-')
        b.write_char(seq2.unsafe_get(j).unsafe_to_char())
        j = j + 1
      }
      k = k - 1
    }
    alignment_with_score(
      [("target", a.to_string()), ("query", b.to_string())],
      if matrix.alphabet.length() > 0 {
        "PROTEIN"
      } else {
        "GENERAL"
      },
      "optimal alignment (matrix, all ties)",
      dp[n][m],
    )
  }
  fn walk(i : Int32, j : Int32) -> Unit {
    if results.length() >= max_alignments {
      return
    }
    if i == 0 && j == 0 {
      results.push(build_alignment(ops))
      return
    }
    if i > 0 && j > 0 {
      let sc = align_ext_score(
        matrix,
        seq1.unsafe_get(i - 1).to_int(),
        seq2.unsafe_get(j - 1).to_int(),
      )
      if align_ext_feq(dp[i][j], dp[i - 1][j - 1] + sc) {
        ops.push(0)
        walk(i - 1, j - 1)
        let _ = ops.pop()
      }
    }
    if results.length() >= max_alignments {
      return
    }
    if i > 0 && align_ext_feq(dp[i][j], dp[i - 1][j] + gap_open) {
      ops.push(1)
      walk(i - 1, j)
      let _ = ops.pop()
    }
    if results.length() >= max_alignments {
      return
    }
    if j > 0 && align_ext_feq(dp[i][j], dp[i][j - 1] + gap_open) {
      ops.push(2)
      walk(i, j - 1)
      let _ = ops.pop()
    }
  }

  walk(n, m)
  results
}
