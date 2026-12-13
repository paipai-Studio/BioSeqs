/// alphafold_esm.mbt — AlphaFold / ESMFold predicted-structure integration.
///
/// Extends the `Bio.PDB.alphafold_db` port (alphafold_db.mbt) with the pieces
/// the native Biotite / Biopython ecosystem is missing:
///
/// 1. Model fetchers for the AlphaFold DB file service (PDB / mmCIF text,
///    transferred through an injected `fetch`, fully offline-testable).
/// 2. pLDDT parsing (B-factor column / `B_iso_or_equiv`), the official
///    four-tier confidence classification and color palette, and an
///    AFDB-style per-model summary.
/// 3. PAE (predicted aligned error) parsing from JSON matrices (AlphaFold
///    result JSON / ESMFold `scores` payloads) and from the mmCIF
///    `_ma_qa_metric.local_pairwise_atom_pair` loop (model versions 2-4).
/// 4. ESMFold / ESM Metagenomic Atlas folding API client: POST a sequence,
///    receive PDB text whose B-factor column is the per-residue pLDDT.
/// 5. Confidence-colored SVG rendering: a pLDDT projection plot (CA trace,
///    four official colors + legend) and a PAE heatmap.

// ---------------------------------------------------------------------------
// pLDDT parsing, classification and official palette
// ---------------------------------------------------------------------------

///|
/// Extract the per-residue pLDDT series from a predicted model.
///
/// AlphaFold/ESMFold predictions store the pLDDT in the B-factor column
/// (`B_iso_or_equiv` in mmCIF) and use the same value for every atom of a
/// residue. This walks the CA trace, so the result is one score per residue
/// in model order.
pub fn alphafold_plddt_from_atomarray(array : AtomArray) -> Array[Double] {
  let scores : Array[Double] = []
  for i = 0; i < array.len(); i = i + 1 {
    if array.names[i] == "CA" {
      scores.push(array.b_factors[i])
    }
  }
  scores
}

///|
/// The four AlphaFold DB confidence tiers for a pLDDT score.
///
/// Returns "very high" (>90), "confident" (70-90), "low" (50-70) or
/// "very low" (<50), matching the AFDB colour legend.
pub fn alphafold_plddt_confidence(score : Double) -> String {
  if score > 90.0 {
    "very high"
  } else if score >= 70.0 {
    "confident"
  } else if score >= 50.0 {
    "low"
  } else {
    "very low"
  }
}

///|
/// The official AlphaFold DB palette for a pLDDT score.
///
/// >90 `#0053D6`, 70-90 `#65CBF3`, 50-70 `#FFDB13`, <50 `#FF7D45`.
pub fn alphafold_plddt_color(score : Double) -> String {
  if score > 90.0 {
    "#0053D6"
  } else if score >= 70.0 {
    "#65CBF3"
  } else if score >= 50.0 {
    "#FFDB13"
  } else {
    "#FF7D45"
  }
}

///|
/// AFDB-style confidence summary of a per-residue pLDDT series.
pub struct AlphafoldPlddtSummary {
  /// Number of residues summarized
  n_residues : Int32
  /// Mean pLDDT over all residues
  mean : Double
  /// Residue counts in tier order: very high / confident / low / very low
  counts : Array[Int32]
  /// Percent of residues per tier (same order, values 0-100)
  percents : Array[Double]
}

///|
/// Get per-tier counts (very high / confident / low / very low).
pub fn AlphafoldPlddtSummary::get_counts(
  self : AlphafoldPlddtSummary,
) -> Array[Int32] {
  self.counts
}

///|
/// Get per-tier percentages (very high / confident / low / very low).
pub fn AlphafoldPlddtSummary::get_percents(
  self : AlphafoldPlddtSummary,
) -> Array[Double] {
  self.percents
}

///|
/// AFESM one-decimal formatter ("78.5"). Avoids locale-dependent formatting.
fn afesm_fmt1(x : Double) -> String {
  let scaled = @math.floor(x * 10.0 + 0.5).to_int().to_double() / 10.0
  let mut s = scaled.to_string()
  if s.contains(".") {
    // pad to exactly one decimal digit
    let dot = afesm_last_dot(s)
    let frac = s.length() - dot - 1
    if frac == 0 {
      s = s + ".0"
    } else if frac > 1 {
      s = substring(s, 0, dot + 2)
    }
  } else {
    s = s + ".0"
  }
  s
}

///|
fn afesm_last_dot(s : String) -> Int32 {
  let mut idx = -1
  let mut j = 0
  while j < s.length() {
    if s.unsafe_get(j).unsafe_to_char() == '.' {
      idx = j
    }
    j = j + 1
  }
  idx
}

///|
fn afesm_fmt_pct(x : Double) -> String {
  afesm_fmt1(x) + "%"
}

///|
/// Summarize a per-residue pLDDT series into the four official tiers.
pub fn alphafold_plddt_summarize(
  scores : Array[Double],
) -> AlphafoldPlddtSummary {
  let counts : Array[Int32] = [0, 0, 0, 0]
  let mut total = 0.0
  for s in scores {
    total = total + s
    if s > 90.0 {
      counts[0] = counts[0] + 1
    } else if s >= 70.0 {
      counts[1] = counts[1] + 1
    } else if s >= 50.0 {
      counts[2] = counts[2] + 1
    } else {
      counts[3] = counts[3] + 1
    }
  }
  let n = scores.length().to_double()
  let percents : Array[Double] = []
  for i = 0; i < 4; i = i + 1 {
    percents.push(if n > 0.0 { counts[i].to_double() * 100.0 / n } else { 0.0 })
  }
  {
    n_residues: scores.length(),
    mean: if n > 0.0 {
      total / n
    } else {
      0.0
    },
    counts,
    percents,
  }
}

///|
/// One-line AFDB-style summary text, e.g.
/// `"mean pLDDT 78.5 (12 residues): 50% very high, 25% confident, 17% low, 8% very low"`.
pub fn AlphafoldPlddtSummary::to_text(self : AlphafoldPlddtSummary) -> String {
  let tiers = ["very high", "confident", "low", "very low"]
  let sb = StringBuilder()
  sb.write_string(
    "mean pLDDT " +
    afesm_fmt1(self.mean) +
    " (" +
    self.n_residues.to_string() +
    " residues): ",
  )
  for i = 0; i < 4; i = i + 1 {
    if i > 0 {
      sb.write_string(", ")
    }
    sb.write_string(afesm_fmt_pct(self.percents[i]) + " " + tiers[i])
  }
  sb.to_string()
}

///|
/// 1-based sequence position of the first residue below a pLDDT threshold
/// (default 70 = the "confident" floor). Returns -1 when none. This mirrors
/// the AFDB "flag low-confidence regions" quick scan.
pub fn alphafold_plddt_first_low_residue(
  array : AtomArray,
  threshold~ : Double = 70.0,
) -> Int32 {
  for i = 0; i < array.len(); i = i + 1 {
    if array.names[i] == "CA" && array.b_factors[i] < threshold {
      return array.res_ids[i]
    }
  }
  -1
}

// ---------------------------------------------------------------------------
// PAE (predicted aligned error)
// ---------------------------------------------------------------------------

///|
/// A predicted-aligned-error matrix: `matrix[i][j]` is the expected position
/// error (Angstrom) at residue j if residue i is aligned, in 1-based residue
/// order. `max_predicted_aligned_error` preserves the scalar header when the
/// source carries one (AlphaFold result JSON).
pub struct AlphafoldPae {
  /// Square N x N matrix (N = number of residues)
  matrix : Array[Array[Double]]
  /// N = number of residues
  n_res : Int32
  /// `max_predicted_aligned_error` scalar, when the source provides it
  max_predicted_aligned_error : Double?
}

///|
/// Get the PAE matrix.
pub fn AlphafoldPae::get_matrix(self : AlphafoldPae) -> Array[Array[Double]] {
  self.matrix
}

///|
/// Get the number of residues covered by the matrix.
pub fn AlphafoldPae::get_n_res(self : AlphafoldPae) -> Int32 {
  self.n_res
}

///|
/// Get the `max_predicted_aligned_error` scalar header, if any.
pub fn AlphafoldPae::get_max_predicted_aligned_error(
  self : AlphafoldPae,
) -> Double? {
  self.max_predicted_aligned_error
}

///|
/// Element access with 1-based residue indices (matches AFDB conventions).
pub fn AlphafoldPae::at(
  self : AlphafoldPae,
  residue_i : Int32,
  residue_j : Int32,
) -> Double {
  self.matrix[residue_i - 1][residue_j - 1]
}

///|
/// Per-position worst-case error: `max_j PAE[i][j]` for every residue i —
/// the column of the AFDB "max PAE per position" bar plot.
pub fn alphafold_pae_max_per_position(pae : AlphafoldPae) -> Array[Double] {
  let out : Array[Double] = []
  for i = 0; i < pae.n_res; i = i + 1 {
    let row = pae.matrix[i]
    let mut m = 0.0
    for j = 0; j < row.length(); j = j + 1 {
      if row[j] > m {
        m = row[j]
      }
    }
    out.push(m)
  }
  out
}

///|
/// Largest off-diagonal element of the matrix (also the default heatmap scale).
pub fn alphafold_pae_max_value(pae : AlphafoldPae) -> Double {
  let mut m = 0.0
  for i = 0; i < pae.n_res; i = i + 1 {
    let row = pae.matrix[i]
    for j = 0; j < row.length(); j = j + 1 {
      if row[j] > m {
        m = row[j]
      }
    }
  }
  m
}

// --- JSON matrix parsing ---------------------------------------------------

///|
fn afesm_skip_ws(s : String, i : Int32) -> Int32 {
  let mut j = i
  while j < s.length() {
    let c = s.unsafe_get(j).to_int()
    if c != 32 && c != 9 && c != 10 && c != 13 {
      break
    }
    j = j + 1
  }
  j
}

///|
/// Parse a JSON string starting at the opening quote. Returns (text, next).
fn afesm_parse_json_string(
  s : String,
  i : Int32,
) -> (String, Int32) raise AlphafoldError {
  let buf = StringBuilder()
  let mut j = i + 1
  while j < s.length() {
    let c = s.unsafe_get(j).to_int()
    if c == 34 {
      return (buf.to_string(), j + 1)
    }
    if c == 92 {
      let e = s.unsafe_get(j + 1).to_int()
      if e == 117 {
        let mut code = 0
        for k = 0; k < 4; k = k + 1 {
          let d = s.unsafe_get(j + 2 + k).to_int()
          let v = if d >= 48 && d <= 57 {
            d - 48
          } else if d >= 97 && d <= 102 {
            d - 97 + 10
          } else if d >= 65 && d <= 70 {
            d - 65 + 10
          } else {
            af_fail("Invalid \\u escape in PAE JSON")
          }
          code = code * 16 + v
        }
        buf.write_char(code.unsafe_to_char())
        j = j + 6
        continue
      }
      if e == 110 {
        buf.write_char('\n')
      } else if e == 116 {
        buf.write_char('\t')
      } else if e == 114 {
        buf.write_char('\r')
      } else {
        buf.write_char(s.unsafe_get(j + 1).unsafe_to_char())
      }
      j = j + 2
      continue
    }
    buf.write_char(s.unsafe_get(j).unsafe_to_char())
    j = j + 1
  }
  af_fail("Unterminated JSON string in PAE payload")
}

///|
/// Parse a JSON number starting at index i. Returns (value, next).
fn afesm_parse_json_number(
  s : String,
  i : Int32,
) -> (Double, Int32) raise AlphafoldError {
  let mut j = i
  while j < s.length() {
    let c = s.unsafe_get(j).to_int()
    if (c >= 48 && c <= 57) ||
      c == 43 ||
      c == 45 ||
      c == 46 ||
      c == 101 ||
      c == 69 {
      j = j + 1
      continue
    }
    break
  }
  if j == i {
    af_fail("Expected a number in PAE JSON")
  }
  match parse_double(s[i:j].to_owned()) {
    Some(v) => (v, j)
    None => af_fail("Malformed number in PAE JSON: " + s[i:j].to_owned())
  }
}

///|
/// Parse a JSON matrix `[[...],[...]]` starting at the outer '['.
fn afesm_parse_json_matrix(
  s : String,
  i : Int32,
) -> (Array[Array[Double]], Int32) raise AlphafoldError {
  let matrix : Array[Array[Double]] = []
  let mut j = afesm_skip_ws(s, i + 1)
  if s.unsafe_get(j).to_int() == 93 {
    return (matrix, j + 1)
  }
  while j < s.length() {
    if s.unsafe_get(j).to_int() != 91 {
      af_fail("Expected a row '[' in PAE matrix")
    }
    let row : Array[Double] = []
    let mut k = afesm_skip_ws(s, j + 1)
    if s.unsafe_get(k).to_int() == 93 {
      matrix.push(row)
      j = afesm_skip_ws(s, k + 1)
    } else {
      while k < s.length() {
        let (v, k2) = afesm_parse_json_number(s, k)
        row.push(v)
        let k3 = afesm_skip_ws(s, k2)
        let d = s.unsafe_get(k3).to_int()
        if d == 44 {
          k = afesm_skip_ws(s, k3 + 1)
        } else if d == 93 {
          matrix.push(row)
          j = afesm_skip_ws(s, k3 + 1)
          break
        } else {
          af_fail("Malformed PAE matrix row: expected ',' or ']'")
        }
      }
    }
    let d = s.unsafe_get(j).to_int()
    if d == 44 {
      j = afesm_skip_ws(s, j + 1)
    } else if d == 93 {
      return (matrix, j + 1)
    } else {
      af_fail("Malformed PAE matrix: expected ',' or ']'")
    }
  }
  af_fail("Unterminated PAE matrix")
}

///|
/// Skip any balanced JSON value (object/array/string/scalar). Returns next
/// index after the value.
fn afesm_skip_json_value(s : String, i : Int32) -> Int32 raise AlphafoldError {
  let c = s.unsafe_get(i).to_int()
  if c == 34 {
    let (_, j) = afesm_parse_json_string(s, i)
    return j
  }
  if c == 91 || c == 123 {
    let open = c
    let close = if c == 91 { 93 } else { 125 }
    let mut depth = 0
    let mut j = i
    while j < s.length() {
      let d = s.unsafe_get(j).to_int()
      if d == 34 {
        let (_, j2) = afesm_parse_json_string(s, j)
        j = j2
        continue
      }
      if d == open {
        depth = depth + 1
      } else if d == close {
        depth = depth - 1
        if depth == 0 {
          return j + 1
        }
      }
      j = j + 1
    }
    af_fail("Unterminated JSON value in PAE payload")
  }
  // scalar
  let mut j = i
  while j < s.length() {
    let d = s.unsafe_get(j).to_int()
    if d == 44 || d == 125 || d == 93 {
      break
    }
    j = j + 1
  }
  j
}

///|
fn afesm_pae_from_matrix(
  matrix : Array[Array[Double]],
) -> AlphafoldPae raise AlphafoldError {
  let n = matrix.length()
  if n == 0 {
    af_fail("Empty PAE matrix")
  }
  for i = 0; i < n; i = i + 1 {
    if matrix[i].length() != n {
      af_fail("PAE matrix is not square: row " + i.to_string())
    }
  }
  { matrix, n_res: n, max_predicted_aligned_error: None, }
}

///|
/// Parse an AlphaFold / ESMFold PAE JSON payload.
///
/// Accepted shapes (all produced by real prediction pipelines):
/// - bare matrix: `[[0.5, 1.2, ...], ...]`
/// - AlphaFold result JSON: `{"predicted_aligned_error": [[...]], "max_predicted_aligned_error": 31.75, ...}`
/// - ESMFold scores JSON: `{"pae": [[...]], ...}`
/// - AFDB errors JSON: `{"pae_matrix": [[...]], ...}`
///
/// Unrecognized sibling keys are skipped.
pub fn alphafold_parse_pae_json(
  json : String,
) -> AlphafoldPae raise AlphafoldError {
  // 截断防护: 追加 8 个 ']' 哨兵 (覆盖 \u 转义的 5 字符前视窗口), 所有
  // skip_ws/子解析返回的越界索引读到的都是非结构终止符 → 走受控 af_fail
  // 而非数组越界 panic; 哨兵被消费 (next > 原长度) 即判定输入截断.
  let orig_len = json.length()
  let s = json + "]]]]]]]]"
  let i = afesm_skip_ws(s, 0)
  if i >= orig_len {
    af_fail("Empty PAE JSON payload")
  }
  let c = s.unsafe_get(i).to_int()
  if c == 91 {
    let (matrix, next) = afesm_parse_json_matrix(s, i)
    if next > orig_len {
      af_fail("Truncated PAE JSON payload")
    }
    return afesm_pae_from_matrix(matrix)
  }
  if c != 123 {
    af_fail("Expected '[' or '{' in PAE JSON payload")
  }
  let mut j = afesm_skip_ws(s, i + 1)
  let mut matrix : Array[Array[Double]]? = None
  let mut max_err : Double? = None
  if s.unsafe_get(j).to_int() == 125 {
    af_fail("PAE JSON object carries no error matrix")
  }
  while j < s.length() {
    if s.unsafe_get(j).to_int() != 34 {
      af_fail("Malformed PAE JSON object: expected a key string")
    }
    let (key, k1) = afesm_parse_json_string(s, j)
    let k2 = afesm_skip_ws(s, k1)
    if s.unsafe_get(k2).to_int() != 58 {
      af_fail("Malformed PAE JSON object: expected ':'")
    }
    let k3 = afesm_skip_ws(s, k2 + 1)
    if key == "predicted_aligned_error" || key == "pae" || key == "pae_matrix" {
      if s.unsafe_get(k3).to_int() != 91 {
        af_fail("Key '" + key + "' is not an array")
      }
      let (m, next) = afesm_parse_json_matrix(s, k3)
      if next > orig_len {
        af_fail("Truncated PAE JSON payload")
      }
      matrix = Some(m)
      j = afesm_skip_ws(s, afesm_skip_json_value(s, k3))
    } else if key == "max_predicted_aligned_error" {
      let (v, _) = afesm_parse_json_number(s, k3)
      max_err = Some(v)
      j = afesm_skip_ws(s, afesm_skip_json_value(s, k3))
    } else {
      j = afesm_skip_ws(s, afesm_skip_json_value(s, k3))
    }
    if j > orig_len {
      af_fail("Truncated PAE JSON payload")
    }
    let d = s.unsafe_get(j).to_int()
    if d == 44 {
      j = afesm_skip_ws(s, j + 1)
      if j > orig_len {
        af_fail("Truncated PAE JSON payload")
      }
    } else if d == 125 {
      break
    } else {
      af_fail("Malformed PAE JSON object: expected ',' or '}'")
    }
  }
  match matrix {
    Some(m) => {
      let pae = afesm_pae_from_matrix(m)
      {
        matrix: pae.matrix,
        n_res: pae.n_res,
        max_predicted_aligned_error: max_err,
      }
    }
    None => af_fail("PAE JSON object carries no error matrix")
  }
}

// --- mmCIF PAE parsing ------------------------------------------------------

///|
/// Build a PAE matrix from `(seq_id_1, seq_id_2, value)` triples.
fn afesm_pae_from_triples(
  triples : Array[(Int32, Int32, Double)],
) -> AlphafoldPae raise AlphafoldError {
  if triples.length() == 0 {
    af_fail("No PAE entries in mmCIF _ma_qa_metric loop")
  }
  let mut n = 0
  for t in triples {
    let (i, j, _) = t
    if i > n {
      n = i
    }
    if j > n {
      n = j
    }
  }
  if n == 0 {
    af_fail("No valid PAE seq_ids in mmCIF _ma_qa_metric loop")
  }
  if n > 10000 {
    af_fail("Implausible PAE matrix size: \{n} (teaching-level cap)")
  }
  let matrix : Array[Array[Double]] = []
  for _i = 0; _i < n; _i = _i + 1 {
    let row : Array[Double] = []
    for _j = 0; _j < n; _j = _j + 1 {
      row.push(0.0)
    }
    matrix.push(row)
  }
  for t in triples {
    let (i, j, v) = t
    if i >= 1 && i <= n && j >= 1 && j <= n {
      matrix[i - 1][j - 1] = v
    }
  }
  { matrix, n_res: n, max_predicted_aligned_error: None, }
}

///|
/// Parse the PAE matrix from an mmCIF data block whose `_ma_qa_metric`
/// loop exposes `...local_pairwise_atom_pair.poly_seq_id_1/2` and `value`
/// columns (AlphaFold model versions 2-4). Intended for blocks in which the
/// PAE loop is the committed `ma_qa_metric` category.
pub fn alphafold_parse_pae_from_mmcif(
  block : MmcifDataBlock,
) -> AlphafoldPae raise AlphafoldError {
  let rows = block.get_category_rows("ma_qa_metric")
  let mut i1 = -1
  let mut i2 = -1
  let mut iv = -1
  let triples : Array[(Int32, Int32, Double)] = []
  for row in rows {
    if row.length() == 0 {
      continue
    }
    // Header rows are stored verbatim by the shared mmCIF parser (with or
    // without the leading underscore); use them to locate the columns.
    let mut is_header = false
    for cell in row {
      if cell.contains("poly_seq_id_1") {
        is_header = true
      }
    }
    if is_header {
      for h = 0; h < row.length(); h = h + 1 {
        let name = row[h]
        if name.contains("poly_seq_id_1") {
          i1 = h
        } else if name.contains("poly_seq_id_2") {
          i2 = h
        } else if name.contains("value") {
          iv = h
        }
      }
      continue
    }
    if i1 >= 0 &&
      i2 >= 0 &&
      iv >= 0 &&
      row.length() > i1 &&
      row.length() > i2 &&
      row.length() > iv {
      let a = parse_int(row[i1])
      let b = parse_int(row[i2])
      let v = match parse_double(row[iv]) {
        Some(x) => x
        None => 0.0
      }
      triples.push((a, b, v))
    }
  }
  afesm_pae_from_triples(triples)
}

///|
/// Parse the PAE matrix directly from AlphaFold mmCIF text.
///
/// Uses a dedicated scanner for `_ma_qa_metric.local_pairwise_atom_pair`
/// loops because AlphaFold mmCIF files contain several `_ma_qa_metric`
/// loops (the metric table and the pair loop) sharing one category name.
pub fn alphafold_parse_pae_mmcif_text(
  text : String,
) -> AlphafoldPae raise AlphafoldError {
  let lines = split_by_char(text, '\n'.to_int())
  let mut i = 0
  while i < lines.length() {
    let line = trim(lines[i])
    if starts_with(line, 0, "loop_") {
      // collect the header lines of this loop
      let headers : Array[String] = []
      let mut j = i + 1
      while j < lines.length() {
        let h = trim(lines[j])
        if h.length() == 0 {
          j = j + 1
          continue
        }
        if h.unsafe_get(0).unsafe_to_char() == '_' {
          headers.push(h)
          j = j + 1
          continue
        }
        break
      }
      let mut i1 = -1
      let mut i2 = -1
      let mut iv = -1
      for h = 0; h < headers.length(); h = h + 1 {
        let name = headers[h]
        if name.contains("local_pairwise_atom_pair.poly_seq_id_1") {
          i1 = h
        } else if name.contains("local_pairwise_atom_pair.poly_seq_id_2") {
          i2 = h
        } else if name.contains("local_pairwise_atom_pair.value") {
          iv = h
        }
      }
      if i1 >= 0 && i2 >= 0 && iv >= 0 {
        // stream value lines into header-sized rows
        let triples : Array[(Int32, Int32, Double)] = []
        let tokens : Array[String] = []
        let mut k = j
        while k < lines.length() {
          let l = trim(lines[k])
          if l.length() == 0 {
            k = k + 1
            continue
          }
          let c = l.unsafe_get(0).unsafe_to_char()
          if c == '_' || starts_with(l, 0, "loop_") || c == '#' {
            break
          }
          for tok in split_by_char(l, ' '.to_int()) {
            let t = trim(tok)
            if t.length() > 0 {
              tokens.push(t)
            }
          }
          while tokens.length() >= headers.length() {
            let row : Array[String] = []
            for x = 0; x < headers.length(); x = x + 1 {
              row.push(tokens[x])
            }
            let rest : Array[String] = []
            for x = headers.length(); x < tokens.length(); x = x + 1 {
              rest.push(tokens[x])
            }
            tokens.clear()
            for t in rest {
              tokens.push(t)
            }
            let a = parse_int(row[i1])
            let b = parse_int(row[i2])
            let v = match parse_double(row[iv]) {
              Some(x) => x
              None => 0.0
            }
            triples.push((a, b, v))
          }
          k = k + 1
        }
        let pae = afesm_pae_from_triples(triples)
        return pae
      }
      // not a PAE loop: continue scanning after it
      i = j
      continue
    }
    i = i + 1
  }
  af_fail("No PAE loop (_ma_qa_metric.local_pairwise_atom_pair) in mmCIF")
}

// ---------------------------------------------------------------------------
// Model fetchers (injected fetch) and parsers
// ---------------------------------------------------------------------------

///|
/// A parsed predicted model: structure, per-residue pLDDT and optional PAE.
pub struct AlphafoldModel {
  /// Residues and coordinates (B-factor column carries the pLDDT)
  atom_array : AtomArray
  /// Per-residue pLDDT in model order (CA trace)
  plddt : Array[Double]
  /// Model title (mmCIF `_struct.title` / PDB TITLE lines), "" when absent
  title : String
  /// PAE matrix (AlphaFold mmCIF only; absent in PDB and ESMFold output)
  pae : AlphafoldPae?
}

///|
/// Get the parsed structure.
pub fn AlphafoldModel::get_atom_array(self : AlphafoldModel) -> AtomArray {
  self.atom_array
}

///|
/// Get the per-residue pLDDT series.
pub fn AlphafoldModel::get_plddt(self : AlphafoldModel) -> Array[Double] {
  self.plddt
}

///|
/// Get the model title.
pub fn AlphafoldModel::get_title(self : AlphafoldModel) -> String {
  self.title
}

///|
/// Get the PAE matrix, when the source carried one.
pub fn AlphafoldModel::get_pae(self : AlphafoldModel) -> AlphafoldPae? {
  self.pae
}

///|
/// AFDB model-file URL for the PDB export,
/// `https://alphafold.ebi.ac.uk/files/AF-{accession}-F{fragment}-model_v{version}.pdb`.
pub fn alphafold_model_pdb_url(
  accession : String,
  version~ : Int32,
  fragment~ : Int32 = 1,
) -> String {
  "https://alphafold.ebi.ac.uk/files/AF-" +
  accession +
  "-F" +
  fragment.to_string() +
  "-model_v" +
  version.to_string() +
  ".pdb"
}

///|
/// AFDB model-file URL for the mmCIF export, same layout with `.cif`.
pub fn alphafold_model_cif_url(
  accession : String,
  version~ : Int32,
  fragment~ : Int32 = 1,
) -> String {
  "https://alphafold.ebi.ac.uk/files/AF-" +
  accession +
  "-F" +
  fragment.to_string() +
  "-model_v" +
  version.to_string() +
  ".cif"
}

///|
/// Fetch the PDB export of a prediction through the injected transport.
pub fn alphafold_fetch_model(
  fetch~ : (String, String?) -> String raise AlphafoldError,
  prediction~ : AlphafoldPrediction,
) -> String raise AlphafoldError {
  if prediction.pdb_url.length() == 0 {
    af_fail("Prediction carries no pdbUrl")
  }
  fetch(prediction.pdb_url, None)
}

///|
/// Fetch the mmCIF export of a prediction through the injected transport.
pub fn alphafold_fetch_model_cif(
  fetch~ : (String, String?) -> String raise AlphafoldError,
  prediction~ : AlphafoldPrediction,
) -> String raise AlphafoldError {
  if prediction.cif_url.length() == 0 {
    af_fail("Prediction carries no cifUrl")
  }
  fetch(prediction.cif_url, None)
}

///|
/// Concatenate the PDB `TITLE` lines into the model title.
fn afesm_pdb_title(text : String) -> String {
  let lines = split_by_char(text, '\n'.to_int())
  let sb = StringBuilder()
  for line in lines {
    if starts_with(line, 0, "TITLE") {
      let rest = if line.length() > 6 { line[6:].to_owned() } else { "" }
      let piece = trim(rest)
      if piece.length() > 0 {
        if sb.to_string().length() > 0 {
          sb.write_string(" ")
        }
        sb.write_string(piece)
      }
    }
  }
  sb.to_string()
}

///|
/// Build the model record shared by the PDB/mmCIF parsers.
fn afesm_model_from_atoms(
  atoms : Array[Atom],
  title : String,
) -> AlphafoldModel raise AlphafoldError {
  if atoms.length() == 0 {
    af_fail("Prediction model carries no atoms")
  }
  let array = AtomArray::from_atoms(atoms)
  let plddt = alphafold_plddt_from_atomarray(array)
  if plddt.length() == 0 {
    af_fail("Prediction model carries no CA trace")
  }
  { atom_array: array, plddt, title, pae: None, }
}

///|
/// Parse an AlphaFold / ESMFold predicted model from PDB text.
///
/// The B-factor column of prediction PDB files is the per-residue pLDDT.
pub fn alphafold_parse_model_pdb(
  text : String,
) -> AlphafoldModel raise AlphafoldError {
  let st = parse_pdb(text)
  let models = st.get_models()
  if models.length() == 0 {
    af_fail("PDB text carries no MODEL")
  }
  let atoms = models[0].get_atoms()
  afesm_model_from_atoms(atoms, afesm_pdb_title(text))
}

///|
/// Strip matched surrounding quotes from an mmCIF scalar value.
fn afesm_strip_quotes(s : String) -> String {
  if s.length() >= 2 {
    let first = s.unsafe_get(0).unsafe_to_char()
    let last = s.unsafe_get(s.length() - 1).unsafe_to_char()
    if (first == '\'' && last == '\'') || (first == '"' && last == '"') {
      return s[1:s.length() - 1].to_owned()
    }
  }
  s
}

///|
/// Parse an AlphaFold predicted model from mmCIF text.
///
/// Reads the `_atom_site` loop (pLDDT in `B_iso_or_equiv`) plus the
/// `_ma_qa_metric.local_pairwise_atom_pair` PAE matrix when present.
pub fn alphafold_parse_model_cif(
  text : String,
) -> AlphafoldModel raise AlphafoldError {
  let block = parse_mmcif(text)
  let atoms = block.to_atoms()
  let model = afesm_model_from_atoms(atoms, "")
  // struct.title (non-loop category: rows of [attr, value])
  let mut title = ""
  let struct_rows = block.get_category_rows("struct")
  for row in struct_rows {
    if row.length() >= 2 && row[0] == "struct.title" {
      title = afesm_strip_quotes(row[1])
    }
  }
  let mut result = {
    atom_array: model.atom_array,
    plddt: model.plddt,
    title,
    pae: None,
  }
  match (Some(alphafold_parse_pae_mmcif_text(text)) catch { _ => None }) {
    Some(pae) =>
      result = {
        atom_array: model.atom_array,
        plddt: model.plddt,
        title,
        pae: Some(pae),
      }
    None => ()
  }
  result
}

// ---------------------------------------------------------------------------
// ESMFold / ESM Metagenomic Atlas folding API
// ---------------------------------------------------------------------------

///|
/// Endpoint of the ESM Metagenomic Atlas folding API
/// (`POST {sequence as FASTA}` -> PDB text with pLDDT B-factors).
pub fn esmfold_fold_url() -> String {
  "https://api.esmatlas.com/foldSequence/v1/pdb/"
}

///|
/// Fold a protein sequence with the ESMFold API and return the predicted
/// model as PDB text. The transfer is injected (`fetch(url, Some(body))`),
/// so callers can point at any compatible endpoint via `endpoint~` and the
/// flow is fully offline-testable.
///
/// Atlas accepts up to 400 residues; uppercase letters only.
pub fn esmfold_fold(
  fetch~ : (String, String?) -> String raise AlphafoldError,
  sequence~ : String,
  endpoint~ : String = esmfold_fold_url(),
) -> String raise AlphafoldError {
  let seq = trim(sequence)
  if seq.length() == 0 {
    af_fail("Empty sequence")
  }
  if seq.length() > 400 {
    af_fail("Sequence exceeds the 400-residue Atlas limit")
  }
  for i = 0; i < seq.length(); i = i + 1 {
    let c = seq.unsafe_get(i).to_int()
    if c < 65 || c > 90 {
      af_fail("Sequence must be uppercase amino-acid letters")
    }
  }
  let body = ">seq\n" + seq + "\n"
  fetch(endpoint, Some(body))
}

///|
/// Parse an ESMFold prediction (PDB text, pLDDT in the B-factor column).
pub fn esmfold_parse_model(
  text : String,
) -> AlphafoldModel raise AlphafoldError {
  alphafold_parse_model_pdb(text)
}

// ---------------------------------------------------------------------------
// Confidence-colored SVG rendering
// ---------------------------------------------------------------------------

///|
fn afesm_svg_open(width : Int32, height : Int32) -> String {
  "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" +
  width.to_string() +
  "\" height=\"" +
  height.to_string() +
  "\">\n"
}

///|
fn afesm_clamp01(t : Double) -> Double {
  if t < 0.0 {
    0.0
  } else if t > 1.0 {
    1.0
  } else {
    t
  }
}

///|
fn afesm_lerp_channel(a : Int32, b : Int32, t : Double) -> Int32 {
  let v = a.to_double() + (b.to_double() - a.to_double()) * t
  let vi = @math.floor(v + 0.5).to_int()
  if vi < 0 {
    0
  } else if vi > 255 {
    255
  } else {
    vi
  }
}

///|
/// PAE heatmap ramp, AFDB-like blue (low error) -> white -> yellow (high).
fn afesm_pae_color(t : Double) -> String {
  let u = afesm_clamp01(t)
  let (r, g, b) = if u <= 0.5 {
    let w = u * 2.0
    (
      afesm_lerp_channel(49, 247, w),
      afesm_lerp_channel(54, 247, w),
      afesm_lerp_channel(149, 247, w),
    )
  } else {
    let w = (u - 0.5) * 2.0
    (
      afesm_lerp_channel(247, 254, w),
      afesm_lerp_channel(247, 224, w),
      afesm_lerp_channel(247, 144, w),
    )
  }
  "rgb(" + r.to_string() + "," + g.to_string() + "," + b.to_string() + ")"
}

///|
/// Render the pLDDT confidence coloring of a predicted model as SVG.
///
/// Projects the CA trace into the x/y plane and colors each residue with the
/// official four-tier palette (deep blue very high -> orange very low); a
/// legend block reports the tier percentages. This is a schematic projection
/// (2D), not a 3D renderer.
pub fn alphafold_plot_plddt(
  model : AlphafoldModel,
  width~ : Int32 = 420,
  height~ : Int32 = 420,
) -> String {
  let array = model.atom_array
  let sb = StringBuilder()
  sb.write_string(afesm_svg_open(width, height))
  // collect CA atoms
  let idx : Array[Int32] = []
  for i = 0; i < array.len(); i = i + 1 {
    if array.names[i] == "CA" {
      idx.push(i)
    }
  }
  if idx.length() == 0 {
    sb.write_string("</svg>\n")
    return sb.to_string()
  }
  let mut min_x = array.coords[idx[0]].x
  let mut max_x = min_x
  let mut min_y = array.coords[idx[0]].y
  let mut max_y = min_y
  for i in idx {
    let c = array.coords[i]
    if c.x < min_x {
      min_x = c.x
    }
    if c.x > max_x {
      max_x = c.x
    }
    if c.y < min_y {
      min_y = c.y
    }
    if c.y > max_y {
      max_y = c.y
    }
  }
  let span_x = max_x - min_x
  let span_y = max_y - min_y
  let sx = if span_x > 0.0 { (width.to_double() - 60.0) / span_x } else { 1.0 }
  let sy = if span_y > 0.0 { (height.to_double() - 20.0) / span_y } else { 1.0 }
  for i in idx {
    let c = array.coords[i]
    let cx = 20.0 + (c.x - min_x) * sx
    let cy = 20.0 + (c.y - min_y) * sy
    let score = array.b_factors[i]
    sb.write_string(
      "<circle cx=\"" +
      cx.to_string() +
      "\" cy=\"" +
      cy.to_string() +
      "\" r=\"3\" fill=\"" +
      alphafold_plddt_color(score) +
      "\"><title>" +
      array.res_names[i] +
      " " +
      array.res_ids[i].to_string() +
      " pLDDT " +
      afesm_fmt1(score) +
      "</title></circle>\n",
    )
  }
  // legend: tier swatches with percentages
  let summary = alphafold_plddt_summarize(model.plddt)
  let tiers : Array[(String, String)] = [
    ("very high", "#0053D6"),
    ("confident", "#65CBF3"),
    ("low", "#FFDB13"),
    ("very low", "#FF7D45"),
  ]
  let legend_top = height.to_double() - 90.0
  sb.write_string("<rect x=\"10\" y=\"")
  sb.write_string(legend_top.to_string())
  sb.write_string(
    "\" width=\"130\" height=\"80\" fill=\"white\" stroke=\"#888\"/>\n",
  )
  for i = 0; i < 4; i = i + 1 {
    let (label, color) = tiers[i]
    let y = legend_top + 14.0 + i.to_double() * 18.0
    sb.write_string(
      "<rect x=\"16\" y=\"" +
      y.to_string() +
      "\" width=\"12\" height=\"12\" fill=\"" +
      color +
      "\"/>\n<text x=\"34\" y=\"" +
      (y + 10.0).to_string() +
      "\" font-size=\"10\">" +
      label +
      " " +
      afesm_fmt_pct(summary.percents[i]) +
      "</text>\n",
    )
  }
  sb.write_string("</svg>\n")
  sb.to_string()
}

///|
/// Render the PAE matrix as an SVG heatmap (upper triangle shown full-matrix
/// style: every cell painted). Scale is `max_value~` when given, otherwise
/// the matrix maximum. Low error = deep blue, high error = pale yellow,
/// mirroring the AFDB PAE plot ramp.
pub fn alphafold_plot_pae(
  pae : AlphafoldPae,
  width~ : Int32 = 320,
  height~ : Int32 = 320,
  max_value~ : Double = 0.0,
) -> String {
  let sb = StringBuilder()
  sb.write_string(afesm_svg_open(width, height))
  let n = pae.n_res
  if n == 0 {
    sb.write_string("</svg>\n")
    return sb.to_string()
  }
  let scale = if max_value > 0.0 {
    max_value
  } else {
    alphafold_pae_max_value(pae)
  }
  // 热图区预留右侧色标带 (此前恒定重叠 4px)
  let cell_x = (width.to_double() - 34.0) / n.to_double()
  let cell_y = (height.to_double() - 20.0) / n.to_double()
  for i = 0; i < n; i = i + 1 {
    let row = pae.matrix[i]
    for j = 0; j < n; j = j + 1 {
      let t = if scale > 0.0 { row[j] / scale } else { 0.0 }
      let x = 10.0 + j.to_double() * cell_x
      let y = 10.0 + i.to_double() * cell_y
      sb.write_string(
        "<rect x=\"" +
        x.to_string() +
        "\" y=\"" +
        y.to_string() +
        "\" width=\"" +
        cell_x.to_string() +
        "\" height=\"" +
        cell_y.to_string() +
        "\" fill=\"" +
        afesm_pae_color(t) +
        "\"/>\n",
      )
    }
  }
  // colorbar ramp
  let bar_x = width.to_double() - 14.0
  for k = 0; k < 24; k = k + 1 {
    let t = 1.0 - k.to_double() / 23.0
    let y = 10.0 + k.to_double() * ((height.to_double() - 20.0) / 24.0)
    sb.write_string(
      "<rect x=\"" +
      bar_x.to_string() +
      "\" y=\"" +
      y.to_string() +
      "\" width=\"10\" height=\"" +
      ((height.to_double() - 20.0) / 24.0).to_string() +
      "\" fill=\"" +
      afesm_pae_color(t) +
      "\"/>\n",
    )
  }
  sb.write_string("</svg>\n")
  sb.to_string()
}

///|
/// Minimal AlphaFold PDB text fixture for tests and demos (5 residues).
pub fn alphafold_sample_model_pdb() -> String {
  "TITLE     ALPHA TRIO PHOSPHATASE\n" +
  "ATOM      1  N   MET A   1       0.000   0.000   0.000  1.00 95.50           N\n" +
  "ATOM      2  CA  MET A   1       1.500   0.000   0.000  1.00 95.50           C\n" +
  "ATOM      3  N   ALA A   2       3.000   1.000   0.000  1.00 88.10           N\n" +
  "ATOM      4  CA  ALA A   2       4.500   1.000   0.000  1.00 88.10           C\n" +
  "ATOM      5  N   GLY A   3       6.000   2.000   0.000  1.00 65.30           N\n" +
  "ATOM      6  CA  GLY A   3       7.500   2.000   0.000  1.00 65.30           C\n" +
  "ATOM      7  N   ASP A   4       9.000   3.000   0.000  1.00 42.70           N\n" +
  "ATOM      8  CA  ASP A   4      10.500   3.000   0.000  1.00 42.70           C\n" +
  "ATOM      9  N   LYS A   5      12.000   4.000   0.000  1.00 31.20           N\n" +
  "ATOM     10  CA  LYS A   5      13.500   4.000   0.000  1.00 31.20           C\n" +
  "END"
}

///|
/// Minimal AlphaFold mmCIF text fixture (5 residues + PAE loop).
pub fn alphafold_sample_model_cif() -> String {
  "data_AF-F1\n" +
  "#\n" +
  "_struct.title 'Alpha Trio Phosphatase'\n" +
  "#\n" +
  "loop_\n" +
  "_atom_site.group_PDB\n" +
  "_atom_site.label_atom_id\n" +
  "_atom_site.label_comp_id\n" +
  "_atom_site.label_asym_id\n" +
  "_atom_site.label_seq_id\n" +
  "_atom_site.Cartn_x\n" +
  "_atom_site.Cartn_y\n" +
  "_atom_site.Cartn_z\n" +
  "_atom_site.occupancy\n" +
  "_atom_site.B_iso_or_equiv\n" +
  "_atom_site.type_symbol\n" +
  "ATOM N MET A 1 0.000 0.000 0.000 1.00 95.50 N\n" +
  "ATOM CA MET A 1 1.500 0.000 0.000 1.00 95.50 C\n" +
  "ATOM N ALA A 2 3.000 1.000 0.000 1.00 88.10 N\n" +
  "ATOM CA ALA A 2 4.500 1.000 0.000 1.00 88.10 C\n" +
  "ATOM N GLY A 3 6.000 2.000 0.000 1.00 65.30 N\n" +
  "ATOM CA GLY A 3 7.500 2.000 0.000 1.00 65.30 C\n" +
  "ATOM N ASP A 4 9.000 3.000 0.000 1.00 42.70 N\n" +
  "ATOM CA ASP A 4 10.500 3.000 0.000 1.00 42.70 C\n" +
  "ATOM N LYS A 5 12.000 4.000 0.000 1.00 31.20 N\n" +
  "ATOM CA LYS A 5 13.500 4.000 0.000 1.00 31.20 C\n" +
  "#\n" +
  "loop_\n" +
  "_ma_qa_metric.local_pairwise_atom_pair.mm_qa_metric_id\n" +
  "_ma_qa_metric.local_pairwise_atom_pair.poly_seq_id_1\n" +
  "_ma_qa_metric.local_pairwise_atom_pair.poly_seq_id_2\n" +
  "_ma_qa_metric.local_pairwise_atom_pair.value\n" +
  "1 1 1 0.49\n" +
  "1 1 2 1.24\n" +
  "1 1 3 4.10\n" +
  "1 1 4 9.80\n" +
  "1 1 5 14.20\n" +
  "1 2 1 1.24\n" +
  "1 2 2 0.51\n" +
  "1 2 3 3.05\n" +
  "1 2 4 8.40\n" +
  "1 2 5 12.90\n" +
  "1 3 1 4.10\n" +
  "1 3 2 3.05\n" +
  "1 3 3 0.55\n" +
  "1 3 4 5.20\n" +
  "1 3 5 9.60\n" +
  "1 4 1 9.80\n" +
  "1 4 2 8.40\n" +
  "1 4 3 5.20\n" +
  "1 4 4 0.62\n" +
  "1 4 5 4.30\n" +
  "1 5 1 14.20\n" +
  "1 5 2 12.90\n" +
  "1 5 3 9.60\n" +
  "1 5 4 4.30\n" +
  "1 5 5 0.71\n" +
  "#\n"
}

///|
/// Minimal ESMFold prediction fixture (3 residues, pLDDT B-factors).
pub fn esmfold_sample_model_pdb() -> String {
  "ATOM      1  CA  GLY A   1       0.000   0.000   0.000  1.00 91.30           C\n" +
  "ATOM      2  CA  VAL A   2       3.800   0.500   0.000  1.00 76.90           C\n" +
  "ATOM      3  CA  SER A   3       7.600   1.000   0.000  1.00 55.40           C\n" +
  "END"
}
