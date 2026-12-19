///|
/// Muon ATAC preprocessing (`muon.atac.pp.tfidf` and
/// `muon.atac.pp.binarize` alignment, source-aligned against muon main
/// `src/muon/atac/pp.py`).
///
/// Official `tfidf` semantics (dense port):
/// - TF: peak counts normalized by the total count per cell
///   `tf[i][j] = counts[i][j] / rowsum[i]`, multiplied by `scale_factor`
///   (default 1e4), then `log1p` when `log_tf=True` (default).
/// - DF: total count of each peak; `IDF = n_cells / colsum[j]`, then
///   `log1p` when `log_idf=True` (default).
/// - `tf_idf = tf * diag(idf)`; when `log_tfidf=True` the product is
///   `log1p`-transformed, which requires `log_tf=False` and
///   `log_idf=False` (official raises otherwise).
/// - NaN values (e.g. zero total counts) are mapped to 0.
///
/// Official `binarize` semantics: all non-zero values become 1.

///|
/// TF-IDF transform (official `muon.atac.pp.tfidf`, dense port). Returns
/// `None` for an empty matrix, or when `log_tfidf` is combined with the
/// other log flags (official `AttributeError`).
pub fn muon_atac_tfidf(
  counts : Array[Array[Double]],
  log_tf~ : Bool = true,
  log_idf~ : Bool = true,
  log_tfidf~ : Bool = false,
  scale_factor~ : Double = 1.0e4,
) -> Array[Array[Double]]? {
  let n = counts.length()
  if n == 0 {
    return None
  }
  let p = counts[0].length()
  if p == 0 {
    return None
  }
  for row in counts {
    if row.length() != p {
      return None
    }
  }
  if log_tfidf && (log_tf || log_idf) {
    return None
  }
  // per-cell totals and per-peak totals
  let rowsum = Array::make(n, 0.0)
  let colsum = Array::make(p, 0.0)
  for i in 0..<n {
    for j in 0..<p {
      rowsum[i] += counts[i][j]
      colsum[j] += counts[i][j]
    }
  }
  let out = []
  for i in 0..<n {
    let row = Array::make(p, 0.0)
    for j in 0..<p {
      // TF (NaN when rowsum == 0)
      let mut v = if rowsum[i] > 0.0 {
        counts[i][j] / rowsum[i]
      } else {
        0.0 / 0.0
      }
      if scale_factor != 0.0 && scale_factor != 1.0 {
        v = v * scale_factor
      }
      if log_tf && rowsum[i] > 0.0 {
        v = @math.ln(v + 1.0)
      }
      // IDF
      let mut idf = n.to_double() / colsum[j]
      if log_idf {
        idf = @math.ln(idf + 1.0)
      }
      row[j] = v * idf
      if log_tfidf {
        row[j] = @math.ln(row[j] + 1.0)
      }
      if row[j].is_nan() {
        row[j] = 0.0
      }
    }
    out.push(row)
  }
  Some(out)
}

///|
/// Binarize counts (official `muon.atac.pp.binarize`): all non-zero values
/// become 1. Returns a new matrix, or `None` when empty.
pub fn muon_atac_binarize(
  counts : Array[Array[Double]],
) -> Array[Array[Double]]? {
  let n = counts.length()
  if n == 0 {
    return None
  }
  let p = counts[0].length()
  if p == 0 {
    return None
  }
  let out = []
  for row in counts {
    let r = Array::make(p, 0.0)
    for j in 0..<p {
      if row[j] != 0.0 {
        r[j] = 1.0
      }
    }
    out.push(r)
  }
  Some(out)
}
