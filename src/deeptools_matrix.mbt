///|
/// deepTools computeMatrix/plotProfile alignment (teaching port over a
/// linear signal array).
///
/// Official semantics (deepTools 3.x, doc-level alignment): computeMatrix
/// discretizes genomic signal around a set of regions into a matrix of
/// per-bin aggregates. In `scale-regions` mode each region body is
/// rescaled to `region_body_length` bins, flanked by `upstream`/`
/// downstream` bins at fixed bin sizes; in `reference-point` mode the
/// body collapses to a single anchor. The teaching port takes a linear
/// signal array indexed by absolute coordinate and returns the region x
/// bin matrix (mean aggregation per bin, the official default). The
/// official tool additionally supports median/sum statistics and bigWig
/// chunked IO; those map onto `deeptools_profile` and the existing
/// `bigwig_parse` respectively.
///
/// plotProfile data layer: per-bin aggregation over regions (mean or
/// median), the numbers plotted by the official `plotProfile`.

///|
/// Region bins in computeMatrix scale-regions mode (teaching port).
/// `signal[c]` is the signal value at coordinate c; regions are
/// `(start, end)` half-open. The body is divided into `body_bins` equal
/// bins (mean of the signal over each bin's coordinate range); flanks
/// use `flank_bins` bins each spanning `flank_length / flank_bins`
/// coordinates. Returns (matrix, labels) where matrix[region][bin], or
/// None for invalid regions/signals.
pub fn deeptools_compute_matrix(
  signal : Array[Double],
  regions : Array[(Int32, Int32)],
  body_bins~ : Int32 = 25,
  flank_bins~ : Int32 = 15,
  flank_length~ : Int32 = 300,
) -> (Array[Array[Double]], Array[String])? {
  let n = signal.length()
  if n == 0 ||
    regions.length() == 0 ||
    body_bins < 1 ||
    flank_bins < 1 ||
    flank_length < 1 {
    return None
  }
  let labels : Array[String] = []
  for r in 0..<(flank_bins + body_bins + flank_bins) {
    if r < flank_bins {
      labels.push("up_" + (flank_bins - r).to_string())
    } else if r < flank_bins + body_bins {
      labels.push("body_" + (r - flank_bins + 1).to_string())
    } else {
      labels.push("down_" + (r - flank_bins - body_bins + 1).to_string())
    }
  }
  let out = []
  for region in regions {
    let start = region.0
    let end = region.1
    if start < 0 || end <= start {
      return None
    }
    let row = []
    // upstream flank: coordinates [start - flank_length, start)
    for b in 0..<flank_bins {
      let lo = start - flank_length + b * flank_length / flank_bins
      let hi = start - flank_length + (b + 1) * flank_length / flank_bins
      row.push(deeptools_bin_mean(signal, lo, hi))
    }
    // body: rescale [start, end) into body_bins
    let body = end - start
    for b in 0..<body_bins {
      let lo = start + b * body / body_bins
      let hi = start + (b + 1) * body / body_bins
      row.push(deeptools_bin_mean(signal, lo, hi))
    }
    // downstream flank
    for b in 0..<flank_bins {
      let lo = end + b * flank_length / flank_bins
      let hi = end + (b + 1) * flank_length / flank_bins
      row.push(deeptools_bin_mean(signal, lo, hi))
    }
    out.push(row)
  }
  Some((out, labels))
}

///|
fn deeptools_bin_mean(signal : Array[Double], lo : Int32, hi : Int32) -> Double {
  let n = signal.length()
  let mut s = 0.0
  let mut c = 0
  for c0 in lo..<hi {
    if c0 >= 0 && c0 < n {
      s += signal[c0]
      c += 1
    }
  }
  if c > 0 {
    s / c.to_double()
  } else {
    0.0
  }
}

///|
/// Per-bin aggregation over regions (official `plotProfile` data layer):
/// "mean" (official default) or "median" per bin across regions.
pub fn deeptools_profile(
  matrix : Array[Array[Double]],
  stat~ : String = "mean",
) -> Array[Double]? {
  if matrix.length() == 0 {
    return None
  }
  let nb = matrix[0].length()
  for row in matrix {
    if row.length() != nb {
      return None
    }
  }
  let out = []
  for b in 0..<nb {
    let col = []
    for row in matrix {
      col.push(row[b])
    }
    if stat == "median" {
      out.push(sq_percentile(col, 0.5))
    } else {
      out.push(sq_mean(col))
    }
  }
  Some(out)
}

///|
/// Region ordering for heatmap display (teaching port of plotProfile's
/// clustering/sorting data layer): returns region indices sorted by
/// descending row mean.
pub fn deeptools_row_order(matrix : Array[Array[Double]]) -> Array[Int32]? {
  if matrix.length() == 0 {
    return None
  }
  let order : Array[(Double, Int32)] = []
  for i in 0..<matrix.length() {
    order.push((sq_mean(matrix[i]), i))
  }
  // descending by mean (stable tie-break by index ascending)
  for a in 1..<order.length() {
    let key = order[a]
    let mut pos = a - 1
    while pos >= 0 {
      let (pd, pj) = order[pos]
      if pd > key.0 || (pd == key.0 && pj < key.1) {
        break
      }
      order[pos + 1] = order[pos]
      pos -= 1
    }
    order[pos + 1] = key
  }
  let out = []
  for entry in order {
    out.push(entry.1)
  }
  Some(out)
}
