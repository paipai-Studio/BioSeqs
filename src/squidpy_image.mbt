///|
/// Squidpy image feature extraction (`sq.im.calculate_image_features` and
/// `sq.im.segment` alignment).
///
/// Official semantics (squidpy 1.8 `im/_features.py`, doc-level alignment):
///
/// - `summary` features: per channel mean, standard deviation, and the
///   25th/75th percentiles of the pixels inside each segmentation region
///   (the official "color_stats" summary family).
/// - `histogram` features: a normalized grayscale histogram over a fixed
///   number of bins (official default `n_bins=10`).
/// - `texture` features: Haralick-style statistics of the gray-level
///   co-occurrence matrix (official skimage `greycomatrix` semantics) —
///   this port computes contrast, ASM (energy^2), correlation and entropy
///   over a quantized grayscale image with offsets of 1 pixel in the four
///   axis directions and symmetric averaging, matching the official
///   default quantization `levels` of 8 bins used by squidpy docs.
/// - `segment` (teaching): the official default pipeline uses Cellpose or
///   StarDist; a MoonBit port cannot bundle those models, so the teaching
///   port provides a threshold + connected-components segmentation with
///   the same observable output shape (a label image), documented as a
///   teaching-level approximation.
///
/// The container is a dense RGB (3-channel) or grayscale (1-channel) image
/// array of shape height x width x channels.

///|
/// A dense image container (official `sq.im.ImageContainer` data layer):
/// `pixels[h][w][c]` with channel count 1 (grayscale) or 3 (RGB).
pub struct SqImageContainer {
  height : Int32
  width : Int32
  pixels : Array[Array[Array[Double]]]
}

///|
/// Construct an image container from a dense pixel array; validates a
/// rectangular h x w x c layout (c in {1, 3}) and returns `None` otherwise.
pub fn sq_im_image(pixels : Array[Array[Array[Double]]]) -> SqImageContainer? {
  let h = pixels.length()
  if h == 0 {
    return None
  }
  let w = pixels[0].length()
  if w == 0 {
    return None
  }
  let c = pixels[0][0].length()
  if c != 1 && c != 3 {
    return None
  }
  for row in pixels {
    if row.length() != w {
      return None
    }
    for px in row {
      if px.length() != c {
        return None
      }
    }
  }
  Some({ height: h, width: w, pixels, })
}

///|
/// Grayscale view of an image (RGB → luminance 0.299 R + 0.587 G + 0.114 B;
/// single channel passthrough).
fn sq_gray(img : SqImageContainer) -> Array[Array[Double]] {
  let out = []
  for y in 0..<img.height {
    let row = []
    for x in 0..<img.width {
      let px = img.pixels[y][x]
      let v = if px.length() == 1 {
        px[0]
      } else {
        0.299 * px[0] + 0.587 * px[1] + 0.114 * px[2]
      }
      row.push(v)
    }
    out.push(row)
  }
  out
}

///|
fn sq_percentile(vals : Array[Double], q : Double) -> Double {
  let sorted = vals.copy()
  sorted.sort()
  let n = sorted.length()
  if n == 0 {
    return 0.0
  }
  let pos = q * (n - 1).to_double()
  let lo = pos.to_int()
  let hi = if lo + 1 < n { lo + 1 } else { lo }
  let frac = pos - lo.to_double()
  sorted[lo] * (1.0 - frac) + sorted[hi] * frac
}

///|
/// Summary features for one region: per channel
/// [mean, std, quantile_0.25, quantile_0.75] (official `summary` family).
fn sq_summary_features(
  img : SqImageContainer,
  region : Array[(Int32, Int32)],
) -> Array[Double] {
  let c = img.pixels[0][0].length()
  let out = []
  for ch in 0..<c {
    let vals : Array[Double] = []
    for p in region {
      vals.push(img.pixels[p.0][p.1][ch])
    }
    let mu = sq_mean(vals)
    let mut vv = 0.0
    for v in vals {
      let d = v - mu
      vv += d * d
    }
    let sd = @math.pow(vv / vals.length().to_double(), 0.5)
    out.push(mu)
    out.push(sd)
    out.push(sq_percentile(vals, 0.25))
    out.push(sq_percentile(vals, 0.75))
  }
  out
}

///|
/// Histogram features for one region: normalized grayscale histogram over
/// [0, 1] with `n_bins` bins (official `histogram` family, `n_bins=10`).
fn sq_histogram_features(
  gray : Array[Array[Double]],
  region : Array[(Int32, Int32)],
  n_bins~ : Int32 = 10,
) -> Array[Double] {
  let counts = Array::make(n_bins, 0)
  for p in region {
    let v = gray[p.0][p.1]
    let v01 = if v < 0.0 { 0.0 } else if v > 1.0 { 1.0 } else { v }
    let mut b = (v01 * n_bins.to_double()).to_int()
    if b >= n_bins {
      b = n_bins - 1
    }
    counts[b] += 1
  }
  let total = region.length().to_double()
  let out = []
  for i in 0..<n_bins {
    out.push(counts[i].to_double() / (if total > 0.0 { total } else { 1.0 }))
  }
  out
}

///|
/// Texture features for one region: Haralick contrast, ASM, correlation
/// and entropy of the symmetric gray-level co-occurrence matrix over the
/// 4 axis directions at distance 1 (official `texture` family, 8 levels).
fn sq_texture_features(
  gray : Array[Array[Double]],
  region : Array[(Int32, Int32)],
  levels~ : Int32 = 8,
) -> Array[Double] {
  // region bounding box
  let mut y0 = gray.length()
  let mut y1 = 0
  let mut x0 = gray[0].length()
  let mut x1 = 0
  for p in region {
    if p.0 < y0 {
      y0 = p.0
    }
    if p.0 > y1 {
      y1 = p.0
    }
    if p.1 < x0 {
      x0 = p.1
    }
    if p.1 > x1 {
      x1 = p.1
    }
  }
  // GLCM accumulation over 4 axis offsets, symmetric
  let glcm = []
  for _i in 0..<levels {
    glcm.push(Array::make(levels, 0.0))
  }
  let dirs : Array[(Int32, Int32)] = [(0, 1), (1, 0), (1, 1), (1, -1)]
  let in_region = fn(y : Int32, x : Int32) -> Bool {
    let mut ok = false
    for p in region {
      if p.0 == y && p.1 == x {
        ok = true
        break
      }
    }
    ok
  }
  let mut total = 0.0
  for d in dirs {
    let (dy, dx) = d
    for y in y0..<=y1 {
      let ny = y + dy
      if ny < 0 || ny >= gray.length() {
        continue
      }
      for x in x0..<=x1 {
        let nx = x + dx
        if nx < 0 || nx >= gray[0].length() {
          continue
        }
        if in_region(y, x) && in_region(ny, nx) {
          let a = sq_quantize(gray[y][x], levels)
          let b = sq_quantize(gray[ny][nx], levels)
          glcm[a][b] += 1.0
          glcm[b][a] += 1.0
          total += 2.0
        }
      }
    }
  }
  if total <= 0.0 {
    return [0.0, 0.0, 0.0, 0.0]
  }
  let p = []
  for i in 0..<levels {
    let row = []
    for j in 0..<levels {
      row.push(glcm[i][j] / total)
    }
    p.push(row)
  }
  // marginal stats
  let mut mu_i = 0.0
  let mut mu_j = 0.0
  let mut sig_i = 0.0
  let mut sig_j = 0.0
  let mut contrast = 0.0
  let mut energy_sq = 0.0
  let mut entropy = 0.0
  for i in 0..<levels {
    for j in 0..<levels {
      let v = p[i][j]
      mu_i += i.to_double() * v
      mu_j += j.to_double() * v
      energy_sq += v * v
      if v > 0.0 {
        entropy -= v * @math.ln(v)
      }
      let df = (i - j).to_double()
      contrast += v * df * df
    }
  }
  for i in 0..<levels {
    for j in 0..<levels {
      let v = p[i][j]
      sig_i += v * (i.to_double() - mu_i) * (i.to_double() - mu_i)
      sig_j += v * (j.to_double() - mu_j) * (j.to_double() - mu_j)
    }
  }
  let mut correlation = 0.0
  let denom = @math.pow(sig_i * sig_j, 0.5)
  if denom > 0.0 {
    for i in 0..<levels {
      for j in 0..<levels {
        let v = p[i][j]
        correlation += v *
          (i.to_double() - mu_i) *
          (j.to_double() - mu_j) /
          denom
      }
    }
  }
  [contrast, energy_sq, correlation, entropy]
}

///|
fn sq_quantize(v : Double, levels : Int32) -> Int32 {
  let v01 = if v < 0.0 { 0.0 } else if v > 1.0 { 1.0 } else { v }
  let mut b = (v01 * levels.to_double()).to_int()
  if b >= levels {
    b = levels - 1
  }
  b
}

///|
/// Squidpy `sq.im.calculate_image_features` (teaching port): feature vector
/// for a rectangular region of the image. `features` selects the families
/// in the official order ("summary", "histogram", "texture"). When
/// `region` is empty the whole image is used. Returns `None` when the
/// image is empty or `region` lies out of bounds.
pub fn sq_im_calculate_image_features(
  img : SqImageContainer,
  region~ : Array[(Int32, Int32)] = [],
  features~ : Array[String] = ["summary", "histogram", "texture"],
) -> Array[Double]? {
  if img.height == 0 || img.width == 0 {
    return None
  }
  let reg : Array[(Int32, Int32)] = if region.length() == 0 {
    let all : Array[(Int32, Int32)] = []
    for y in 0..<img.height {
      for x in 0..<img.width {
        all.push((y, x))
      }
    }
    all
  } else {
    for p in region {
      if p.0 < 0 || p.0 >= img.height || p.1 < 0 || p.1 >= img.width {
        return None
      }
    }
    region
  }
  let out = []
  for f in features {
    if f == "summary" {
      for v in sq_summary_features(img, reg) {
        out.push(v)
      }
    } else if f == "histogram" {
      let gray = sq_gray(img)
      for v in sq_histogram_features(gray, reg) {
        out.push(v)
      }
    } else if f == "texture" {
      let gray = sq_gray(img)
      for v in sq_texture_features(gray, reg) {
        out.push(v)
      }
    } else {
      return None
    }
  }
  Some(out)
}

///|
/// Squidpy `sq.im.segment` (teaching port): threshold segmentation into
/// connected components via 4-neighborhood flood fill; pixels with
/// grayscale value >= `threshold` are foreground. Component labels start
/// at 1, background is 0. Teaching-level approximation of the official
/// Cellpose/StarDist pipelines (same output shape: a label image).
pub fn sq_im_segment(
  img : SqImageContainer,
  threshold~ : Double = 0.5,
) -> Array[Array[Int32]] {
  let gray = sq_gray(img)
  let h = img.height
  let w = img.width
  let labels = []
  for _y in 0..<h {
    labels.push(Array::make(w, 0))
  }
  let mut next_label = 0
  for y in 0..<h {
    for x in 0..<w {
      if labels[y][x] == 0 && gray[y][x] >= threshold {
        next_label += 1
        // flood fill
        let stack : Array[(Int32, Int32)] = [(y, x)]
        let mut head = 0
        labels[y][x] = next_label
        while head < stack.length() {
          let p = stack[head]
          head += 1
          let py = p.0
          let px = p.1
          let nbrs : Array[(Int32, Int32)] = [
            (py - 1, px),
            (py + 1, px),
            (py, px - 1),
            (py, px + 1),
          ]
          for q in nbrs {
            let qy = q.0
            let qx = q.1
            if qy >= 0 &&
              qy < h &&
              qx >= 0 &&
              qx < w &&
              labels[qy][qx] == 0 &&
              gray[qy][qx] >= threshold {
              labels[qy][qx] = next_label
              stack.push(q)
            }
          }
        }
      }
    }
  }
  labels
}
