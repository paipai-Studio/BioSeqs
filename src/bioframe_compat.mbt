/// bioframe_compat.mbt — Bioframe compatibility helpers: BED serialization,
/// UCSC itemRgb colors, select masks/indices/labels, bedframe predicates,
/// dict/tuple constructors, outer overlap pairs, and region parsing.

// ================================================================
// BED serialization
// ================================================================

///|
/// Serialize intervals as BED3 text (`chrom<TAB>start<TAB>end`).
/// Equivalent to `bioframe.to_bed` with the minimal BED3 schema.
pub fn bf_to_bed(intervals : Array[BedInterval]) -> String {
  let builder = StringBuilder()
  for interval in intervals {
    builder.write_string(interval.chrom)
    builder.write_char('\t')
    builder.write_string(interval.start.to_string())
    builder.write_char('\t')
    builder.write_string(interval.end.to_string())
    builder.write_char('\n')
  }
  builder.to_string()
}

// ================================================================
// UCSC itemRgb color strings
// ================================================================

///|
fn bf_named_color(name : String) -> (Int32, Int32, Int32)? {
  match name {
    "red" => Some((255, 0, 0))
    "blue" => Some((0, 0, 255))
    "green" => Some((0, 128, 0))
    "black" => Some((0, 0, 0))
    "white" => Some((255, 255, 255))
    "tomato" => Some((255, 99, 71))
    "orange" => Some((255, 165, 0))
    "purple" => Some((128, 0, 128))
    "yellow" => Some((255, 255, 0))
    "gray" => Some((128, 128, 128))
    "grey" => Some((128, 128, 128))
    "cyan" => Some((0, 255, 255))
    "magenta" => Some((255, 0, 255))
    "pink" => Some((255, 192, 203))
    "brown" => Some((165, 42, 42))
    "lime" => Some((0, 255, 0))
    "navy" => Some((0, 0, 128))
    "teal" => Some((0, 128, 128))
    "olive" => Some((128, 128, 0))
    "maroon" => Some((128, 0, 0))
    "silver" => Some((192, 192, 192))
    "gold" => Some((255, 215, 0))
    "darkred" => Some((139, 0, 0))
    "darkblue" => Some((0, 0, 139))
    "darkgreen" => Some((0, 100, 0))
    "lightblue" => Some((173, 216, 230))
    "lightgreen" => Some((144, 238, 144))
    "violet" => Some((238, 130, 238))
    "indigo" => Some((75, 0, 130))
    "coral" => Some((255, 127, 80))
    "salmon" => Some((250, 128, 114))
    "chocolate" => Some((210, 105, 30))
    "tan" => Some((210, 180, 140))
    "beige" => Some((245, 245, 220))
    "ivory" => Some((255, 255, 240))
    "khaki" => Some((240, 230, 140))
    "orchid" => Some((218, 112, 214))
    "plum" => Some((221, 160, 221))
    "turquoise" => Some((64, 224, 208))
    "skyblue" => Some((135, 206, 235))
    "steelblue" => Some((70, 130, 180))
    "slategray" => Some((112, 128, 144))
    "dimgray" => Some((105, 105, 105))
    "lightgray" => Some((211, 211, 211))
    "darkgray" => Some((169, 169, 169))
    _ => None
  }
}

///|
fn bf_hex_digit(c : UInt16) -> Int32? {
  let code = c.to_int()
  if code >= 48 && code <= 57 {
    Some(code - 48)
  } else if code >= 97 && code <= 102 {
    Some(code - 87)
  } else if code >= 65 && code <= 70 {
    Some(code - 55)
  } else {
    None
  }
}

///|
fn bf_hex_color(value : String) -> (Int32, Int32, Int32)? {
  let digits = value.length() - 1
  if digits != 3 && digits != 4 && digits != 6 && digits != 8 {
    return None
  }
  let codes : Array[Int32] = Array(capacity=digits)
  for i = 1; i <= digits; i = i + 1 {
    match bf_hex_digit(value.unsafe_get(i)) {
      Some(code) => codes.push(code)
      None => return None
    }
  }
  if digits == 3 || digits == 4 {
    Some((codes[0] * 17, codes[1] * 17, codes[2] * 17))
  } else {
    Some(
      (
        codes[0] * 16 + codes[1],
        codes[2] * 16 + codes[3],
        codes[4] * 16 + codes[5],
      ),
    )
  }
}

///|
/// Convert a color name or hex string into a UCSC `itemRgb` string
/// (`"r,g,b"`). Null-like input maps to `"0"`, matching Bioframe.
pub fn bf_to_ucsc_colorstring(color : String) -> String {
  let value = color.trim().to_owned().to_lower()
  if value.length() == 0 || value == "none" || value == "null" || value == "nan" {
    return "0"
  }
  let rgb = if value.unsafe_get(0).to_int() == 35 {
    bf_hex_color(value)
  } else {
    bf_named_color(value)
  }
  match rgb {
    Some((r, g, b)) => r.to_string() + "," + g.to_string() + "," + b.to_string()
    None => "0"
  }
}

///|
/// Bioframe equivalent: `to_ucsc_colorstring` (vis) — RGB(A) tuple form.
///
/// The official signature accepts `Union[str, tuple]`; the string form (color
/// names / hex) is covered by `bf_to_ucsc_colorstring` above.  This function
/// maps the tuple form: matplotlib `to_rgb` tuples of length 3 (RGB) or 4
/// (RGBA, alpha channel ignored) with channels in 0..1.  Each channel is
/// converted with `int(x * 255)` truncation, matching Python `int()`.
///
/// Teaching-level leniency: tuple lengths other than 3 or 4 return "0",
/// matching the lenient null-like behavior of the string form; the official
/// `to_rgb` raises for invalid color representations.
pub fn bf_to_ucsc_colorstring_tuple(components : Array[Double]) -> String {
  if components.length() < 3 {
    return "0"
  }
  let r = (components[0] * 255.0).to_int()
  let g = (components[1] * 255.0).to_int()
  let b = (components[2] * 255.0).to_int()
  r.to_string() + "," + g.to_string() + "," + b.to_string()
}

// ================================================================
// Selection by window
// ================================================================

///|
/// Boolean mask: true when the interval overlaps `[start, end)` on `chrom`.
pub fn bf_select_mask(
  intervals : Array[BedInterval],
  chrom : String,
  start : Int32,
  end : Int32,
) -> Array[Bool] {
  let out : Array[Bool] = Array::make(intervals.length(), false)
  for i = 0; i < intervals.length(); i = i + 1 {
    let interval = intervals[i]
    out[i] = interval.chrom == chrom &&
      interval.start < end &&
      start < interval.end
  }
  out
}

///|
/// Indices of intervals overlapping `[start, end)` on `chrom`.
pub fn bf_select_indices(
  intervals : Array[BedInterval],
  chrom : String,
  start : Int32,
  end : Int32,
) -> Array[Int32] {
  let out : Array[Int32] = Array(capacity=0)
  for i = 0; i < intervals.length(); i = i + 1 {
    let interval = intervals[i]
    if interval.chrom == chrom && interval.start < end && start < interval.end {
      out.push(i)
    }
  }
  out
}

///|
/// Select annotated intervals by label.
/// Alias of `bf_select_by_label`, matching `bioframe.select_labels`.
pub fn bf_select_labels(
  annotated : Array[BfAnnotatedInterval],
  labels : Array[String],
) -> Array[BfAnnotatedInterval] {
  bf_select_by_label(annotated, labels)
}

// ================================================================
// Bedframe predicates
// ================================================================

///|
/// True when every interval has a chromosome name and a positive span.
/// Equivalent to the structural part of `bioframe.is_bedframe`.
pub fn bf_is_bedframe(intervals : Array[BedInterval]) -> Bool {
  for interval in intervals {
    if interval.chrom.length() == 0 ||
      interval.start < 0 ||
      interval.end <= interval.start {
      return false
    }
  }
  true
}

///|
/// True when every view region is fully covered by `intervals`.
/// Equivalent to `bioframe.is_covering` (complement of intervals in view empty).
pub fn bf_is_covering(
  intervals : Array[BedInterval],
  view : Array[BedInterval],
) -> Bool {
  if view.length() == 0 {
    return true
  }
  let covered = bf_coverage_per_interval(view, intervals)
  for i = 0; i < view.length(); i = i + 1 {
    let length = view[i].end - view[i].start
    if covered[i] < length {
      return false
    }
  }
  true
}

///|
fn bf_interval_within_view(
  interval : BedInterval,
  view : Array[BedInterval],
) -> Bool {
  for region in view {
    if interval.chrom == region.chrom &&
      region.start <= interval.start &&
      interval.end <= region.end {
      return true
    }
  }
  false
}

///|
/// True when `intervals` tile the view: non-overlapping, covering, and
/// contained. Equivalent to `bioframe.is_tiling`.
pub fn bf_is_tiling(
  intervals : Array[BedInterval],
  view : Array[BedInterval],
) -> Bool {
  if bf_is_overlapping(intervals) {
    return false
  }
  if !bf_is_covering(intervals, view) {
    return false
  }
  for interval in intervals {
    if !bf_interval_within_view(interval, view) {
      return false
    }
  }
  true
}

///|
/// Name-level chromosome dtype check. MoonBit has no pandas dtypes, so this
/// accepts any non-empty name without whitespace or control characters.
pub fn bf_is_chrom_dtype(name : String) -> Bool {
  if name.length() == 0 {
    return false
  }
  for c in name {
    let code = c.to_int()
    if code <= 32 || code == 127 {
      return false
    }
  }
  true
}

// ================================================================
// Construction helpers
// ================================================================

///|
/// Build `(chrom, 0, length)` intervals from a chromosome-size mapping.
/// Equivalent to `bioframe.from_dict` for `{str: int}` input.
pub fn bf_from_dict(sizes : Array[(String, Int32)]) -> Array[BedInterval] {
  let out : Array[BedInterval] = Array(capacity=sizes.length())
  for entry in sizes {
    if entry.0.length() > 0 && entry.1 >= 0 {
      out.push(BedInterval::new(entry.0, 0, entry.1))
    }
  }
  out
}

///|
/// Build intervals from `(chrom, start, end)` tuples.
/// This is the tuple-list branch of `bioframe.from_any`.
pub fn bf_from_any(rows : Array[(String, Int32, Int32)]) -> Array[BedInterval] {
  let out : Array[BedInterval] = Array(capacity=rows.length())
  for row in rows {
    out.push(BedInterval::new(row.0, row.1, row.2))
  }
  out
}

// ================================================================
// Outer overlap pairs
// ================================================================

///|
/// Partition overlap results into inner and outer pairs, mirroring
/// `bioframe.arrops.overlap_intervals_outer`.
/// Returns `(inner_a, inner_b, outer_a, outer_b)`, where outer indices are
/// intervals with no overlap on the opposite side.
pub fn bf_overlap_intervals_outer(
  starts_a : Array[Int32],
  ends_a : Array[Int32],
  starts_b : Array[Int32],
  ends_b : Array[Int32],
) -> (Array[Int32], Array[Int32], Array[Int32], Array[Int32]) {
  let inner_a : Array[Int32] = Array(capacity=0)
  let inner_b : Array[Int32] = Array(capacity=0)
  let hit_a : Array[Bool] = Array::make(starts_a.length(), false)
  let hit_b : Array[Bool] = Array::make(starts_b.length(), false)
  for i = 0; i < starts_a.length(); i = i + 1 {
    for j = 0; j < starts_b.length(); j = j + 1 {
      if starts_a[i] < ends_b[j] && starts_b[j] < ends_a[i] {
        inner_a.push(i)
        inner_b.push(j)
        hit_a[i] = true
        hit_b[j] = true
      }
    }
  }
  let outer_a : Array[Int32] = Array(capacity=0)
  let outer_b : Array[Int32] = Array(capacity=0)
  for i = 0; i < starts_a.length(); i = i + 1 {
    if !hit_a[i] {
      outer_a.push(i)
    }
  }
  for j = 0; j < starts_b.length(); j = j + 1 {
    if !hit_b[j] {
      outer_b.push(j)
    }
  }
  (inner_a, inner_b, outer_a, outer_b)
}

// ================================================================
// Region parsing
// ================================================================

///|
/// Parse a UCSC region string into `(chrom, start?, end?)`.
/// Returns None when the chromosome part is empty.
/// Equivalent to `bioframe.parse_region`.
pub fn bf_parse_region(region : String) -> (String, Int32?, Int32?)? {
  let (chrom, start, end_) = bf_parse_region_string(region)
  if chrom.length() == 0 {
    None
  } else {
    Some((chrom, start, end_))
  }
}
