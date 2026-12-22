///|
/// bioframe_schemas.mbt — Schema registry and tabular I/O for Bioframe.
///
/// Bioframe equivalent: `bioframe.SCHEMAS` dict + `bioframe.read_table(schema=)`.
///
/// Bioframe's killer feature: give a file path + a schema name, get back
/// a Pandas DataFrame with columns already named.  Here we can't use
/// Pandas, but we can:
///
///   1. enumerate the most common schema names as String constants
///   2. map each schema name → array of canonical column names (via fn)
///   3. supply a `bf_read_table` function that parses tab-delimited
///      text into rows + a column-name array, applying the schema to
///      fill column names when the file itself doesn't have a header
///   4. supply helpers to extract BedInterval arrays from parsed rows
///
/// All coordinates remain in the canonical 0-based half-open convention
/// that BioSeqs uses internally.

// ================================================================
// 1. Schema NAME constants (primitive String — MoonBit allows these)
// ================================================================

const BF_SCHEMA_BED3 : String = "bed3"

///|
const BF_SCHEMA_BED4 : String = "bed4"

///|
const BF_SCHEMA_BED5 : String = "bed5"

///|
const BF_SCHEMA_BED6 : String = "bed6"

///|
const BF_SCHEMA_BED7 : String = "bed7"

///|
const BF_SCHEMA_BED8 : String = "bed8"

///|
const BF_SCHEMA_BED9 : String = "bed9"

///|
const BF_SCHEMA_BED12 : String = "bed12"

///|
const BF_SCHEMA_NARROWPEAK : String = "narrowPeak"

///|
const BF_SCHEMA_BROADPEAK : String = "broadPeak"

///|
const BF_SCHEMA_GAPPEDPEAK : String = "gappedPeak"

///|
const BF_SCHEMA_PAIRS : String = "pairs"

///|
const BF_SCHEMA_PAIRS_PX : String = "pairs_px"

///|
const BF_SCHEMA_TAD : String = "tad"

///|
const BF_SCHEMA_REFSEQ : String = "refSeq"

///|
const BF_SCHEMA_SIMPLEREPEAT : String = "simpleRepeat"

///|
const BF_SCHEMA_JASPAR : String = "jaspar"

///|
const BF_SCHEMA_BEDMETHYL : String = "bedMethyl"

// ================================================================
// 2. Column-list FNs  (MoonBit const disallows Array types, so we
//                     expose each schema's columns through a fn)
// ================================================================

///|
fn bf_cols_bed3() -> Array[String] {
  ["chrom", "start", "end"]
}

///|
fn bf_cols_bed4() -> Array[String] {
  ["chrom", "start", "end", "name"]
}

///|
fn bf_cols_bed5() -> Array[String] {
  ["chrom", "start", "end", "name", "score"]
}

///|
fn bf_cols_bed6() -> Array[String] {
  ["chrom", "start", "end", "name", "score", "strand"]
}

///|
fn bf_cols_bed7() -> Array[String] {
  ["chrom", "start", "end", "name", "score", "strand", "thickStart"]
}

///|
fn bf_cols_bed8() -> Array[String] {
  ["chrom", "start", "end", "name", "score", "strand", "thickStart", "thickEnd"]
}

///|
fn bf_cols_bed9() -> Array[String] {
  [
    "chrom", "start", "end", "name", "score", "strand", "thickStart", "thickEnd",
    "itemRgb",
  ]
}

///|
fn bf_cols_bed12() -> Array[String] {
  [
    "chrom", "start", "end", "name", "score", "strand", "thickStart", "thickEnd",
    "itemRgb", "blockCount", "blockSizes", "blockStarts",
  ]
}

///|
fn bf_cols_narrowpeak() -> Array[String] {
  [
    "chrom", "start", "end", "name", "score", "strand", "fc", "negLog10p", "negLog10q",
    "relSummit",
  ]
}

///|
fn bf_cols_broadpeak() -> Array[String] {
  [
    "chrom", "start", "end", "name", "score", "strand", "fc", "negLog10p", "negLog10q",
  ]
}

///|
fn bf_cols_gappedpeak() -> Array[String] {
  [
    "chrom", "start", "end", "name", "score", "strand", "fc", "negLog10p", "negLog10q",
    "relSummit", "blockCount", "blockSizes", "blockStarts", "blockAq", "blockP",
    "blockQ",
  ]
}

///|
fn bf_cols_pairs() -> Array[String] {
  ["chrom1", "pos1", "chrom2", "pos2"]
}

///|
fn bf_cols_pairs_px() -> Array[String] {
  ["read_id", "chrom1", "pos1", "chrom2", "pos2", "strand1", "strand2"]
}

///|
fn bf_cols_tad() -> Array[String] {
  ["chrom", "start", "end", "name"]
}

///|
fn bf_cols_refseq() -> Array[String] {
  [
    "bin", "name", "chrom", "strand", "txStart", "txEnd", "cdsStart", "cdsEnd", "exonCount",
    "exonStarts", "exonEnds", "score", "name2", "cdsStartStat", "cdsEndStat", "exonFrames",
  ]
}

///|
fn bf_cols_simplerepeat() -> Array[String] {
  [
    "bin", "chrom", "chromStart", "chromEnd", "name", "period", "copyNum", "consensusSize",
    "perMatch", "perIndel", "score", "A", "C", "G", "T", "entropy", "sequence",
  ]
}

///|
fn bf_cols_jaspar() -> Array[String] {
  ["chrom", "start", "end", "name", "score", "strand"]
}

///|
fn bf_cols_bedmethyl() -> Array[String] {
  [
    "chrom", "start", "end", "name", "score", "strand", "thickStart", "thickEnd",
    "itemRgb", "coverage", "methylationPct",
  ]
}

// ================================================================
// 3. Public resolver
// ================================================================

///|
/// Look up the canonical column list for a known schema name.
/// Returns None if the schema is unknown.
pub fn bf_schema_cols(name : String) -> Array[String]? {
  match name {
    BF_SCHEMA_BED3 => Some(bf_cols_bed3())
    BF_SCHEMA_BED4 => Some(bf_cols_bed4())
    BF_SCHEMA_BED5 => Some(bf_cols_bed5())
    BF_SCHEMA_BED6 => Some(bf_cols_bed6())
    BF_SCHEMA_BED7 => Some(bf_cols_bed7())
    BF_SCHEMA_BED8 => Some(bf_cols_bed8())
    BF_SCHEMA_BED9 => Some(bf_cols_bed9())
    BF_SCHEMA_BED12 => Some(bf_cols_bed12())
    BF_SCHEMA_NARROWPEAK => Some(bf_cols_narrowpeak())
    BF_SCHEMA_BROADPEAK => Some(bf_cols_broadpeak())
    BF_SCHEMA_GAPPEDPEAK => Some(bf_cols_gappedpeak())
    BF_SCHEMA_PAIRS => Some(bf_cols_pairs())
    BF_SCHEMA_PAIRS_PX => Some(bf_cols_pairs_px())
    BF_SCHEMA_TAD => Some(bf_cols_tad())
    BF_SCHEMA_REFSEQ => Some(bf_cols_refseq())
    BF_SCHEMA_SIMPLEREPEAT => Some(bf_cols_simplerepeat())
    BF_SCHEMA_JASPAR => Some(bf_cols_jaspar())
    BF_SCHEMA_BEDMETHYL => Some(bf_cols_bedmethyl())
    _ => None
  }
}

///|
/// List all known schema names.
pub fn bf_schemas_available() -> Array[String] {
  [
    BF_SCHEMA_BED3,
    BF_SCHEMA_BED4,
    BF_SCHEMA_BED5,
    BF_SCHEMA_BED6,
    BF_SCHEMA_BED7,
    BF_SCHEMA_BED8,
    BF_SCHEMA_BED9,
    BF_SCHEMA_BED12,
    BF_SCHEMA_NARROWPEAK,
    BF_SCHEMA_BROADPEAK,
    BF_SCHEMA_GAPPEDPEAK,
    BF_SCHEMA_PAIRS,
    BF_SCHEMA_PAIRS_PX,
    BF_SCHEMA_TAD,
    BF_SCHEMA_REFSEQ,
    BF_SCHEMA_SIMPLEREPEAT,
    BF_SCHEMA_JASPAR,
    BF_SCHEMA_BEDMETHYL,
  ]
}

// ================================================================
// 4. Row + I/O types
// ================================================================

///|
/// A parsed row from a tabular schema-driven file.
pub struct BfTableRow {
  fields : Array[String]
}

///|
/// Get the raw field by column index.
pub fn BfTableRow::field(self : BfTableRow, idx : Int32) -> String? {
  if idx >= 0 && idx < self.fields.length() {
    Some(self.fields[idx])
  } else {
    None
  }
}

// ================================================================
// 5. bf_read_table
// ================================================================

///|
/// Parse tab-delimited text into (header_cols, rows).
///
/// - `schema`: if provided, column names come from the schema and the
///   first data line is NOT treated as a header.  Otherwise: first
///   non-comment line is used as header when it looks like text, or
///   default column names are invented if it looks numeric.
/// - `schema_hint`: when the first line looks numeric, use this schema
///   instead of the width-based default.  Several widths are ambiguous
///   (e.g. 4 columns = BED4 / pairs / TAD); call
///   `bf_schema_candidates_for_width` to inspect the alternatives.
pub fn bf_read_table(
  text : String,
  schema~ : String? = None,
  schema_hint~ : String = "",
) -> (Array[String], Array[BfTableRow]) {
  let mut header : Array[String] = []
  let rows : Array[BfTableRow] = Array(capacity=0)
  let mut current = StringBuilder()
  let mut is_first_line = true
  for c in text {
    if c == '\n' {
      let line = current.to_string()
      current = StringBuilder()
      let trimmed = bf_trim(line)
      if trimmed.length() == 0 {
        is_first_line = false
        continue
      }
      if trimmed.has_prefix("#") ||
        trimmed.has_prefix("track ") ||
        trimmed.has_prefix("browser ") ||
        trimmed.has_prefix("##") {
        is_first_line = false
        continue
      }
      let cols = bf_sch_split_tab(line)
      if is_first_line {
        match schema {
          Some(sch) => {
            match bf_schema_cols(sch) {
              Some(h) => header = h
              None => header = cols
            }
            rows.push(BfTableRow::{ fields: cols, })
          }
          None =>
            if bf_looks_like_table_header(cols) {
              header = cols
            } else {
              let chosen = if schema_hint.length() > 0 {
                Some(schema_hint)
              } else {
                bf_schema_for_width(cols.length())
              }
              header = match chosen {
                Some(name) =>
                  match bf_schema_cols(name) {
                    Some(h) => h
                    None => bf_default_header(cols.length())
                  }
                None => bf_default_header(cols.length())
              }
              rows.push(BfTableRow::{ fields: cols, })
            }
        }
        is_first_line = false
      } else {
        rows.push(BfTableRow::{ fields: cols, })
      }
    } else {
      current.write_char(c)
    }
  }
  (header, rows)
}

///|
/// Get a column from a row by column name.
pub fn bf_row_get(
  header : Array[String],
  row : BfTableRow,
  col : String,
) -> String? {
  let mut i : Int32 = 0
  while i < header.length() {
    if header[i] == col {
      return row.field(i)
    }
    i = i + 1
  }
  None
}

///|
/// Extract BedInterval array from parsed rows using schema header names.
pub fn bf_rows_to_intervals(
  header : Array[String],
  rows : Array[BfTableRow],
) -> Array[BedInterval] {
  let out : Array[BedInterval] = Array(capacity=0)
  let mut ci : Int32 = 0
  let mut si : Int32 = 1
  let mut ei : Int32 = 2
  let mut i : Int32 = 0
  while i < header.length() {
    let h = header[i].to_lower()
    if h == "chrom" || h == "chr" {
      ci = i
    } else if h == "start" || h == "chromstart" || h == "pos1" {
      si = i
    } else if h == "end" || h == "chromend" || h == "pos2" {
      ei = i
    }
    i = i + 1
  }
  for r in rows {
    let chrom = match r.field(ci) {
      Some(c) => c
      None => continue
    }
    let s_txt = match r.field(si) {
      Some(v) => v
      None => continue
    }
    let e_txt = match r.field(ei) {
      Some(v) => v
      None => continue
    }
    let s = parse_int(s_txt)
    let e = parse_int(e_txt)
    if chrom.length() > 0 {
      out.push(BedInterval::new(chrom, s, e))
    }
  }
  out
}

// ================================================================
// 6. Internal helpers
// ================================================================

///|
fn bf_trim(s : String) -> String {
  let mut start = 0
  let mut end = s.length()
  while start < end {
    let c = s.unsafe_get(start).to_int()
    if c == ' '.to_int() ||
      c == '\t'.to_int() ||
      c == '\n'.to_int() ||
      c == '\r'.to_int() {
      start = start + 1
    } else {
      break
    }
  }
  while end > start {
    let c = s.unsafe_get(end - 1).to_int()
    if c == ' '.to_int() ||
      c == '\t'.to_int() ||
      c == '\n'.to_int() ||
      c == '\r'.to_int() {
      end = end - 1
    } else {
      break
    }
  }
  s[start:end].to_owned()
}

///|
/// Tab split helper, unique name (assemblies.mbt has bf_split_tab too).
fn bf_sch_split_tab(line : String) -> Array[String] {
  let out : Array[String] = []
  let mut sb = StringBuilder()
  for c in line {
    if c == '\t' {
      out.push(sb.to_string())
      sb = StringBuilder()
    } else {
      sb.write_char(c)
    }
  }
  out.push(sb.to_string())
  out
}

///|
/// Header detection: the first column is a known column name. This avoids
/// misclassifying BED data (`chr1 0 10`) as a header row.
fn bf_looks_like_table_header(cols : Array[String]) -> Bool {
  if cols.length() == 0 {
    return false
  }
  let names = [
    "chrom", "chr", "seqnames", "start", "end", "chromstart", "chromend", "name",
    "score", "strand", "seqid", "source", "type", "phase", "attributes", "bin", "read_id",
    "chrom1", "chrom2", "pos1", "pos2",
  ]
  let first = cols[0].to_lower()
  for n in names {
    if n == first {
      return true
    }
  }
  false
}

///|
/// Pick a schema by column count for headerless data. Uses the canonical BED
/// widths (3–9, 12) plus common peak/gapped/refseq/repeat/methyl tables.
/// Ambiguous widths pick the BED/composite default; use
/// `bf_schema_candidates_for_width` to list every alternative.
fn bf_schema_for_width(n : Int32) -> String? {
  if n == 3 {
    Some("bed3")
  } else if n == 4 {
    Some("bed4")
  } else if n == 5 {
    Some("bed5")
  } else if n == 6 {
    Some("bed6")
  } else if n == 7 {
    Some("pairs_px")
  } else if n == 8 {
    Some("bed8")
  } else if n == 9 {
    Some("bed9")
  } else if n == 10 {
    Some("narrowpeak")
  } else if n == 11 {
    Some("bedmethyl")
  } else if n == 12 {
    Some("bed12")
  } else if n == 15 {
    Some("gappedpeak")
  } else if n == 16 {
    Some("refseq")
  } else if n == 17 {
    Some("simplerepeat")
  } else {
    None
  }
}

///|
/// All known schemas whose canonical column count equals `width`, in
/// `bf_schemas_available` order. More than one entry means headerless data
/// of that width is ambiguous; pass one name as `schema_hint` to
/// `bf_read_table`.
pub fn bf_schema_candidates_for_width(width : Int32) -> Array[String] {
  let out : Array[String] = Array(capacity=0)
  for name in bf_schemas_available() {
    match bf_schema_cols(name) {
      Some(cols) => if cols.length() == width { out.push(name) }
      None => ()
    }
  }
  out
}

///|
/// True when more than one known schema matches `width`.
pub fn bf_schema_width_ambiguous(width : Int32) -> Bool {
  bf_schema_candidates_for_width(width).length() > 1
}

///|
fn bf_default_header(n : Int32) -> Array[String] {
  let out : Array[String] = []
  let mut i : Int32 = 0
  while i < n {
    out.push("col" + i.to_string())
    i = i + 1
  }
  out
}

// ================================================================
// 7. is_chrom_dtype (official bioframe.core.specs.is_chrom_dtype)
// ================================================================

///|
/// Bioframe equivalent: `is_chrom_dtype` (core.specs) — dtype-identifier form.
///
/// Official semantics: returns True if dtype is any of the allowed bioframe
/// chrom dtypes — `is_string_dtype`, `is_object_dtype`, or `CategoricalDtype`
/// (per `_verify_column_dtypes`: "must be object, string, or categorical").
///
/// Layering note: `bf_is_chrom_dtype` (bioframe_compat.mbt) already provides
/// the *name-level* teaching approximation of the official function (accepts
/// any non-empty chromosome name without whitespace/control characters).
/// This function instead maps the official *dtype-class* check onto dtype
/// identifier strings, since MoonBit has no dtype system: prefix/equality
/// tests cover the object family ('O'/'object'), the string family
/// ('str'/'string'/'string[pyarrow]'/'unicode'/'bytes' plus the numpy
/// single-letter forms 'U10'/'S10'), and the categorical family
/// ('category'/'categorical'/'CategoricalDtype').  The 'U'/'S' single-letter
/// forms require a trailing digit so numeric prefixes like 'uint8' are not
/// confused with the unicode/bytes forms.
pub fn bf_is_chrom_dtype_identifier(dtype : String) -> Bool {
  let lower = dtype.to_lower()
  // object family (official is_object_dtype; 'O' is the numpy str form)
  if lower == "object" || lower == "o" {
    return true
  }
  // string family (official is_string_dtype)
  if lower.has_prefix("str") {
    return true
  }
  if lower.has_prefix("unicode") || lower.has_prefix("bytes") {
    return true
  }
  // numpy single-letter unicode/bytes forms: 'U{n}' / 'S{n}' — the trailing
  // digit distinguishes them from numeric prefixes like 'uint8'
  if lower.length() > 1 {
    let c1 = lower.unsafe_get(1).to_int()
    if c1 >= '0'.to_int() && c1 <= '9'.to_int() {
      if lower.has_prefix("u") || lower.has_prefix("s") {
        return true
      }
    }
  }
  // categorical family (official CategoricalDtype instances)
  if lower.has_prefix("categor") {
    return true
  }
  false
}
