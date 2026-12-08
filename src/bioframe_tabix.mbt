/// bioframe_tabix.mbt — Bioframe tabix reading bridge.
///
/// Bioframe equivalent: `bioframe.read_tabix`. Takes the raw `.tbi` index
/// bytes plus the already-decompressed text content and returns matching
/// lines for a region.

///|
/// Read tabix-indexed text lines overlapping `[start, end)` on `chrom`.
/// `index_data` is the raw `.tbi` byte string; `content` is the decompressed
/// text body (header/comment lines are filtered by the index metadata).
pub fn bf_read_tabix(
  index_data : String,
  content : String,
  chrom : String,
  start~ : Int32 = 0,
  end~ : Int32 = 2147483647,
) -> Array[String] raise TabixError {
  let index = parse_tabix(index_data)
  let file = TabixFile::from_text(index, content)
  file.fetch(chrom, start, end)
}

///|
/// Read tabix-indexed lines using a `chrom:start-end` region string.
pub fn bf_read_tabix_region(
  index_data : String,
  content : String,
  region : String,
) -> Array[String] raise TabixError {
  let index = parse_tabix(index_data)
  let file = TabixFile::from_text(index, content)
  file.fetch_region(region)
}

///|
/// Column-structured view of tabix reads (bioframe `read_tabix` returns a
/// DataFrame; the raw-line API stays available via `bf_read_tabix`).
///
/// BED3+ semantics: the first three columns are parsed as
/// chrom/start(0-based)/end; remaining columns keep their text and names
/// from the header line when one exists, otherwise the standard BED names.
pub struct BfTabixTable {
  chrom : Array[String]
  start : Array[Int32]
  end : Array[Int32]
  extra_names : Array[String]
  extra : Array[Array[String]]
}

///|
/// Default BED column names for files without a header line.
fn bf_tabix_default_column(i : Int32) -> String {
  let names = [
    "chrom", "start", "end", "name", "score", "strand", "thickStart", "thickEnd",
    "itemRgb", "blockCount", "blockSizes", "blockStarts",
  ]
  if i < names.length() {
    names[i]
  } else {
    "col" + (i + 1).to_string()
  }
}

///|
/// Try to find a `#`-prefixed header line whose first column is `chrom`
/// (the bioframe/BED convention); returns the column names or [].
fn bf_tabix_header(content : String) -> Array[String] {
  for line in content.split("\n") {
    let text = line.to_owned()
    if text.has_prefix("#") {
      if text.has_prefix("##") {
        continue
      }
      let fields = text[1:text.length()].to_owned().split("\t").to_array()
      if fields.length() >= 3 && fields[0].to_owned().trim() == "chrom" {
        let names : Array[String] = []
        for f in fields {
          names.push(f.trim().to_owned())
        }
        return names
      }
    }
  }
  []
}

///|
/// Read tabix-indexed lines overlapping `[start, end)` on `chrom`, parsed
/// into columns (chrom/start/end plus extras).
pub fn bf_read_tabix_table(
  index_data : String,
  content : String,
  chrom : String,
  start~ : Int32 = 0,
  end~ : Int32 = 2147483647,
) -> BfTabixTable raise TabixError {
  let lines = bf_read_tabix(index_data, content, chrom, start~, end~)
  let header = bf_tabix_header(content)
  let chroms : Array[String] = Array(capacity=0)
  let starts : Array[Int32] = Array(capacity=0)
  let ends : Array[Int32] = Array(capacity=0)
  let extra : Array[Array[String]] = Array(capacity=0)
  let mut width = 3
  for line in lines {
    let fields = line.split("\t").to_array()
    if fields.length() < 3 {
      continue
    }
    if fields.length() > width {
      width = fields.length()
    }
    chroms.push(fields[0].to_owned())
    starts.push(parse_int(fields[1].to_owned()))
    ends.push(parse_int(fields[2].to_owned()))
    let rest : Array[String] = []
    let mut k = 3
    while k < fields.length() {
      rest.push(fields[k].to_owned())
      k = k + 1
    }
    extra.push(rest)
  }
  let extra_names : Array[String] = []
  if header.length() >= 3 {
    let mut k = 3
    while k < header.length() {
      extra_names.push(header[k])
      k = k + 1
    }
  } else {
    let mut k = 3
    while k < width {
      extra_names.push(bf_tabix_default_column(k))
      k = k + 1
    }
  }
  BfTabixTable::{ chrom: chroms, start: starts, end: ends, extra_names, extra, }
}
