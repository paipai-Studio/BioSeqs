/// bioframe_ucsc.mbt — Fetch chromosome sizes / centromeres from UCSC.
///
/// Bioframe equivalent: `fetch_chromsizes`, `fetch_centromeres`.
///
/// MoonBit has no standard HTTP client yet, so these functions offer
/// two paths:
///   1. `fetch_url` callback (optional) — callers on a platform that
///      supplies HTTP transport (e.g. WASM host, wasm-gc + browser) can
///      plug one in.
///   2. Built-in fallback data — every assembly registered in
///      bioframe_assemblies.mbt ships its chromsizes and centromeres
///      as static constants, so these functions always return useful
///      values without needing network access.
///
/// UCSC goldenPath FTP base URLs:
///   https://hgdownload.soe.ucsc.edu/goldenPath/<build>/bigZips/<build>.chrom.sizes
///   https://hgdownload.soe.ucsc.edu/goldenPath/<build>/bigZips/<build>.centromeres

///|
/// UCSC goldenPath base (can be overridden).
pub const BF_UCSC_GOLDENPATH_BASE : String = "https://hgdownload.soe.ucsc.edu/goldenPath"

///|
/// Optional external fetch callback type alias.
/// Takes a URL and returns the response body as a String, or None on error.
pub type FetchUrlFn = (String) -> String?

///|
/// Construct the UCSC .chrom.sizes URL for an assembly.
pub fn bf_ucsc_chromsizes_url(assembly : String) -> String {
  BF_UCSC_GOLDENPATH_BASE +
  "/" +
  assembly +
  "/bigZips/" +
  assembly +
  ".chrom.sizes"
}

///|
/// Construct the UCSC centromeres URL for an assembly.
/// Not every assembly has this file — caller should check fallback.
pub fn bf_ucsc_centromeres_url(assembly : String) -> String {
  BF_UCSC_GOLDENPATH_BASE +
  "/" +
  assembly +
  "/bigZips/" +
  assembly +
  ".centromeres"
}

///|
/// Fetch chromsizes from UCSC with an optional fetch callback.
///
/// - If `fetch_url` is provided, tries to download from the UCSC URL.
///   Parses the two-column TSV (name, length).
/// - Otherwise (or if download fails), falls back to the built-in
///   chromsizes embedded in `bioframe_assemblies.mbt`.
/// - If the assembly is unknown even in the fallback, returns an empty
///   Array (never crashes).
///
/// Returns Array[(chrom, length)].
pub fn bf_fetch_chromsizes_from_ucsc(
  assembly : String,
  fetch_url~ : FetchUrlFn? = None,
) -> Array[(String, Int32)] {
  // Try remote
  match fetch_url {
    Some(fetcher) => {
      let url = bf_ucsc_chromsizes_url(assembly)
      match fetcher(url) {
        Some(body) => {
          let parsed = bf_parse_chromsizes_tsv(body)
          if parsed.length() > 0 {
            return parsed
          }
        }
        None => ()
      }
    }
    None => ()
  }

  // Fallback to built-in
  bf_assembly_chromsizes(assembly)
}

///|
/// Fetch centromere positions from UCSC. Same fallback behaviour as
/// bf_fetch_chromsizes_from_ucsc.
///
/// Returns Array[(chrom, start, end)].
pub fn bf_fetch_centromeres_from_ucsc(
  assembly : String,
  fetch_url~ : FetchUrlFn? = None,
) -> Array[(String, Int32, Int32)] {
  match fetch_url {
    Some(fetcher) => {
      let url = bf_ucsc_centromeres_url(assembly)
      match fetcher(url) {
        Some(body) => {
          let parsed = bf_parse_centromeres_tsv(body)
          if parsed.length() > 0 {
            return parsed
          }
        }
        None => ()
      }
    }
    None => ()
  }

  bf_assembly_centromeres(assembly)
}

///|
/// Parse UCSC chrom.sizes TSV (two columns: chrom<TAB>length).
fn bf_parse_chromsizes_tsv(body : String) -> Array[(String, Int32)] {
  let out : Array[(String, Int32)] = []
  let mut sb_line = StringBuilder()
  for c in body {
    if c == '\n' {
      let line = sb_line.to_string()
      sb_line = StringBuilder()
      if line.length() == 0 {
        continue
      }
      let mut sb = StringBuilder()
      let mut chrom : String = ""
      let mut found_tab = false
      for c2 in line {
        if c2 == '\t' {
          chrom = sb.to_string()
          sb = StringBuilder()
          found_tab = true
        } else {
          sb.write_char(c2)
        }
      }
      if found_tab && chrom.length() > 0 {
        let l = parse_int(sb.to_string())
        out.push((chrom, l))
      }
    } else {
      sb_line.write_char(c)
    }
  }
  out
}

///|
/// Parse UCSC centromeres TSV (three columns: chrom<TAB>start<TAB>end).
fn bf_parse_centromeres_tsv(body : String) -> Array[(String, Int32, Int32)] {
  let out : Array[(String, Int32, Int32)] = []
  let mut sb_line = StringBuilder()
  for c in body {
    if c == '\n' {
      let line = sb_line.to_string()
      sb_line = StringBuilder()
      if line.length() == 0 {
        continue
      }
      let mut col : Int32 = 0
      let mut chrom : String = ""
      let mut sb = StringBuilder()
      let mut s = 0
      let mut e = 0
      for c2 in line {
        if c2 == '\t' {
          let val = sb.to_string()
          sb = StringBuilder()
          if col == 0 {
            chrom = val
          } else if col == 1 {
            s = parse_int(val)
          }
          col = col + 1
        } else {
          sb.write_char(c2)
        }
      }
      // last col
      e = parse_int(sb.to_string())
      if col >= 2 && chrom.length() > 0 {
        out.push((chrom, s, e))
      }
    } else {
      sb_line.write_char(c)
    }
  }
  out
}

///|
/// Construct the UCSC gap track URL (`database/gap.txt.gz`).
pub fn bf_ucsc_gaps_url(assembly : String) -> String {
  BF_UCSC_GOLDENPATH_BASE + "/" + assembly + "/database/gap.txt.gz"
}

///|
/// Fetch gap regions from UCSC.
///
/// Sources are tried in order:
///   1. `gap_text` — caller-supplied raw UCSC gap table (exact gaps).
///   2. `fetch_url` — remote UCSC `database/gap.txt.gz`.
///   3. `use_builtin_gaps=true` — curated built-in gaps: centromeres plus
///      10 kb telomere caps (`bf_assembly_gaps`).
///   4. `fallback_to_centromeres=true` — centromeres only.
/// Returns Array[(chrom, start, end)].
pub fn bf_fetch_gaps_from_ucsc(
  assembly : String,
  fetch_url~ : FetchUrlFn? = None,
  fallback_to_centromeres~ : Bool = true,
  gap_text~ : String = "",
  use_builtin_gaps~ : Bool = true,
) -> Array[(String, Int32, Int32)] {
  if gap_text.length() > 0 {
    let local_gaps = bf_parse_gaps_tsv(gap_text)
    if local_gaps.length() > 0 {
      return local_gaps
    }
  }
  let remote = match fetch_url {
    Some(fetcher) =>
      match fetcher(bf_ucsc_gaps_url(assembly)) {
        Some(body) => bf_parse_gaps_tsv(body)
        None => Array(capacity=0)
      }
    None => Array(capacity=0)
  }
  if remote.length() > 0 {
    return remote
  }
  if use_builtin_gaps {
    let builtin = bf_assembly_gaps(assembly)
    if builtin.length() > 0 {
      return builtin
    }
  }
  if fallback_to_centromeres {
    bf_assembly_centromeres(assembly)
  } else {
    Array(capacity=0)
  }
}

///|
/// Parse UCSC gap table rows (bin, chrom, start, end, ...).
/// Public so callers can turn a local gap file into intervals directly.
pub fn bf_parse_gaps_tsv(body : String) -> Array[(String, Int32, Int32)] {
  let out : Array[(String, Int32, Int32)] = Array(capacity=0)
  for line in bf_split_lines(body) {
    if line.length() == 0 {
      continue
    }
    let cols = bf_split_tab(line)
    if cols.length() >= 4 && cols[0] != "bin" && cols[0] != "#bin" {
      out.push((cols[1], parse_int(cols[2]), parse_int(cols[3])))
    }
  }
  out
}

///|
/// NCBI Datasets sequence_reports URL. The response is JSON; use
/// bf_fetch_chromsizes_with_parser with an NCBI-specific parser.
pub fn bf_ncbi_chromsizes_url(accession : String) -> String {
  "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/" +
  accession +
  "/sequence_reports"
}

///|
/// Ensembl REST assembly-info URL. The response is JSON; use
/// bf_fetch_chromsizes_with_parser with an Ensembl-specific parser.
pub fn bf_ensembl_chromsizes_url(species : String) -> String {
  "https://rest.ensembl.org/info/assembly/" +
  species +
  "?content-type=application/json"
}

///|
/// Fetch two-column chrom.sizes TSV from an arbitrary provider URL.
pub fn bf_fetch_chromsizes_from_url(
  url : String,
  fetch_url~ : FetchUrlFn? = None,
) -> Array[(String, Int32)] {
  match fetch_url {
    Some(fetcher) =>
      match fetcher(url) {
        Some(body) => bf_parse_chromsizes_tsv(body)
        None => Array(capacity=0)
      }
    None => Array(capacity=0)
  }
}

///|
/// Fetch chromsizes with a provider-specific response parser (e.g. NCBI or
/// Ensembl JSON). The parser receives the raw response body.
pub fn bf_fetch_chromsizes_with_parser(
  url : String,
  fetcher : FetchUrlFn,
  parser : (String) -> Array[(String, Int32)],
) -> Array[(String, Int32)] {
  match fetcher(url) {
    Some(body) => parser(body)
    None => Array(capacity=0)
  }
}

///|
/// Parse NCBI Datasets `sequence_reports` JSON into (accession, length).
pub fn bf_ncbi_sequence_reports_chromsizes(
  json : String,
) -> Array[(String, Int32)] {
  let out : Array[(String, Int32)] = Array(capacity=0)
  match parse_json(json) {
    Some(JsonValue::JsonObj(obj)) =>
      match obj.get("reports") {
        Some(JsonValue::JsonArr(reports)) =>
          for r in reports {
            match r {
              JsonValue::JsonObj(ro) => {
                let name = match ro.get("accession") {
                  Some(JsonValue::JsonStr(s)) => s
                  _ => ""
                }
                let length = match ro.get("seq_length") {
                  Some(JsonValue::JsonNum(n)) => n.to_int()
                  _ => 0
                }
                if name.length() > 0 && length > 0 {
                  out.push((name, length))
                }
              }
              _ => ()
            }
          }
        _ => ()
      }
    _ => ()
  }
  out
}

///|
/// Parse Ensembl `/info/assembly` JSON (`top_level_region`) into
/// (seq_region_name, length), keeping chromosome-level entries.
pub fn bf_ensembl_assembly_chromsizes(json : String) -> Array[(String, Int32)] {
  let out : Array[(String, Int32)] = Array(capacity=0)
  match parse_json(json) {
    Some(JsonValue::JsonObj(obj)) =>
      match obj.get("top_level_region") {
        Some(JsonValue::JsonArr(regions)) =>
          for r in regions {
            match r {
              JsonValue::JsonObj(ro) => {
                let name = match ro.get("name") {
                  Some(JsonValue::JsonStr(s)) => s
                  _ => ""
                }
                let length = match ro.get("length") {
                  Some(JsonValue::JsonNum(n)) => n.to_int()
                  _ => 0
                }
                let coord = match ro.get("coord_system") {
                  Some(JsonValue::JsonStr(s)) => s
                  _ => "chromosome"
                }
                if name.length() > 0 && length > 0 && coord == "chromosome" {
                  out.push((name, length))
                }
              }
              _ => ()
            }
          }
        _ => ()
      }
    _ => ()
  }
  out
}

///|
/// Fetch chromsizes from NCBI Datasets by accession.
pub fn bf_fetch_chromsizes_from_ncbi(
  accession : String,
  fetch_url~ : FetchUrlFn? = None,
) -> Array[(String, Int32)] {
  match fetch_url {
    Some(fetcher) =>
      match fetcher(bf_ncbi_chromsizes_url(accession)) {
        Some(body) => bf_ncbi_sequence_reports_chromsizes(body)
        None => Array(capacity=0)
      }
    None => Array(capacity=0)
  }
}

///|
/// Fetch chromsizes from Ensembl REST by species (e.g. "homo_sapiens").
pub fn bf_fetch_chromsizes_from_ensembl(
  species : String,
  fetch_url~ : FetchUrlFn? = None,
) -> Array[(String, Int32)] {
  match fetch_url {
    Some(fetcher) =>
      match fetcher(bf_ensembl_chromsizes_url(species)) {
        Some(body) => bf_ensembl_assembly_chromsizes(body)
        None => Array(capacity=0)
      }
    None => Array(capacity=0)
  }
}
