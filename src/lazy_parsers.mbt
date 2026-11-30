// ============================================================================
// lazy_parsers — incremental record readers for plain (non-indexed) payloads.
//
// `BamBytesReader`, `VcfTextReader` and `BcfBytesReader` decode one record at
// a time from an in-memory payload. `parse_bam` / `parse_vcf` / `parse_bcf`
// still return aggregate structures (those types hold a record array by
// design), but they now drive these same incremental decoders, so a caller
// that only needs a prefix can stop early without touching the rest of the
// payload. The BGZF-backed `BamRecordReader` / `VcfRecordReader` /
// `BcfRecordReader` remain the streaming entry points for compressed input.
// ============================================================================

///|
/// Record-by-record reader over decompressed BAM bytes.
pub struct BamBytesReader {
  data : String
  header : BamHeader
  mut pos : Int32
}

///|
pub fn BamBytesReader::open(data : String) -> BamBytesReader raise BamError {
  if data.length() < 4 {
    raise BamError("BAM file too short")
  }
  for i = 0; i < 4; i = i + 1 {
    if data.unsafe_get(i).to_int() != bam_magic[i] {
      raise BamError("Invalid BAM magic number")
    }
  }
  let (header, pos) = parse_bam_header(data, 4)
  BamBytesReader::{ data, header, pos, }
}

///|
/// Header parsed at open time.
pub fn BamBytesReader::header(self : BamBytesReader) -> BamHeader {
  self.header
}

///|
/// Return the next record, or `None` at EOF (or a truncated trailing block).
pub fn BamBytesReader::next(self : BamBytesReader) -> BamRecord? raise BamError {
  let n = self.data.length()
  if self.pos + 4 > n {
    return None
  }
  let (block_size, body_pos) = read_int32_le(self.data, self.pos)
  if block_size < 0 || body_pos + block_size > n {
    return None
  }
  let (record, _) = parse_bam_record(self.data, body_pos, body_pos + block_size)
  self.pos = body_pos + block_size
  Some(record)
}

///|
/// Record-by-record reader over plain-text VCF content. Header lines are
/// consumed by `open`; records are decoded on demand by `next`.
pub struct VcfTextReader {
  content : String
  mut pos : Int32
  meta_headers : Array[VcfMetaHeader]
  mut fixed_header : VcfFixedHeader?
  mut samples : Array[String]
}

///|
fn vcf_text_next_line(content : String, pos : Int32) -> (StringView, Int32) {
  let n = content.length()
  let mut p = pos
  while p < n && content.unsafe_get(p).to_int() != '\n'.to_int() {
    p = p + 1
  }
  let next_pos = if p < n { p + 1 } else { n }
  (content[pos:p], next_pos)
}

///|
pub fn VcfTextReader::open(content : String) -> VcfTextReader {
  let reader = VcfTextReader::{
    content,
    pos: 0,
    meta_headers: [],
    fixed_header: None,
    samples: [],
  }
  let n = content.length()
  while reader.pos < n {
    let (line_view, next_pos) = vcf_text_next_line(content, reader.pos)
    let line = line_view.to_owned()
    if line.length() == 0 {
      reader.pos = next_pos
      continue
    }
    if line.unsafe_get(0).to_int() != '#'.to_int() {
      break
    }
    if line.length() > 1 && line.unsafe_get(1).to_int() == '#'.to_int() {
      match parse_vcf_meta_header(line) {
        Some(h) => reader.meta_headers.push(h)
        None => ()
      }
    } else {
      match parse_vcf_fixed_header(line) {
        Some(h) => {
          reader.fixed_header = Some(h)
          let names : Array[String] = Array(capacity=0)
          let mut j = 9
          while j < h.columns.length() {
            names.push(h.columns[j])
            j = j + 1
          }
          reader.samples = names
        }
        None => ()
      }
    }
    reader.pos = next_pos
  }
  reader
}

///|
pub fn VcfTextReader::meta_headers(
  self : VcfTextReader,
) -> Array[VcfMetaHeader] {
  self.meta_headers
}

///|
pub fn VcfTextReader::fixed_header(self : VcfTextReader) -> VcfFixedHeader? {
  self.fixed_header
}

///|
pub fn VcfTextReader::samples(self : VcfTextReader) -> Array[String] {
  self.samples
}

///|
/// Return the next record, or `None` at EOF. Malformed data lines are skipped,
/// matching `parse_vcf`.
pub fn VcfTextReader::next(self : VcfTextReader) -> VcfRecord? {
  let n = self.content.length()
  while self.pos < n {
    let (line_view, next_pos) = vcf_text_next_line(self.content, self.pos)
    let line = line_view.to_owned()
    self.pos = next_pos
    if line.length() == 0 || line.unsafe_get(0).to_int() == '#'.to_int() {
      continue
    }
    match parse_vcf_record(line, self.samples) {
      Some(rec) => return Some(rec)
      None => ()
    }
  }
  None
}

///|
/// Record-by-record reader over decompressed BCF bytes.
pub struct BcfBytesReader {
  data : String
  header : BcfHeader
  mut pos : Int32
}

///|
pub fn BcfBytesReader::open(data : String) -> BcfBytesReader raise BcfError {
  let header = parse_bcf_header(data)
  let pos = 9 + bcf_read_u32(data, 5)
  BcfBytesReader::{ data, header, pos, }
}

///|
pub fn BcfBytesReader::header(self : BcfBytesReader) -> BcfHeader {
  self.header
}

///|
/// Return the next record, or `None` at EOF.
pub fn BcfBytesReader::next(self : BcfBytesReader) -> BcfRecord? raise BcfError {
  if self.pos >= self.data.length() {
    return None
  }
  let (record, next_pos) = bcf_parse_record(self.data, self.pos, self.header)
  if next_pos <= self.pos {
    return None
  }
  self.pos = next_pos
  Some(record)
}
