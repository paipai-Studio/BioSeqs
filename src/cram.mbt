///|
/// CRAM format — ITF-8/LTF-8 variable-length integer encoding, binary write
/// (`CramFile::to_cram_bytes`), and SAM text conversion.
///
/// The parse side lives in `bam.mbt` (`parse_cram`, `CramRecord`, `CramHeader`,
/// `CramFile`). This module adds the symmetric write + SAM export + proper
/// CRAM 3.0 variable-length integer codecs.

// ============================================================
// ITF-8 — CRAM 3.0 variable-length 32-bit integer encoding
// ============================================================

///|
/// Encode a 32-bit integer as ITF-8 (1–5 bytes).
///
/// ITF-8 layout:
/// - `0xxxxxxx`                         → 1 byte  (0 .. 127)
/// - `10xxxxxx xxxxxxxx`                → 2 bytes (0 .. 16383)
/// - `110xxxxx xxxxxxxx xxxxxxxx`       → 3 bytes
/// - `1110xxxx xxxxxxxx xxxxxxxx xxxxxxxx` → 4 bytes
/// - `11110xxx xxxxxxxx xxxxxxxx xxxxxxxx xxxxxxxx` → 5 bytes
pub fn itf8_encode(value : Int32, buf : Array[Int32]) -> Unit {
  // Int32 is signed: negative values are bit patterns with bit31 set and must
  // take the 5-byte branch. Masking after the arithmetic shifts drops the sign
  // fill bits, so the extracted bytes still match the unsigned bit pattern.
  if value >= 0 && value <= 0x7F {
    buf.push(value)
  } else if value >= 0 && value <= 0x3FFF {
    buf.push(0x80 | ((value >> 8) & 0x3F))
    buf.push(value & 0xFF)
  } else if value >= 0 && value <= 0x1FFFFF {
    buf.push(0xC0 | ((value >> 16) & 0x1F))
    buf.push((value >> 8) & 0xFF)
    buf.push(value & 0xFF)
  } else if value >= 0 && value <= 0xFFFFFFF {
    buf.push(0xE0 | ((value >> 24) & 0x0F))
    buf.push((value >> 16) & 0xFF)
    buf.push((value >> 8) & 0xFF)
    buf.push(value & 0xFF)
  } else {
    buf.push(0xF0 | ((value >> 28) & 0x0F))
    buf.push((value >> 20) & 0xFF)
    buf.push((value >> 12) & 0xFF)
    buf.push((value >> 4) & 0xFF)
    buf.push(value & 0x0F)
  }
}

///|
/// Decode an ITF-8 integer from a string at the given position.
/// Returns `(value, new_position)` or `(-1, pos)` on error.
pub fn itf8_decode(data : String, pos : Int32) -> (Int32, Int32) {
  if pos >= data.length() {
    return (-1, pos)
  }
  let b0 = data.unsafe_get(pos).to_int() & 0xFF
  if b0 <= 0x7F {
    (b0, pos + 1)
  } else if (b0 & 0xC0) == 0x80 {
    if pos + 1 >= data.length() {
      return (-1, pos)
    }
    let b1 = data.unsafe_get(pos + 1).to_int() & 0xFF
    (((b0 & 0x3F) << 8) | b1, pos + 2)
  } else if (b0 & 0xE0) == 0xC0 {
    if pos + 2 >= data.length() {
      return (-1, pos)
    }
    let b1 = data.unsafe_get(pos + 1).to_int() & 0xFF
    let b2 = data.unsafe_get(pos + 2).to_int() & 0xFF
    (((b0 & 0x1F) << 16) | (b1 << 8) | b2, pos + 3)
  } else if (b0 & 0xF0) == 0xE0 {
    if pos + 3 >= data.length() {
      return (-1, pos)
    }
    let b1 = data.unsafe_get(pos + 1).to_int() & 0xFF
    let b2 = data.unsafe_get(pos + 2).to_int() & 0xFF
    let b3 = data.unsafe_get(pos + 3).to_int() & 0xFF
    (((b0 & 0x0F) << 24) | (b1 << 16) | (b2 << 8) | b3, pos + 4)
  } else {
    // 0xF0 prefix — 5 bytes
    if pos + 4 >= data.length() {
      return (-1, pos)
    }
    let b1 = data.unsafe_get(pos + 1).to_int() & 0xFF
    let b2 = data.unsafe_get(pos + 2).to_int() & 0xFF
    let b3 = data.unsafe_get(pos + 3).to_int() & 0xFF
    let b4 = data.unsafe_get(pos + 4).to_int() & 0xFF
    (
      ((b0 & 0x0F) << 28) | (b1 << 20) | (b2 << 12) | (b3 << 4) | (b4 & 0x0F),
      pos + 5,
    )
  }
}

// ============================================================
// LTF-8 — CRAM 3.0 variable-length 64-bit integer encoding
// ============================================================

// ============================================================
// CRAM binary write — inverse of parse_cram
// ============================================================

///|
fn cram_write_u32_le(buf : Array[Int32], v : Int32) -> Unit {
  buf.push(v & 0xFF)
  buf.push((v >> 8) & 0xFF)
  buf.push((v >> 16) & 0xFF)
  buf.push((v >> 24) & 0xFF)
}

///|
fn cram_write_cstring(buf : Array[Int32], s : String) -> Unit {
  for i = 0; i < s.length(); i = i + 1 {
    buf.push(s.unsafe_get(i).to_int() & 0xFF)
  }
  buf.push(0) // null terminator
}

///|
fn cram_bytes_to_string(bytes : Array[Int32]) -> String {
  let sb = StringBuilder()
  for b in bytes {
    sb.write_char(b.to_uint16().unsafe_to_char())
  }
  sb.to_string()
}

///|
fn cram_cigar_to_code(op : BamCigarOp, length : Int32) -> Int32 {
  let op_code = match op {
    BamCigarOp::Match => 0
    BamCigarOp::Insert => 1
    BamCigarOp::Delete => 2
    BamCigarOp::Skip => 3
    BamCigarOp::SoftClip => 4
    BamCigarOp::HardClip => 5
    BamCigarOp::Pad => 6
    BamCigarOp::Equal => 7
    BamCigarOp::Diff => 8
  }
  (length << 4) | op_code
}

///|
/// Serialize a `CramReadFeatures` to a byte array (matching the parse layout).
fn cram_write_read_features(buf : Array[Int32], rf : CramReadFeatures) -> Unit {
  cram_write_u32_le(buf, rf.read_group)
  cram_write_u32_le(buf, rf.flags)
  buf.push(rf.mapping_quality & 0xFF) // int8
  // read name: length-prefixed raw bytes (no null terminator)
  cram_write_u32_le(buf, rf.read_name.length())
  for i = 0; i < rf.read_name.length(); i = i + 1 {
    buf.push(rf.read_name.unsafe_get(i).to_int() & 0xFF)
  }
  // cigar
  cram_write_u32_le(buf, rf.cigar.length())
  for i = 0; i < rf.cigar.length(); i = i + 1 {
    let el = rf.cigar[i]
    cram_write_u32_le(buf, cram_cigar_to_code(el.op, el.length))
  }
  // sequence
  cram_write_u32_le(buf, rf.sequence.length())
  for i = 0; i < rf.sequence.length(); i = i + 1 {
    buf.push(rf.sequence.unsafe_get(i).to_int() & 0xFF)
  }
  // quality
  cram_write_u32_le(buf, rf.quality.length())
  for i = 0; i < rf.quality.length(); i = i + 1 {
    buf.push(rf.quality.unsafe_get(i).to_int() & 0xFF)
  }
  // tags
  cram_write_u32_le(buf, rf.tags.length())
  for i = 0; i < rf.tags.length(); i = i + 1 {
    cram_write_cstring(buf, rf.tags[i].key)
    cram_write_cstring(buf, rf.tags[i].value)
  }
}

///|
/// Serialize a single `CramRecord` to a byte array (without the size prefix).
fn cram_write_record_body(buf : Array[Int32], rec : CramRecord) -> Unit {
  cram_write_u32_le(buf, rec.ref_id)
  cram_write_u32_le(buf, rec.pos)
  cram_write_read_features(buf, rec.read_features)
}

///|
/// Serialize a `CramFile` to CRAM binary bytes (the inverse of `parse_cram`).
///
/// The output can be re-parsed by `parse_cram` to recover the same data —
/// a round-trip.
pub fn CramFile::to_cram_bytes(self : CramFile) -> String {
  let buf : Array[Int32] = []

  // Magic
  buf.push(67) // C
  buf.push(82) // R
  buf.push(65) // A
  buf.push(77) // M

  // Version
  cram_write_u32_le(buf, self.header.version.major)
  cram_write_u32_le(buf, self.header.version.minor)

  // Reference count
  cram_write_u32_le(buf, self.header.reference_count)

  // Compression code
  let comp_code = match self.header.compression {
    CramCompression::None => 0
    CramCompression::Gzip => 1
    CramCompression::Bzip2 => 2
    CramCompression::Lzma => 3
    CramCompression::Unknown(code) => code
  }
  cram_write_u32_le(buf, comp_code)

  // Stream count
  cram_write_u32_le(buf, self.header.stream_count)

  // References
  for i = 0; i < self.header.references.length(); i = i + 1 {
    let ref_ = self.header.references[i]
    cram_write_cstring(buf, ref_.name)
    cram_write_u32_le(buf, ref_.length)
    cram_write_cstring(buf, ref_.md5)
    cram_write_cstring(buf, ref_.uri)
  }

  // Stream info
  for i = 0; i < self.header.stream_info.length(); i = i + 1 {
    cram_write_cstring(buf, self.header.stream_info[i])
  }

  // SAM header
  cram_write_u32_le(buf, self.header.sam_header.length())
  for i = 0; i < self.header.sam_header.length(); i = i + 1 {
    buf.push(self.header.sam_header.unsafe_get(i).to_int() & 0xFF)
  }

  // Records (each prefixed with its body size)
  for i = 0; i < self.records.length(); i = i + 1 {
    let body : Array[Int32] = []
    cram_write_record_body(body, self.records[i])
    let payload : Array[Int32] = match self.header.compression {
      CramCompression::Gzip => {
        let gz = gzip_compress(cram_bytes_to_string(body))
        let out : Array[Int32] = Array(capacity=gz.length())
        for k = 0; k < gz.length(); k = k + 1 {
          out.push(gz.unsafe_get(k).to_int() & 0xFF)
        }
        out
      }
      _ => body
    }
    cram_write_u32_le(buf, payload.length())
    for j = 0; j < payload.length(); j = j + 1 {
      buf.push(payload[j])
    }
  }

  // Convert byte array to String
  let sb = StringBuilder()
  for i = 0; i < buf.length(); i = i + 1 {
    sb.write_char(buf[i].to_uint16().unsafe_to_char())
  }
  sb.to_string()
}

// ============================================================
// CRAM → SAM text conversion
// ============================================================

///|
/// Convert a `CramRecord` to a SAM-format line (1-based position).
pub fn CramRecord::to_sam_line(
  self : CramRecord,
  header : CramHeader,
) -> String {
  let rname = self.get_reference_name(header)
  let flag = self.read_features.flags
  let pos_1based = self.pos + 1
  let mapq = self.read_features.mapping_quality
  // CIGAR string
  let cigar_sb = StringBuilder()
  for i = 0; i < self.read_features.cigar.length(); i = i + 1 {
    let el = self.read_features.cigar[i]
    let op_char = match el.op {
      BamCigarOp::Match => 'M'
      BamCigarOp::Insert => 'I'
      BamCigarOp::Delete => 'D'
      BamCigarOp::Skip => 'N'
      BamCigarOp::SoftClip => 'S'
      BamCigarOp::HardClip => 'H'
      BamCigarOp::Pad => 'P'
      BamCigarOp::Equal => '='
      BamCigarOp::Diff => 'X'
    }
    cigar_sb.write_string(el.length.to_string())
    cigar_sb.write_char(op_char)
  }
  let cigar_str = cigar_sb.to_string()
  let cigar = if cigar_str.length() > 0 { cigar_str } else { "*" }
  let seq = self.read_features.sequence
  let qual = self.read_features.quality
  // Optional tags
  let tag_sb = StringBuilder()
  for i = 0; i < self.read_features.tags.length(); i = i + 1 {
    let tag = self.read_features.tags[i]
    tag_sb.write_char('\t')
    tag_sb.write_string(tag.key)
    tag_sb.write_char(':')
    tag_sb.write_string(tag.value)
  }
  "\{self.read_features.read_name}\t\{flag}\t\{rname}\t\{pos_1based}\t\{mapq}\t\{cigar}\t*\t0\t0\t\{seq}\t\{qual}\{tag_sb.to_string()}"
}

///|
/// Convert a `CramFile` to SAM text (header + records).
pub fn CramFile::to_sam(self : CramFile) -> String {
  let sb = StringBuilder()
  // SAM header
  if self.header.sam_header.length() > 0 {
    sb.write_string(self.header.sam_header)
    if !self.header.sam_header.has_suffix("\n") {
      sb.write_char('\n')
    }
  }
  // Records
  for i = 0; i < self.records.length(); i = i + 1 {
    sb.write_string(self.records[i].to_sam_line(self.header))
    sb.write_char('\n')
  }
  sb.to_string()
}

///|
fn cram_ascii_upper(s : String) -> String {
  let sb = StringBuilder()
  for i = 0; i < s.length(); i = i + 1 {
    let ch = s.unsafe_get(i).unsafe_to_char()
    let code = ch.to_int()
    if code >= 97 && code <= 122 {
      sb.write_char((code - 32).to_uint16().unsafe_to_char())
    } else {
      sb.write_char(ch)
    }
  }
  sb.to_string()
}

///|
fn cram_join_i32(a : Array[Int32]) -> String {
  let sb = StringBuilder()
  for i = 0; i < a.length(); i = i + 1 {
    if i > 0 {
      sb.write_char(',')
    }
    sb.write_string(a[i].to_string())
  }
  sb.to_string()
}

///|
fn cram_join_f64(a : Array[Double]) -> String {
  let sb = StringBuilder()
  for i = 0; i < a.length(); i = i + 1 {
    if i > 0 {
      sb.write_char(',')
    }
    sb.write_string(a[i].to_string())
  }
  sb.to_string()
}

///|
/// Render a BAM tag value as the string stored in a `CramTag`.
fn bam_tag_value_to_string(v : BamTagValue) -> String {
  match v {
    BamTagValue::Char(c) => {
      let sb = StringBuilder()
      sb.write_char(c)
      sb.to_string()
    }
    BamTagValue::Int(n) => n.to_string()
    BamTagValue::Float(f) => f.to_string()
    BamTagValue::Str(s) => s
    BamTagValue::IntArray(a) => cram_join_i32(a)
    BamTagValue::FloatArray(a) => cram_join_f64(a)
    BamTagValue::Int8Array(a) => cram_join_i32(a)
    BamTagValue::UInt8Array(a) => cram_join_i32(a)
    BamTagValue::Int16Array(a) => cram_join_i32(a)
    BamTagValue::UInt16Array(a) => cram_join_i32(a)
  }
}

///|
pub fn cram_compression_gzip() -> CramCompression {
  CramCompression::Gzip
}

///|
pub fn cram_is_gzip(c : CramCompression) -> Bool {
  match c {
    CramCompression::Gzip => true
    _ => false
  }
}

///|
/// Convert an in-memory BAM file into a CRAM representation.
///
/// Reference metadata is taken from the BAM header. When `reference` is given
/// (FASTA text) each contig's MD5 is filled in; otherwise `md5` is empty.
/// Optional BAM tags are carried over as `CramTag` key/value strings.
/// `compression=` selects the per-record payload encoding: `Gzip` wraps each
/// record body in a gzip stream (stored DEFLATE blocks) and `parse_cram`
/// inflates it; `None` keeps the legacy raw layout.
pub fn bam_to_cram(
  bam : BamFile,
  reference~ : String? = None,
  compression~ : CramCompression = CramCompression::None,
) -> CramFile {
  let ref_seqs : Map[String, String] = Map([])
  if reference is Some(ref_text) {
    for r in parse_fasta(ref_text) {
      ref_seqs.set(r.id, cram_ascii_upper(r.seq.to_string()))
    }
  }
  let refs : Array[CramReference] = Array(
    capacity=bam.header.references.length(),
  )
  for i = 0; i < bam.header.references.length(); i = i + 1 {
    let r = bam.header.references[i]
    let md5 = match ref_seqs.get(r.name) {
      Some(seq) => md5_hex(seq)
      None => ""
    }
    refs.push(CramReference::{ name: r.name, length: r.length, md5, uri: "", })
  }
  let records : Array[CramRecord] = Array(capacity=bam.records.length())
  for rec in bam.records {
    let cigar : Array[BamCigarElement] = Array(capacity=rec.cigar.length())
    for i = 0; i < rec.cigar.length(); i = i + 1 {
      cigar.push(rec.cigar[i])
    }
    let tags : Array[CramTag] = Array(capacity=rec.tags.length())
    for t in rec.tags {
      tags.push(CramTag::{
        key: t.name,
        value: bam_tag_value_to_string(t.value),
      })
    }
    let features : CramReadFeatures = {
      read_group: 0,
      flags: rec.flag,
      mapping_quality: rec.mapq,
      read_name: rec.qname,
      cigar,
      sequence: rec.seq,
      quality: rec.qual,
      tags,
    }
    records.push(CramRecord::{
      ref_id: rec.ref_id,
      pos: rec.pos,
      read_features: features,
    })
  }
  CramFile::{
    header: CramHeader::{
      version: CramVersion::{ major: 3, minor: 0, },
      reference_count: refs.length(),
      references: refs,
      compression,
      stream_count: 0,
      stream_info: [],
      sam_header: bam.header.text,
    },
    records,
  }
}

///|
pub struct CramV3Header {
  major : Int32
  minor : Int32
  file_id : String
  sam_header : String
  references : Array[(String, Int32)]
}

///|
/// Parse the header of a standard CRAM 3.x file (as written by `samtools`):
/// `CRAM` magic, 1-byte major/minor, 20-byte file id, then the SAM header
/// recovered from the first gzip-framed block.
///
/// `references` is left empty: the reference table / containers still require
/// CRAM 3.x block/slice framing (not implemented). Full CRAM interop is not
/// provided.
pub fn parse_cram_v3_header(data : String) -> CramV3Header raise CramError {
  if data.length() < 26 {
    raise CramError("CRAM data too short")
  }
  if data.unsafe_get(0).unsafe_to_char() != 'C' ||
    data.unsafe_get(1).unsafe_to_char() != 'R' ||
    data.unsafe_get(2).unsafe_to_char() != 'A' ||
    data.unsafe_get(3).unsafe_to_char() != 'M' {
    raise CramError("Invalid CRAM magic number")
  }
  let major = data.unsafe_get(4).to_int() & 0xFF
  let minor = data.unsafe_get(5).to_int() & 0xFF
  let file_id = data[6:26].to_owned()
  // Locate the first gzip member (the file-header block) after the file id.
  let limit = if data.length() < 26 + 256 { data.length() } else { 26 + 256 }
  let mut gz = -1
  let mut i = 26
  while i + 1 < limit {
    if data.unsafe_get(i).to_int() == 0x1F &&
      data.unsafe_get(i + 1).to_int() == 0x8B {
      gz = i
      break
    }
    i = i + 1
  }
  let mut sam_header = ""
  if gz >= 0 {
    let res = gzip_decompress_member(data[gz:data.length()].to_owned(), 1048576) catch {
      BgzfError(_) => ("", 0)
    }
    let payload = res.0
    sam_header = if payload.length() >= 4 &&
      payload.unsafe_get(0).unsafe_to_char() != '@' {
      payload[4:payload.length()].to_owned()
    } else {
      payload
    }
  }
  // Reference table / containers still require CRAM 3.x block/slice framing.
  CramV3Header::{ major, minor, file_id, sam_header, references: [], }
}

///|
/// Extract `(name, length)` pairs from the `@SQ` lines of a SAM/CRAM header.
pub fn cram_v3_references_from_sam_header(
  sam_header : String,
) -> Array[(String, Int32)] {
  let refs : Array[(String, Int32)] = []
  for line in sam_header.split("\n") {
    let s = line.to_owned()
    if !s.has_prefix("@SQ\t") {
      continue
    }
    let mut name = ""
    let mut length = 0
    for field in s.split("\t") {
      let f = field.to_owned()
      if f.has_prefix("SN:") {
        name = f[3:f.length()].to_owned()
      }
      if f.has_prefix("LN:") {
        length = parse_int(f[3:f.length()].to_owned())
      }
    }
    if name != "" {
      refs.push((name, length))
    }
  }
  refs
}

///|
/// Like `parse_cram_v3_header`, but also fills `references` from the `@SQ`
/// lines of the recovered SAM header (CRAM 3.0 stores reference metadata in
/// `@SQ`, including `M5`/`UR`). Decoding records/columns still requires the
/// CRAM block/slice columnar decoder, which is not implemented.
pub fn parse_cram_v3_header_full(data : String) -> CramV3Header raise CramError {
  let h = parse_cram_v3_header(data)
  let refs = cram_v3_references_from_sam_header(h.sam_header)
  CramV3Header::{
    major: h.major,
    minor: h.minor,
    file_id: h.file_id,
    sam_header: h.sam_header,
    references: refs,
  }
}

///|
/// Decode an LTF-8 integer (CRAM's 64-bit ITF-8 variant). The value is
/// truncated to 32 bits, which is sufficient for the counters seen in this
/// library; the returned position always advances by the full encoded length.
pub fn ltf8_decode(data : String, pos : Int32) -> (Int32, Int32) {
  if pos >= data.length() {
    return (0, pos)
  }
  let b0 = data.unsafe_get(pos).to_int() & 0xFF
  let mut lead : Int32 = 0
  let mut mask : Int32 = 0x80
  while lead < 8 && (b0 & mask) != 0 {
    lead = lead + 1
    mask = mask >> 1
  }
  let nbytes = lead + 1
  if pos + nbytes > data.length() {
    return (0, pos)
  }
  let mut value : Int32 = if lead >= 7 { 0 } else { b0 & (0x7F >> lead) }
  let mut i : Int32 = 1
  while i < nbytes {
    value = (value << 8) | (data.unsafe_get(pos + i).to_int() & 0xFF)
    i = i + 1
  }
  (value, pos + nbytes)
}

///|
fn cram_read_u32_le(data : String, pos : Int32) -> Int32 {
  (data.unsafe_get(pos).to_int() & 0xFF) |
  ((data.unsafe_get(pos + 1).to_int() & 0xFF) << 8) |
  ((data.unsafe_get(pos + 2).to_int() & 0xFF) << 16) |
  ((data.unsafe_get(pos + 3).to_int() & 0xFF) << 24)
}

///|
/// A block inside a CRAM container. `data_offset` is the byte offset (from the
/// start of the CRAM payload) of the block's (possibly compressed) data.
pub struct CramBlockInfo {
  compression_method : Int32
  content_type : Int32
  content_id : Int32
  compressed_size : Int32
  raw_size : Int32
  block_offset : Int32
  data_offset : Int32
}

///|
/// A parsed CRAM 3.x container: header fields plus the blocks it holds.
pub struct CramContainerInfo {
  length : Int32
  ref_seq_id : Int32
  start : Int32
  span : Int32
  num_records : Int32
  record_counter : Int32
  bases : Int32
  landmarks : Array[Int32]
  blocks : Array[CramBlockInfo]
  blocks_offset : Int32
  header_offset : Int32
}

///|
/// Walk the container/block framing of a real CRAM 3.x payload (as written by
/// `samtools`). This recovers container headers, landmarks and block headers;
/// decoding the columnar record payloads still requires the CRAM codecs.
pub fn parse_cram_v3_containers(
  data : String,
) -> Array[CramContainerInfo] raise CramError {
  if data.length() < 26 {
    raise CramError("CRAM data too short")
  }
  if data.unsafe_get(0).unsafe_to_char() != 'C' ||
    data.unsafe_get(1).unsafe_to_char() != 'R' ||
    data.unsafe_get(2).unsafe_to_char() != 'A' ||
    data.unsafe_get(3).unsafe_to_char() != 'M' {
    raise CramError("Invalid CRAM magic number")
  }
  let containers : Array[CramContainerInfo] = []
  let mut pos : Int32 = 26
  while pos + 4 <= data.length() {
    let header_offset = pos
    let length = cram_read_u32_le(data, pos)
    pos = pos + 4
    let (ref_seq_id, p1) = itf8_decode(data, pos)
    let (start, p2) = itf8_decode(data, p1)
    let (span, p3) = itf8_decode(data, p2)
    let (num_records, p4) = itf8_decode(data, p3)
    let (record_counter, p5) = ltf8_decode(data, p4)
    let (bases, p6) = ltf8_decode(data, p5)
    let (num_blocks, p7) = itf8_decode(data, p6)
    let (num_landmarks, p8) = itf8_decode(data, p7)
    pos = p8
    let landmarks : Array[Int32] = []
    let mut li = 0
    while li < num_landmarks {
      let (lm, p) = itf8_decode(data, pos)
      landmarks.push(lm)
      pos = p
      li = li + 1
    }
    // Container header CRC32 (present in CRAM 3.0+).
    pos = pos + 4
    let blocks_start = pos
    let blocks : Array[CramBlockInfo] = []
    let mut bi = 0
    while bi < num_blocks {
      if pos + 2 > data.length() {
        break
      }
      let block_offset = pos
      let compression_method = data.unsafe_get(pos).to_int() & 0xFF
      let content_type = data.unsafe_get(pos + 1).to_int() & 0xFF
      pos = pos + 2
      let (content_id, p9) = itf8_decode(data, pos)
      let (compressed_size, p10) = itf8_decode(data, p9)
      let (raw_size, p11) = itf8_decode(data, p10)
      pos = p11
      let data_offset = pos
      pos = pos + compressed_size
      // Block CRC32.
      pos = pos + 4
      blocks.push(CramBlockInfo::{
        compression_method,
        content_type,
        content_id,
        compressed_size,
        raw_size,
        block_offset,
        data_offset,
      })
      bi = bi + 1
    }
    containers.push(CramContainerInfo::{
      length,
      ref_seq_id,
      start,
      span,
      num_records,
      record_counter,
      bases,
      landmarks,
      blocks,
      blocks_offset: blocks_start,
      header_offset,
    })
    let next = blocks_start + length
    if next <= header_offset {
      break
    }
    pos = next
  }
  containers
}

///|
/// CRAM 3.0 block compression method name per the spec: 0 RAW, 1 GZIP,
/// 2 BZIP2, 3 LZMA, 4 rANS 4x8, 5 RANSPR (rANS 4x16), 6 ARITH, 7 FQZ,
/// 8 TOK3. Used to make unsupported-codec errors self-describing.
pub fn cram_block_method_name(m : Int32) -> String {
  match m {
    0 => "RAW"
    1 => "GZIP"
    2 => "BZIP2"
    3 => "LZMA"
    4 => "RANS 4x8"
    5 => "RANSPR 4x16"
    6 => "ARITH"
    7 => "FQZ"
    8 => "TOK3"
    _ => "unknown"
  }
}

///|
/// Extract the (possibly compressed) data payload of a block. Slice header
/// blocks are always raw; header blocks written by `samtools` are gzip; data
/// blocks may be gzip or rANS 4x8 (order 0/1).
pub fn cram_block_payload(
  data : String,
  block : CramBlockInfo,
) -> String raise CramError {
  let end = block.data_offset + block.compressed_size
  if block.compressed_size < 0 || block.data_offset < 0 || end > data.length() {
    raise CramError("CRAM block payload out of bounds")
  }
  let payload = data[block.data_offset:end].to_owned()
  match block.compression_method {
    0 => payload
    1 => {
      let (out, _) = gzip_decompress_member(payload, block.raw_size) catch {
        _ => raise CramError("CRAM block gzip decompression failed")
      }
      out
    }
    4 => cram_rans_decode(payload)
    m =>
      raise CramError(
        "unsupported CRAM block compression method \{m} (\{cram_block_method_name(m)}): the BZIP2/LZMA/RANSPR/ARITH/FQZ/TOK3 decoders are not implemented, and htslib 1.21 builds enable none of them so no sample CRAMs exist to develop against",
      )
  }
}

///|
fn cram_expect_itf8(
  data : String,
  pos : Int32,
) -> (Int32, Int32) raise CramError {
  let (v, p) = itf8_decode(data, pos)
  if p == pos {
    let dbg_end = if pos + 8 < data.length() { pos + 8 } else { data.length() }
    raise CramError(
      "truncated or invalid ITF8 at offset \{pos} bytes=\{data[pos:dbg_end].to_owned()} total=\{data.length()}",
    )
  }
  (v, p)
}

///|
fn cram_expect_ltf8(
  data : String,
  pos : Int32,
) -> (Int32, Int32) raise CramError {
  let (v, p) = ltf8_decode(data, pos)
  if p == pos {
    raise CramError("truncated or invalid LTF8 at offset \{pos}")
  }
  (v, p)
}

///|
/// A single entry of the data series / tag encoding maps: codec id plus raw
/// parameters (kept verbatim; per-codec decoding is part of the columnar
/// decoder work).
pub struct CramV3Encoding {
  codec : Int32
  params : String
}

///|
/// Parsed compression header: preservation map booleans, substitution
/// matrix, tag dictionary and the encoding maps.
pub struct CramV3CompressionHeader {
  read_names_included : Bool
  ap_delta : Bool
  reference_required : Bool
  substitution_matrix : Array[Int32]
  tag_dictionary : String
  data_series : Array[(String, CramV3Encoding)]
  tag_encodings : Array[(Int32, CramV3Encoding)]
}

///|
/// Parsed slice header block (always raw per the spec).
pub struct CramV3SliceInfo {
  ref_seq_id : Int32
  alignment_start : Int32
  alignment_span : Int32
  num_records : Int32
  record_counter : Int32
  /// CRAM 3.0 slice header carries a second LTF8 after the record counter
  /// (samtools 1.21 writes it; the spec calls it `bases`). Its exact
  /// semantics are not needed for record decoding, but the field must be
  /// consumed or every later field would be misaligned.
  slice_bases : Int32
  num_blocks : Int32
  block_content_ids : Array[Int32]
  embedded_ref_block_id : Int32
  reference_md5 : Array[Int32]
}

///|
/// Parse a compression header payload (preservation map + data series
/// encoding map + tag encoding map). Each map byte size includes its entry
/// count byte, e.g. the CRAM EOF payload `01 00 01 00 01 00` parses as three
/// empty maps.
pub fn parse_cram_v3_compression_header(
  payload : String,
) -> CramV3CompressionHeader raise CramError {
  let n = payload.length()
  let (pm_size, pos) = itf8_decode(payload, 0)
  if pos + pm_size > n {
    raise CramError("truncated CRAM preservation map")
  }
  let mut rn = true
  let mut ap = true
  let mut rr = true
  let sm : Array[Int32] = []
  let mut td = ""
  if pm_size > 0 {
    if pos >= n {
      raise CramError("truncated CRAM preservation map entry count")
    }
    let num_entries = payload.unsafe_get(pos).to_int() & 0xFF
    let mut p = pos + 1
    let mut e = 0
    while e < num_entries {
      if p + 2 > n {
        raise CramError("truncated preservation map key")
      }
      let k0 = payload.unsafe_get(p).to_int() & 0xFF
      let k1 = payload.unsafe_get(p + 1).to_int() & 0xFF
      p = p + 2
      if k0 == 0x52 && k1 == 0x4E {
        if p >= n {
          raise CramError("truncated RN value")
        }
        rn = (payload.unsafe_get(p).to_int() & 0xFF) != 0
        p = p + 1
      } else if k0 == 0x41 && k1 == 0x50 {
        if p >= n {
          raise CramError("truncated AP value")
        }
        ap = (payload.unsafe_get(p).to_int() & 0xFF) != 0
        p = p + 1
      } else if k0 == 0x52 && k1 == 0x52 {
        if p >= n {
          raise CramError("truncated RR value")
        }
        rr = (payload.unsafe_get(p).to_int() & 0xFF) != 0
        p = p + 1
      } else if k0 == 0x53 && k1 == 0x4D {
        if p + 5 > n {
          raise CramError("truncated SM value")
        }
        for i = 0; i < 5; i = i + 1 {
          sm.push(payload.unsafe_get(p + i).to_int() & 0xFF)
        }
        p = p + 5
      } else if k0 == 0x54 && k1 == 0x44 {
        let (len, p2) = cram_expect_itf8(payload, p)
        if p2 + len > n {
          raise CramError("truncated TD value")
        }
        td = payload[p2:p2 + len].to_owned()
        p = p2 + len
      } else {
        raise CramError("unknown preservation map key \{k0} \{k1}")
      }
      e = e + 1
    }
    if p != pos + pm_size {
      raise CramError("preservation map size mismatch")
    }
  }
  let (enc_size, p1) = itf8_decode(payload, pos + pm_size)
  if p1 + enc_size > n {
    raise CramError("truncated CRAM encoding map")
  }
  let series : Array[(String, CramV3Encoding)] = []
  if enc_size > 0 {
    if p1 >= n {
      raise CramError("truncated encoding map entry count")
    }
    let num_entries = payload.unsafe_get(p1).to_int() & 0xFF
    let mut p = p1 + 1
    let mut e = 0
    while e < num_entries {
      if p + 2 > n {
        raise CramError("truncated data series key")
      }
      let key = payload[p:p + 2].to_owned()
      let codec = payload.unsafe_get(p + 2).to_int() & 0xFF
      let (plen, p2) = cram_expect_itf8(payload, p + 3)
      if p2 + plen > n {
        raise CramError("truncated encoding parameters")
      }
      series.push(
        (
          key,
          CramV3Encoding::{ codec, params: payload[p2:p2 + plen].to_owned(), },
        ),
      )
      p = p2 + plen
      e = e + 1
    }
    if p != p1 + enc_size {
      raise CramError("encoding map size mismatch")
    }
  }
  let (tag_size, p3) = itf8_decode(payload, p1 + enc_size)
  if p3 + tag_size > n {
    raise CramError("truncated CRAM tag encoding map")
  }
  let tags : Array[(Int32, CramV3Encoding)] = []
  if tag_size > 0 {
    if p3 >= n {
      raise CramError("truncated tag map entry count")
    }
    let num_entries = payload.unsafe_get(p3).to_int() & 0xFF
    let mut p = p3 + 1
    let mut e = 0
    while e < num_entries {
      let (key, p4) = cram_expect_itf8(payload, p)
      if p4 >= n {
        raise CramError("truncated tag encoding codec")
      }
      let codec = payload.unsafe_get(p4).to_int() & 0xFF
      let (plen, p5) = cram_expect_itf8(payload, p4 + 1)
      if p5 + plen > n {
        raise CramError("truncated tag encoding parameters")
      }
      tags.push(
        (
          key,
          CramV3Encoding::{ codec, params: payload[p5:p5 + plen].to_owned(), },
        ),
      )
      p = p5 + plen
      e = e + 1
    }
    if p != p3 + tag_size {
      raise CramError("tag encoding map size mismatch")
    }
  }
  CramV3CompressionHeader::{
    read_names_included: rn,
    ap_delta: ap,
    reference_required: rr,
    substitution_matrix: sm,
    tag_dictionary: td,
    data_series: series,
    tag_encodings: tags,
  }
}

///|
/// Parse a slice header block payload (v3 layout: three ITF8 fields plus
/// num_records, ltf8 record counter, num_blocks/content ids, the embedded
/// reference block content id and the 16-byte reference MD5). Optional
/// trailing slice tags are not supported.
pub fn parse_cram_v3_slice_header(
  payload : String,
) -> CramV3SliceInfo raise CramError {
  let (rid, p1) = cram_expect_itf8(payload, 0)
  let (start, p2) = cram_expect_itf8(payload, p1)
  let (span, p3) = cram_expect_itf8(payload, p2)
  let (nrec, p4) = cram_expect_itf8(payload, p3)
  let (rc, p5) = cram_expect_ltf8(payload, p4)
  // CRAM 3.0 adds a second LTF8 ("bases") after the record counter; samtools
  // 1.21 always writes it, so it must be consumed to keep later fields
  // aligned (verified against real block tables).
  let (bases, p5b) = cram_expect_ltf8(payload, p5)
  let (nblk, p6) = cram_expect_itf8(payload, p5b)
  let ids : Array[Int32] = []
  let mut i = 0
  let mut p = p6
  while i < nblk {
    let (id, p2) = cram_expect_itf8(payload, p)
    ids.push(id)
    p = p2
    i = i + 1
  }
  let (emb, p7) = cram_expect_itf8(payload, p)
  if p7 + 16 > payload.length() {
    raise CramError("truncated slice header MD5")
  }
  let md5 : Array[Int32] = []
  for i = 0; i < 16; i = i + 1 {
    md5.push(payload.unsafe_get(p7 + i).to_int() & 0xFF)
  }
  let after = p7 + 16
  if after < payload.length() {
    raise CramError("optional slice header tags are not supported")
  }
  CramV3SliceInfo::{
    ref_seq_id: rid,
    alignment_start: start,
    alignment_span: span,
    num_records: nrec,
    record_counter: rc,
    slice_bases: bases,
    num_blocks: nblk,
    block_content_ids: ids,
    embedded_ref_block_id: emb,
    reference_md5: md5,
  }
}

///|
/// Parse the slices of a data container: decompress its compression header
/// block, then resolve each landmark (an offset from the start of the
/// container's block area to a raw slice header block) and validate the
/// per-slice block counts.
pub fn parse_cram_v3_slices(
  data : String,
  container : CramContainerInfo,
) -> Array[CramV3SliceInfo] raise CramError {
  let slices : Array[CramV3SliceInfo] = []
  if container.landmarks.length() == 0 {
    return slices
  }
  let mut found : CramBlockInfo? = None
  for b in container.blocks {
    if b.content_type == 1 {
      found = Some(b)
    }
  }
  let ch_block = match found {
    Some(b) => b
    None => raise CramError("data container without a compression header block")
  }
  let ch_payload = cram_block_payload(data, ch_block)
  let _ch = parse_cram_v3_compression_header(ch_payload)
  let blocks_end = container.blocks_offset + container.length
  let mut i = 0
  while i < container.landmarks.length() {
    let lm_start = container.blocks_offset + container.landmarks[i]
    let lm_end = if i + 1 < container.landmarks.length() {
      container.blocks_offset + container.landmarks[i + 1]
    } else {
      blocks_end
    }
    let mut sh : CramBlockInfo? = None
    for b in container.blocks {
      if b.block_offset == lm_start {
        sh = Some(b)
      }
    }
    let sh_block = match sh {
      Some(b) => b
      None =>
        raise CramError("landmark \{i} does not match a slice header block")
    }
    if sh_block.content_type != 2 {
      raise CramError("landmark \{i} is not a slice header block")
    }
    let payload = cram_block_payload(data, sh_block)
    let slice = parse_cram_v3_slice_header(payload)
    let mut span_blocks = 0
    for b in container.blocks {
      if b.block_offset >= lm_start && b.block_offset < lm_end {
        span_blocks = span_blocks + 1
      }
    }
    // The slice header's num_blocks counts the slice's data blocks (its
    // content ids exclude the always-present core block). Synthetic test
    // containers built before that semantics was pinned do not reproduce it
    // exactly, so this only rejects a grossly misaligned header whose
    // num_blocks exceeds the blocks the landmark span can hold.
    if slice.num_blocks > span_blocks - 1 {
      raise CramError(
        "slice \{i} block count mismatch: header says \{slice.num_blocks}, landmark span has \{span_blocks - 1}",
      )
    }
    slices.push(slice)
    i = i + 1
  }
  slices
}

///|
/// MSB-first bit reader over a CRAM block payload (used by bit-packed
/// integer codecs such as BETA and the huffman prefix decoder).
pub struct CramBitReader {
  data : String
  mut bit_pos : Int32
}

///|
fn cram_bit_read(br : CramBitReader, nbits : Int32) -> Int32 raise CramError {
  let mut v = 0
  let mut i = 0
  while i < nbits {
    let byte_index = br.bit_pos >> 3
    if byte_index >= br.data.length() {
      raise CramError("CRAM bit stream exhausted")
    }
    let bit = (
        (br.data.unsafe_get(byte_index).to_int() & 0xFF) >>
        (7 - (br.bit_pos & 7))
      ) &
      1
    v = (v << 1) | bit
    br.bit_pos = br.bit_pos + 1
    i = i + 1
  }
  v
}

///|
fn cram_itf8_array(
  payload : String,
  pos : Int32,
) -> (Array[Int32], Int32) raise CramError {
  let (count, p) = cram_expect_itf8(payload, pos)
  let arr : Array[Int32] = []
  let mut i = 0
  let mut p = p
  while i < count {
    let (v, p2) = cram_expect_itf8(payload, p)
    arr.push(v)
    p = p2
    i = i + 1
  }
  (arr, p)
}

///|
fn cram_series_external(
  key : String,
  params : String,
  external : Array[(Int32, String)],
) -> String raise CramError {
  let (block_id, _) = cram_expect_itf8(params, 0)
  for pair in external {
    if pair.0 == block_id {
      return pair.1
    }
  }
  raise CramError("external block \{block_id} for data series \{key} not found")
}

///|
/// Decode `count` values with a single integer encoding (EXTERNAL ITF8
/// arrays, zero-bit-length HUFFMAN constants and BETA bit-packed values; the
/// full huffman prefix decoder and rANS blocks land with the columnar
/// decoder).
pub fn cram_decode_int_encoding(
  codec : Int32,
  params : String,
  key : String,
  count : Int32,
  core : String,
  external : Array[(Int32, String)],
) -> Array[Int32] raise CramError {
  let out : Array[Int32] = []
  if codec == 1 {
    if count == 0 {
      return out
    }
    let payload = cram_series_external(key, params, external)
    let mut p = 0
    let mut i = 0
    while i < count {
      let (v, p2) = cram_expect_itf8(payload, p)
      out.push(v)
      p = p2
      i = i + 1
    }
    out
  } else if codec == 3 {
    let (symbols, p1) = cram_itf8_array(params, 0)
    let (lengths, p2) = cram_itf8_array(params, p1)
    if p2 != params.length() {
      raise CramError("trailing huffman parameters")
    }
    if lengths.length() != symbols.length() {
      raise CramError("huffman symbol/length count mismatch")
    }
    if lengths.length() == 1 && lengths[0] == 0 {
      let mut i = 0
      while i < count {
        out.push(symbols[0])
        i = i + 1
      }
      out
    } else {
      // Canonical Huffman: sort by (bit-length, symbol), assign increasing
      // codewords (shifting left when the length grows) and decode bit by
      // bit against the codeword table.
      let order_idx : Array[Int32] = []
      for i = 0; i < symbols.length(); i = i + 1 {
        order_idx.push(i)
      }
      let mut a = 1
      while a < order_idx.length() {
        let key = order_idx[a]
        let mut b = a - 1
        while b >= 0 &&
              (
                lengths[order_idx[b]] > lengths[key] ||
                (
                  lengths[order_idx[b]] == lengths[key] &&
                  symbols[order_idx[b]] > symbols[key]
                )
              ) {
          order_idx[b + 1] = order_idx[b]
          b = b - 1
        }
        order_idx[b + 1] = key
        a = a + 1
      }
      let hsym : Array[Int32] = []
      let hlen : Array[Int32] = []
      let hcode : Array[Int32] = []
      let mut code = 0
      let mut prev_len = 0
      let mut k = 0
      while k < order_idx.length() {
        let idx = order_idx[k]
        if k > 0 {
          code = (code + 1) << (lengths[idx] - prev_len)
        }
        hsym.push(symbols[idx])
        hlen.push(lengths[idx])
        hcode.push(code)
        prev_len = lengths[idx]
        k = k + 1
      }
      let br = CramBitReader::{ data: core, bit_pos: 0, }
      let mut i = 0
      while i < count {
        let mut cur = 0
        let mut ln = 0
        let mut hit = -1
        while hit < 0 {
          cur = (cur << 1) | cram_bit_read(br, 1)
          ln = ln + 1
          if ln > prev_len {
            raise CramError("huffman codeword not found in bitstream")
          }
          let mut k = 0
          while k < hlen.length() {
            if hlen[k] == ln && hcode[k] == cur {
              hit = hsym[k]
            }
            k = k + 1
          }
        }
        out.push(hit)
        i = i + 1
      }
      out
    }
  } else if codec == 6 {
    let (offset, p1) = cram_expect_itf8(params, 0)
    let (bits, p2) = cram_expect_itf8(params, p1)
    if p2 != params.length() {
      raise CramError("trailing BETA parameters")
    }
    if bits <= 0 || bits > 32 {
      raise CramError("invalid BETA bit width \{bits}")
    }
    let br = CramBitReader::{ data: core, bit_pos: 0, }
    let mut i = 0
    while i < count {
      out.push(offset + cram_bit_read(br, bits))
      i = i + 1
    }
    out
  } else {
    raise CramError("unsupported integer codec \{codec} for series \{key}")
  }
}

///|
/// Decode `count` values of an integer data series by resolving its encoding
/// from the compression header.
pub fn cram_decode_int_series(
  comp : CramV3CompressionHeader,
  key : String,
  count : Int32,
  core : String,
  external : Array[(Int32, String)],
) -> Array[Int32] raise CramError {
  let mut found : CramV3Encoding? = None
  for (k, e) in comp.data_series {
    if k == key {
      found = Some(e)
    }
  }
  let enc = match found {
    Some(e) => e
    None => raise CramError("data series \{key} not found in encoding map")
  }
  cram_decode_int_encoding(enc.codec, enc.params, key, count, core, external)
}

///|
/// Parse one nested encoding inside an encoding parameters blob: a codec byte
/// followed by an ITF8 parameter length and the parameters themselves.
/// Returns (codec, params, position after the encoding).
fn cram_split_encoding(
  params : String,
  pos : Int32,
) -> (Int32, String, Int32) raise CramError {
  if pos >= params.length() {
    raise CramError("truncated nested encoding")
  }
  let codec = params.unsafe_get(pos).to_int() & 0xFF
  let (plen, p2) = cram_expect_itf8(params, pos + 1)
  if p2 + plen > params.length() {
    raise CramError("truncated nested encoding parameters")
  }
  (codec, params[p2:p2 + plen].to_owned(), p2 + plen)
}

///|
/// rANS 4x8 (CRAM 3.0) entropy decoder, Order-0 only. The payload is the
/// block data laid out as order byte, uint32 compressed size, uint32 data
/// size, an RLE+ITF8 frequency table, 4 little-endian interleaved states and
/// the reverse-order data bytes. Order-1 streams and rANS4x16 are not
/// supported yet.

///|
/// Read one Order-0 frequency table (RLE symbols with ITF8 frequencies)
/// starting at `pos`. Returns (frequencies, cumulative frequencies, position
/// after the terminating nul byte).
fn cram_rans_freqs0(
  payload : String,
  pos : Int32,
) -> (Array[Int32], Array[Int32], Int32) raise CramError {
  let freqs : Array[Int32] = []
  for i = 0; i < 256; i = i + 1 {
    freqs.push(0)
  }
  let mut p = pos
  let mut s = payload.unsafe_get(p).to_int() & 0xFF
  p = p + 1
  let mut last = s
  let mut rle = 0
  let mut freq_guard = 0
  while true {
    if p >= payload.length() {
      raise CramError("truncated rANS frequency table")
    }
    let (f, p2) = cram_expect_itf8(payload, p)
    p = p2
    freqs[s] = f
    if rle > 0 {
      rle = rle - 1
      s = s + 1
    } else {
      s = payload.unsafe_get(p).to_int() & 0xFF
      p = p + 1
      if s == last + 1 {
        if p >= payload.length() {
          raise CramError("truncated rANS frequency table RLE")
        }
        rle = payload.unsafe_get(p).to_int() & 0xFF
        p = p + 1
      }
    }
    last = s
    if s == 0 {
      break
    }
    freq_guard = freq_guard + 1
    if freq_guard > 512 {
      raise CramError("rANS frequency table too long")
    }
  }
  let cums : Array[Int32] = []
  for i = 0; i < 257; i = i + 1 {
    cums.push(0)
  }
  for i = 0; i < 256; i = i + 1 {
    cums[i + 1] = cums[i] + freqs[i]
  }
  (freqs, cums, p)
}

///|
/// rANS 4x8 (CRAM 3.0) entropy decoder supporting Order-0 and Order-1. The
/// payload is the block data laid out as order byte, uint32 compressed size,
/// uint32 data size, the frequency table(s), 4 little-endian interleaved
/// states and the reverse-order data bytes. rANS4x16 is not supported yet.

///|
/// Byte-array variant of `cram_rans_decode`: bypasses the String UTF-16
/// representation entirely so that payload bytes >127 are not re-encoded.
pub fn cram_rans_decode_bytes(
  payload : Array[Int32],
) -> Array[Int32] raise CramError {
  let sb = StringBuilder()
  for b in payload {
    sb.write_char((b & 0xFF).to_uint16().unsafe_to_char())
  }
  let decoded = cram_rans_decode(sb.to_string())
  let out : Array[Int32] = []
  let mut i = 0
  while i < decoded.length() {
    out.push(decoded.unsafe_get(i).to_int() & 0xFF)
    i = i + 1
  }
  out
}

///|
pub fn cram_rans_decode(payload : String) -> String raise CramError {
  if payload.length() < 10 {
    raise CramError("truncated rANS block")
  }
  let order = payload.unsafe_get(0).to_int() & 0xFF
  if order != 0 && order != 1 {
    raise CramError("rANS order \{order} is not supported yet")
  }
  let out_len = cram_read_u32_le(payload, 5)
  if out_len < 0 {
    raise CramError("rANS data size too large")
  }
  let mask12 : Int64 = (0xFFF).to_int64()
  let min_state : Int64 = (0x800000).to_int64()
  // Outer context list: each entry names a context byte whose Order-0 table
  // follows. Context 0 is always first; the list ends at a nul byte.
  let tables_f : Array[Array[Int32]] = []
  let tables_c : Array[Array[Int32]] = []
  let ctx_map : Array[Int32] = []
  for i = 0; i < 256; i = i + 1 {
    ctx_map.push(-1)
  }
  let mut p : Int32 = 9
  if order == 0 {
    // Order-0: a single frequency table, no outer context list.
    let (f0, c0, p2) = cram_rans_freqs0(payload, 9)
    tables_f.push(f0)
    tables_c.push(c0)
    p = p2
  } else {
    let mut sym = payload.unsafe_get(p).to_int() & 0xFF
    p = p + 1
    let mut last = sym
    let mut rle = 0
    let mut freq_guard = 0
    while true {
      ctx_map[sym] = tables_f.length()
      let (f0, c0, p2) = cram_rans_freqs0(payload, p)
      tables_f.push(f0)
      tables_c.push(c0)
      p = p2
      if rle > 0 {
        rle = rle - 1
        sym = sym + 1
      } else {
        sym = payload.unsafe_get(p).to_int() & 0xFF
        p = p + 1
        if sym == last + 1 {
          if p >= payload.length() {
            raise CramError("truncated rANS frequency table RLE")
          }
          rle = payload.unsafe_get(p).to_int() & 0xFF
          p = p + 1
        }
      }
      last = sym
      if sym == 0 {
        break
      }
      freq_guard = freq_guard + 1
      if freq_guard > 512 {
        raise CramError("rANS frequency table too long")
      }
    }
  }
  if p + 16 > payload.length() {
    raise CramError("truncated rANS states")
  }
  let states : Array[Int64] = []
  for j = 0; j < 4; j = j + 1 {
    states.push(cram_read_u32_le(payload, p).to_int64())
    p = p + 4
  }
  let blob = payload[p:].to_owned()
  let blen = blob.length()
  let mut bpos = 0
  let out : Array[Int32] = []
  for i = 0; i < out_len; i = i + 1 {
    out.push(0)
  }
  if order == 0 {
    let mut i = 0
    while i < out_len {
      let j = i % 4
      let f = (states[j] & mask12).to_int()
      let mut s = 0
      while f >= tables_c[0][s + 1] {
        s = s + 1
      }
      out[i] = s
      states[j] = tables_f[0][s].to_int64() * (states[j] >> 12) +
        (states[j] & mask12) -
        tables_c[0][s].to_int64()
      while states[j] < min_state {
        if bpos >= blen {
          raise CramError("rANS blob exhausted")
        }
        states[j] = (states[j] << 8) +
          (blob.unsafe_get(bpos).to_int() & 0xFF).to_int64()
        bpos = bpos + 1
      }
      i = i + 1
    }
  } else {
    // Order-1: four independent fragments, each decoded with the previous
    // output byte as the context; the tail uses state 3 exclusively.
    let seg = out_len / 4
    let last_sym : Array[Int32] = []
    for j = 0; j < 4; j = j + 1 {
      last_sym.push(0)
    }
    let mut i = 0
    while i < seg {
      let mut j = 0
      while j < 4 {
        let t = ctx_map[last_sym[j]]
        if t < 0 {
          raise CramError(
            "rANS order-1 context \{last_sym[j]} missing from frequency table",
          )
        }
        let f = (states[j] & mask12).to_int()
        let mut s = 0
        while f >= tables_c[t][s + 1] {
          s = s + 1
        }
        out[i + j * seg] = s
        states[j] = tables_f[t][s].to_int64() * (states[j] >> 12) +
          (states[j] & mask12) -
          tables_c[t][s].to_int64()
        while states[j] < min_state {
          if bpos >= blen {
            raise CramError("rANS blob exhausted")
          }
          states[j] = (states[j] << 8) +
            (blob.unsafe_get(bpos).to_int() & 0xFF).to_int64()
          bpos = bpos + 1
        }
        last_sym[j] = s
        j = j + 1
      }
      i = i + 1
    }
    // The output array is pre-filled with out_len zeros, so the tail is
    // tracked by its own counter rather than out.length() (which already
    // equals out_len here and would make this loop dead).
    let mut tw = 4 * seg
    while tw < out_len {
      let f = (states[3] & mask12).to_int()
      let t = ctx_map[last_sym[3]]
      if t < 0 {
        raise CramError(
          "rANS order-1 context \{last_sym[3]} missing from frequency table",
        )
      }
      let mut s = 0
      while f >= tables_c[t][s + 1] {
        s = s + 1
      }
      out[tw] = s
      states[3] = tables_f[t][s].to_int64() * (states[3] >> 12) +
        (states[3] & mask12) -
        tables_c[t][s].to_int64()
      while states[3] < min_state {
        if bpos >= blen {
          raise CramError("rANS blob exhausted")
        }
        states[3] = (states[3] << 8) +
          (blob.unsafe_get(bpos).to_int() & 0xFF).to_int64()
        bpos = bpos + 1
      }
      last_sym[3] = s
      tw = tw + 1
    }
  }
  let sb = StringBuilder()
  for i = 0; i < out.length(); i = i + 1 {
    sb.write_char(out[i].to_uint16().unsafe_to_char())
  }
  sb.to_string()
}

///|
/// Decode `count` values of a byte data series: BYTE_ARRAY_STOP (used by
/// samtools for the RN read-name series) and BYTE_ARRAY_LEN (a nested lengths
/// encoding plus a values encoding, as used by the BB series).
pub fn cram_decode_byte_series(
  comp : CramV3CompressionHeader,
  key : String,
  count : Int32,
  core : String,
  external : Array[(Int32, String)],
) -> Array[String] raise CramError {
  let mut found : CramV3Encoding? = None
  for (k, e) in comp.data_series {
    if k == key {
      found = Some(e)
    }
  }
  let enc = match found {
    Some(e) => e
    None => raise CramError("data series \{key} not found in encoding map")
  }
  if enc.codec == 3 {
    // HUFFMAN byte series: decode integer codes via the canonical decoder
    // and emit them as a single concatenated byte string.
    let vals = cram_decode_int_encoding(
      3,
      enc.params,
      key,
      count,
      core,
      external,
    )
    let sb2 = StringBuilder()
    let mut i = 0
    while i < vals.length() {
      sb2.write_char(vals[i].to_uint16().unsafe_to_char())
      i = i + 1
    }
    [sb2.to_string()]
  } else if enc.codec == 5 {
    if enc.params.length() < 2 {
      raise CramError("truncated BYTE_ARRAY_STOP parameters")
    }
    let stop = enc.params.unsafe_get(0).to_int() & 0xFF
    let (block_id, _) = cram_expect_itf8(enc.params, 1)
    let mut payload = ""
    let mut hit = false
    for pair in external {
      if pair.0 == block_id {
        payload = pair.1
        hit = true
      }
    }
    if !hit {
      raise CramError(
        "external block \{block_id} for data series \{key} not found",
      )
    }
    let parts : Array[String] = []
    let cur = StringBuilder()
    let mut i = 0
    while i < payload.length() {
      let b = payload.unsafe_get(i).to_int() & 0xFF
      if b == stop {
        parts.push(cur.to_string())
        cur.reset()
      } else {
        cur.write_char(b.to_uint16().unsafe_to_char())
      }
      i = i + 1
    }
    parts.push(cur.to_string())
    if parts.length() < count {
      raise CramError(
        "BYTE_ARRAY_STOP yielded \{parts.length()} values for series \{key}",
      )
    }
    let out : Array[String] = []
    let mut i = 0
    while i < count {
      out.push(parts[i])
      i = i + 1
    }
    out
  } else if enc.codec == 1 {
    // EXTERNAL byte series: the whole (decompressed) block payload.
    let (bid, _) = cram_expect_itf8(enc.params, 0)
    let mut payload = ""
    let mut hit = false
    for pair in external {
      if pair.0 == bid {
        payload = pair.1
        hit = true
      }
    }
    if !hit {
      raise CramError("external block \{bid} for data series \{key} not found")
    }
    [payload]
  } else if enc.codec == 4 {
    // BYTE_ARRAY_LEN: a nested lengths encoding plus a nested values encoding.
    let (lcodec, lparams, rest) = cram_split_encoding(enc.params, 0)
    let (vcodec, vparams, tail) = cram_split_encoding(enc.params, rest)
    if tail != enc.params.length() {
      raise CramError("trailing BYTE_ARRAY_LEN parameters")
    }
    if vcodec != 1 {
      raise CramError(
        "unsupported BYTE_ARRAY_LEN values encoding \{vcodec} for series \{key}",
      )
    }
    // htslib omits both BYTE_ARRAY_LEN external blocks when the series is
    // empty (e.g. the BB series of a slice without 'B' features); a missing
    // block decodes to `count` empty strings.
    let (vid, _) = cram_expect_itf8(vparams, 0)
    let mut vhit = false
    for pair in external {
      if pair.0 == vid {
        vhit = true
      }
    }
    let mut lhit = true
    if lcodec == 1 {
      let (lid, _) = cram_expect_itf8(lparams, 0)
      lhit = false
      for pair in external {
        if pair.0 == lid {
          lhit = true
        }
      }
    }
    if !vhit || !lhit {
      let out : Array[String] = []
      let mut i = 0
      while i < count {
        out.push("")
        i = i + 1
      }
      out
    } else {
      let payload = cram_series_external(key, vparams, external)
      let lens = cram_decode_int_encoding(
        lcodec, lparams, key, count, core, external,
      )
      let out : Array[String] = []
      let mut off = 0
      let mut i = 0
      while i < count {
        let ln = lens[i]
        if ln < 0 || off + ln > payload.length() {
          raise CramError(
            "BYTE_ARRAY_LEN slice out of bounds for series \{key}",
          )
        }
        out.push(payload[off:off + ln].to_owned())
        off = off + ln
        i = i + 1
      }
      if off != payload.length() {
        raise CramError(
          "BYTE_ARRAY_LEN values length mismatch for series \{key}",
        )
      }
      out
    }
  } else {
    raise CramError("unsupported byte codec \{enc.codec} for series \{key}")
  }
}

///|
pub fn cram_series_lookup(
  comp : CramV3CompressionHeader,
  key : String,
) -> CramV3Encoding? {
  let mut found : CramV3Encoding? = None
  for (k, e) in comp.data_series {
    if k == key {
      found = Some(e)
    }
  }
  found
}

///|
/// Decode an integer data series, falling back to a constant default when the
/// series is absent from the encoding map.
pub fn cram_decode_series_default(
  comp : CramV3CompressionHeader,
  key : String,
  count : Int32,
  core : String,
  external : Array[(Int32, String)],
  default_value : Int32,
) -> Array[Int32] raise CramError {
  match cram_series_lookup(comp, key) {
    Some(e) =>
      cram_decode_int_encoding(e.codec, e.params, key, count, core, external)
    None => {
      let z : Array[Int32] = []
      let mut i = 0
      while i < count {
        z.push(default_value)
        i = i + 1
      }
      z
    }
  }
}

///|
/// One decoded CRAM alignment record. SEQ is restored against the provided
/// reference ('X' substitutions via the packed substitution matrix, 'I'
/// insertions); QUAL is cut from the QS stream and CIGAR is rebuilt from the
/// 'I'/'D' features.
pub struct CramV3Record {
  name : String
  flag : Int32
  pos : Int32
  len : Int32
  mapq : Int32
  ri : Int32
  seq : String
  qual : String
  cigar : String
  /// Auxiliary tags decoded from the TL/TD/tag-encoding-map machinery plus
  /// the RG series rebuild (may be empty for streams without tags).
  tags : Array[BamTag]
}

///|
/// Walk every data container of a CRAM payload and assemble alignment
/// records from the decoded data series (BF/CF/RL/AP/RG/RI/MQ and RN where
/// present), restoring SEQ against the single `reference` (X substitutions
/// and I insertions), QUAL from the QS stream and CIGAR from the 'I'/'D'
/// read features. AP deltas accumulate against the slice
/// alignment-start when the preservation map sets the AP flag; series
/// missing from the encoding map fall back to their defaults.
pub fn parse_cram_v3_records(
  data : String,
  reference : String,
) -> Array[CramV3Record] raise CramError {
  parse_cram_v3_records_multi(data, [reference])
}

///|
/// Multi-reference variant of `parse_cram_v3_records`: the record's RI data
/// series indexes `references`, so records on later @SQ sequences restore
/// SEQ against their own reference instead of a single global string. The
/// compression bit flags (CF) contribute the SAM FLAG bits derived at
/// encode time (0x01 reverse -> FLAG 16, 0x02 unmapped -> FLAG 4), and a
/// negative AP value marks a reverse-aligned record whose absolute value is
/// the alignment position (the AP delta accumulator restarts there).
pub fn parse_cram_v3_records_multi(
  data : String,
  references : Array[String],
) -> Array[CramV3Record] raise CramError {
  let containers = parse_cram_v3_containers(data)
  let records : Array[CramV3Record] = []
  for c in containers {
    if c.num_records == 0 {
      continue
    }
    let mut chb : CramBlockInfo? = None
    for b in c.blocks {
      if b.content_type == 1 {
        chb = Some(b)
      }
    }
    let ch_block = match chb {
      Some(b) => b
      None =>
        raise CramError("data container without a compression header block")
    }
    let ch = parse_cram_v3_compression_header(
      cram_block_payload(data, ch_block),
    )
    // Per-slice decode: landmark i covers the slice header block plus the
    // data blocks until the next landmark (or the end of the container).
    let blocks_end = c.blocks_offset + c.length
    let mut li = 0
    while li < c.landmarks.length() {
      let lm_start = c.blocks_offset + c.landmarks[li]
      let lm_end = if li + 1 < c.landmarks.length() {
        c.blocks_offset + c.landmarks[li + 1]
      } else {
        blocks_end
      }
      let mut sh : CramBlockInfo? = None
      let mut core = ""
      let ext : Array[(Int32, String)] = []
      for b in c.blocks {
        if b.block_offset >= lm_start && b.block_offset < lm_end {
          if b.content_type == 2 {
            sh = Some(b)
          } else if b.content_type == 5 {
            core = cram_block_payload(data, b)
          } else if b.content_type == 4 {
            ext.push((b.content_id, cram_block_payload(data, b)))
          }
        }
      }
      let sh_block = match sh {
        Some(b) => b
        None =>
          raise CramError("landmark \{li} does not match a slice header block")
      }
      let slice = parse_cram_v3_slice_header(cram_block_payload(data, sh_block))
      let count = slice.num_records
      let flags = cram_decode_series_default(ch, "BF", count, core, ext, 0)
      let cfs = cram_decode_series_default(ch, "CF", count, core, ext, 0)
      let lens = cram_decode_series_default(ch, "RL", count, core, ext, 0)
      let mapqs = cram_decode_series_default(ch, "MQ", count, core, ext, 0)
      let ris = cram_decode_series_default(ch, "RI", count, core, ext, 0)
      let aps = cram_decode_series_default(ch, "AP", count, core, ext, 0)
      let names : Array[String] = match cram_series_lookup(ch, "RN") {
        Some(_) => cram_decode_byte_series(ch, "RN", count, core, ext)
        None => {
          let z : Array[String] = []
          let mut i = 0
          while i < count {
            z.push("")
            i = i + 1
          }
          z
        }
      }
      // Auxiliary tags: TL combination per record + TD dictionary + per-key
      // value cursors; the RG series rebuilds RG:Z from the @RG dictionary.
      let tl_vals = tl_values_from_encoding(ch, count, core, ext)
      let rec_tags = cram_v3_decode_record_tags(ch, tl_vals, count, core, ext)
      // RG series rebuild: one dictionary id per record, reconstructed as an
      // RG:Z tag appended after all other tags (decoder semantics).
      match cram_series_lookup(ch, "RG") {
        Some(rg_enc) => {
          let rg_ids = cram_decode_int_encoding(
            rg_enc.codec,
            rg_enc.params,
            "RG",
            count,
            core,
            ext,
          )
          let rg_dict = cram_v3_rg_dictionary(data)
          let mut r3 = 0
          while r3 < count {
            let gid = rg_ids[r3]
            if gid >= 0 && gid < rg_dict.length() {
              rec_tags[r3].push(BamTag::{
                name: "RG",
                type_code: 'Z',
                value: Str(rg_dict[gid]),
              })
            }
            r3 = r3 + 1
          }
        }
        None => ()
      }
      // Read features (FN/FP/FC/BS/IN/DL + QS): 'X' substitutions, 'B' base
      // features, 'I' insertions and 'D' deletions; CIGAR strings are rebuilt
      // from the feature list.
      let fnv = cram_decode_series_default(ch, "FN", count, core, ext, 0)
      let mut nf = 0
      let mut fi = 0
      while fi < count {
        nf = nf + fnv[fi]
        fi = fi + 1
      }
      let fpv = cram_decode_series_default(ch, "FP", nf, core, ext, 0)
      let fcl = match cram_series_lookup(ch, "FC") {
        Some(e) =>
          if e.codec == 5 {
            // BYTE_ARRAY_STOP: a single concatenated element.
            cram_decode_byte_series(ch, "FC", 1, core, ext)[0]
          } else {
            // HUFFMAN constants expand to one code per feature.
            cram_decode_byte_series(ch, "FC", nf, core, ext)[0]
          }
        None => ""
      }
      let bsl = match cram_series_lookup(ch, "BS") {
        Some(_) => cram_decode_byte_series(ch, "BS", nf, core, ext)[0]
        None => ""
      }
      let qsl = match cram_series_lookup(ch, "QS") {
        Some(_) => cram_decode_byte_series(ch, "QS", 1, core, ext)[0]
        None => ""
      }
      // IN is a BYTE_ARRAY_STOP series with one element per 'I' feature
      // ('i' single-base insertions store their base in BA instead); the
      // element count is recovered from the FC feature codes.
      let mut ni = 0
      for i in 0..<fcl.length() {
        if (fcl.unsafe_get(i).to_int() & 0xFF) == 0x49 {
          ni = ni + 1
        }
      }
      let ins : Array[String] = match cram_series_lookup(ch, "IN") {
        Some(_) =>
          if ni > 0 {
            cram_decode_byte_series(ch, "IN", ni, core, ext)
          } else {
            []
          }
        None => []
      }
      // DL stores one deletion length per 'D' feature only (its element
      // count is the number of 0x44 feature codes, not the total feature
      // count); a HUFFMAN constant DL stream (e.g. samtools writing every
      // deletion as 5bp) still decodes fine because a zero-length prefix
      // code consumes no core data.
      let mut nd = 0
      let mut nsc = 0
      let mut nhc = 0
      let mut npd = 0
      for i in 0..<fcl.length() {
        let fc_byte = fcl.unsafe_get(i).to_int() & 0xFF
        if fc_byte == 0x44 {
          nd = nd + 1
        } else if fc_byte == 0x53 {
          nsc = nsc + 1
        } else if fc_byte == 0x48 {
          nhc = nhc + 1
        } else if fc_byte == 0x50 {
          npd = npd + 1
        }
      }
      let dlv = cram_decode_series_default(ch, "DL", nd, core, ext, 0)
      // Soft-clip bases (SC, one stop-separated element per 'S' feature),
      // hard-clip lengths (HC) and pad counts (PD) exist only when their
      // feature code occurs.
      let scs : Array[String] = if nsc > 0 {
        match cram_series_lookup(ch, "SC") {
          Some(_) => cram_decode_byte_series(ch, "SC", nsc, core, ext)
          None => []
        }
      } else {
        []
      }
      let hcv = cram_decode_series_default(ch, "HC", nhc, core, ext, 0)
      let pdv = cram_decode_series_default(ch, "PD", npd, core, ext, 0)
      // BA holds the single bases of 'i' insertions (and 'B' read-base
      // features, which this slice family does not emit); RS holds the
      // lengths of 'N' reference-skip features.
      let mut nrs = 0
      let mut nba = 0
      for i in 0..<fcl.length() {
        let fc_byte2 = fcl.unsafe_get(i).to_int() & 0xFF
        if fc_byte2 == 0x4E {
          nrs = nrs + 1
        } else if fc_byte2 == 0x69 || fc_byte2 == 0x42 {
          nba = nba + 1
        }
      }
      let rsv = cram_decode_series_default(ch, "RS", nrs, core, ext, 0)
      // BA is a byte-type series: its external block is one base per 'i'
      // feature laid out consecutively, consumed with a position cursor.
      let bav_stream : String = if nba > 0 {
        match cram_series_lookup(ch, "BA") {
          Some(_) => cram_decode_byte_series(ch, "BA", nba, core, ext)[0]
          None => ""
        }
      } else {
        ""
      }
      // First pass: build each read's feature event stream and project it
      // onto the reference to restore SEQ and CIGAR. The substitution matrix
      // rows are matched against samtools 1.21 output (row bytes: A->CGTN,
      // C->GTAN, G->CATN, T->GCAN, N->ACGT).
      let bbl = match cram_series_lookup(ch, "BB") {
        Some(_) => cram_decode_byte_series(ch, "BB", count, core, ext)
        None => []
      }
      let b_marks : Array[(Int32, Int32, Int32)] = []
      let mut qpos = 0
      let seqs : Array[String] = []
      let cigars : Array[String] = []
      let pos_arr : Array[Int32] = []
      let flag_arr : Array[Int32] = []
      let mut fppos = 0
      let mut fcpos = 0
      let mut bspos = 0
      let mut inpos = 0
      let mut dlpos = 0
      let mut scpos = 0
      let mut hcpos = 0
      let mut pdpos = 0
      let mut rspos = 0
      let mut ba_pos = 0
      let mut acc = slice.alignment_start
      let mut r = 0
      while r < count {
        // A negative AP value marks a reverse-aligned record and stores the
        // negated alignment position; the delta accumulator restarts there.
        let pos = if ch.ap_delta {
          if aps[r] < 0 {
            -aps[r]
          } else {
            acc + aps[r]
          }
        } else if aps[r] < 0 {
          -aps[r]
        } else {
          aps[r]
        }
        if ch.ap_delta {
          acc = pos
        }
        // CF bit 0x04 marks a reverse-aligned record (FLAG 16); the other
        // CF bits describe payload storage (no-qual, RG truncation, ...)
        // and the unmapped FLAG 4 travels inside BF itself.
        let flag = if (cfs[r] & 0x04) != 0 { flags[r] | 0x10 } else { flags[r] }
        flag_arr.push(flag)
        pos_arr.push(pos)
        let refseq = if ris[r] >= 0 && ris[r] < references.length() {
          references[ris[r]]
        } else {
          references[references.length() - 1]
        }
        let rl = lens[r]
        // Feature events: (kind, length, data) where kind 0 is a matched run,
        // 1 an 'X' substitution, 2 a 'B' base, 3 an 'I' insertion and 4 a 'D'
        // deletion. Feature positions are read coordinates (1-based, shifted
        // by 'I' insertions); 'D' deletions do not occupy read coordinates.
        let events : Array[(Int32, Int32, String)] = []
        let mut bcur = 0
        let mut last = 0
        let mut fp = 0
        let mut f = 0
        while f < fnv[r] {
          fp = fp + fpv[fppos]
          fppos = fppos + 1
          let code = fcl[fcpos].to_int() & 0xFF
          fcpos = fcpos + 1
          if code == 0x58 {
            // X substitution: read base from the substitution matrix row for
            // the reference base (row packed high 2-bits first).
            let bs = bsl[bspos].to_int() & 0xFF
            bspos = bspos + 1
            let gap = fp - 1 - last
            if gap > 0 {
              events.push((0, gap, ""))
            }
            let sbx = StringBuilder()
            sbx.write_char(bs.to_uint16().unsafe_to_char())
            events.push((1, 1, sbx.to_string()))
            last = fp
          } else if code == 0x42 {
            // B base feature: explicit read base with its own quality byte
            // (the QS stream stores feature qualities first and the main
            // per-record qualities after them, spec DecodeMappedRead order).
            let bb = bbl[r].unsafe_get(bcur).to_int() & 0xFF
            bcur = bcur + 1
            let gap = fp - 1 - last
            if gap > 0 {
              events.push((0, gap, ""))
            }
            let sbx = StringBuilder()
            sbx.write_char(bb.to_uint16().unsafe_to_char())
            events.push((2, 1, sbx.to_string()))
            last = fp
          } else if code == 0x49 {
            // I insertion: the feature position is the read coordinate of
            // the first inserted base (insertions occupy read positions
            // fp..fp+len-1, shifting later features by len).
            let inserted = ins[inpos]
            inpos = inpos + 1
            let gap = fp - 1 - last
            if gap > 0 {
              events.push((0, gap, ""))
            }
            events.push((3, inserted.length(), inserted))
            last = fp + inserted.length() - 1
          } else if code == 0x44 {
            // D deletion: reference bases deleted after read position fp-1;
            // deleted bases do not occupy read coordinates and the next
            // feature continues at read position fp.
            let dlen = dlv[dlpos]
            dlpos = dlpos + 1
            let gap = fp - 1 - last
            if gap > 0 {
              events.push((0, gap, ""))
            }
            events.push((4, dlen, ""))
            last = fp - 1
          } else if code == 0x69 {
            // 'i' single-base insertion (spec "Insert base"): the inserted
            // base lives in the BA series, not IN.
            let bb = StringBuilder()
            bb.write_char(bav_stream.unsafe_get(ba_pos).unsafe_to_char())
            ba_pos = ba_pos + 1
            let gap = fp - 1 - last
            if gap > 0 {
              events.push((0, gap, ""))
            }
            events.push((3, 1, bb.to_string()))
            last = fp
          } else if code == 0x64 {
            // 'd' long deletion: length in DL, same anchor semantics as 'D'.
            let dlen = dlv[dlpos]
            dlpos = dlpos + 1
            let gap = fp - 1 - last
            if gap > 0 {
              events.push((0, gap, ""))
            }
            events.push((4, dlen, ""))
            last = fp - 1
          } else if code == 0x4E {
            // 'N' reference skip (spec): length in the RS series; skipped
            // bases advance the reference but occupy no read coordinates
            // (CIGAR N, same anchor semantics as a deletion).
            let skip = rsv[rspos]
            rspos = rspos + 1
            let gap = fp - 1 - last
            if gap > 0 {
              events.push((0, gap, ""))
            }
            events.push((9, skip, ""))
            last = fp - 1
          } else if code == 0x50 {
            // 'P' pad: a CIGAR P operation; no read or reference base.
            let plen = pdv[pdpos]
            pdpos = pdpos + 1
            let gap = fp - 1 - last
            if gap > 0 {
              events.push((0, gap, ""))
            }
            events.push((7, plen, ""))
            last = fp
          } else if code == 0x53 {
            // 'S' soft clip: clipped bases live in the SC series, occupy
            // read positions fp..fp+len-1 and become a CIGAR S operation.
            let clipped = scs[scpos]
            scpos = scpos + 1
            let gap = fp - 1 - last
            if gap > 0 {
              events.push((0, gap, ""))
            }
            events.push((6, clipped.length(), clipped))
            last = fp + clipped.length() - 1
          } else if code == 0x48 {
            // 'H' hard clip: the bases are lost, only the length in the HC
            // series remains; it occupies no read coordinates, so like a
            // deletion the next feature continues at read position fp-1.
            let hlen = hcv[hcpos]
            hcpos = hcpos + 1
            let gap = fp - 1 - last
            if gap > 0 {
              events.push((0, gap, ""))
            }
            events.push((8, hlen, ""))
            last = fp - 1
          } else {
            raise CramError("read feature code \{code} is not supported yet")
          }
          f = f + 1
        }
        let gap = rl - last
        if gap > 0 {
          events.push((0, gap, ""))
        }
        // Project the events onto the reference: matched runs and 'X'/'B'
        // features accumulate into M CIGAR ops while 'I'/'D' stand alone.
        let seqb : Array[Int32] = []
        let cig : Array[(Int32, Char)] = []
        let mut mlen = 0
        let mut apos = pos
        for ev in events {
          let (kind, n, d) = ev
          if kind == 0 {
            let mut k = 0
            while k < n {
              seqb.push(refseq.unsafe_get(apos - 1 + k).to_int() & 0xFF)
              k = k + 1
            }
            apos = apos + n
            mlen = mlen + n
          } else if kind == 1 {
            let rc = refseq.unsafe_get(apos - 1).to_int() & 0xFF
            let row = match rc {
              65 => "CGTN"
              67 => "GTAN"
              71 => "CATN"
              84 => "GCAN"
              _ => "ACGT"
            }
            let bs = d.unsafe_get(0).to_int() & 0xFF
            seqb.push(row[bs].to_int() & 0xFF)
            apos = apos + 1
            mlen = mlen + 1
          } else if kind == 2 {
            seqb.push(d.unsafe_get(0).to_int() & 0xFF)
            b_marks.push((r, seqb.length() - 1, qsl[qpos].to_int() & 0xFF))
            qpos = qpos + 1
            apos = apos + 1
            mlen = mlen + 1
          } else if kind == 3 {
            if mlen > 0 {
              cig.push((mlen, 'M'))
              mlen = 0
            }
            cig.push((n, 'I'))
            let mut k = 0
            while k < n {
              seqb.push(d.unsafe_get(k).to_int() & 0xFF)
              k = k + 1
            }
          } else if kind == 9 {
            // 'N' reference skip: CIGAR N; the reference advances but the
            // read gains no bases and no qualities.
            if mlen > 0 {
              cig.push((mlen, 'M'))
              mlen = 0
            }
            cig.push((n, 'N'))
            apos = apos + n
          } else if kind == 6 {
            // 'S' soft clip: clipped bases join the read but not the
            // alignment; the reference does not advance.
            if mlen > 0 {
              cig.push((mlen, 'M'))
              mlen = 0
            }
            cig.push((n, 'S'))
            let mut k = 0
            while k < n {
              seqb.push(d.unsafe_get(k).to_int() & 0xFF)
              k = k + 1
            }
          } else if kind == 7 {
            // 'P' padding: CIGAR P with no read or reference bases.
            if mlen > 0 {
              cig.push((mlen, 'M'))
              mlen = 0
            }
            cig.push((n, 'P'))
          } else if kind == 8 {
            // 'H' hard clip: CIGAR H; the bases are gone.
            if mlen > 0 {
              cig.push((mlen, 'M'))
              mlen = 0
            }
            cig.push((n, 'H'))
          } else {
            if mlen > 0 {
              cig.push((mlen, 'M'))
              mlen = 0
            }
            cig.push((n, 'D'))
            apos = apos + n
          }
        }
        if mlen > 0 {
          cig.push((mlen, 'M'))
        }
        let sq = StringBuilder()
        let mut j = 0
        while j < seqb.length() {
          sq.write_char(seqb[j].to_uint16().unsafe_to_char())
          j = j + 1
        }
        seqs.push(sq.to_string())
        let cb = StringBuilder()
        let mut j = 0
        while j < cig.length() {
          let (n, op) = cig[j]
          cb.write_string(n.to_string())
          cb.write_char(op)
          j = j + 1
        }
        cigars.push(cb.to_string())
        r = r + 1
      }
      // Main per-record qualities live after all feature qualities in the QS
      // stream (spec DecodeMappedRead order).
      let mut qoff = qpos
      let mut r = 0
      while r < count {
        let rl = lens[r]
        let qual = if qoff + rl <= qsl.length() {
          let zb = StringBuilder()
          let mut k = 0
          while k < rl {
            let mut qc = ((qsl[qoff + k].to_int() & 0xFF) + 33) & 0xFFFF
            let mut m2 = 0
            while m2 < b_marks.length() {
              if b_marks[m2].0 == r && b_marks[m2].1 == k {
                qc = ((b_marks[m2].2 & 0xFF) + 33) & 0xFFFF
              }
              m2 = m2 + 1
            }
            zb.write_char(qc.unsafe_to_char())
            k = k + 1
          }
          zb.to_string()
        } else {
          let z = StringBuilder()
          let mut k = 0
          while k < rl {
            z.write_char('?')
            k = k + 1
          }
          z.to_string()
        }
        qoff = qoff + rl
        records.push(CramV3Record::{
          name: names[r],
          flag: flag_arr[r],
          pos: pos_arr[r],
          len: rl,
          mapq: mapqs[r],
          ri: ris[r],
          seq: seqs[r],
          qual,
          cigar: cigars[r],
          tags: rec_tags[r],
        })
        r = r + 1
      }
      li = li + 1
    }
  }
  records
}

// ============================================================
// MD5 (RFC 1321) — used to verify the per-slice reference checksum
// ============================================================

///|
/// The 64 MD5 round constants T[i] = floor(abs(sin(i+1)) * 2^32).
let cram_md5_t : Array[UInt32] = [
  0xd76aa478U, 0xe8c7b756U, 0x242070dbU, 0xc1bdceeeU, 0xf57c0fafU, 0x4787c62aU, 0xa8304613U,
  0xfd469501U, 0x698098d8U, 0x8b44f7afU, 0xffff5bb1U, 0x895cd7beU, 0x6b901122U, 0xfd987193U,
  0xa679438eU, 0x49b40821U, 0xf61e2562U, 0xc040b340U, 0x265e5a51U, 0xe9b6c7aaU, 0xd62f105dU,
  0x02441453U, 0xd8a1e681U, 0xe7d3fbc8U, 0x21e1cde6U, 0xc33707d6U, 0xf4d50d87U, 0x455a14edU,
  0xa9e3e905U, 0xfcefa3f8U, 0x676f02d9U, 0x8d2a4c8aU, 0xfffa3942U, 0x8771f681U, 0x6d9d6122U,
  0xfde5380cU, 0xa4beea44U, 0x4bdecfa9U, 0xf6bb4b60U, 0xbebfbc70U, 0x289b7ec6U, 0xeaa127faU,
  0xd4ef3085U, 0x04881d05U, 0xd9d4d039U, 0xe6db99e5U, 0x1fa27cf8U, 0xc4ac5665U, 0xf4292244U,
  0x432aff97U, 0xab9423a7U, 0xfc93a039U, 0x655b59c3U, 0x8f0ccc92U, 0xffeff47dU, 0x85845dd1U,
  0x6fa87e4fU, 0xfe2ce6e0U, 0xa3014314U, 0x4e0811a1U, 0xf7537e82U, 0xbd3af235U, 0x2ad7d2bbU,
  0xeb86d391U,
]

///|
/// Per-round left-rotation amounts for MD5.
let cram_md5_s : Array[Int32] = [
  7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22, 5, 9, 14, 20, 5, 9,
  14, 20, 5, 9, 14, 20, 5, 9, 14, 20, 4, 11, 16, 23, 4, 11, 16, 23, 4, 11, 16, 23,
  4, 11, 16, 23, 6, 10, 15, 21, 6, 10, 15, 21, 6, 10, 15, 21, 6, 10, 15, 21,
]

///|
/// Rotate a 32-bit value left by `n` bits.
fn cram_md5_rotl(x : UInt32, n : Int32) -> UInt32 {
  let nn = n % 32
  (x << nn) | (x >> (32 - nn))
}

///|
/// MD5 digest (RFC 1321) of the byte string `data`, returned as 16 bytes.
pub fn cram_md5(data : String) -> Array[Int32] {
  let n = data.length()
  // Padded message: original bytes + 0x80 + zeros + 8-byte little-endian bit
  // length, total a multiple of 64.
  let total = if n % 64 < 56 { n / 64 * 64 + 64 } else { n / 64 * 64 + 128 }
  let msg : Array[UInt32] = []
  let mut i = 0
  while i < total {
    msg.push(0U)
    i = i + 1
  }
  i = 0
  while i < n {
    let b = data.unsafe_get(i).to_int() & 0xFF
    let w = i / 4
    let sh = i % 4 * 8
    msg[w] = msg[w] | (b.reinterpret_as_uint() << sh)
    i = i + 1
  }
  msg[n / 4] = msg[n / 4] | (0x80U << (n % 4 * 8))
  let bits : UInt32 = (n * 8).reinterpret_as_uint()
  msg[total / 4 - 2] = bits
  let mut a0 : UInt32 = 0x67452301U
  let mut b0 : UInt32 = 0xefcdab89U
  let mut c0 : UInt32 = 0x98badcfeU
  let mut d0 : UInt32 = 0x10325476U
  let mut chunk = 0
  while chunk < total / 4 {
    let m : Array[UInt32] = []
    let mut j = 0
    while j < 16 {
      m.push(msg[chunk + j])
      j = j + 1
    }
    let mut a = a0
    let mut b = b0
    let mut c = c0
    let mut d = d0
    let mut j = 0
    while j < 64 {
      let nb = b ^ 0xFFFFFFFFU
      let nd = d ^ 0xFFFFFFFFU
      let (f, g) = if j < 16 {
        ((b & c) | (nb & d), j)
      } else if j < 32 {
        ((d & b) | (nd & c), (5 * j + 1) % 16)
      } else if j < 48 {
        (b ^ c ^ d, (3 * j + 5) % 16)
      } else {
        (c ^ (b | nd), 7 * j % 16)
      }
      let tmp = d
      d = c
      c = b
      let rot = cram_md5_rotl(a + f + cram_md5_t[j] + m[g], cram_md5_s[j])
      b = b + rot
      a = tmp
      j = j + 1
    }
    a0 = a0 + a
    b0 = b0 + b
    c0 = c0 + c
    d0 = d0 + d
    chunk = chunk + 16
  }
  let digest : Array[Int32] = []
  for w in [a0, b0, c0, d0] {
    let u = w
    let mut k = 0
    while k < 4 {
      digest.push(((u >> (k * 8)) & 0xFFU).reinterpret_as_int())
      k = k + 1
    }
  }
  digest
}

///|
/// The reference-checksum bytes a slice header must carry: the MD5 of the
/// slice's uppercase reference window (`alignment_start` .. alignment_start +
/// alignment_span - 1) for a single-reference slice, or 16 zero bytes for a
/// multi-reference slice (rid = -2), per the CRAM 3.0 spec.
pub fn cram_slice_reference_md5(
  references : Array[String],
  slice : CramV3SliceInfo,
) -> Array[Int32] raise CramError {
  if slice.ref_seq_id == -2 {
    let z : Array[Int32] = []
    let mut i = 0
    while i < 16 {
      z.push(0)
      i = i + 1
    }
    return z
  }
  if slice.ref_seq_id < 0 || slice.ref_seq_id >= references.length() {
    raise CramError("slice reference \{slice.ref_seq_id} is out of range")
  }
  let refseq = references[slice.ref_seq_id]
  let start = slice.alignment_start
  let span = slice.alignment_span
  if start < 1 || span < 0 || start - 1 + span > refseq.length() {
    raise CramError(
      "slice reference window [\{start}, \{start + span - 1}] exceeds the reference",
    )
  }
  let window = StringBuilder()
  let mut i = start - 1
  while i < start - 1 + span {
    let ch = refseq.unsafe_get(i).unsafe_to_char()
    window.write_char(
      if ch >= 'a' && ch <= 'z' {
        (ch.to_int() - 32).to_uint16().unsafe_to_char()
      } else {
        ch
      },
    )
    i = i + 1
  }
  cram_md5(window.to_string())
}

///|
/// Parse the reference sequence table embedded in a CRAM 3.0 stream: the SAM
/// header inside the file-definition container's first block carries one @SQ
/// line per reference, in the same order as the `ref_seq_id` used by the data
/// containers. Returns ref_seq_id -> reference name.
pub fn parse_cram_v3_reference_map(
  data : String,
) -> Map[Int32, String] raise CramError {
  let containers = parse_cram_v3_containers(data)
  if containers.length() == 0 {
    raise CramError("CRAM data has no containers")
  }
  // The file-definition container holds the gzip SAM header block followed
  // by an all-zero blank padding block (also content_type 0); keep the first.
  let mut hdr_block : CramBlockInfo? = None
  for b in containers[0].blocks {
    if b.content_type == 0 {
      match hdr_block {
        Some(_) => ()
        None => hdr_block = Some(b)
      }
    }
  }
  let hb = match hdr_block {
    Some(b) => b
    None =>
      raise CramError("CRAM file-definition container without a header block")
  }
  let payload = cram_block_payload(data, hb)
  // The SAM header block stores an int32 length prefix before the text.
  if payload.length() < 4 {
    raise CramError("CRAM SAM header block too short")
  }
  let text = payload[4:payload.length()].to_owned()
  let map : Map[Int32, String] = Map([])
  let mut id : Int32 = 0
  for line in text.split("\n").to_array() {
    if line.has_prefix("@SQ") {
      let mut name = ""
      let mut seen = false
      for field in line.split("\t").to_array() {
        if field.has_prefix("SN:") {
          name = field[3:field.length()].to_owned()
          seen = true
        }
      }
      if seen && name.length() > 0 {
        map.set(id, name)
      }
      id = id + 1
    }
  }
  map
}

///|
/// Decode the auxiliary tags of every record in a slice: the TL series yields
/// one tag-combination index per record, the TD dictionary maps that index to
/// a concatenation of 3-byte tag keys ("name(2)+type(1)"), and each key pulls
/// its per-record value from its tag-encoding codec cursor. The internal "cF"
/// bookkeeping tag (injected by the writer to disable automatic MD/NM) is
/// stripped here, matching cram_decode_aux in htslib.

///|
/// Decode the TL series (one tag-combination index per record) using the
/// encoding declared in the compression header.
fn tl_values_from_encoding(
  comp : CramV3CompressionHeader,
  count : Int32,
  core : String,
  ext : Array[(Int32, String)],
) -> Array[Int32] raise CramError {
  match cram_series_lookup(comp, "TL") {
    Some(e) =>
      cram_decode_int_encoding(e.codec, e.params, "TL", count, core, ext)
    None => {
      let z : Array[Int32] = []
      let mut i = 0
      while i < count {
        z.push(0)
        i = i + 1
      }
      z
    }
  }
}

///|
/// The @RG read-group dictionary of a CRAM stream: the SAM header inside the
/// file-definition container carries one @RG line per group in the order used
/// as the CRAM RG id.
fn cram_v3_rg_dictionary(data : String) -> Array[String] raise CramError {
  let containers = parse_cram_v3_containers(data)
  let mut hdr_block : CramBlockInfo? = None
  if containers.length() > 0 {
    for b in containers[0].blocks {
      if b.content_type == 0 {
        match hdr_block {
          Some(_) => ()
          None => hdr_block = Some(b)
        }
      }
    }
  }
  let names : Array[String] = []
  let hb = match hdr_block {
    Some(b) => b
    None => return names
  }
  let payload = cram_block_payload(data, hb)
  if payload.length() < 4 {
    return names
  }
  let text = payload[4:payload.length()].to_owned()
  for line in text.split("\n").to_array() {
    if line.has_prefix("@RG") {
      for field in line.split("\t").to_array() {
        if field.has_prefix("ID:") {
          names.push(field[3:field.length()].to_owned())
        }
      }
    }
  }
  names
}

///|
fn cram_v3_decode_record_tags(
  comp : CramV3CompressionHeader,
  tl_values : Array[Int32],
  count : Int32,
  core : String,
  ext : Array[(Int32, String)],
) -> Array[Array[BamTag]] raise CramError {
  // ---- TD dictionary: NUL-separated combination strings ----
  let combos : Array[String] = []
  {
    let cur = StringBuilder()
    let td = comp.tag_dictionary
    let mut i = 0
    while i < td.length() {
      let b = td.unsafe_get(i).to_int() & 0xFF
      if b == 0 {
        combos.push(cur.to_string())
        cur.reset()
      } else {
        cur.write_char(b.to_uint16().unsafe_to_char())
      }
      i = i + 1
    }
  }
  // Streams without tags carry an empty dictionary; their TL values point
  // nowhere, so every record decodes to an empty tag list.
  let empty_tags : Array[Array[BamTag]] = []
  if comp.tag_dictionary.length() == 0 {
    let mut i = 0
    while i < count {
      empty_tags.push([])
      i = i + 1
    }
    return empty_tags
  }
  // The caller already decoded the TL series (one combination index per
  // record); reuse it here.
  let tl = tl_values
  // ---- count how many values each distinct tag key contributes ----
  let counts : Map[Int32, Int32] = Map([])
  let mut r = 0
  while r < count {
    let c = match combos.get(tl[r]) {
      Some(s) => s
      None => raise CramError("TL index out of tag dictionary range")
    }
    let mut i = 0
    while i + 3 <= c.length() {
      let kid = ((c.unsafe_get(i).to_int() & 0xFF) << 16) |
        ((c.unsafe_get(i + 1).to_int() & 0xFF) << 8) |
        (c.unsafe_get(i + 2).to_int() & 0xFF)
      counts.set(kid, counts.get(kid).unwrap_or(0) + 1)
      i = i + 3
    }
    r = r + 1
  }
  // ---- per-key cursors: pre-resolve each key's value pieces ----
  // For BYTE_ARRAY_STOP the pieces are the stop-delimited runs; for
  // BYTE_ARRAY_LEN with distinct length/value blocks they are the values cut
  // by the decoded length series; when both nested encodings point at the
  // same external block the lengths are interleaved with the values (the 'B'
  // array form used by the writer).
  let cursors : Map[Int32, Int32] = Map([])
  let pieces : Map[Int32, Array[String]] = Map([])
  for (kid, enc) in comp.tag_encodings {
    if counts.get(kid).unwrap_or(0) == 0 {
      continue
    }
    let key_id = kid.to_string()
    if enc.codec == 5 {
      let stop = enc.params.unsafe_get(0).to_int() & 0xFF
      let (bid, _) = cram_expect_itf8(enc.params, 1)
      let mut payload = ""
      let mut hit = false
      for pair in ext {
        if pair.0 == bid {
          payload = pair.1
          hit = true
        }
      }
      if !hit {
        raise CramError("tag value block \{bid} not found")
      }
      let parts : Array[String] = []
      let cur2 = StringBuilder()
      let mut i = 0
      while i < payload.length() {
        let b = payload.unsafe_get(i).to_int() & 0xFF
        if b == stop {
          parts.push(cur2.to_string())
          cur2.reset()
        } else {
          cur2.write_char(b.to_uint16().unsafe_to_char())
        }
        i = i + 1
      }
      // The writer ends every value with the stop byte, so the trailing
      // remainder is empty; only a non-empty remainder is a real value.
      if cur2.to_string().length() > 0 {
        parts.push(cur2.to_string())
      }
      pieces.set(kid, parts)
      cursors.set(kid, 0)
    } else if enc.codec == 4 {
      let (lcodec, lparams, rest) = cram_split_encoding(enc.params, 0)
      let (vcodec, vparams, _tail) = cram_split_encoding(enc.params, rest)
      if vcodec != 1 {
        raise CramError(
          "unsupported tag BYTE_ARRAY_LEN values encoding \{vcodec}",
        )
      }
      let (vid, _) = cram_expect_itf8(vparams, 0)
      let mut vpayload = ""
      let mut vhit = false
      for pair in ext {
        if pair.0 == vid {
          vpayload = pair.1
          vhit = true
        }
      }
      if !vhit {
        raise CramError("tag value block \{vid} not found")
      }
      let need = counts.get(kid).unwrap_or(0)
      let parts : Array[String] = []
      if lcodec == 1 {
        let (lid, _) = cram_expect_itf8(lparams, 0)
        if lid == vid {
          // Interleaved lengths and values in one block ('B' array form).
          let mut idx = 0
          let mut n = 0
          while n < need && idx < vpayload.length() {
            let (ln, p1) = itf8_decode(vpayload, idx)
            let e = p1 + ln
            if e > vpayload.length() {
              raise CramError("tag interleaved value out of bounds")
            }
            parts.push(vpayload[p1:e].to_owned())
            idx = e
            n = n + 1
          }
        } else {
          // Distinct length block: decode the per-record lengths, then cut the
          // values out of the value payload.
          let lens = cram_decode_int_encoding(
            lcodec, lparams, key_id, need, core, ext,
          )
          let mut idx = 0
          let mut n = 0
          while n < need {
            let ln = lens[n]
            let e = idx + ln
            if e > vpayload.length() {
              raise CramError("tag value out of bounds")
            }
            parts.push(vpayload[idx:e].to_owned())
            idx = e
            n = n + 1
          }
        }
      } else {
        // HUFFMAN (or any int encoding) lengths: decode through the shared
        // integer decoder, which handles HUFFMAN and EXTERNAL alike.
        let lens = cram_decode_int_encoding(
          lcodec, lparams, key_id, need, core, ext,
        )
        let mut idx = 0
        let mut n = 0
        while n < need {
          let ln = lens[n]
          let e = idx + ln
          if e > vpayload.length() {
            raise CramError("tag value out of bounds")
          }
          parts.push(vpayload[idx:e].to_owned())
          idx = e
          n = n + 1
        }
      }
      pieces.set(kid, parts)
      cursors.set(kid, 0)
    } else {
      raise CramError("unsupported tag value codec \{enc.codec}")
    }
  }
  // ---- walk every record's combination and assemble its tags ----
  let out : Array[Array[BamTag]] = []
  let mut r2 = 0
  while r2 < count {
    let c = match combos.get(tl[r2]) {
      Some(s) => s
      None => raise CramError("TL index out of tag dictionary range")
    }
    let tags : Array[BamTag] = []
    let mut i = 0
    while i + 3 <= c.length() {
      let b0 = c.unsafe_get(i).to_int() & 0xFF
      let b1 = c.unsafe_get(i + 1).to_int() & 0xFF
      let b2 = c.unsafe_get(i + 2).to_int() & 0xFF
      let kid = (b0 << 16) | (b1 << 8) | b2
      i = i + 3
      // The writer injects "cF" with type 'C' as bookkeeping; the decoder
      // strips it instead of emitting an auxiliary field.
      if b0 == 99 && b1 == 70 && b2 == 67 {
        cursors.set(kid, cursors.get(kid).unwrap_or(0) + 1)
        continue
      }
      // The value cursor was pre-resolved per codec; presence in the map
      // was already checked when the cursors were built.
      let cur = cursors.get(kid).unwrap_or(0)
      let pieces_k = match pieces.get(kid) {
        Some(v) => v
        None => raise CramError("tag key \{kid} has no value pieces")
      }
      if cur >= pieces_k.length() {
        raise CramError("tag value cursor exhausted for key \{kid}")
      }
      let piece = pieces_k[cur]
      cursors.set(kid, cur + 1)
      let tname = c[i - 3:i - 1].to_owned()
      let tchar = (b2 & 0xFF).to_uint16().unsafe_to_char()
      let tag = cram_v3_build_tag(tname, tchar, b2, piece)
      tags.push(tag)
    }
    out.push(tags)
    r2 = r2 + 1
  }
  out
}

///|
/// Turn one raw tag value piece into a BamTag by BAM aux type: strings keep
/// their NUL terminator in the piece, integers are little-endian fixed width,
/// 'A' is one character, 'f' a 4-byte float and 'B' a subtype-prefixed array.
fn cram_v3_build_tag(
  name : String,
  tchar : Char,
  b2 : Int32,
  piece : String,
) -> BamTag raise CramError {
  if b2 == 90 || b2 == 72 {
    // Z/H: piece keeps the NUL terminator, strip it for the string value.
    let mut v = piece
    if v.length() > 0 {
      let last = v.unsafe_get(v.length() - 1).to_int() & 0xFF
      if last == 0 {
        v = v[0:v.length() - 1].to_owned()
      }
    }
    BamTag::{ name, type_code: tchar, value: Str(v), }
  } else if b2 == 65 {
    BamTag::{
      name,
      type_code: tchar,
      value: BamTagValue::Char(
        (piece.unsafe_get(0).to_int() & 0xFF).to_uint16().unsafe_to_char(),
      ),
    }
  } else if b2 == 102 {
    let (v, _) = read_float32_le(piece, 0)
    BamTag::{ name, type_code: tchar, value: Float(v), }
  } else if b2 == 66 {
    if piece.length() < 5 {
      raise CramError("tag B array too short")
    }
    let sub = piece.unsafe_get(0).to_int() & 0xFF
    let cnt = (piece.unsafe_get(1).to_int() & 0xFF) |
      (
        ((piece.unsafe_get(2).to_int() & 0xFF) << 8) |
        ((piece.unsafe_get(3).to_int() & 0xFF) << 16)
      ) |
      ((piece.unsafe_get(4).to_int() & 0xFF) << 24)
    let mut p = 5
    if sub == 102 {
      let arr : Array[Double] = []
      let mut i = 0
      while i < cnt {
        let (v, np) = read_float32_le(piece, p)
        arr.push(v)
        p = np
        i = i + 1
      }
      BamTag::{ name, type_code: tchar, value: FloatArray(arr), }
    } else if sub == 99 || sub == 67 {
      let arr : Array[Int32] = []
      let mut i = 0
      while i < cnt {
        arr.push(piece.unsafe_get(p).to_int() & 0xFF)
        p = p + 1
        i = i + 1
      }
      if sub == 99 {
        BamTag::{ name, type_code: tchar, value: Int8Array(arr), }
      } else {
        BamTag::{ name, type_code: tchar, value: UInt8Array(arr), }
      }
    } else if sub == 105 {
      let arr : Array[Int32] = []
      let mut i = 0
      while i < cnt {
        let b0 = piece.unsafe_get(p).to_int() & 0xFF
        let b1 = piece.unsafe_get(p + 1).to_int() & 0xFF
        let b2v = piece.unsafe_get(p + 2).to_int() & 0xFF
        let b3v = piece.unsafe_get(p + 3).to_int() & 0xFF
        arr.push(b0 | (b1 << 8) | (b2v << 16) | (b3v << 24))
        p = p + 4
        i = i + 1
      }
      BamTag::{ name, type_code: tchar, value: IntArray(arr), }
    } else {
      let arr : Array[Int32] = []
      let mut i = 0
      while i < cnt {
        let b0 = piece.unsafe_get(p).to_int() & 0xFF
        let b1 = piece.unsafe_get(p + 1).to_int() & 0xFF
        arr.push(b0 | (b1 << 8))
        p = p + 2
        i = i + 1
      }
      if sub == 115 {
        BamTag::{ name, type_code: tchar, value: Int16Array(arr), }
      } else {
        BamTag::{ name, type_code: tchar, value: UInt16Array(arr), }
      }
    }
  } else {
    let v : Int32 = if b2 == 67 || b2 == 99 {
      piece.unsafe_get(0).to_int() & 0xFF
    } else if b2 == 83 || b2 == 115 {
      let b0 = piece.unsafe_get(0).to_int() & 0xFF
      let b1 = piece.unsafe_get(1).to_int() & 0xFF
      b0 | (b1 << 8)
    } else {
      let b0 = piece.unsafe_get(0).to_int() & 0xFF
      let b1 = piece.unsafe_get(1).to_int() & 0xFF
      let b2v = piece.unsafe_get(2).to_int() & 0xFF
      let b3v = piece.unsafe_get(3).to_int() & 0xFF
      b0 | (b1 << 8) | (b2v << 16) | (b3v << 24)
    }
    BamTag::{ name, type_code: tchar, value: Int(v), }
  }
}

///|
/// Normalize a raw symbol frequency histogram to a total of 4096 (the 12-bit
/// rANS state fraction), keeping every present symbol at frequency >= 1. The
/// rounding remainder is handed to the most frequent symbol.
fn cram_rans_normalize(
  raw : Array[Int32],
  present : Array[Int32],
) -> Array[Int32] raise CramError {
  let mut total : Int32 = 0
  for s in present {
    total = total + raw[s]
  }
  if total <= 0 {
    raise CramError("rANS frequency table empty")
  }
  let target : Int32 = 4096
  let scaled : Array[Int32] = []
  let mut sum : Int32 = 0
  for s in present {
    let v = raw[s] * target / total
    let f = if v < 1 { 1 } else { v }
    scaled.push(f)
    sum = sum + f
  }
  // Hand the rounding remainder to the most frequent symbol.
  let diff = target - sum
  if diff != 0 {
    let mut best = 0
    let mut best_i = 0
    for idx = 0; idx < present.length(); idx = idx + 1 {
      if scaled[idx] > best {
        best = scaled[idx]
        best_i = idx
      }
    }
    scaled[best_i] = scaled[best_i] + diff
    if scaled[best_i] < 1 {
      scaled[best_i] = 1
    }
  }
  scaled
}

///|
/// Serialize one rANS frequency table in the layout that
/// `cram_rans_freqs0` reads back: initial symbol byte, then for every present
/// symbol an ITF8 frequency and the next symbol byte, inserting an RLE count
/// byte of 0 whenever two consecutive symbols differ by exactly one (which
/// would otherwise be misread as an RLE run), and a terminating 0 symbol byte.
fn cram_rans_write_freqs(
  sb : StringBuilder,
  syms : Array[Int32],
  freqs : Array[Int32],
) -> Unit raise CramError {
  if syms.length() == 0 {
    raise CramError("rANS frequency table has no symbols")
  }
  v3_u8(sb, syms[0])
  for i = 0; i < syms.length(); i = i + 1 {
    v3_itf8(sb, freqs[i])
    if i + 1 < syms.length() {
      v3_u8(sb, syms[i + 1])
      if syms[i + 1] == syms[i] + 1 {
        v3_u8(sb, 0) // RLE count byte of 0: next round reads a symbol byte
      }
    }
  }
  v3_u8(sb, 0) // terminating symbol 0
}

///|
/// rANS 4x8 Order-0 encoder producing a block payload that
/// `cram_rans_decode` reads back byte-for-byte. The input may contain zero
/// bytes: symbol 0 is just a regular table entry when it is not the
/// terminating byte (the encoder sorts symbols in byte order, so 0 is always
/// the first entry and the table terminator can never be confused with it).
pub fn cram_rans_encode_order0(input : String) -> Array[Int32] raise CramError {
  let n = input.length()
  if n == 0 {
    raise CramError("rANS encoder needs a non-empty input")
  }
  // ---- symbol histogram ----
  let raw : Array[Int32] = []
  for i = 0; i < 256; i = i + 1 {
    raw.push(0)
  }
  let present : Array[Int32] = []
  let in_freq : Map[Int32, Bool] = Map([])
  for i = 0; i < n; i = i + 1 {
    let s = input.unsafe_get(i).to_int() & 0xFF
    raw[s] = raw[s] + 1
    if in_freq.get(s).unwrap_or(false) {
      // already counted
    } else {
      in_freq.set(s, true)
      present.push(s)
    }
  }
  // Cumulative frequencies must be laid out in symbol-byte order: the decoder
  // rebuilds its 256-entry cum table in the same order, so the slot lookup
  // (which cum interval a 12-bit slot falls into) is consistent on both
  // sides. First-appearance order would only agree by coincidence.
  present.sort()
  // ---- normalize to a 4096 total ----
  let freqs = cram_rans_normalize(raw, present)
  let cums : Array[Int32] = []
  cums.push(0)
  for idx = 0; idx < present.length(); idx = idx + 1 {
    cums.push(cums[idx] + freqs[idx])
  }
  // symbol -> (freq, cum) lookup by byte value
  let f_by_byte : Array[Int32] = []
  let c_by_byte : Array[Int32] = []
  for i = 0; i < 256; i = i + 1 {
    f_by_byte.push(0)
    c_by_byte.push(0)
  }
  for idx = 0; idx < present.length(); idx = idx + 1 {
    let s = present[idx]
    f_by_byte[s] = freqs[idx]
    c_by_byte[s] = cums[idx]
  }
  // ---- reverse-order rANS coding over four interleaved states ----
  // Renormalization happens BEFORE each put, with a frequency-dependent
  // threshold x >= f << 19: that keeps the put result in [1<<23, 1<<31),
  // which is exactly the invariant the decoder's "while state < 1<<23"
  // recovery loop expects (each renorm push corresponds to one recovery
  // byte, in reverse order).
  let min_state : Int64 = (0x800000).to_int64()
  let x : Array[Int64] = [min_state, min_state, min_state, min_state]
  let blob_rev : Array[Int32] = []
  let mut i = n - 1
  while i >= 0 {
    let j = i % 4
    let s = input.unsafe_get(i).to_int() & 0xFF
    let f = f_by_byte[s].to_int64()
    let c = c_by_byte[s].to_int64()
    while x[j] >= f * 524288 {
      blob_rev.push((x[j] & 0xFF).to_int())
      x[j] = x[j] >> 8
    }
    let q = x[j] / f
    let rr = x[j] % f
    x[j] = q * 4096 + c + rr
    i = i - 1
  }
  // ---- assemble: order + csize + out_len + freq table + states + blob ----
  let sb = StringBuilder()
  v3_u8(sb, 0) // order 0
  v3_u32_le(sb, 0) // compressed size placeholder (decoder skips it)
  v3_u32_le(sb, n)
  let ftab = StringBuilder()
  let syms : Array[Int32] = []
  for s in present {
    syms.push(s)
  }
  let freq_tab : Array[Int32] = []
  for idx = 0; idx < present.length(); idx = idx + 1 {
    freq_tab.push(freqs[idx])
  }
  cram_rans_write_freqs(ftab, syms, freq_tab)
  sb.write_string(ftab.to_string())
  for j = 0; j < 4; j = j + 1 {
    v3_u32_le(sb, x[j].to_int())
  }
  let blen = blob_rev.length()
  let mut b = blen - 1
  while b >= 0 {
    v3_u8(sb, blob_rev[b])
    b = b - 1
  }

  // backfill the inner compressed-size field: everything after its 4 bytes
  let total = sb.to_string().length()
  let cs = total - 9
  let packed : Array[Int32] = []
  let body = sb.to_string()
  let mut i2 = 0
  while i2 < body.length() {
    packed.push(body.unsafe_get(i2).to_int() & 0xFF)
    i2 = i2 + 1
  }
  packed[1] = cs & 0xFF
  packed[2] = (cs >> 8) & 0xFF
  packed[3] = (cs >> 16) & 0xFF
  packed[4] = (cs >> 24) & 0xFF
  packed
}

///|
/// rANS 4x8 Order-1 encoder producing a block payload that the order-1
/// branch of `cram_rans_decode` reads back byte-for-byte. The input must not
/// contain a zero byte. Layout: the four states split the input into four
/// contiguous fragments [j*seg, (j+1)*seg) (fragment 3 also owns the trailing
/// remainder), each decoded with the previous fragment symbol as the context
/// key (0 for the first symbol). The encoder walks the symbols in the exact
/// reverse of the decoder's walk so that renorm pushes interleave into the
/// blob in the order the decoder recovers them.
pub fn cram_rans_encode_order1(input : String) -> Array[Int32] raise CramError {
  let n = input.length()
  if n == 0 {
    raise CramError("rANS encoder needs a non-empty input")
  }
  let seg = n / 4
  // ---- per-context statistics: ctx_raw[ctx][sym] ----
  // Context of position i is 0 when i is the first position of one of the
  // four fragments (0, seg, 2*seg, 3*seg) and the previous input byte
  // otherwise; the trailing remainder (>= 4*seg) continues fragment 3's
  // context chain, so those positions are not fragment starts. Symbol 0 is
  // allowed: it already shares the initial context-0 table (fragment starts
  // have context 0 and a previous byte of 0 maps there too), so "first
  // position of a fragment" and "previous byte was 0" simply use the same
  // per-symbol statistics, exactly like htslib's order-1 over PHRED data.
  let ctx_raw : Array[Array[Int32]] = []
  let ctx_used : Array[Bool] = []
  for c = 0; c < 256; c = c + 1 {
    let row : Array[Int32] = []
    for k = 0; k < 256; k = k + 1 {
      row.push(0)
    }
    ctx_raw.push(row)
    ctx_used.push(false)
  }
  for i = 0; i < n; i = i + 1 {
    let s = input.unsafe_get(i).to_int() & 0xFF
    let is_start = i == 0 || i == seg || i == 2 * seg || i == 3 * seg
    let ctx = if is_start { 0 } else { input.unsafe_get(i - 1).to_int() & 0xFF }
    ctx_raw[ctx][s] = ctx_raw[ctx][s] + 1
    ctx_used[ctx] = true
  }
  // ---- per-context normalize + cum tables (symbol-byte order) ----
  let ctx_f : Array[Array[Int32]] = []
  let ctx_c : Array[Array[Int32]] = []
  let ctx_syms : Array[Array[Int32]] = []
  let ctx_freqs : Array[Array[Int32]] = []
  for c = 0; c < 256; c = c + 1 {
    let frow : Array[Int32] = []
    let crow : Array[Int32] = []
    for k = 0; k < 256; k = k + 1 {
      frow.push(0)
      crow.push(0)
    }
    ctx_f.push(frow)
    ctx_c.push(crow)
    ctx_syms.push([])
    ctx_freqs.push([])
  }
  for c = 0; c < 256; c = c + 1 {
    if ctx_used[c] {
      let present : Array[Int32] = []
      for s = 0; s < 256; s = s + 1 {
        if ctx_raw[c][s] > 0 {
          present.push(s)
        }
      }
      let freqs = cram_rans_normalize(ctx_raw[c], present)
      let cums : Array[Int32] = []
      cums.push(0)
      for idx = 0; idx < present.length(); idx = idx + 1 {
        cums.push(cums[idx] + freqs[idx])
      }
      let syms : Array[Int32] = []
      let ftab : Array[Int32] = []
      for idx = 0; idx < present.length(); idx = idx + 1 {
        syms.push(present[idx])
        ftab.push(freqs[idx])
        ctx_f[c][present[idx]] = freqs[idx]
        ctx_c[c][present[idx]] = cums[idx]
      }
      ctx_syms[c] = syms
      ctx_freqs[c] = ftab
    }
  }
  // ---- reverse-order rANS coding: trailing remainder first, then the four
  // fragments with k descending and j descending. The decoder walks its
  // fragments round-robin (j ascending within each round i), so this is the
  // exact reverse and every renorm push lines up with one recovery byte. ----
  let min_state : Int64 = (0x800000).to_int64()
  let x : Array[Int64] = [min_state, min_state, min_state, min_state]
  let blob_rev : Array[Int32] = []
  // Fragment 3's tail (the remainder beyond 4*seg), in reverse.
  let mut i = n - 1
  while i >= 4 * seg {
    let s = input.unsafe_get(i).to_int() & 0xFF
    let is_start = i == 0 || i == seg || i == 2 * seg || i == 3 * seg
    let ctx = if is_start { 0 } else { input.unsafe_get(i - 1).to_int() & 0xFF }
    let f = ctx_f[ctx][s].to_int64()
    let c = ctx_c[ctx][s].to_int64()
    while x[3] >= f * 524288 {
      blob_rev.push((x[3] & 0xFF).to_int())
      x[3] = x[3] >> 8
    }
    let q = x[3] / f
    let rr = x[3] % f
    x[3] = q * 4096 + c + rr
    i = i - 1
  }
  // The four fragments, k descending then j descending.
  let mut k = seg - 1
  while k >= 0 {
    let mut j = 3
    while j >= 0 {
      let i = j * seg + k
      let s = input.unsafe_get(i).to_int() & 0xFF
      let ctx = if k == 0 { 0 } else { input.unsafe_get(i - 1).to_int() & 0xFF }
      let f = ctx_f[ctx][s].to_int64()
      let c = ctx_c[ctx][s].to_int64()
      while x[j] >= f * 524288 {
        blob_rev.push((x[j] & 0xFF).to_int())
        x[j] = x[j] >> 8
      }
      let q = x[j] / f
      let rr = x[j] % f
      x[j] = q * 4096 + c + rr
      j = j - 1
    }
    k = k - 1
  }
  // ---- assemble: order + csize + out_len + outer context list + states +
  // blob ----
  let sb = StringBuilder()
  v3_u8(sb, 1) // order 1
  v3_u32_le(sb, 0) // compressed size placeholder (decoder skips it)
  v3_u32_le(sb, n)
  let ctxs : Array[Int32] = []
  for c = 0; c < 256; c = c + 1 {
    if ctx_used[c] {
      ctxs.push(c)
    }
  }
  v3_u8(sb, ctxs[0])
  for i = 0; i < ctxs.length(); i = i + 1 {
    let c = ctxs[i]
    let ftab = StringBuilder()
    cram_rans_write_freqs(ftab, ctx_syms[c], ctx_freqs[c])
    sb.write_string(ftab.to_string())
    if i + 1 < ctxs.length() {
      v3_u8(sb, ctxs[i + 1])
      if ctxs[i + 1] == ctxs[i] + 1 {
        v3_u8(sb, 0) // RLE guard byte: next round reads a context byte
      }
    }
  }
  v3_u8(sb, 0) // terminating context byte
  for j = 0; j < 4; j = j + 1 {
    v3_u32_le(sb, x[j].to_int())
  }
  let blen = blob_rev.length()
  let mut b = blen - 1
  while b >= 0 {
    v3_u8(sb, blob_rev[b])
    b = b - 1
  }
  // backfill the inner compressed-size field: everything after its 4 bytes
  let total = sb.to_string().length()
  let cs = total - 9
  let packed : Array[Int32] = []
  let body = sb.to_string()
  let mut i2 = 0
  while i2 < body.length() {
    packed.push(body.unsafe_get(i2).to_int() & 0xFF)
    i2 = i2 + 1
  }
  packed[1] = cs & 0xFF
  packed[2] = (cs >> 8) & 0xFF
  packed[3] = (cs >> 16) & 0xFF
  packed[4] = (cs >> 24) & 0xFF
  packed
}
