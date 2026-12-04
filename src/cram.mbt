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
