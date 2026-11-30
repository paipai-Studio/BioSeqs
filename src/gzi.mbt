// ============================================================================
// gzi — BGZF random access for bgzip-compressed FASTA (.fai + .gzi).
//
// `.gzi` stores one 8-byte entry per BGZF block: the low 48 bits are the
// compressed block offset and the high 16 bits are the uncompressed offset
// within that block. `.fai` offsets are uncompressed byte offsets, so a fetch
// maps them to a BGZF virtual offset and seeks directly to the block.
// ============================================================================

///|
pub suberror GziError {
  GziError(String)
}

///|
pub struct GziEntry {
  compressed_offset : Int64
  uncompressed_offset : Int32
}

///|
fn gzi_u64(data : String, pos : Int32) -> Int64 {
  if pos + 8 > data.length() {
    return 0L
  }
  let b0 = (data.unsafe_get(pos).to_int() & 0xFF).to_int64()
  let b1 = (data.unsafe_get(pos + 1).to_int() & 0xFF).to_int64()
  let b2 = (data.unsafe_get(pos + 2).to_int() & 0xFF).to_int64()
  let b3 = (data.unsafe_get(pos + 3).to_int() & 0xFF).to_int64()
  let b4 = (data.unsafe_get(pos + 4).to_int() & 0xFF).to_int64()
  let b5 = (data.unsafe_get(pos + 5).to_int() & 0xFF).to_int64()
  let b6 = (data.unsafe_get(pos + 6).to_int() & 0xFF).to_int64()
  let b7 = (data.unsafe_get(pos + 7).to_int() & 0xFF).to_int64()
  b0 |
  (b1 << 8) |
  (b2 << 16) |
  (b3 << 24) |
  (b4 << 32) |
  (b5 << 40) |
  (b6 << 48) |
  (b7 << 56)
}

///|
/// Parse a `.gzi` block-offset table.
pub fn parse_gzi(data : String) -> Array[GziEntry] raise GziError {
  if data.length() % 8 != 0 {
    raise GziError("Invalid .gzi length: not a multiple of 8")
  }
  let entries : Array[GziEntry] = Array(capacity=data.length() / 8)
  let mut pos = 0
  while pos + 8 <= data.length() {
    let v = gzi_u64(data, pos)
    let compressed = v & 0x0000FFFFFFFFFFFFL
    let uncompressed = ((v >> 48) & 0xFFFFL).to_int()
    entries.push(GziEntry::{
      compressed_offset: compressed,
      uncompressed_offset: uncompressed,
    })
    pos = pos + 8
  }
  entries
}

///|
fn gzi_write_u64(buf : StringBuilder, v : Int64) -> Unit {
  buf.write_char((v & 255).to_int().to_uint16().unsafe_to_char())
  buf.write_char(((v >> 8) & 255).to_int().to_uint16().unsafe_to_char())
  buf.write_char(((v >> 16) & 255).to_int().to_uint16().unsafe_to_char())
  buf.write_char(((v >> 24) & 255).to_int().to_uint16().unsafe_to_char())
  buf.write_char(((v >> 32) & 255).to_int().to_uint16().unsafe_to_char())
  buf.write_char(((v >> 40) & 255).to_int().to_uint16().unsafe_to_char())
  buf.write_char(((v >> 48) & 255).to_int().to_uint16().unsafe_to_char())
  buf.write_char(((v >> 56) & 255).to_int().to_uint16().unsafe_to_char())
}

///|
/// Build a `.gzi` table from a BGZF stream by recording each block start.
/// For concatenated streams every data block (including blocks after an
/// empty EOF block) gets one entry; `compressed_offset` is the absolute byte
/// offset in the concatenated file and the 16-bit field stays 0 because each
/// entry marks the start of a block.
pub fn build_gzi_from_bgzf(bgzf_data : String) -> String raise GziError {
  let blocks = bgzf_blocks(bgzf_data) catch {
    _ => raise GziError("Cannot scan BGZF blocks")
  }
  let buf = StringBuilder()
  for b in blocks {
    if b.data_length > 0 {
      let v = b.start_offset.to_int64() & 0x0000FFFFFFFFFFFFL
      gzi_write_u64(buf, v)
    }
  }
  buf.to_string()
}

///|
/// Internal map entry: the global uncompressed start of one data block and
/// the absolute compressed offset of that block. Built by scanning the BGZF
/// bytes, so concatenated streams map correctly (each stream restarts its own
/// block offsets but contributes a contiguous slice of uncompressed data).
struct GziBlock {
  uncompressed : Int64
  compressed : Int64
}

///|
/// Map an uncompressed byte offset to a BGZF virtual offset.
fn gzi_virtual_offset(blocks : Array[GziBlock], offset : Int64) -> Int64 {
  let mut found = 0
  for i = 0; i < blocks.length(); i = i + 1 {
    if blocks[i].uncompressed <= offset {
      found = i
    } else {
      break
    }
  }
  let base = blocks[found]
  let within = offset - base.uncompressed
  (base.compressed << 16) | (within & 0xFFFFL)
}

///|
/// Random-access reader over a bgzip-compressed FASTA with `.fai` + `.gzi`.
pub struct GziFasta {
  data : String
  index : FastaIndex
  gzi : Array[GziEntry]
  blocks : Array[GziBlock]
}

///|
fn gzi_reader(data : String) -> BgzfReader raise GziError {
  BgzfReader::new(data) catch {
    _ => raise GziError("Cannot open BGZF stream")
  }
}

///|
/// Open a bgzip-compressed FASTA from its BGZF bytes, `.fai` and `.gzi`.
pub fn GziFasta::open(
  bgzf_data : String,
  fai_content : String,
  gzi_data : String,
) -> GziFasta raise GziError {
  let index = parse_fai(fai_content) catch {
    _ => raise GziError("Invalid .fai index")
  }
  let gzi = parse_gzi(gzi_data)
  ignore(gzi_reader(bgzf_data))
  let scanned = bgzf_blocks(bgzf_data) catch {
    _ => raise GziError("Cannot scan BGZF blocks")
  }
  let blocks : Array[GziBlock] = Array(capacity=scanned.length())
  for b in scanned {
    if b.data_length > 0 {
      blocks.push(GziBlock::{
        uncompressed: b.data_offset.to_int64(),
        compressed: b.start_offset.to_int64(),
      })
    }
  }
  if blocks.length() == 0 {
    raise GziError("BGZF FASTA contains no data blocks")
  }
  GziFasta::{ data: bgzf_data, index, gzi, blocks, }
}

///|
/// Fetch the half-open region [start, end) from a named sequence.
pub fn GziFasta::fetch(
  self : GziFasta,
  name : String,
  start : Int32,
  end : Int32,
) -> String raise GziError {
  let rec = match self.index.get_record(name) {
    Some(r) => r
    None => raise GziError("Sequence not found: " + name)
  }
  if start < 0 || end < start || end > rec.length {
    raise GziError("Invalid fetch interval")
  }
  if start == end {
    return ""
  }
  let start_off = rec.offset +
    start / rec.line_len * rec.line_blen +
    start % rec.line_len
  let last = end - 1
  let end_off = rec.offset +
    last / rec.line_len * rec.line_blen +
    last % rec.line_len +
    1
  let reader = gzi_reader(self.data)
  let vo = gzi_virtual_offset(self.blocks, start_off.to_int64())
  reader.seek(vo) catch {
    _ => raise GziError("Cannot seek in BGZF FASTA")
  }
  let raw = reader.read(size=end_off - start_off) catch {
    _ => raise GziError("Cannot read BGZF FASTA")
  }
  let out = StringBuilder()
  let mut i = 0
  let mut kept = 0
  let want = end - start
  while i < raw.length() && kept < want {
    let c = raw.unsafe_get(i)
    if c.to_int() != '\n'.to_int() && c.to_int() != '\r'.to_int() {
      out.write_char(c.unsafe_to_char())
      kept = kept + 1
    }
    i = i + 1
  }
  out.to_string()
}

///|
/// Fetch the complete sequence for `name`.
pub fn GziFasta::fetch_all(
  self : GziFasta,
  name : String,
) -> String raise GziError {
  let rec = match self.index.get_record(name) {
    Some(r) => r
    None => raise GziError("Sequence not found: " + name)
  }
  self.fetch(name, 0, rec.length)
}
