///|
/// Standard CRAM 3.0 writer — stage 2.
///
/// Produces a genuine CRAM 3.0 stream that `samtools view` reads back
/// correctly (validated out-of-tree against samtools 1.21). Scope:
///   * reference-matching reads with X (substitution), I (insertion) and
///     D (deletion) read features, all encoded with EXTERNAL codecs (FN/FC/
///     FP/BS/DL as int/byte series, IN as BYTE_ARRAY_STOP); the CIGAR is
///     reconstructed by the decoder from features plus implicit matches,
///   * read names (RN) and base qualities (QS) are written; tags are dropped,
///   * CIGAR ops other than M/=/X/I/D (soft clip, hard clip, ref-skip,
///     padding) and records carrying aux tags raise `CramError` rather than
///     being silently mis-encoded,
///   * one data container per reference id, one slice per container.
///
/// The compression header, EOF marker block and EOF container are the fixed
/// byte templates emitted by samtools 1.21.

///|
fn v3_eof_marker() -> Array[Int32] {
  Array::make(104, 0)
}

///|
/// Append one record encoding map entry: 2-byte key, encoding itf8, size itf8
/// and the codec parameters.
fn v3_rmap_entry(
  sb : StringBuilder,
  key : Array[Int32],
  params : Array[Int32],
) -> Unit {
  v3_u8(sb, key[0])
  v3_u8(sb, key[1])
  v3_u8(sb, 1) // encoding = EXTERNAL
  v3_u8(sb, params.length())
  for b in params {
    v3_u8(sb, b)
  }
}

///|
/// Compression header payload, built dynamically so that the tag dictionary
/// (TD), the TL series codec and the optional HC/PD/RS read-feature series
/// can vary per container. With an empty `tag_keys` and no feature series
/// this reproduces the byte layout of the original no-tag header (empty TD
/// entry of size 1, TL as a constant HUFFMAN over an empty combination and
/// an empty tag encoding map). Map sizes include the map_count byte, matching
/// the `cp - cp_copy == map_size` check in htslib's
/// cram_decode_compression_header.
fn v3_ch_payload_dynamic(
  td : String,
  tag_keys : Array[String],
  kinds : Map[String, Int32],
  need_hc : Bool,
  need_pd : Bool,
  need_rs : Bool,
  rg_single_id : Int32,
) -> Array[Int32] {
  let has_tags = true // tag_keys always contains "cFC" (cF=3 injection)
  let sb = StringBuilder()
  // ---- preservation map: RN, AP, TD, SM ----
  let td_len = td.length()
  let pres_size = if has_tags {
    1 + 3 + 3 + 2 + v3_itf8_len(td_len) + td_len + 7
  } else {
    1 + 3 + 3 + 4 + 7
  }
  v3_itf8(sb, pres_size)
  v3_u8(sb, 4)
  v3_u8(sb, 0x52)
  v3_u8(sb, 0x4E)
  v3_u8(sb, 1)
  v3_u8(sb, 0x41)
  v3_u8(sb, 0x50)
  v3_u8(sb, 1)
  v3_u8(sb, 0x54)
  v3_u8(sb, 0x44)
  if td_len == 0 {
    // Empty tag dictionary: one entry (the empty combination), NUL only, so
    // the TL value 0 resolves to a valid (empty) combination.
    v3_u8(sb, 1)
    v3_u8(sb, 0)
  } else {
    v3_itf8(sb, td_len)
    sb.write_string(td)
  }
  v3_u8(sb, 0x53)
  v3_u8(sb, 0x4D)
  v3_u8(sb, 0x1B)
  v3_u8(sb, 0x87)
  v3_u8(sb, 0x4B)
  v3_u8(sb, 0x93)
  v3_u8(sb, 0x1B)
  // ---- record encoding map ----
  let rmap = StringBuilder()
  v3_rmap_entry(rmap, [0x42, 0x46], [0x0F]) // BF -> EXTERNAL 15
  v3_append_bytes(rmap, [0x43, 0x46, 0x03, 0x04, 0x01, 0x03, 0x01, 0x00]) // CF
  v3_rmap_entry(rmap, [0x52, 0x4C], [0x15]) // RL -> EXTERNAL 21
  v3_rmap_entry(rmap, [0x41, 0x50], [0x17]) // AP -> EXTERNAL 23
  if rg_single_id == -2 {
    v3_rmap_entry(rmap, [0x52, 0x47], [0x22]) // RG -> EXTERNAL 34
  } else {
    // Constant single-symbol HUFFMAN with a zero-bit code: every record
    // decodes to the same dictionary id without touching the core block.
    let params = StringBuilder()
    v3_itf8(params, 1)
    v3_itf8(params, rg_single_id)
    v3_itf8(params, 1)
    v3_itf8(params, 0)
    let ps = params.to_string()
    let kp = StringBuilder()
    v3_u8(kp, 3) // encoding = HUFFMAN
    v3_itf8(kp, ps.length())
    kp.write_string(ps)
    v3_u8(rmap, 0x52)
    v3_u8(rmap, 0x47)
    rmap.write_string(kp.to_string())
  }
  v3_append_bytes(rmap, [0x4D, 0x46, 0x03, 0x04, 0x01, 0x00, 0x01, 0x00]) // MF
  v3_append_bytes(rmap, [
    0x4E, 0x53, 0x03, 0x08, 0x01, 0xFF, 0xFF, 0xFF, 0xFF, 0x0F, 0x01, 0x00,
  ]) // NS
  v3_append_bytes(rmap, [0x4E, 0x50, 0x03, 0x04, 0x01, 0x00, 0x01, 0x00]) // NP
  v3_append_bytes(rmap, [0x54, 0x53, 0x03, 0x04, 0x01, 0x00, 0x01, 0x00]) // TS
  // TL -> EXTERNAL 30 (one itf8 combination index per record; the records
  // always carry the injected "cF" bookkeeping tag with value 3).
  v3_rmap_entry(rmap, [0x54, 0x4C], [0x1E])
  v3_rmap_entry(rmap, [0x46, 0x4E], [0x19]) // FN -> EXTERNAL 25
  v3_rmap_entry(rmap, [0x46, 0x43], [0x1A]) // FC -> EXTERNAL 26
  v3_rmap_entry(rmap, [0x46, 0x50], [0x1B]) // FP -> EXTERNAL 27
  v3_rmap_entry(rmap, [0x42, 0x53], [0x1C]) // BS -> EXTERNAL 28
  v3_append_bytes(rmap, [0x49, 0x4E, 0x05, 0x02, 0x00, 0x0D]) // IN -> STOP 13
  v3_rmap_entry(rmap, [0x44, 0x4C], [0x1D]) // DL -> EXTERNAL 29
  v3_append_bytes(rmap, [
    0x42, 0x42, 0x04, 0x06, 0x01, 0x01, 0x2A, 0x01, 0x01, 0x25,
  ]) // BB
  v3_rmap_entry(rmap, [0x4D, 0x51], [0x16]) // MQ -> EXTERNAL 22
  v3_append_bytes(rmap, [0x52, 0x4E, 0x05, 0x02, 0x00, 0x0B]) // RN -> STOP 11
  v3_rmap_entry(rmap, [0x51, 0x53], [0x0C]) // QS -> EXTERNAL 12
  v3_append_bytes(rmap, [0x52, 0x49, 0x03, 0x04, 0x01, 0x00, 0x01, 0x00]) // RI
  if need_hc {
    v3_rmap_entry(rmap, [0x48, 0x43], [0x1F]) // HC -> EXTERNAL 31
  }
  if need_pd {
    v3_rmap_entry(rmap, [0x50, 0x44], [0x20]) // PD -> EXTERNAL 32
  }
  if need_rs {
    v3_rmap_entry(rmap, [0x52, 0x53], [0x21]) // RS -> EXTERNAL 33
  }
  v3_append_bytes(rmap, [0x53, 0x43, 0x05, 0x02, 0x00, 0x0E]) // SC -> STOP 14
  let mut n_entries = 22
  if need_hc {
    n_entries = n_entries + 1
  }
  if need_pd {
    n_entries = n_entries + 1
  }
  if need_rs {
    n_entries = n_entries + 1
  }
  // need_rg swaps the RG entry in place (HUFFMAN(-1) -> EXTERNAL 34), it does
  // not add a new one.
  v3_itf8(sb, v3_itf8_len(n_entries) + rmap.to_string().length())
  v3_itf8(sb, n_entries)
  sb.write_string(rmap.to_string())
  // ---- tag encoding map ----
  let tmap = StringBuilder()
  for key in tag_keys {
    let kid = v3_key_int(key)
    v3_itf8(tmap, kid)
    let kind = kinds.get(key).unwrap_or(0)
    if kind == 1 {
      // BYTE_ARRAY_LEN: EXTERNAL length series (itf8 of the per-record byte
      // count) + EXTERNAL value series (raw BAM aux bytes).
      v3_u8(tmap, 4) // BYTE_ARRAY_LEN
      v3_u8(tmap, 12) // params size
      v3_u8(tmap, 1) // length encoding = EXTERNAL
      v3_u8(tmap, 4) // length params size
      v3_itf8(tmap, kid | 0x1000000) // length content id
      v3_u8(tmap, 1) // value encoding = EXTERNAL
      v3_u8(tmap, 4) // value params size
      v3_itf8(tmap, kid) // value content id
    } else if kind == 2 {
      // B arrays: same BYTE_ARRAY_LEN but length and value interleaved in
      // one series (both content ids = key), matching samtools.
      v3_u8(tmap, 4) // BYTE_ARRAY_LEN
      v3_u8(tmap, 12) // params size
      v3_u8(tmap, 1) // length encoding = EXTERNAL
      v3_u8(tmap, 4) // length params size
      v3_itf8(tmap, kid) // length content id
      v3_u8(tmap, 1) // value encoding = EXTERNAL
      v3_u8(tmap, 4) // value params size
      v3_itf8(tmap, kid) // value content id
    } else {
      // BYTE_ARRAY_STOP over an EXTERNAL block id'ed by the key itself.
      v3_u8(tmap, 5) // BYTE_ARRAY_STOP
      v3_u8(tmap, 5) // params: 1 stop byte + 4-byte itf8 content id
      v3_u8(tmap, 9) // stop byte = TAB
      v3_itf8(tmap, kid)
    }
  }
  v3_itf8(sb, v3_itf8_len(tag_keys.length()) + tmap.to_string().length())
  v3_itf8(sb, tag_keys.length())
  sb.write_string(tmap.to_string())
  let out : Array[Int32] = []
  let s2 = sb.to_string()
  let mut i = 0
  while i < s2.length() {
    out.push(s2.unsafe_get(i).to_int() & 0xFF)
    i = i + 1
  }
  out
}

///|
fn v3_eof_container() -> Array[Int32] {
  [
    0x0F, 0x00, 0x00, 0x00, 0xFF, 0xFF, 0xFF, 0xFF, 0x0F, 0xE0, 0x45, 0x4F, 0x46,
    0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x05, 0xBD, 0xD9, 0x4F, 0x00, 0x01, 0x00,
    0x06, 0x06, 0x01, 0x00, 0x01, 0x00, 0x01, 0x00, 0xEE, 0x63, 0x01, 0x4B,
  ]
}

///|
fn v3_itf8_len(v : Int32) -> Int32 {
  if v >= 0 && v < 0x80 {
    1
  } else if v >= 0 && v < 0x4000 {
    2
  } else if v >= 0 && v < 0x200000 {
    3
  } else if v >= 0 && v < 0x10000000 {
    4
  } else {
    5
  }
}

///|
/// Turn a 3-character tag key "name(2)+type(1)" into the content id used for
/// its EXTERNAL value block (the key bytes packed into an Int32).
fn v3_key_int(key : String) -> Int32 {
  let c0 = key.unsafe_get(0).to_int() & 0xFF
  let c1 = key.unsafe_get(1).to_int() & 0xFF
  let c2 = key.unsafe_get(2).to_int() & 0xFF
  (c0 << 16) | (c1 << 8) | c2
}

///|
/// Choose the CRAM tag type character for a BAM auxiliary tag. Integers are
/// narrowed to the smallest fixed-width type holding the value (C/c 8-bit,
/// S/s 16-bit, i 32-bit); all other kinds keep their BAM type code, so the
/// supported set is A, c/C, s/S, i/I, f, Z/H and B arrays.
fn v3_cram_tag_type(tag : BamTag) -> Char {
  match tag.value {
    Int(n) =>
      if n >= 0 && n <= 255 {
        'C'
      } else if n >= -128 && n < 0 {
        'c'
      } else if n > 255 && n <= 65535 {
        'S'
      } else if n >= -32768 && n < -128 {
        's'
      } else {
        'i'
      }
    _ => tag.type_code
  }
}

///|
/// Codec kind for a tag key: 1 = fixed-width tag with separate length and
/// value series (A/c/C/s/S/i/I/f), 2 = B array with interleaved length and
/// value in one series (samtools style), 0 = string (Z/H, BYTE_ARRAY_STOP).
fn v3_tag_codec_kind(type_char : Char) -> Int32 {
  if type_char == 'Z' || type_char == 'H' {
    0
  } else if type_char == 'B' {
    2
  } else {
    1
  }
}

///|
/// The 3-byte CRAM tag key ("name(2)+type(1)") for a BAM auxiliary tag.
fn v3_tag_key(tag : BamTag) -> String {
  let kb = StringBuilder()
  kb.write_string(tag.name)
  kb.write_char(v3_cram_tag_type(tag))
  kb.to_string()
}

///|
/// The number of value bytes for a fixed-width tag type (BAM aux layout:
/// 'A'/'C'/'c' 1 byte, 'S'/'s' 2 bytes, 'i'/'I'/'f' 4 bytes).
fn v3_tag_value_len(type_char : Char) -> Int32 {
  if type_char == 'A' || type_char == 'C' || type_char == 'c' {
    1
  } else if type_char == 'S' || type_char == 's' {
    2
  } else {
    4
  }
}

///|
/// Append one fixed-width tag value (BAM aux little-endian bytes) to a value
/// block, without any separator. BYTE_ARRAY_LEN delimits each record by the
/// per-record length series, so no stop byte is needed (a value byte equal
/// to TAB would otherwise truncate the value when using BYTE_ARRAY_STOP).
fn v3_tag_value_bytes(
  tag : BamTag,
  type_char : Char,
  sb : StringBuilder,
) -> Unit raise CramError {
  match tag.value {
    Int(n) =>
      if type_char == 'A' || type_char == 'C' || type_char == 'c' {
        v3_u8(sb, n & 0xFF)
      } else if type_char == 'S' || type_char == 's' {
        v3_u8(sb, n & 0xFF)
        v3_u8(sb, (n >> 8) & 0xFF)
      } else {
        v3_u32_le(sb, n)
      }
    Char(c) => v3_u8(sb, c.to_int() & 0xFF)
    Float(v) => v3_u32_le(sb, f32_bits(v))
    _ =>
      raise CramError(
        "bam_to_cram_v3: unsupported tag type (only int and Z/H supported)",
      )
  }
}

///|
/// The BAM aux value size in bytes of a 'B' array tag (subtype byte + count +
/// count elements).
fn v3_tag_b_len(tag : BamTag) -> Int32 {
  let (subtype, count) = match tag.value {
    IntArray(arr) => ('i', arr.length())
    FloatArray(arr) => ('f', arr.length())
    Int8Array(arr) => ('c', arr.length())
    UInt8Array(arr) => ('C', arr.length())
    Int16Array(arr) => ('s', arr.length())
    UInt16Array(arr) => ('S', arr.length())
    _ => ('i', 0) // unreachable: only B-array kinds reach this function
  }
  let elem = if subtype == 'c' || subtype == 'C' {
    1
  } else if subtype == 's' || subtype == 'S' {
    2
  } else {
    4
  }
  5 + count * elem
}

///|
/// Append one 'B' array tag value (BAM aux layout: subtype byte, little-endian
/// count, little-endian elements) to a value block.
fn v3_tag_b_bytes(tag : BamTag, sb : StringBuilder) -> Unit {
  let (subtype, arr) : (Char, Array[Double]) = match tag.value {
    IntArray(arr) => ('i', arr.map(fn(x) { x.to_double() }))
    FloatArray(arr) => ('f', arr)
    Int8Array(arr) => ('c', arr.map(fn(x) { x.to_double() }))
    UInt8Array(arr) => ('C', arr.map(fn(x) { x.to_double() }))
    Int16Array(arr) => ('s', arr.map(fn(x) { x.to_double() }))
    UInt16Array(arr) => ('S', arr.map(fn(x) { x.to_double() }))
    _ => ('i', []) // unreachable: only B-array kinds reach this function
  }
  v3_u8(sb, subtype.to_int() & 0xFF)
  v3_u32_le(sb, arr.length())
  for v in arr {
    if subtype == 'c' || subtype == 'C' {
      v3_u8(sb, v.to_int() & 0xFF)
    } else if subtype == 's' || subtype == 'S' {
      v3_u8(sb, v.to_int() & 0xFF)
      v3_u8(sb, (v.to_int() >> 8) & 0xFF)
    } else if subtype == 'f' {
      v3_u32_le(sb, f32_bits(v))
    } else {
      v3_u32_le(sb, v.to_int())
    }
  }
}

///|
/// Append one string tag value (NUL-terminated, as in BAM aux) plus the
/// BYTE_ARRAY_STOP terminator to a tag value block.
fn v3_tag_str_bytes(tag : BamTag, sb : StringBuilder) -> Unit raise CramError {
  match tag.value {
    Str(s) => {
      let mut i = 0
      while i < s.length() {
        v3_u8(sb, s.unsafe_get(i).to_int() & 0xFF)
        i = i + 1
      }
      v3_u8(sb, 0)
    }
    _ =>
      raise CramError(
        "bam_to_cram_v3: unsupported tag type (only int and Z/H supported)",
      )
  }
  v3_u8(sb, 9) // BYTE_ARRAY_STOP terminator (TAB), one per record
}

///|
fn v3_u8(sb : StringBuilder, v : Int32) -> Unit {
  sb.write_char((v & 0xFF).to_uint16().unsafe_to_char())
}

///|
fn v3_u32_le(sb : StringBuilder, v : Int32) -> Unit {
  v3_u8(sb, v)
  v3_u8(sb, v >> 8)
  v3_u8(sb, v >> 16)
  v3_u8(sb, v >> 24)
}

///|
fn v3_itf8(sb : StringBuilder, v : Int32) -> Unit {
  if v >= 0 && v < 0x80 {
    v3_u8(sb, v)
  } else if v >= 0 && v < 0x4000 {
    v3_u8(sb, 0x80 | (v >> 8))
    v3_u8(sb, v)
  } else if v >= 0 && v < 0x200000 {
    v3_u8(sb, 0xC0 | (v >> 16))
    v3_u8(sb, v >> 8)
    v3_u8(sb, v)
  } else if v >= 0 && v < 0x10000000 {
    v3_u8(sb, 0xE0 | (v >> 24))
    v3_u8(sb, v >> 16)
    v3_u8(sb, v >> 8)
    v3_u8(sb, v)
  } else {
    v3_u8(sb, 0xF0 | ((v >> 28) & 0x0F))
    v3_u8(sb, v >> 20)
    v3_u8(sb, v >> 12)
    v3_u8(sb, v >> 4)
    v3_u8(sb, v & 0x0F)
  }
}

///|
fn v3_ltf8(sb : StringBuilder, v : Int32) -> Unit {
  if v >= 0 && v < 0x80 {
    v3_u8(sb, v)
  } else if v >= 0 && v < 0x4000 {
    v3_u8(sb, 0x80 | (v >> 8))
    v3_u8(sb, v)
  } else if v >= 0 && v < 0x200000 {
    v3_u8(sb, 0xC0 | (v >> 16))
    v3_u8(sb, v >> 8)
    v3_u8(sb, v)
  } else if v >= 0 && v < 0x10000000 {
    v3_u8(sb, 0xE0 | (v >> 24))
    v3_u8(sb, v >> 16)
    v3_u8(sb, v >> 8)
    v3_u8(sb, v)
  } else {
    // 5-byte form; Int32 arguments never use the top 4 bits of the first byte.
    v3_u8(sb, 0xF0)
    v3_u8(sb, v >> 24)
    v3_u8(sb, v >> 16)
    v3_u8(sb, v >> 8)
    v3_u8(sb, v)
  }
}

///|
fn v3_append_bytes(sb : StringBuilder, bytes : Array[Int32]) -> Unit {
  for b in bytes {
    v3_u8(sb, b)
  }
}

///|
fn v3_block(
  comp_method : Int32,
  content_type : Int32,
  content_id : Int32,
  payload : String,
  raw_size : Int32,
) -> String {
  let body = StringBuilder()
  v3_u8(body, comp_method)
  v3_u8(body, content_type)
  v3_itf8(body, content_id)
  v3_itf8(body, payload.length())
  v3_itf8(body, raw_size)
  body.write_string(payload)
  let bs = body.to_string()
  let out = StringBuilder()
  out.write_string(bs)
  v3_u32_le(out, crc32(bs))
  out.to_string()
}

///|
/// Encode a data-series (EXTERNAL) block with the smallest of gzip, rANS 4x8
/// Order-0 and rANS 4x8 Order-1, falling back to RAW (stored) when nothing
/// actually shrinks the payload (small blocks would only grow by the framing).
/// Mirrors htslib's cram_compress_block behaviour of keeping the smaller
/// encoding; the CRAM 3.0 block compression method byte distinguishes them
/// (1 = gzip, 4 = rANS 4x8). rANS rejects zero bytes, so series containing
/// NUL (e.g. tag values ending NUL+TAB) silently drop out of the rANS race.
fn v3_rans_to_string(arr : Array[Int32]) -> String {
  let sb = StringBuilder()
  for b in arr {
    sb.write_char(b.to_uint16().unsafe_to_char())
  }
  sb.to_string()
}

///|
fn v3_cdata_block(
  content_id : Int32,
  payload : String,
  level : Int32,
) -> String {
  if level == 0 {
    // Level 0 disables deflate for data-series blocks (kept stored).
    v3_block(0, 4, content_id, payload, payload.length())
  } else {
    let gz = gzip_compress(payload)
    let mut best = gz
    let mut comp_method = 1
    let r0 = cram_rans_encode_order0(payload) catch { _ => [] }
    if r0.length() > 0 {
      let r0s = v3_rans_to_string(r0)
      if r0s.length() < best.length() {
        best = r0s
        comp_method = 4
      }
    }
    let r1 = cram_rans_encode_order1(payload) catch { _ => [] }
    if r1.length() > 0 {
      let r1s = v3_rans_to_string(r1)
      if r1s.length() < best.length() {
        best = r1s
        comp_method = 4
      }
    }
    if best.length() < payload.length() {
      v3_block(comp_method, 4, content_id, best, payload.length())
    } else {
      v3_block(0, 4, content_id, payload, payload.length())
    }
  }
}

///|
fn v3_container_header(
  length : Int32,
  ref_seq_id : Int32,
  start : Int32,
  span : Int32,
  nrec : Int32,
  counter : Int32,
  bases : Int32,
  nblocks : Int32,
  landmarks : Array[Int32],
) -> String {
  let b = StringBuilder()
  v3_u32_le(b, length)
  v3_itf8(b, ref_seq_id)
  v3_itf8(b, start)
  v3_itf8(b, span)
  v3_itf8(b, nrec)
  v3_ltf8(b, counter)
  v3_ltf8(b, bases)
  v3_itf8(b, nblocks)
  v3_itf8(b, landmarks.length())
  for x in landmarks {
    v3_itf8(b, x)
  }
  let bs = b.to_string()
  let out = StringBuilder()
  out.write_string(bs)
  v3_u32_le(out, crc32(bs))
  out.to_string()
}

///|
fn v3_upper(s : String) -> String {
  let sb = StringBuilder()
  let mut i = 0
  while i < s.length() {
    let ch = s.unsafe_get(i).unsafe_to_char()
    if ch >= 'a' && ch <= 'z' {
      sb.write_char((ch.to_int() - 32).to_uint16().unsafe_to_char())
    } else {
      sb.write_char(ch)
    }
    i = i + 1
  }
  sb.to_string()
}

///|
fn v3_slice_md5(
  refseq : String,
  start : Int32,
  span : Int32,
) -> Array[Int32] raise CramError {
  if start < 1 || span < 0 || start - 1 + span > refseq.length() {
    raise CramError("bam_to_cram_v3: slice window outside reference")
  }
  let window = StringBuilder()
  let mut i = start - 1
  while i < start - 1 + span {
    window.write_char(refseq.unsafe_get(i).unsafe_to_char())
    i = i + 1
  }
  cram_md5(v3_upper(window.to_string()))
}

///|
fn v3_upper_byte(b : Int32) -> Int32 {
  if b >= 97 && b <= 122 {
    b - 32
  } else {
    b
  }
}

///|
/// Map a (ref_base, read_base) substitution pair to its 2-bit code under the
/// CRAM substitution matrix `CRAM_SUBST_MATRIX = "CGTNGTANCATNGCANACGT"`.
/// Rows are ordered by reference base A,C,G,T,N; each row lists the read base
/// that each code 0..3 decodes to. `rb` and `sb` are uppercased ASCII bytes.
fn v3_sub_code(rb : Int32, sb : Int32) -> Int32 raise CramError {
  // ASCII: A=65 C=67 G=71 T=84 N=78
  let row : Array[Int32] = if rb == 65 {
    [67, 71, 84, 78] // A -> C G T N
  } else if rb == 67 {
    [71, 84, 65, 78] // C -> G T A N
  } else if rb == 71 {
    [67, 65, 84, 78] // G -> C A T N
  } else if rb == 84 {
    [71, 67, 65, 78] // T -> G C A N
  } else if rb == 78 {
    [65, 67, 71, 84] // N -> A C G T
  } else {
    raise CramError("bam_to_cram_v3: reference base not A/C/G/T/N")
  }
  let mut code = -1
  let mut j = 0
  while j < 4 {
    if row[j] == sb {
      code = j
    }
    j = j + 1
  }
  if code < 0 {
    raise CramError("bam_to_cram_v3: read base not encodable as a substitution")
  }
  code
}

///|
/// Write a standard CRAM 3.0 stream from a BAM file (stage-1 subset).
pub fn bam_to_cram_v3(
  bam : BamFile,
  reference~ : String,
  records_per_slice~ : Int32 = 10000,
  compression_level~ : Int32 = 6,
) -> String raise CramError {
  let ref_seqs : Map[String, String] = Map([])
  for r in parse_fasta(reference) {
    ref_seqs.set(r.id, v3_upper(r.seq.to_string()))
  }
  let out = StringBuilder()
  // ---- file definition (CRAM 3.0, 20-byte file id) ----
  out.write_string("CRAM")
  v3_u8(out, 3)
  v3_u8(out, 0)
  let mut fi = 0
  while fi < 20 {
    v3_u8(out, 0)
    fi = fi + 1
  }
  // ---- SAM header container ----
  let htext = v3_augment_header(bam, ref_seqs)
  let raw_hdr = StringBuilder()
  let htext_nl = if htext.length() == 0 ||
    htext.unsafe_get(htext.length() - 1).unsafe_to_char() != '\n' {
    htext + "\n"
  } else {
    htext
  }
  v3_u32_le(raw_hdr, htext_nl.length())
  raw_hdr.write_string(htext_nl)
  let hdr_raw = raw_hdr.to_string()
  let hdr_gz = gzip_compress(hdr_raw)
  let b0 = v3_block(1, 0, 0, hdr_gz, hdr_raw.length())
  let eof_payload = StringBuilder()
  v3_append_bytes(eof_payload, v3_eof_marker())
  let b1 = v3_block(0, 0, 0, eof_payload.to_string(), 104)
  let hdr_len = b0.length() + b1.length()
  out.write_string(
    v3_container_header(hdr_len, 0, 0, 0, 0, 0, 0, 2, [0, b0.length()]),
  )
  out.write_string(b0)
  out.write_string(b1)
  // ---- data containers, one per reference id (per-container CH) ----
  // Read-group dictionary from the @RG header lines (order = CRAM RG id).
  let rg_ids : Map[String, Int32] = Map([])
  let mut rg_next = 0
  for line in bam.header.text.split("\n").to_array() {
    if line.has_prefix("@RG") {
      for field in line.split("\t").to_array() {
        if field.has_prefix("ID:") {
          rg_ids.set(field[3:field.length()].to_owned(), rg_next)
          rg_next = rg_next + 1
        }
      }
    }
  }
  let nref = bam.header.references.length()
  let mut rid = 0
  while rid < nref {
    let all_reads : Array[BamRecord] = []
    for rec in bam.records {
      if rec.ref_id == rid && !rec.is_unmapped() {
        all_reads.push(rec)
      }
    }
    // A CRAM slice is one data container; records are split into containers
    // of at most `records_per_slice` records (htslib's SEQS_PER_SLICE default
    // is 10000, together with a bases-per-slice cap of 5000000).
    let per_slice = if records_per_slice < 1 { 1 } else { records_per_slice }
    let n_chunks = (all_reads.length() + per_slice - 1) / per_slice
    let mut chunk = 0
    while chunk < n_chunks {
      let cstart = chunk * per_slice
      let cend = if cstart + per_slice < all_reads.length() {
        cstart + per_slice
      } else {
        all_reads.length()
      }
      let reads : Array[BamRecord] = []
      let mut ci2 = cstart
      while ci2 < cend {
        reads.push(all_reads[ci2])
        ci2 = ci2 + 1
      }
      if reads.length() > 0 {
        let refname = bam.header.references[rid].name
        let refseq = match ref_seqs.get(refname) {
          Some(s) => s
          None =>
            raise CramError("bam_to_cram_v3: reference \{refname} not provided")
        }
        // ---- pass 1: build the tag dictionary (TD) and per-read TL values ----
        // Every record's tag keys ("name(2)+type(1)") are concatenated in order
        // and followed by the "cFC" bookkeeping key; unique combinations form
        // the TD dictionary and each record stores its combination index (TL).
        let tag_keys : Array[String] = []
        let tag_key_idx : Map[String, Int32] = Map([])
        let combos : Array[String] = []
        let combo_idx : Map[String, Int32] = Map([])
        let tl_values : Array[Int32] = []
        let tag_val_blocks : Map[String, StringBuilder] = Map([])
        let tag_len_blocks : Map[String, StringBuilder] = Map([])
        let kinds : Map[String, Int32] = Map([])
        let tl_vals = StringBuilder()
        let rg_vals = StringBuilder()
        let mut need_rg = false
        // A single distinct RG id lets the RG series use a constant
        // single-symbol HUFFMAN code with no external block (samtools does
        // the same for constant int series); several ids need an EXTERNAL
        // series with one itf8 id per record.
        let mut rg_first : Int32 = 0
        let mut rg_any = false
        let mut rg_multi = false
        // Read-feature series for soft/hard clips, ref skips and pads.
        let sc_vals = StringBuilder()
        let hc_vals = StringBuilder()
        let pd_vals = StringBuilder()
        let rs_vals = StringBuilder()
        let mut need_hc = false
        let mut need_pd = false
        let mut need_rs = false
        let mut ri = 0
        while ri < reads.length() {
          let rec = reads[ri]
          // RG:Z may be lifted out of the tag set into the RG data series
          // when it is the record's last auxiliary tag and its value is
          // present in the @RG dictionary; the decoder rebuilds it after all
          // other tags, which matches the input only in that position.
          let rg_id : Int32 = if rec.tags.length() > 0 {
            let last = rec.tags[rec.tags.length() - 1]
            if last.name == "RG" && last.type_code == 'Z' {
              match last.value {
                Str(v) => rg_ids.get(v).unwrap_or(-1)
                _ => -1
              }
            } else {
              -1
            }
          } else {
            -1
          }
          let combo = StringBuilder()
          for tag in rec.tags {
            if rg_id >= 0 && tag.name == "RG" && tag.type_code == 'Z' {
              continue
            }
            let key = v3_tag_key(tag)
            combo.write_string(key)
            match tag_key_idx.get(key) {
              Some(_) => ()
              None => {
                tag_keys.push(key)
                tag_key_idx.set(key, tag_keys.length() - 1)
                tag_val_blocks.set(key, StringBuilder())
                let tc = v3_cram_tag_type(tag)
                let kind = v3_tag_codec_kind(tc)
                kinds.set(key, kind)
                if kind == 1 {
                  tag_len_blocks.set(key, StringBuilder())
                }
              }
            }
          }
          match tag_key_idx.get("cFC") {
            Some(_) => ()
            None => {
              tag_keys.push("cFC")
              tag_key_idx.set("cFC", tag_keys.length() - 1)
              tag_val_blocks.set("cFC", StringBuilder())
              kinds.set("cFC", 1)
              tag_len_blocks.set("cFC", StringBuilder())
            }
          }
          combo.write_string("cFC")
          let cs = combo.to_string()
          let idx = match combo_idx.get(cs) {
            Some(i) => i
            None => {
              combos.push(cs)
              combo_idx.set(cs, combos.length() - 1)
              combos.length() - 1
            }
          }
          tl_values.push(idx)
          ri = ri + 1
        }
        let mut mn0 = -1
        let mut max_end = -1
        let mut total_bases = 0
        let mut prev_pos0 = -1
        let names = StringBuilder()
        let quals = StringBuilder()
        let bf_vals = StringBuilder()
        let rl_vals = StringBuilder()
        let mq_vals = StringBuilder()
        let ap_vals = StringBuilder()
        let fn_vals = StringBuilder()
        let fc_vals = StringBuilder()
        let fp_vals = StringBuilder()
        let bs_vals = StringBuilder()
        let in_vals = StringBuilder()
        let dl_vals = StringBuilder()
        ri = 0
        while ri < reads.length() {
          let rec = reads[ri]
          let rg_id : Int32 = if rec.tags.length() > 0 {
            let last = rec.tags[rec.tags.length() - 1]
            if last.name == "RG" && last.type_code == 'Z' {
              match last.value {
                Str(v) => rg_ids.get(v).unwrap_or(-1)
                _ => -1
              }
            } else {
              -1
            }
          } else {
            -1
          }
          // TL (tag combination index) and tag values, in pass-1 order. The
          // "cFC" value 3 (bits 0+1) tells the CRAM decoder not to auto-generate
          // MD/NM; the decoder strips the cF tag itself on read-back.
          // Every record contributes one RG dictionary id (records without
          // an RG:Z tag contribute -1, the decoder's "no read group" value).
          if !rg_any {
            rg_any = true
            rg_first = rg_id
          } else if rg_first != rg_id {
            rg_multi = true
          }
          need_rg = true
          v3_itf8(rg_vals, rg_id)
          v3_itf8(tl_vals, tl_values[ri])
          for tag in rec.tags {
            if rg_id >= 0 && tag.name == "RG" && tag.type_code == 'Z' {
              continue
            }
            let tc = v3_cram_tag_type(tag)
            let key = v3_tag_key(tag)
            if tc == 'Z' || tc == 'H' {
              match tag_val_blocks.get(key) {
                Some(sb) => v3_tag_str_bytes(tag, sb)
                None =>
                  raise CramError(
                    "bam_to_cram_v3: internal error: missing tag block",
                  )
              }
            } else if tc == 'B' {
              // B arrays: per-record length interleaved with the value bytes in
              // one EXTERNAL series (samtools uses the key as both length and
              // value content id).
              match tag_val_blocks.get(key) {
                Some(sb) => {
                  v3_itf8(sb, v3_tag_b_len(tag))
                  v3_tag_b_bytes(tag, sb)
                }
                None =>
                  raise CramError(
                    "bam_to_cram_v3: internal error: missing tag block",
                  )
              }
            } else {
              // Fixed-width tags (A/c/C/s/S/i/I/f): per-record length series +
              // raw value bytes.
              let nb = v3_tag_value_len(tc)
              match (tag_len_blocks.get(key), tag_val_blocks.get(key)) {
                (Some(lb), Some(vb)) => {
                  v3_itf8(lb, nb)
                  v3_tag_value_bytes(tag, tc, vb)
                }
                _ =>
                  raise CramError(
                    "bam_to_cram_v3: internal error: missing tag block",
                  )
              }
            }
          }
          match (tag_len_blocks.get("cFC"), tag_val_blocks.get("cFC")) {
            (Some(cf_len), Some(cf_val)) => {
              v3_itf8(cf_len, 1)
              v3_u8(cf_val, 3) // cF=3: decoder must not auto-generate MD or NM
            }
            _ => ()
          }
          if rec.pos < 0 {
            raise CramError("bam_to_cram_v3: read outside reference")
          }
          if prev_pos0 >= 0 && rec.pos < prev_pos0 {
            raise CramError("bam_to_cram_v3: reads must be coordinate-sorted")
          }
          if mn0 < 0 {
            mn0 = rec.pos
          }
          // Walk the CIGAR, emitting X / I / D features and reconstructing the
          // reference span; M/=/X matches are left implicit (filled from the ref).
          let mut read_pos = 1 // 1-based position within SEQ
          let mut ref_pos = rec.pos // 0-based position on the reference
          let mut feat_count = 0
          let mut prev_fp = 0
          let mut ci = 0
          while ci < rec.cigar.length() {
            let e = rec.cigar[ci]
            let op = e.op
            let ln = e.length
            if op == BamCigarOp::Match ||
              op == BamCigarOp::Equal ||
              op == BamCigarOp::Diff {
              let mut k = 0
              while k < ln {
                if read_pos - 1 >= rec.seq.length() ||
                  ref_pos >= refseq.length() {
                  raise CramError(
                    "bam_to_cram_v3: CIGAR extends past read/reference",
                  )
                }
                let rb = refseq.unsafe_get(ref_pos).to_int() & 0xFF
                let sb = v3_upper_byte(
                  rec.seq.unsafe_get(read_pos - 1).to_int() & 0xFF,
                )
                if rb != sb {
                  let code = v3_sub_code(rb, sb)
                  v3_u8(fc_vals, 88) // 'X'
                  v3_itf8(fp_vals, read_pos - prev_fp)
                  prev_fp = read_pos
                  v3_u8(bs_vals, code)
                  feat_count = feat_count + 1
                }
                read_pos = read_pos + 1
                ref_pos = ref_pos + 1
                k = k + 1
              }
            } else if op == BamCigarOp::Insert {
              v3_u8(fc_vals, 73) // 'I'
              v3_itf8(fp_vals, read_pos - prev_fp)
              prev_fp = read_pos
              let mut k = 0
              while k < ln {
                if read_pos - 1 >= rec.seq.length() {
                  raise CramError("bam_to_cram_v3: insertion extends past read")
                }
                v3_u8(in_vals, rec.seq.unsafe_get(read_pos - 1).to_int() & 0xFF)
                read_pos = read_pos + 1
                k = k + 1
              }
              v3_u8(in_vals, 0) // BYTE_ARRAY_STOP terminator
              feat_count = feat_count + 1
            } else if op == BamCigarOp::Delete {
              v3_u8(fc_vals, 68) // 'D'
              v3_itf8(fp_vals, read_pos - prev_fp)
              prev_fp = read_pos
              v3_itf8(dl_vals, ln)
              ref_pos = ref_pos + ln
              feat_count = feat_count + 1
            } else if op == BamCigarOp::SoftClip {
              // Soft clip: FC='S' with the clipped SEQ bytes in the SC series
              // (BYTE_ARRAY_STOP, NUL-terminated), like the IN series.
              v3_u8(fc_vals, 83) // 'S'
              v3_itf8(fp_vals, read_pos - prev_fp)
              prev_fp = read_pos
              let mut k = 0
              while k < ln {
                if read_pos - 1 >= rec.seq.length() {
                  raise CramError("bam_to_cram_v3: soft clip extends past read")
                }
                v3_u8(sc_vals, rec.seq.unsafe_get(read_pos - 1).to_int() & 0xFF)
                read_pos = read_pos + 1
                k = k + 1
              }
              v3_u8(sc_vals, 0) // BYTE_ARRAY_STOP terminator
              feat_count = feat_count + 1
            } else if op == BamCigarOp::HardClip {
              // Hard clip: FC='H' with the clip length in the HC series; the
              // clipped bases are absent from SEQ.
              need_hc = true
              v3_u8(fc_vals, 72) // 'H'
              v3_itf8(fp_vals, read_pos - prev_fp)
              prev_fp = read_pos
              v3_itf8(hc_vals, ln)
              feat_count = feat_count + 1
            } else if op == BamCigarOp::Skip {
              // Ref skip: FC='N' with the skipped length in the RS series.
              need_rs = true
              v3_u8(fc_vals, 78) // 'N'
              v3_itf8(fp_vals, read_pos - prev_fp)
              prev_fp = read_pos
              v3_itf8(rs_vals, ln)
              ref_pos = ref_pos + ln
              feat_count = feat_count + 1
            } else if op == BamCigarOp::Pad {
              // Pad: FC='P' with the padding length in the PD series; neither
              // the read nor the reference advance.
              need_pd = true
              v3_u8(fc_vals, 80) // 'P'
              v3_itf8(fp_vals, read_pos - prev_fp)
              prev_fp = read_pos
              v3_itf8(pd_vals, ln)
              feat_count = feat_count + 1
            } else {
              raise CramError(
                "bam_to_cram_v3: unsupported CIGAR op (only M/=/X/I/D/S/H/N/P supported)",
              )
            }
            ci = ci + 1
          }
          if read_pos - 1 != rec.seq.length() {
            raise CramError(
              "bam_to_cram_v3: CIGAR length does not match SEQ length",
            )
          }
          if rec.qual.length() != rec.seq.length() {
            raise CramError(
              "bam_to_cram_v3: QUAL length does not match SEQ length",
            )
          }
          if ref_pos > refseq.length() {
            raise CramError("bam_to_cram_v3: read outside reference")
          }
          if ref_pos > max_end {
            max_end = ref_pos
          }
          total_bases = total_bases + rec.seq.length()
          let ap = if prev_pos0 < 0 {
            rec.pos - mn0
          } else {
            rec.pos - prev_pos0
          }
          v3_itf8(ap_vals, ap)
          prev_pos0 = rec.pos
          v3_itf8(bf_vals, rec.flag)
          v3_itf8(rl_vals, rec.seq.length())
          v3_itf8(mq_vals, rec.mapq)
          v3_itf8(fn_vals, feat_count)
          names.write_string(rec.qname)
          v3_u8(names, 0)
          let mut q = 0
          while q < rec.qual.length() {
            let qv = (rec.qual.unsafe_get(q).to_int() & 0xFF) - 33
            v3_u8(quals, qv)
            q = q + 1
          }
          ri = ri + 1
        }
        // Build the compression header after the walk so the HC/PD/RS series
        // flags reflect the CIGAR ops actually emitted.
        let td = StringBuilder()
        for cs in combos {
          td.write_string(cs)
          v3_u8(td, 0)
        }
        // The dictionary always contains at least the "cFC" combination.
        let td_str = td.to_string()
        // -2 = EXTERNAL series; -1 or a dictionary id = constant single-symbol
        // HUFFMAN (rg_first may be -1 for records without RG:Z tags).
        let rg_single_id : Int32 = if !rg_multi { rg_first } else { -2 }
        let arr = v3_ch_payload_dynamic(
          td_str, tag_keys, kinds, need_hc, need_pd, need_rs, rg_single_id,
        )
        let sb2 = StringBuilder()
        v3_append_bytes(sb2, arr)
        let ch_block = v3_block(0, 1, 0, sb2.to_string(), arr.length())
        let start = mn0 + 1
        let span = max_end - start + 1
        let md5 = v3_slice_md5(refseq, start, span)
        // slice header: 1 core block + 12 external series (+ TL, tag value
        // blocks and per-tag length series when tags are present)
        let mut n_extra : Int32 = 1 // TL series
        if rg_single_id == -2 {
          n_extra = n_extra + 1 // RG series (EXTERNAL form only)
        }
        for key in tag_keys {
          let k_extra : Int32 = if kinds.get(key).unwrap_or(0) == 1 {
            2
          } else {
            1
          }
          n_extra = n_extra + k_extra
        }
        // Read-feature series blocks: SC always exists once declared by the
        // record map; HC/PD/RS only when their CIGAR ops occurred.
        let mut n_feat : Int32 = 0
        if fn_vals.to_string().length() > 0 || true {
          // SC is declared unconditionally in the record map; a block is only
          // needed when soft clips occurred (feat content present).
          if sc_vals.to_string().length() > 0 {
            n_feat = n_feat + 1
          }
          if need_hc {
            n_feat = n_feat + 1
          }
          if need_pd {
            n_feat = n_feat + 1
          }
          if need_rs {
            n_feat = n_feat + 1
          }
        }
        let sh = StringBuilder()
        v3_itf8(sh, rid)
        v3_itf8(sh, start)
        v3_itf8(sh, span)
        v3_itf8(sh, reads.length())
        v3_ltf8(sh, 0)
        v3_itf8(sh, 13 + n_extra + n_feat) // num_blocks = core + external series
        v3_itf8(sh, 12 + n_extra + n_feat) // num_content_ids
        let content_ids : Array[Int32] = [
          11, 12, 13, 23, 21, 15, 22, 25, 26, 27, 28, 29,
        ]
        for cid in content_ids {
          v3_itf8(sh, cid)
        }
        if sc_vals.to_string().length() > 0 {
          v3_itf8(sh, 14) // SC series
        }
        if need_hc {
          v3_itf8(sh, 31) // HC series
        }
        if need_pd {
          v3_itf8(sh, 32) // PD series
        }
        if need_rs {
          v3_itf8(sh, 33) // RS series
        }
        if rg_single_id == -2 {
          v3_itf8(sh, 34) // RG series (EXTERNAL form only)
        }
        v3_itf8(sh, 30) // TL values
        for key in tag_keys {
          let kid = v3_key_int(key)
          if kinds.get(key).unwrap_or(0) == 1 {
            v3_itf8(sh, kid | 0x1000000) // tag length series
          }
          v3_itf8(sh, kid) // tag value series
        }
        v3_u8(sh, 0xFF)
        v3_u8(sh, 0xFF)
        v3_u8(sh, 0xFF)
        v3_u8(sh, 0xFF)
        v3_u8(sh, 0x0F)
        v3_append_bytes(sh, md5)
        let sh_str = sh.to_string()
        let sh_block = v3_block(0, 2, 0, sh_str, sh_str.length())
        let core_block = v3_block(0, 5, 0, "", 0)
        let rn_str = names.to_string()
        let qs_str = quals.to_string()
        let in_str = in_vals.to_string()
        let ap_str = ap_vals.to_string()
        let rl_str = rl_vals.to_string()
        let bf_str = bf_vals.to_string()
        let mq_str = mq_vals.to_string()
        let fn_str = fn_vals.to_string()
        let fc_str = fc_vals.to_string()
        let fp_str = fp_vals.to_string()
        let bs_str = bs_vals.to_string()
        let dl_str = dl_vals.to_string()
        let rn_block = v3_cdata_block(11, rn_str, compression_level)
        let qs_block = v3_cdata_block(12, qs_str, compression_level)
        let in_block = v3_cdata_block(13, in_str, compression_level)
        let ap_block = v3_cdata_block(23, ap_str, compression_level)
        let rl_block = v3_cdata_block(21, rl_str, compression_level)
        let bf_block = v3_cdata_block(15, bf_str, compression_level)
        let mq_block = v3_cdata_block(22, mq_str, compression_level)
        let fn_block = v3_cdata_block(25, fn_str, compression_level)
        let fc_block = v3_cdata_block(26, fc_str, compression_level)
        let fp_block = v3_cdata_block(27, fp_str, compression_level)
        let bs_block = v3_cdata_block(28, bs_str, compression_level)
        let dl_block = v3_cdata_block(29, dl_str, compression_level)
        let mut blocks = ch_block +
          sh_block +
          core_block +
          rn_block +
          qs_block +
          in_block +
          ap_block +
          rl_block +
          bf_block +
          mq_block +
          fn_block +
          fc_block +
          fp_block +
          bs_block +
          dl_block
        if sc_vals.to_string().length() > 0 {
          let sc_str = sc_vals.to_string()
          blocks = blocks + v3_cdata_block(14, sc_str, compression_level)
        }
        if need_hc {
          let hc_str = hc_vals.to_string()
          blocks = blocks + v3_cdata_block(31, hc_str, compression_level)
        }
        if need_pd {
          let pd_str = pd_vals.to_string()
          blocks = blocks + v3_cdata_block(32, pd_str, compression_level)
        }
        if need_rs {
          let rs_str = rs_vals.to_string()
          blocks = blocks + v3_cdata_block(33, rs_str, compression_level)
        }
        if rg_single_id == -2 {
          let rg_str = rg_vals.to_string()
          blocks = blocks + v3_cdata_block(34, rg_str, compression_level)
        }
        let tl_str = tl_vals.to_string()
        blocks = blocks + v3_cdata_block(30, tl_str, compression_level)
        for key in tag_keys {
          let kid = v3_key_int(key)
          if kinds.get(key).unwrap_or(0) == 1 {
            match tag_len_blocks.get(key) {
              Some(lb) => {
                let ls = lb.to_string()
                blocks = blocks +
                  v3_cdata_block(kid | 0x1000000, ls, compression_level)
              }
              None => ()
            }
          }
          match tag_val_blocks.get(key) {
            Some(sb) => {
              let vs = sb.to_string()
              blocks = blocks + v3_cdata_block(kid, vs, compression_level)
            }
            None => ()
          }
        }
        out.write_string(
          v3_container_header(
            blocks.length(),
            rid,
            start,
            span,
            reads.length(),
            0,
            total_bases,
            15 + n_extra + n_feat,
            [ch_block.length()],
          ),
        )
        out.write_string(blocks)
      }
      chunk = chunk + 1
    }
    rid = rid + 1
  }
  // ---- EOF container ----
  let eofc = StringBuilder()
  v3_append_bytes(eofc, v3_eof_container())
  out.write_string(eofc.to_string())
  out.to_string()
}

///|
fn v3_md5_hex(bytes : Array[Int32]) -> String {
  let hexchars = "0123456789abcdef"
  let sb = StringBuilder()
  for b in bytes {
    sb.write_char(hexchars.unsafe_get((b >> 4) & 0xF).unsafe_to_char())
    sb.write_char(hexchars.unsafe_get(b & 0xF).unsafe_to_char())
  }
  sb.to_string()
}

///|
/// Rebuild the SAM header with @SQ lines (with M5 = uppercase reference MD5)
/// derived from the BAM references, so samtools can associate the external
/// reference when decoding SEQ. Non-@SQ lines from the original header text
/// are preserved.
fn v3_augment_header(bam : BamFile, ref_seqs : Map[String, String]) -> String {
  let out = StringBuilder()
  for line in bam.header.text.split("\n").to_array() {
    let ls = line.to_owned()
    if ls.length() == 0 {
      continue
    }
    if ls.has_prefix("@SQ") {
      continue
    }
    out.write_string(ls)
    out.write_char('\n')
  }
  for r in bam.header.references {
    out.write_string("@SQ\tSN:" + r.name + "\tLN:" + r.length.to_string())
    match ref_seqs.get(r.name) {
      Some(seq) => out.write_string("\tM5:" + v3_md5_hex(cram_md5(seq)))
      None => ()
    }
    out.write_char('\n')
  }
  out.to_string()
}
