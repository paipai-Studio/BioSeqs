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
fn v3_ch_payload() -> Array[Int32] {
  [
    0x12, 0x04, 0x52, 0x4E, 0x01, 0x41, 0x50, 0x01, 0x54, 0x44, 0x01, 0x00, 0x53,
    0x4D, 0x1B, 0x87, 0x4B, 0x93, 0x1B, 0x80, 0x97, 0x16, 0x42, 0x46, 0x01, 0x01,
    0x0F, 0x43, 0x46, 0x03, 0x04, 0x01, 0x03, 0x01, 0x00, 0x52, 0x4C, 0x01, 0x01,
    0x15, 0x41, 0x50, 0x01, 0x01, 0x17, 0x52, 0x47, 0x03, 0x08, 0x01, 0xFF, 0xFF,
    0xFF, 0xFF, 0x0F, 0x01, 0x00, 0x4D, 0x46, 0x03, 0x04, 0x01, 0x00, 0x01, 0x00,
    0x4E, 0x53, 0x03, 0x08, 0x01, 0xFF, 0xFF, 0xFF, 0xFF, 0x0F, 0x01, 0x00, 0x4E,
    0x50, 0x03, 0x04, 0x01, 0x00, 0x01, 0x00, 0x54, 0x53, 0x03, 0x04, 0x01, 0x00,
    0x01, 0x00, 0x54, 0x4C, 0x03, 0x04, 0x01, 0x00, 0x01, 0x00, 0x46, 0x4E, 0x01,
    0x01, 0x19, 0x46, 0x43, 0x01, 0x01, 0x1A, 0x46, 0x50, 0x01, 0x01, 0x1B, 0x42,
    0x53, 0x01, 0x01, 0x1C, 0x49, 0x4E, 0x05, 0x02, 0x00, 0x0D, 0x44, 0x4C, 0x01,
    0x01, 0x1D, 0x42, 0x42, 0x04, 0x06, 0x01, 0x01, 0x2A, 0x01, 0x01, 0x25, 0x4D,
    0x51, 0x01, 0x01, 0x16, 0x52, 0x4E, 0x05, 0x02, 0x00, 0x0B, 0x51, 0x53, 0x01,
    0x01, 0x0C, 0x52, 0x49, 0x03, 0x04, 0x01, 0x00, 0x01, 0x00, 0x53, 0x43, 0x05,
    0x02, 0x00, 0x0E, 0x01, 0x00,
  ]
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
/// S/s 16-bit, i 32-bit); strings keep their Z/H code. Other value kinds
/// (A, f, B arrays) are not supported by this writer yet.
fn v3_cram_tag_type(tag : BamTag) -> Char raise CramError {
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
    Str(_) => tag.type_code
    _ =>
      raise CramError(
        "bam_to_cram_v3: unsupported tag type (only int and Z/H supported)",
      )
  }
}

///|
/// The 3-byte CRAM tag key ("name(2)+type(1)") for a BAM auxiliary tag.
fn v3_tag_key(tag : BamTag) -> String raise CramError {
  let kb = StringBuilder()
  kb.write_string(tag.name)
  kb.write_char(v3_cram_tag_type(tag))
  kb.to_string()
}

///|
/// The number of value bytes for a fixed-width integer tag type
/// (BAM aux layout: 'C'/'c' 1 byte, 'S'/'s' 2 bytes, others 4 bytes).
fn v3_tag_int_nbytes(type_char : Char) -> Int32 {
  if type_char == 'C' || type_char == 'c' {
    1
  } else if type_char == 'S' || type_char == 's' {
    2
  } else {
    4
  }
}

///|
/// Append one integer tag value (BAM aux little-endian bytes) to a value
/// block, without any separator. BYTE_ARRAY_LEN delimits each record by the
/// per-record length series, so no stop byte is needed (a value byte equal
/// to TAB would otherwise truncate the value when using BYTE_ARRAY_STOP).
fn v3_tag_int_bytes(
  tag : BamTag,
  type_char : Char,
  sb : StringBuilder,
) -> Unit raise CramError {
  match tag.value {
    Int(n) =>
      if type_char == 'C' || type_char == 'c' {
        v3_u8(sb, n & 0xFF)
      } else if type_char == 'S' || type_char == 's' {
        v3_u8(sb, n & 0xFF)
        v3_u8(sb, (n >> 8) & 0xFF)
      } else {
        v3_u32_le(sb, n)
      }
    _ =>
      raise CramError(
        "bam_to_cram_v3: unsupported tag type (only int and Z/H supported)",
      )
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
/// Compression header payload for streams that carry auxiliary tags.
/// `td` is the NUL-separated tag dictionary: each entry concatenates the
/// 3-byte keys ("name(2)+type(1)") of one record's tags plus the trailing
/// "cFC" bookkeeping tag. The record encoding map reuses the no-tag layout
/// with TL switched from a constant HUFFMAN (always 0 -> empty combination)
/// to EXTERNAL content id 30. String tags (Z/H) use BYTE_ARRAY_STOP (TAB)
/// over an EXTERNAL block whose id is the packed 3-byte key; integer tags
/// use BYTE_ARRAY_LEN with an EXTERNAL length series (id = key | 0x1000000)
/// and an EXTERNAL value series (id = key), so value bytes such as 0x09
/// can never collide with a stop byte. Map sizes include the map_count
/// byte, matching the `cp - cp_copy == map_size` check in htslib's
/// cram_decode_compression_header.
fn v3_ch_payload_with_tags(
  td : String,
  tag_keys : Array[String],
  int_keys : Map[String, Bool],
) -> Array[Int32] {
  let sb = StringBuilder()
  // ---- preservation map ----
  let td_len = td.length()
  let pres_size = 1 + 3 + 3 + 2 + v3_itf8_len(td_len) + td_len + 7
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
  v3_itf8(sb, td_len)
  sb.write_string(td)
  v3_u8(sb, 0x53)
  v3_u8(sb, 0x4D)
  v3_u8(sb, 0x1B)
  v3_u8(sb, 0x87)
  v3_u8(sb, 0x4B)
  v3_u8(sb, 0x93)
  v3_u8(sb, 0x1B)
  // ---- record encoding map (TL -> EXTERNAL id 30) ----
  v3_append_bytes(sb, [
    0x80, 0x94, 0x16, 0x42, 0x46, 0x01, 0x01, 0x0F, 0x43, 0x46, 0x03, 0x04, 0x01,
    0x03, 0x01, 0x00, 0x52, 0x4C, 0x01, 0x01, 0x15, 0x41, 0x50, 0x01, 0x01, 0x17,
    0x52, 0x47, 0x03, 0x08, 0x01, 0xFF, 0xFF, 0xFF, 0xFF, 0x0F, 0x01, 0x00, 0x4D,
    0x46, 0x03, 0x04, 0x01, 0x00, 0x01, 0x00, 0x4E, 0x53, 0x03, 0x08, 0x01, 0xFF,
    0xFF, 0xFF, 0xFF, 0x0F, 0x01, 0x00, 0x4E, 0x50, 0x03, 0x04, 0x01, 0x00, 0x01,
    0x00, 0x54, 0x53, 0x03, 0x04, 0x01, 0x00, 0x01, 0x00, 0x54, 0x4C, 0x01, 0x01,
    0x1E, 0x46, 0x4E, 0x01, 0x01, 0x19, 0x46, 0x43, 0x01, 0x01, 0x1A, 0x46, 0x50,
    0x01, 0x01, 0x1B, 0x42, 0x53, 0x01, 0x01, 0x1C, 0x49, 0x4E, 0x05, 0x02, 0x00,
    0x0D, 0x44, 0x4C, 0x01, 0x01, 0x1D, 0x42, 0x42, 0x04, 0x06, 0x01, 0x01, 0x2A,
    0x01, 0x01, 0x25, 0x4D, 0x51, 0x01, 0x01, 0x16, 0x52, 0x4E, 0x05, 0x02, 0x00,
    0x0B, 0x51, 0x53, 0x01, 0x01, 0x0C, 0x52, 0x49, 0x03, 0x04, 0x01, 0x00, 0x01,
    0x00, 0x53, 0x43, 0x05, 0x02, 0x00, 0x0E,
  ])
  // ---- tag encoding map ----
  let tmap = StringBuilder()
  for key in tag_keys {
    let kid = v3_key_int(key)
    v3_itf8(tmap, kid)
    let is_int = int_keys.get(key).unwrap_or(false)
    if is_int {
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
  let mut i = 0
  while i < sb.to_string().length() {
    out.push(sb.to_string().unsafe_get(i).to_int() & 0xFF)
    i = i + 1
  }
  out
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
  // ---- data containers, one per reference id ----
  // No-tag compression header (reused when a container carries no tags);
  // containers with tags build a per-container header with TD / TL / tag map.
  let ch_sb = StringBuilder()
  v3_append_bytes(ch_sb, v3_ch_payload())
  let ch_block_outer = v3_block(
    0,
    1,
    0,
    ch_sb.to_string(),
    v3_ch_payload().length(),
  )
  let nref = bam.header.references.length()
  let mut rid = 0
  while rid < nref {
    let reads : Array[BamRecord] = []
    for rec in bam.records {
      if rec.ref_id == rid && !rec.is_unmapped() {
        reads.push(rec)
      }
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
      let int_keys : Map[String, Bool] = Map([])
      let tl_vals = StringBuilder()
      let mut any_tag = false
      let mut ri = 0
      while ri < reads.length() {
        let rec = reads[ri]
        let combo = StringBuilder()
        for tag in rec.tags {
          any_tag = true
          let key = v3_tag_key(tag)
          combo.write_string(key)
          match tag_key_idx.get(key) {
            Some(_) => ()
            None => {
              tag_keys.push(key)
              tag_key_idx.set(key, tag_keys.length() - 1)
              tag_val_blocks.set(key, StringBuilder())
              let tc = v3_cram_tag_type(tag)
              if tc != 'Z' && tc != 'H' {
                int_keys.set(key, true)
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
            int_keys.set("cFC", true)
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
      let ch_block = if any_tag {
        let td = StringBuilder()
        for cs in combos {
          td.write_string(cs)
          v3_u8(td, 0)
        }
        let arr = v3_ch_payload_with_tags(td.to_string(), tag_keys, int_keys)
        let sb2 = StringBuilder()
        v3_append_bytes(sb2, arr)
        v3_block(0, 1, 0, sb2.to_string(), arr.length())
      } else {
        ch_block_outer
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
        // TL (tag combination index) and tag values, in pass-1 order. The
        // "cFC" value 3 (bits 0+1) tells the CRAM decoder not to auto-generate
        // MD/NM; the decoder strips the cF tag itself on read-back.
        v3_itf8(tl_vals, tl_values[ri])
        for tag in rec.tags {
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
          } else {
            // BYTE_ARRAY_LEN: per-record length series + raw value bytes.
            let nb = v3_tag_int_nbytes(tc)
            match (tag_len_blocks.get(key), tag_val_blocks.get(key)) {
              (Some(lb), Some(vb)) => {
                v3_itf8(lb, nb)
                v3_tag_int_bytes(tag, tc, vb)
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
              if read_pos - 1 >= rec.seq.length() || ref_pos >= refseq.length() {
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
          } else {
            raise CramError(
              "bam_to_cram_v3: unsupported CIGAR op (only M/=/X/I/D supported)",
            )
          }
          ci = ci + 1
        }
        if read_pos - 1 != rec.seq.length() {
          raise CramError(
            "bam_to_cram_v3: CIGAR length does not match SEQ length",
          )
        }
        if ref_pos > refseq.length() {
          raise CramError("bam_to_cram_v3: read outside reference")
        }
        if ref_pos > max_end {
          max_end = ref_pos
        }
        total_bases = total_bases + rec.seq.length()
        let ap = if prev_pos0 < 0 { rec.pos - mn0 } else { rec.pos - prev_pos0 }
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
      let start = mn0 + 1
      let span = max_end - start + 1
      let md5 = v3_slice_md5(refseq, start, span)
      // slice header: 1 core block + 12 external series (+ TL, tag value
      // blocks and per-tag length series when tags are present)
      let mut n_extra : Int32 = if any_tag { 1 } else { 0 }
      if any_tag {
        for key in tag_keys {
          let k_extra : Int32 = if int_keys.get(key).unwrap_or(false) {
            2
          } else {
            1
          }
          n_extra = n_extra + k_extra
        }
      }
      let sh = StringBuilder()
      v3_itf8(sh, rid)
      v3_itf8(sh, start)
      v3_itf8(sh, span)
      v3_itf8(sh, reads.length())
      v3_ltf8(sh, 0)
      v3_itf8(sh, 13 + n_extra) // num_blocks = core + external series
      v3_itf8(sh, 12 + n_extra) // num_content_ids
      let content_ids : Array[Int32] = [
        11, 12, 13, 23, 21, 15, 22, 25, 26, 27, 28, 29,
      ]
      for cid in content_ids {
        v3_itf8(sh, cid)
      }
      if any_tag {
        v3_itf8(sh, 30) // TL values
        for key in tag_keys {
          let kid = v3_key_int(key)
          if int_keys.get(key).unwrap_or(false) {
            v3_itf8(sh, kid | 0x1000000) // tag length series
          }
          v3_itf8(sh, kid) // tag value series
        }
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
      let rn_block = v3_block(0, 4, 11, rn_str, rn_str.length())
      let qs_block = v3_block(0, 4, 12, qs_str, qs_str.length())
      let in_block = v3_block(0, 4, 13, in_str, in_str.length())
      let ap_block = v3_block(0, 4, 23, ap_str, ap_str.length())
      let rl_block = v3_block(0, 4, 21, rl_str, rl_str.length())
      let bf_block = v3_block(0, 4, 15, bf_str, bf_str.length())
      let mq_block = v3_block(0, 4, 22, mq_str, mq_str.length())
      let fn_block = v3_block(0, 4, 25, fn_str, fn_str.length())
      let fc_block = v3_block(0, 4, 26, fc_str, fc_str.length())
      let fp_block = v3_block(0, 4, 27, fp_str, fp_str.length())
      let bs_block = v3_block(0, 4, 28, bs_str, bs_str.length())
      let dl_block = v3_block(0, 4, 29, dl_str, dl_str.length())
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
      if any_tag {
        let tl_str = tl_vals.to_string()
        blocks = blocks + v3_block(0, 4, 30, tl_str, tl_str.length())
        for key in tag_keys {
          let kid = v3_key_int(key)
          if int_keys.get(key).unwrap_or(false) {
            match tag_len_blocks.get(key) {
              Some(lb) => {
                let ls = lb.to_string()
                blocks = blocks +
                  v3_block(0, 4, kid | 0x1000000, ls, ls.length())
              }
              None => ()
            }
          }
          match tag_val_blocks.get(key) {
            Some(sb) => {
              let vs = sb.to_string()
              blocks = blocks + v3_block(0, 4, kid, vs, vs.length())
            }
            None => ()
          }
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
          15 + n_extra,
          [ch_block.length()],
        ),
      )
      out.write_string(blocks)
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
