///|
/// Standard gzip (RFC 1952) decompression, reusing the DEFLATE decoder from
/// `bgzf.mbt`. Handles a single-member stream (the usual `.gz` file layout).

///|
pub fn gzip_decompress(data : String) -> String raise BgzfError {
  let n = data.length()
  if n < 18 {
    raise BgzfError("gzip data too short")
  }
  if data.unsafe_get(0).to_int() != 0x1F || data.unsafe_get(1).to_int() != 0x8B {
    raise BgzfError("Invalid gzip magic number")
  }
  if (data.unsafe_get(2).to_int() & 0xFF) != 8 {
    raise BgzfError("Unsupported gzip compression method")
  }
  let flags = data.unsafe_get(3).to_int() & 0xFF
  let mut pos = 10
  if (flags & 0x04) != 0 {
    let xlen = (data.unsafe_get(pos).to_int() & 0xFF) |
      ((data.unsafe_get(pos + 1).to_int() & 0xFF) << 8)
    pos = pos + 2 + xlen
  }
  if (flags & 0x08) != 0 {
    while pos < n && data.unsafe_get(pos) != 0 {
      pos = pos + 1
    }
    pos = pos + 1
  }
  if (flags & 0x10) != 0 {
    while pos < n && data.unsafe_get(pos) != 0 {
      pos = pos + 1
    }
    pos = pos + 1
  }
  if (flags & 0x02) != 0 {
    pos = pos + 2
  }
  let trailer_pos = n - 8
  if trailer_pos < pos {
    raise BgzfError("Invalid gzip trailer")
  }
  let isize = get_uint32_le(data, trailer_pos + 4)
  let compressed = data[pos:trailer_pos].to_owned()
  deflate_decode(compressed, isize)
}

///|
/// Decompress `data` if it begins with the gzip magic number; return it
/// unchanged otherwise.
pub fn gunzip_if_needed(data : String) -> String raise BgzfError {
  if data.length() >= 2 &&
    data.unsafe_get(0).to_int() == 0x1F &&
    data.unsafe_get(1).to_int() == 0x8B {
    gzip_decompress(data)
  } else {
    data
  }
}

///|
fn gzip_put_u16_le(sb : StringBuilder, v : Int32) -> Unit {
  sb.write_char((v & 0xFF).to_uint16().unsafe_to_char())
  sb.write_char(((v >> 8) & 0xFF).to_uint16().unsafe_to_char())
}

///|
fn gzip_put_u32_le(sb : StringBuilder, v : Int32) -> Unit {
  sb.write_char((v & 0xFF).to_uint16().unsafe_to_char())
  sb.write_char(((v >> 8) & 0xFF).to_uint16().unsafe_to_char())
  sb.write_char(((v >> 16) & 0xFF).to_uint16().unsafe_to_char())
  sb.write_char(((v >> 24) & 0xFF).to_uint16().unsafe_to_char())
}

///|
/// Compress `data` into a single-member gzip (RFC 1952) stream.
///
/// For payloads up to one BGZF block (65505 bytes) the DEFLATE payload comes
/// from the project's real LZ77 + Huffman encoder (`bgzf_build_block`), so
/// compressible data is genuinely smaller. Larger payloads fall back to stored
/// DEFLATE blocks (still valid gzip, no size reduction).
pub fn gzip_compress(data : String) -> String {
  let n = data.length()
  let sb = StringBuilder()
  sb.write_char((0x1F).to_uint16().unsafe_to_char())
  sb.write_char((0x8B).to_uint16().unsafe_to_char())
  sb.write_char((0x08).to_uint16().unsafe_to_char())
  sb.write_char((0x00).to_uint16().unsafe_to_char())
  gzip_put_u32_le(sb, 0) // MTIME
  sb.write_char((0x00).to_uint16().unsafe_to_char()) // XFL
  sb.write_char((0xFF).to_uint16().unsafe_to_char()) // OS unknown
  if n <= 65505 {
    // Reuse the BGZF encoder; strip its 18-byte header and 8-byte trailer.
    let block = bgzf_build_block(data)
    sb.write_string(block[18:block.length() - 8].to_owned())
  } else {
    let mut pos = 0
    while pos < n {
      let remain = n - pos
      let len = if remain > 65535 { 65535 } else { remain }
      let is_final = if pos + len >= n { 1 } else { 0 }
      sb.write_char(is_final.to_uint16().unsafe_to_char())
      gzip_put_u16_le(sb, len)
      gzip_put_u16_le(sb, len ^ 0xFFFF)
      for j = 0; j < len; j = j + 1 {
        sb.write_char(data.unsafe_get(pos + j).unsafe_to_char())
      }
      pos = pos + len
    }
  }
  gzip_put_u32_le(sb, crc32(data))
  gzip_put_u32_le(sb, n)
  sb.to_string()
}

///|
/// Raw DEFLATE stream (no gzip/BGZF container) for ZIP method-8 entries.
/// Uses the project's real LZ77 + Huffman encoder for payloads up to one
/// BGZF block (65505 bytes); larger payloads are rejected (the caller falls
/// back to STORED).
pub fn deflate_compress_raw(data : String) -> String? {
  if data.length() > 65505 {
    return None
  }
  let block = bgzf_build_block(data)
  Some(block[18:block.length() - 8].to_owned())
}

///|
/// Decompress a single gzip member and report how many **input bytes** it
/// consumed (header + DEFLATE + 8-byte trailer). Lets callers slice a gzip
/// member embedded inside a larger buffer (e.g. a CRAM block).
pub fn gzip_decompress_member(
  data : String,
  max_output : Int32,
) -> (String, Int32) raise BgzfError {
  let n = data.length()
  if n < 18 ||
    data.unsafe_get(0).to_int() != 0x1F ||
    data.unsafe_get(1).to_int() != 0x8B ||
    (data.unsafe_get(2).to_int() & 0xFF) != 8 {
    raise BgzfError("Invalid gzip header")
  }
  let flags = data.unsafe_get(3).to_int() & 0xFF
  let mut p = 10
  if (flags & 0x04) != 0 {
    if p + 2 > n {
      raise BgzfError("Truncated gzip FEXTRA")
    }
    let xlen = (data.unsafe_get(p).to_int() & 0xFF) |
      ((data.unsafe_get(p + 1).to_int() & 0xFF) << 8)
    p = p + 2 + xlen
  }
  if (flags & 0x08) != 0 {
    while p < n && data.unsafe_get(p) != 0 {
      p = p + 1
    }
    p = p + 1
  }
  if (flags & 0x10) != 0 {
    while p < n && data.unsafe_get(p) != 0 {
      p = p + 1
    }
    p = p + 1
  }
  if (flags & 0x20) != 0 {
    while p < n && data.unsafe_get(p) != 0 {
      p = p + 1
    }
    p = p + 1
  }
  if p > n {
    raise BgzfError("Truncated gzip header")
  }
  let (out, dlen) = deflate_decode_pos(data[p:].to_owned(), max_output)
  let end = p + dlen
  if end + 8 > n {
    raise BgzfError("Truncated gzip trailer")
  }
  let stored_crc = get_uint32_le(data, end)
  if crc32(out) != stored_crc {
    raise BgzfError("CRC32 check failed")
  }
  (out, end + 8)
}
