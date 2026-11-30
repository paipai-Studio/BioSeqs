// ============================================================================
// bgzf_fixed — fixed-Huffman DEFLATE encoder (BTYPE=01) for BGZF blocks.
//
// The encoder uses greedy LZ77 with a 3-byte hash chain, then emits literal /
// length / distance symbols with the RFC 1951 fixed Huffman tables. Blocks
// that do not shrink fall back to stored blocks in `bgzf_build_block`.
// ============================================================================

///|
struct BgzfBitWriter {
  buf : StringBuilder
  mut acc : Int32
  mut nbits : Int32
}

///|
fn BgzfBitWriter::new() -> BgzfBitWriter {
  BgzfBitWriter::{ buf: StringBuilder(), acc: 0, nbits: 0, }
}

///|
fn BgzfBitWriter::put(self : BgzfBitWriter, value : Int32, n : Int32) -> Unit {
  if n <= 0 {
    return
  }
  let mask = (1 << n) - 1
  self.acc = self.acc | ((value & mask) << self.nbits)
  self.nbits = self.nbits + n
  while self.nbits >= 8 {
    self.buf.write_char((self.acc & 0xFF).to_uint16().unsafe_to_char())
    self.acc = self.acc >> 8
    self.nbits = self.nbits - 8
  }
}

///|
fn BgzfBitWriter::finish(self : BgzfBitWriter) -> String {
  if self.nbits > 0 {
    self.buf.write_char((self.acc & 0xFF).to_uint16().unsafe_to_char())
    self.acc = 0
    self.nbits = 0
  }
  self.buf.to_string()
}

///|
fn bgzf_fixed_reverse(code : Int32, n : Int32) -> Int32 {
  let mut out = 0
  let mut i = 0
  while i < n {
    out = (out << 1) | ((code >> i) & 1)
    i = i + 1
  }
  out
}

///|
let bgzf_len_base : Array[Int32] = [
  3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83,
  99, 115, 131, 163, 195, 227, 258,
]

///|
let bgzf_len_extra : Array[Int32] = [
  0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5,
  5, 0,
]

///|
let bgzf_dist_base : Array[Int32] = [
  1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769,
  1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577,
]

///|
let bgzf_dist_extra : Array[Int32] = [
  0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11,
  12, 12, 13, 13,
]

///|
fn bgzf_fixed_len_symbol(l : Int32) -> (Int32, Int32, Int32) {
  let mut idx = 0
  while idx < bgzf_len_base.length() {
    let extra = bgzf_len_extra[idx]
    let max_v = bgzf_len_base[idx] + (1 << extra) - 1
    if l >= bgzf_len_base[idx] && l <= max_v {
      return (257 + idx, extra, l - bgzf_len_base[idx])
    }
    idx = idx + 1
  }
  (285, 0, 0)
}

///|
fn bgzf_fixed_dist_symbol(d : Int32) -> (Int32, Int32, Int32) {
  let mut idx = 0
  while idx < bgzf_dist_base.length() {
    let extra = bgzf_dist_extra[idx]
    let max_v = bgzf_dist_base[idx] + (1 << extra) - 1
    if d >= bgzf_dist_base[idx] && d <= max_v {
      return (idx, extra, d - bgzf_dist_base[idx])
    }
    idx = idx + 1
  }
  (29, 13, d - 24577)
}

///|
/// One LZ77 token: either a literal byte (`lit >= 0`, `len_sym < 0`) or a
/// length/distance pair. Length and distance symbols are already resolved to
/// their DEFLATE symbol numbers plus extra-bit payloads, so both the fixed and
/// the dynamic Huffman encoders can replay the same token stream.
struct BgzfToken {
  lit : Int32
  len_sym : Int32
  len_extra_bits : Int32
  len_extra_val : Int32
  dist_sym : Int32
  dist_extra_bits : Int32
  dist_extra_val : Int32
}

///|
fn bgzf_fixed_lit_codes() -> Array[Int32] {
  let codes : Array[Int32] = Array::make(288, 0)
  for i = 0; i < 288; i = i + 1 {
    let code = if i <= 143 {
      0x30 + i
    } else if i <= 255 {
      0x190 + (i - 144)
    } else if i <= 279 {
      i - 256
    } else {
      0xC0 + (i - 280)
    }
    let len = if i <= 143 {
      8
    } else if i <= 255 {
      9
    } else if i <= 279 {
      7
    } else {
      8
    }
    codes[i] = bgzf_fixed_reverse(code, len)
  }
  codes
}

///|
fn bgzf_fixed_lit_lens() -> Array[Int32] {
  let lens : Array[Int32] = Array::make(288, 0)
  for i = 0; i < 288; i = i + 1 {
    lens[i] = if i <= 143 {
      8
    } else if i <= 255 {
      9
    } else if i <= 279 {
      7
    } else {
      8
    }
  }
  lens
}

///|
fn bgzf_fixed_dist_codes() -> Array[Int32] {
  let codes : Array[Int32] = Array::make(32, 0)
  for i = 0; i < 32; i = i + 1 {
    codes[i] = bgzf_fixed_reverse(i, 5)
  }
  codes
}

///|
/// Tokenize `payload` with greedy LZ77 (3-byte hash chain, depth 64). The
/// resulting stream is shared by the fixed- and dynamic-Huffman encoders.
fn bgzf_lz77_tokens(payload : String) -> Array[BgzfToken] {
  let n = payload.length()
  let tokens : Array[BgzfToken] = Array(capacity=n / 2 + 1)
  let head : Map[Int32, Int32] = Map([])
  let prev : Array[Int32] = Array::make(n, -1)
  let mut i = 0
  while i < n {
    let mut best_len = 0
    let mut best_dist = 0
    if i + 2 < n {
      let b0 = payload.unsafe_get(i).to_int() & 0xFF
      let b1 = payload.unsafe_get(i + 1).to_int() & 0xFF
      let b2 = payload.unsafe_get(i + 2).to_int() & 0xFF
      let key = (b0 << 16) | (b1 << 8) | b2
      let candidate = head.get(key).unwrap_or(-1)
      prev[i] = candidate
      head[key] = i
      let mut c = candidate
      let mut depth = 0
      while c >= 0 && i - c <= 32768 && depth < 64 {
        let mut l = 0
        while l < 258 &&
              i + l < n &&
              payload.unsafe_get(c + l).to_int() ==
              payload.unsafe_get(i + l).to_int() {
          l = l + 1
        }
        if l > best_len {
          best_len = l
          best_dist = i - c
          if l == 258 {
            break
          }
        }
        c = prev[c]
        depth = depth + 1
      }
    }
    if best_len >= 3 {
      let (len_sym, len_extra, len_val) = bgzf_fixed_len_symbol(best_len)
      let (dist_sym, dist_extra, dist_val) = bgzf_fixed_dist_symbol(best_dist)
      tokens.push(BgzfToken::{
        lit: -1,
        len_sym,
        len_extra_bits: len_extra,
        len_extra_val: len_val,
        dist_sym,
        dist_extra_bits: dist_extra,
        dist_extra_val: dist_val,
      })
      let mut p = i + 1
      while p < i + best_len && p + 2 < n {
        let b0 = payload.unsafe_get(p).to_int() & 0xFF
        let b1 = payload.unsafe_get(p + 1).to_int() & 0xFF
        let b2 = payload.unsafe_get(p + 2).to_int() & 0xFF
        let key = (b0 << 16) | (b1 << 8) | b2
        prev[p] = head.get(key).unwrap_or(-1)
        head[key] = p
        p = p + 1
      }
      i = i + best_len
    } else {
      let b = payload.unsafe_get(i).to_int() & 0xFF
      tokens.push(BgzfToken::{
        lit: b,
        len_sym: -1,
        len_extra_bits: 0,
        len_extra_val: 0,
        dist_sym: 0,
        dist_extra_bits: 0,
        dist_extra_val: 0,
      })
      i = i + 1
    }
  }
  tokens
}

///|
/// Emit a fixed-Huffman (BTYPE=01) DEFLATE stream (BFINAL=1) for `tokens`.
fn bgzf_fixed_emit(tokens : Array[BgzfToken]) -> String {
  let bw = BgzfBitWriter::new()
  let lit_codes = bgzf_fixed_lit_codes()
  let lit_lens = bgzf_fixed_lit_lens()
  let dist_codes = bgzf_fixed_dist_codes()
  // BFINAL=1, BTYPE=01
  bw.put(1, 1)
  bw.put(1, 2)
  for t in tokens {
    if t.len_sym < 0 {
      bw.put(lit_codes[t.lit], lit_lens[t.lit])
    } else {
      bw.put(lit_codes[t.len_sym], lit_lens[t.len_sym])
      if t.len_extra_bits > 0 {
        bw.put(t.len_extra_val, t.len_extra_bits)
      }
      bw.put(dist_codes[t.dist_sym], 5)
      if t.dist_extra_bits > 0 {
        bw.put(t.dist_extra_val, t.dist_extra_bits)
      }
    }
  }
  bw.put(lit_codes[256], lit_lens[256])
  bw.finish()
}

///|
/// Compress `payload` into a single fixed-Huffman DEFLATE stream (BFINAL=1).
fn bgzf_fixed_compress(payload : String) -> String {
  bgzf_fixed_emit(bgzf_lz77_tokens(payload))
}

///|
/// Wrap an already compressed DEFLATE stream (or a stored block) in a BGZF
/// block with the BC extra field and the CRC32/ISIZE trailer.
fn bgzf_pack_block(payload : String, deflate : String) -> String {
  let total = 18 + deflate.length() + 8
  let bsize = total - 1
  let crc = crc32(payload) & 0xFFFFFFFF
  let isize = payload.length() & 0xFFFFFFFF
  let buf : FixedArray[UInt16] = FixedArray::make(total, 0)
  buf[0] = (0x1f).to_uint16()
  buf[1] = (0x8b).to_uint16()
  buf[2] = (0x08).to_uint16()
  buf[3] = (0x04).to_uint16()
  buf[9] = (0xff).to_uint16()
  buf[10] = (0x06).to_uint16()
  buf[11] = (0x00).to_uint16()
  buf[12] = (0x42).to_uint16()
  buf[13] = (0x43).to_uint16()
  buf[14] = (0x02).to_uint16()
  buf[15] = (0x00).to_uint16()
  buf[16] = (bsize & 0xff).to_uint16()
  buf[17] = ((bsize >> 8) & 0xff).to_uint16()
  for i = 0; i < deflate.length(); i = i + 1 {
    buf[18 + i] = (deflate.unsafe_get(i).to_int() & 0xFF).to_uint16()
  }
  let t = 18 + deflate.length()
  buf[t] = (crc & 0xFF).to_uint16()
  buf[t + 1] = ((crc >> 8) & 0xFF).to_uint16()
  buf[t + 2] = ((crc >> 16) & 0xFF).to_uint16()
  buf[t + 3] = ((crc >> 24) & 0xFF).to_uint16()
  buf[t + 4] = (isize & 0xFF).to_uint16()
  buf[t + 5] = ((isize >> 8) & 0xFF).to_uint16()
  buf[t + 6] = ((isize >> 16) & 0xFF).to_uint16()
  buf[t + 7] = ((isize >> 24) & 0xFF).to_uint16()
  unsafe_from_uint16_fixedarray(buf)
}
