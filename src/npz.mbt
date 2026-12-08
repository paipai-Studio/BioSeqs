// ============================================================================
// npz — NumPy NPY / NPZ structure IO (Biotite `structure.io.npz` subset).
//
// An NPZ file is a ZIP archive holding `.npy` members. This module implements
// enough of ZIP (stored + DEFLATE read, stored write) and NPY (numeric and
// Unicode arrays) to round-trip Biotite style AtomArray data:
//   "coords" (n, 3) float32, "atom_name", "res_name", "chain_id", "res_id",
//   "element", "b_factor", "occupancy", "altloc" and an optional "box".
//
// Supported: ZIP64 archives up to 2 GB, Fortran-ordered NPY (reordered to C),
// full 64-bit i8/u8 values, and hetero / ins_code / atom_id annotations.
// Documented limitations:
//   - Encrypted and multi-disk archives are not supported.
//   - Payloads over one BGZF block (65505 bytes) are written STORED.
//   - Integer values above 2^53 lose precision when read as doubles.
// ============================================================================

///|
/// Error raised by NPZ / NPY operations.
pub suberror NpzError {
  NpzError(String)
}

// ---------------------------------------------------------------------------
// Byte helpers
// ---------------------------------------------------------------------------

///|
fn npz_u8(s : String, pos : Int32) -> Int32 {
  s.unsafe_get(pos).to_int() & 0xFF
}

///|
fn npz_u16(s : String, pos : Int32) -> Int32 {
  npz_u8(s, pos) | (npz_u8(s, pos + 1) << 8)
}

///|
fn npz_u32(s : String, pos : Int32) -> Int32 {
  npz_u8(s, pos) |
  (npz_u8(s, pos + 1) << 8) |
  (npz_u8(s, pos + 2) << 16) |
  (npz_u8(s, pos + 3) << 24)
}

///|
fn npz_u64(s : String, pos : Int32) -> Int64 {
  (npz_u32(s, pos).to_int64() & 4294967295L) |
  (npz_u32(s, pos + 4).to_int64() << 32)
}

///|
fn npz_u64_to_i32(value : Int64, label : String) -> Int32 raise NpzError {
  if value < 0L || value > 2147483647L {
    raise NpzError("\{label} exceeds the supported Int32 range")
  }
  value.to_int()
}

///|
/// Read the ZIP64 extra field (id 0x0001) and fill any 0xFFFFFFFF sentinel.
/// Fields appear in the spec order: uncompressed, compressed, local offset.
fn npz_read_zip64_extra(
  content : String,
  extra_start : Int32,
  extra_len : Int32,
  uncomp : Int32,
  comp : Int32,
  offset : Int32,
) -> (Int32, Int32, Int32) raise NpzError {
  let mut uncomp_size = uncomp
  let mut comp_size = comp
  let mut local_offset = offset
  let n = content.length()
  let end = if extra_start + extra_len < n {
    extra_start + extra_len
  } else {
    n
  }
  let mut p = extra_start
  while p + 4 <= end {
    let id = npz_u16(content, p)
    let size = npz_u16(content, p + 2)
    let data = p + 4
    if id == 0x0001 {
      let mut cursor = data
      if uncomp_size == -1 {
        uncomp_size = npz_u64_to_i32(
          npz_u64(content, cursor),
          "ZIP64 uncompressed size",
        )
        cursor = cursor + 8
      }
      if comp_size == -1 {
        comp_size = npz_u64_to_i32(
          npz_u64(content, cursor),
          "ZIP64 compressed size",
        )
        cursor = cursor + 8
      }
      if local_offset == -1 {
        local_offset = npz_u64_to_i32(
          npz_u64(content, cursor),
          "ZIP64 local header offset",
        )
      }
      break
    }
    p = data + size
  }
  (uncomp_size, comp_size, local_offset)
}

///|
fn npz_put_u16(buf : StringBuilder, v : Int32) -> Unit {
  buf.write_char((v & 0xFF).to_uint16().unsafe_to_char())
  buf.write_char(((v >> 8) & 0xFF).to_uint16().unsafe_to_char())
}

///|
fn npz_put_u32(buf : StringBuilder, v : Int32) -> Unit {
  buf.write_char((v & 0xFF).to_uint16().unsafe_to_char())
  buf.write_char(((v >> 8) & 0xFF).to_uint16().unsafe_to_char())
  buf.write_char(((v >> 16) & 0xFF).to_uint16().unsafe_to_char())
  buf.write_char(((v >> 24) & 0xFF).to_uint16().unsafe_to_char())
}

///|
fn npz_index_of(s : String, pat : String, start~ : Int32 = 0) -> Int32 {
  let n = s.length()
  let m = pat.length()
  if m == 0 {
    return start
  }
  let mut i = start
  while i + m <= n {
    let mut j = 0
    let mut ok = true
    while j < m {
      if s.unsafe_get(i + j) != pat.unsafe_get(j) {
        ok = false
        break
      }
      j = j + 1
    }
    if ok {
      return i
    }
    i = i + 1
  }
  -1
}

///|
fn npz_ends_with(s : String, suffix : String) -> Bool {
  if suffix.length() > s.length() {
    return false
  }
  let offset = s.length() - suffix.length()
  for i = 0; i < suffix.length(); i = i + 1 {
    if s.unsafe_get(offset + i) != suffix.unsafe_get(i) {
      return false
    }
  }
  true
}

///|
fn npz_trim(s : String) -> String {
  let n = s.length()
  let mut start = 0
  while start < n {
    let c = s.unsafe_get(start).to_int()
    if c != 32 && c != 9 && c != 10 && c != 13 {
      break
    }
    start = start + 1
  }
  let mut stop = n
  while stop > start {
    let c = s.unsafe_get(stop - 1).to_int()
    if c != 32 && c != 9 && c != 10 && c != 13 {
      break
    }
    stop = stop - 1
  }
  s[start:stop].to_owned()
}

// ---------------------------------------------------------------------------
// NPY header
// ---------------------------------------------------------------------------

///|
pub struct NpyArray {
  descr : String
  shape : Array[Int32]
  fortran_order : Bool
  data : String
}

///|
pub fn NpyArray::descr(self : NpyArray) -> String {
  self.descr
}

///|
pub fn NpyArray::shape(self : NpyArray) -> Array[Int32] {
  self.shape
}

///|
pub fn NpyArray::fortran_order(self : NpyArray) -> Bool {
  self.fortran_order
}

///|
pub fn NpyArray::data(self : NpyArray) -> String {
  self.data
}

///|
pub fn NpyArray::element_count(self : NpyArray) -> Int32 {
  if self.shape.length() == 0 {
    return 1
  }
  let mut count = 1
  for dim in self.shape {
    count = count * dim
  }
  count
}

///|
fn npy_parse_shape(header : String) -> Array[Int32] {
  let out : Array[Int32] = []
  let key = npz_index_of(header, "'shape':")
  if key < 0 {
    return out
  }
  let lp = npz_index_of(header, "(", start=key)
  let rp = npz_index_of(header, ")", start=lp)
  if lp < 0 || rp < 0 || rp <= lp {
    return out
  }
  let inner = header[lp + 1:rp].to_owned()
  for part in inner.split(",") {
    let trimmed = npz_trim(part.to_owned())
    if trimmed.length() > 0 {
      out.push(npz_parse_int(trimmed))
    }
  }
  out
}

///|
fn npz_parse_int(s : String) -> Int32 {
  let mut result = 0
  let mut i = 0
  let zero = '0'.to_int()
  while i < s.length() {
    let c = s.unsafe_get(i).to_int()
    if c >= zero && c <= zero + 9 {
      result = result * 10 + (c - zero)
    }
    i = i + 1
  }
  result
}

///|
fn npy_element_count(shape : Array[Int32]) -> Int32 {
  let mut count = 1
  for dim in shape {
    count = count * dim
  }
  count
}

///|
fn npy_itemsize(descr : String) -> Int32 {
  if descr.contains("f8") || descr.contains("i8") || descr.contains("u8") {
    8
  } else if descr.contains("f4") || descr.contains("i4") || descr.contains("u4") {
    4
  } else if descr.contains("i2") || descr.contains("u2") {
    2
  } else if descr.contains("i1") || descr.contains("u1") || descr.contains("b1") {
    1
  } else if descr.contains("U") {
    npz_parse_int(descr[npz_index_of(descr, "U") + 1:].to_owned()) * 4
  } else if descr.contains("S") {
    npz_parse_int(descr[npz_index_of(descr, "S") + 1:].to_owned())
  } else {
    0
  }
}

///|
/// Reorder a Fortran-ordered payload into C order (last dimension fastest).
fn npy_fortran_to_c(
  payload : String,
  shape : Array[Int32],
  itemsize : Int32,
) -> String {
  let count = npy_element_count(shape)
  if count <= 1 || shape.length() <= 1 || itemsize <= 0 {
    return payload
  }
  let strides : Array[Int32] = Array(capacity=shape.length())
  let mut stride = 1
  for j = 0; j < shape.length(); j = j + 1 {
    strides.push(stride)
    stride = stride * shape[j]
  }
  let indices : Array[Int32] = Array::make(shape.length(), 0)
  let out = StringBuilder()
  for _c = 0; _c < count; _c = _c + 1 {
    let mut offset = 0
    for j = 0; j < shape.length(); j = j + 1 {
      offset = offset + indices[j] * strides[j]
    }
    let base = offset * itemsize
    for b = 0; b < itemsize; b = b + 1 {
      out.write_char(payload.unsafe_get(base + b).unsafe_to_char())
    }
    let mut j = shape.length() - 1
    while j >= 0 {
      indices[j] = indices[j] + 1
      if indices[j] < shape[j] {
        break
      }
      indices[j] = 0
      j = j - 1
    }
  }
  out.to_string()
}

///|
/// Parse a `.npy` byte buffer into an `NpyArray`.
pub fn npy_parse(content : String) -> NpyArray raise NpzError {
  let n = content.length()
  if n < 10 {
    raise NpzError("NPY data too short")
  }
  if npz_u8(content, 0) != 0x93 || content[1:6].to_owned() != "NUMPY" {
    raise NpzError("Invalid NPY magic string")
  }
  let major = npz_u8(content, 6)
  let header_len = if major >= 2 {
    if n < 12 {
      raise NpzError("NPY v2 header truncated")
    }
    npz_u32(content, 8)
  } else {
    npz_u16(content, 8)
  }
  let header_start = if major >= 2 { 12 } else { 10 }
  if header_start + header_len > n {
    raise NpzError("NPY header exceeds buffer size")
  }
  let header = content[header_start:header_start + header_len].to_owned()
  let descr = npy_parse_descr(header)
  if descr.length() == 0 {
    raise NpzError("NPY header has no 'descr' field")
  }
  let fortran = npz_index_of(header, "'fortran_order': True") >= 0
  let shape = npy_parse_shape(header)
  let mut payload = content[header_start + header_len:n].to_owned()
  if fortran && shape.length() > 1 {
    let itemsize = npy_itemsize(descr)
    let count = npy_element_count(shape)
    if itemsize > 0 && payload.length() >= count * itemsize {
      payload = npy_fortran_to_c(payload, shape, itemsize)
    }
  }
  NpyArray::{ descr, shape, fortran_order: fortran, data: payload, }
}

///|
fn npy_parse_descr(header : String) -> String {
  let key = npz_index_of(header, "'descr':")
  if key < 0 {
    return ""
  }
  let q1 = npz_index_of(header, "'", start=key + 8)
  if q1 < 0 {
    return ""
  }
  let q2 = npz_index_of(header, "'", start=q1 + 1)
  if q2 < 0 {
    return ""
  }
  header[q1 + 1:q2].to_owned()
}

///|
fn npz_shape_string(shape : Array[Int32]) -> String {
  if shape.length() == 0 {
    return "()"
  }
  let buf = StringBuilder()
  buf.write_char('(')
  for i = 0; i < shape.length(); i = i + 1 {
    if i > 0 {
      buf.write_string(", ")
    }
    buf.write_string(shape[i].to_string())
  }
  if shape.length() == 1 {
    buf.write_char(',')
  }
  buf.write_char(')')
  buf.to_string()
}

///|
fn npz_spaces(count : Int32) -> String {
  let buf = StringBuilder()
  for i = 0; i < count; i = i + 1 {
    buf.write_char(' ')
  }
  buf.to_string()
}

///|
/// Build a `.npy` buffer from a descriptor, shape and raw payload.
pub fn npy_build_raw(
  descr : String,
  shape : Array[Int32],
  payload : String,
) -> String {
  let prefix = "{'descr': '" +
    descr +
    "', 'fortran_order': False, 'shape': " +
    npz_shape_string(shape) +
    ", }"
  let base = 10 + prefix.length() + 1
  let pad = (16 - base % 16) % 16
  let header = prefix + npz_spaces(pad) + "\n"
  let buf = StringBuilder()
  buf.write_string("\u{0093}NUMPY\u{0001}\u{0000}")
  npz_put_u16(buf, header.length())
  buf.write_string(header)
  buf.write_string(payload)
  buf.to_string()
}

///|
/// Build a little-endian float32 `.npy` array.
pub fn npy_build_float32(
  shape : Array[Int32],
  values : Array[Double],
) -> String {
  let buf = StringBuilder()
  for v in values {
    npz_put_u32(buf, f32_bits(v))
  }
  npy_build_raw("<f4", shape, buf.to_string())
}

///|
/// Build a little-endian int32 `.npy` array.
pub fn npy_build_int32(shape : Array[Int32], values : Array[Int32]) -> String {
  let buf = StringBuilder()
  for v in values {
    npz_put_u32(buf, v)
  }
  npy_build_raw("<i4", shape, buf.to_string())
}

///|
/// Build a little-endian UTF-32 (`<U`) Unicode `.npy` array.
pub fn npy_build_unicode(
  shape : Array[Int32],
  values : Array[String],
) -> String {
  let mut width = 1
  for v in values {
    if v.length() > width {
      width = v.length()
    }
  }
  let descr = "<U" + width.to_string()
  let buf = StringBuilder()
  for v in values {
    for i = 0; i < width; i = i + 1 {
      let code = if i < v.length() { v.unsafe_get(i).to_int() } else { 0 }
      npz_put_u32(buf, code)
    }
  }
  npy_build_raw(descr, shape, buf.to_string())
}

// ---------------------------------------------------------------------------
// NPY payload decoding
// ---------------------------------------------------------------------------

///|
/// Decode the payload as floating point values (`f4`, `f8`, integers, bytes).
pub fn NpyArray::to_doubles(self : NpyArray) -> Array[Double] raise NpzError {
  let count = self.element_count()
  let descr = self.descr
  let payload = self.data
  let out : Array[Double] = Array(capacity=count)
  if descr.contains("f8") {
    if payload.length() < count * 8 {
      raise NpzError("NPY f8 payload is shorter than the declared shape")
    }
    for i = 0; i < count; i = i + 1 {
      let pos = i * 8
      let low = npz_u32(payload, pos)
      let high = npz_u32(payload, pos + 4)
      out.push(bigwig_f64_from_words(low, high))
    }
  } else if descr.contains("f4") {
    if payload.length() < count * 4 {
      raise NpzError("NPY f4 payload is shorter than the declared shape")
    }
    for i = 0; i < count; i = i + 1 {
      let (v, _) = read_float32_le(payload, i * 4)
      out.push(v)
    }
  } else if descr.contains("i8") || descr.contains("u8") {
    if payload.length() < count * 8 {
      raise NpzError("NPY 8-byte integer payload is too short")
    }
    for i = 0; i < count; i = i + 1 {
      let low = npz_u32(payload, i * 8)
      let high = npz_u32(payload, i * 8 + 4)
      let value = (high.to_int64() << 32) | (low.to_int64() & 4294967295L)
      out.push(value.to_double())
    }
  } else if descr.contains("i4") || descr.contains("u4") {
    if payload.length() < count * 4 {
      raise NpzError("NPY 4-byte integer payload is too short")
    }
    for i = 0; i < count; i = i + 1 {
      out.push(npz_u32(payload, i * 4).to_double())
    }
  } else if descr.contains("i2") || descr.contains("u2") {
    if payload.length() < count * 2 {
      raise NpzError("NPY 2-byte integer payload is too short")
    }
    for i = 0; i < count; i = i + 1 {
      out.push(npz_u16(payload, i * 2).to_double())
    }
  } else if descr.contains("i1") || descr.contains("u1") || descr.contains("b1") {
    if payload.length() < count {
      raise NpzError("NPY byte payload is too short")
    }
    for i = 0; i < count; i = i + 1 {
      out.push(npz_u8(payload, i).to_double())
    }
  } else {
    raise NpzError("Unsupported NPY dtype for numeric decoding: \{descr}")
  }
  out
}

///|
/// Decode the payload as integers.
pub fn NpyArray::to_ints(self : NpyArray) -> Array[Int32] raise NpzError {
  let doubles = self.to_doubles()
  let out : Array[Int32] = Array(capacity=doubles.length())
  for v in doubles {
    out.push(v.to_int())
  }
  out
}

///|
/// Decode the payload as strings (`<U` UTF-32 or `S` bytes).
pub fn NpyArray::to_strings(self : NpyArray) -> Array[String] raise NpzError {
  let count = self.element_count()
  let descr = self.descr
  let payload = self.data
  let out : Array[String] = Array(capacity=count)
  let mut itemsize = 0
  let mut unicode = true
  if descr.contains("U") {
    itemsize = npz_parse_int(descr[npz_index_of(descr, "U") + 1:].to_owned()) *
      4
  } else if descr.contains("S") {
    unicode = false
    itemsize = npz_parse_int(descr[npz_index_of(descr, "S") + 1:].to_owned())
  } else {
    raise NpzError("Unsupported NPY dtype for string decoding: \{descr}")
  }
  if itemsize <= 0 {
    itemsize = 1
  }
  if payload.length() < count * itemsize {
    raise NpzError("NPY string payload is shorter than the declared shape")
  }
  for i = 0; i < count; i = i + 1 {
    let base = i * itemsize
    let buf = StringBuilder()
    if unicode {
      let mut k = 0
      while k < itemsize {
        let code = npz_u32(payload, base + k)
        if code != 0 {
          buf.write_char(code.to_uint16().unsafe_to_char())
        }
        k = k + 4
      }
    } else {
      let mut k = 0
      while k < itemsize {
        let code = npz_u8(payload, base + k)
        if code == 0 {
          break
        }
        buf.write_char(code.to_uint16().unsafe_to_char())
        k = k + 1
      }
    }
    out.push(buf.to_string())
  }
  out
}

// ---------------------------------------------------------------------------
// ZIP container
// ---------------------------------------------------------------------------

///|
pub struct NpzArchive {
  entries : Array[(String, NpyArray)]
}

///|
pub fn NpzArchive::get(self : NpzArchive, name : String) -> NpyArray? {
  for entry in self.entries {
    if entry.0 == name {
      return Some(entry.1)
    }
  }
  None
}

///|
pub fn NpzArchive::names(self : NpzArchive) -> Array[String] {
  let out : Array[String] = Array(capacity=self.entries.length())
  for entry in self.entries {
    out.push(entry.0)
  }
  out
}

///|
fn npz_entry_payload(
  raw : String,
  comp_method : Int32,
  uncompressed_size : Int32,
) -> String raise NpzError {
  if comp_method == 0 {
    raw
  } else if comp_method == 8 {
    deflate_decode(raw, uncompressed_size) catch {
      _ => raise NpzError("NPZ entry failed DEFLATE decoding")
    }
  } else {
    raise NpzError("Unsupported NPZ compression method: \{comp_method}")
  }
}

///|
/// Parse a ZIP archive into NPY members.
pub fn npz_parse(content : String) -> NpzArchive raise NpzError {
  let n = content.length()
  if n < 22 {
    raise NpzError("NPZ data too short")
  }
  let min_pos = if n > 65557 { n - 65557 } else { 0 }
  let mut eocd = -1
  let mut p = n - 22
  while p >= min_pos {
    if npz_u32(content, p) == 0x06054B50 {
      eocd = p
      break
    }
    p = p - 1
  }
  if eocd < 0 {
    raise NpzError("NPZ archive has no end-of-central-directory record")
  }
  let mut total = npz_u16(content, eocd + 10)
  let mut cd_offset = npz_u32(content, eocd + 16)
  if eocd >= 20 && npz_u32(content, eocd - 20) == 0x07064B50 {
    let zip64_offset = npz_u64_to_i32(
      npz_u64(content, eocd - 12),
      "ZIP64 end-of-central-directory offset",
    )
    if zip64_offset + 56 > n || npz_u32(content, zip64_offset) != 0x06064B50 {
      raise NpzError("Malformed ZIP64 end-of-central-directory record")
    }
    total = npz_u64_to_i32(
      npz_u64(content, zip64_offset + 32),
      "ZIP64 entry count",
    )
    cd_offset = npz_u64_to_i32(
      npz_u64(content, zip64_offset + 48),
      "ZIP64 central directory offset",
    )
  }
  let entries : Array[(String, NpyArray)] = []
  let mut q = cd_offset
  for k = 0; k < total; k = k + 1 {
    if q + 46 > n || npz_u32(content, q) != 0x02014B50 {
      raise NpzError("Malformed NPZ central directory")
    }
    let comp_method = npz_u16(content, q + 10)
    let mut comp_size = npz_u32(content, q + 20)
    let mut uncomp_size = npz_u32(content, q + 24)
    let name_len = npz_u16(content, q + 28)
    let extra_len = npz_u16(content, q + 30)
    let comment_len = npz_u16(content, q + 32)
    let mut local_offset = npz_u32(content, q + 42)
    if comp_size == -1 || uncomp_size == -1 || local_offset == -1 {
      let extra_start = q + 46 + name_len
      let (filled_uncomp, filled_comp, filled_offset) = npz_read_zip64_extra(
        content, extra_start, extra_len, uncomp_size, comp_size, local_offset,
      )
      uncomp_size = filled_uncomp
      comp_size = filled_comp
      local_offset = filled_offset
    }
    if q + 46 + name_len > n {
      raise NpzError("NPZ central directory name is truncated")
    }
    let member_name = content[q + 46:q + 46 + name_len].to_owned()
    let name = if npz_ends_with(member_name, ".npy") {
      member_name[:member_name.length() - 4].to_owned()
    } else {
      member_name
    }
    if local_offset + 30 > n || npz_u32(content, local_offset) != 0x04034B50 {
      raise NpzError("Malformed NPZ local file header")
    }
    let local_name_len = npz_u16(content, local_offset + 26)
    let local_extra_len = npz_u16(content, local_offset + 28)
    let data_start = local_offset + 30 + local_name_len + local_extra_len
    if data_start + comp_size > n {
      raise NpzError("NPZ entry data is truncated")
    }
    let raw = content[data_start:data_start + comp_size].to_owned()
    let payload = npz_entry_payload(raw, comp_method, uncomp_size)
    let is_dir = name.length() > 0 && name.unsafe_get(name.length() - 1) == '/'
    if !is_dir {
      entries.push((name, npy_parse(payload)))
    }
    q = q + 46 + name_len + extra_len + comment_len
  }
  NpzArchive::{ entries, }
}

///|
/// Build a ZIP archive from `(name, npy_bytes)` pairs.
///
/// Entries up to one BGZF block (65505 bytes) are DEFLATE-compressed (method
/// 8) with the project's real LZ77 + Huffman encoder when that actually
/// shrinks them; larger or incompressible payloads fall back to STORED
/// (method 0). ZIP64 offsets up to 2 GB are supported.
pub fn npz_build(entries : Array[(String, String)]) -> String {
  let out = StringBuilder()
  let records : Array[(String, Int32, Int32, Int32, Int32, Int32)] = []
  let mut offset = 0
  for entry in entries {
    let name = if npz_ends_with(entry.0, ".npy") {
      entry.0
    } else {
      entry.0 + ".npy"
    }
    let payload = entry.1
    let crc = crc32(payload)
    let size = payload.length()
    // DEFLATE-compress when it genuinely shrinks the payload.
    let mut zip_method = 0
    let mut body = payload
    match deflate_compress_raw(payload) {
      Some(deflated) =>
        if deflated.length() < payload.length() {
          zip_method = 8
          body = deflated
        }
      None => ()
    }
    let stored_size = body.length()
    npz_put_u32(out, 0x04034B50)
    npz_put_u16(out, 20)
    npz_put_u16(out, 0)
    npz_put_u16(out, zip_method)
    npz_put_u16(out, 0)
    npz_put_u16(out, 0x21)
    npz_put_u32(out, crc)
    npz_put_u32(out, stored_size)
    npz_put_u32(out, size)
    npz_put_u16(out, name.length())
    npz_put_u16(out, 0)
    out.write_string(name)
    out.write_string(body)
    records.push((name, crc, size, offset, stored_size, zip_method))
    offset = offset + 30 + name.length() + stored_size
  }
  let cd_offset = offset
  for record in records {
    npz_put_u32(out, 0x02014B50)
    npz_put_u16(out, 20)
    npz_put_u16(out, 20)
    npz_put_u16(out, 0)
    npz_put_u16(out, record.5)
    npz_put_u16(out, 0)
    npz_put_u16(out, 0x21)
    npz_put_u32(out, record.1)
    npz_put_u32(out, record.4)
    npz_put_u32(out, record.2)
    npz_put_u16(out, record.0.length())
    npz_put_u16(out, 0)
    npz_put_u16(out, 0)
    npz_put_u16(out, 0)
    npz_put_u16(out, 0)
    npz_put_u32(out, 0)
    npz_put_u32(out, record.3)
    out.write_string(record.0)
    offset = offset + 46 + record.0.length()
  }
  let cd_size = offset - cd_offset
  npz_put_u32(out, 0x06054B50)
  npz_put_u16(out, 0)
  npz_put_u16(out, 0)
  npz_put_u16(out, records.length())
  npz_put_u16(out, records.length())
  npz_put_u32(out, cd_size)
  npz_put_u32(out, cd_offset)
  npz_put_u16(out, 0)
  out.to_string()
}

// ---------------------------------------------------------------------------
// AtomArray bridge
// ---------------------------------------------------------------------------

///|
fn npz_string_annotation(
  archive : NpzArchive,
  name : String,
  n : Int32,
  fallback : String,
) -> Array[String] raise NpzError {
  let out : Array[String] = Array::make(n, fallback)
  match archive.get(name) {
    Some(arr) => {
      let values = arr.to_strings()
      for i = 0; i < n; i = i + 1 {
        if i < values.length() {
          out[i] = values[i]
        }
      }
    }
    None => ()
  }
  out
}

///|
fn npz_int_annotation(
  archive : NpzArchive,
  name : String,
  n : Int32,
  fallback : Int32,
) -> Array[Int32] raise NpzError {
  let out : Array[Int32] = Array::make(n, fallback)
  match archive.get(name) {
    Some(arr) => {
      let values = arr.to_ints()
      for i = 0; i < n; i = i + 1 {
        if i < values.length() {
          out[i] = values[i]
        }
      }
    }
    None => ()
  }
  out
}

///|
fn npz_double_annotation(
  archive : NpzArchive,
  name : String,
  n : Int32,
  fallback : Double,
) -> Array[Double] raise NpzError {
  let out : Array[Double] = Array::make(n, fallback)
  match archive.get(name) {
    Some(arr) => {
      let values = arr.to_doubles()
      for i = 0; i < n; i = i + 1 {
        if i < values.length() {
          out[i] = values[i]
        }
      }
    }
    None => ()
  }
  out
}

///|
fn npz_annotation_ints(
  array : AtomArray,
  name : String,
  n : Int32,
) -> Array[Int32]? {
  match array.annotations.get(name) {
    Some(values) => {
      let out : Array[Int32] = Array::make(n, 0)
      for i = 0; i < n && i < values.length(); i = i + 1 {
        match values[i] {
          AnnotationBool(v) => out[i] = if v { 1 } else { 0 }
          AnnotationInt(v) => out[i] = v
          _ => ()
        }
      }
      Some(out)
    }
    None => None
  }
}

///|
fn npz_annotation_chars(
  array : AtomArray,
  name : String,
  n : Int32,
) -> Array[String]? {
  match array.annotations.get(name) {
    Some(values) => {
      let out : Array[String] = Array::make(n, " ")
      for i = 0; i < n && i < values.length(); i = i + 1 {
        match values[i] {
          AnnotationChar(c) => out[i] = c.to_string()
          AnnotationString(s) => out[i] = s
          _ => ()
        }
      }
      Some(out)
    }
    None => None
  }
}

///|
fn npz_first_char(s : String) -> Char {
  if s.length() == 0 {
    ' '
  } else {
    s.unsafe_get(0).unsafe_to_char()
  }
}

///|
/// Load an `AtomArray` from NPZ content.
///
/// The `coords` member is required and must have shape `(n, 3)`. Annotations
/// are read when present and otherwise filled with defaults.
pub fn npz_load_atom_array(content : String) -> AtomArray raise NpzError {
  let archive = npz_parse(content)
  let coords = match archive.get("coords") {
    Some(arr) => arr
    None => raise NpzError("NPZ file has no 'coords' array")
  }
  let shape = coords.shape()
  if shape.length() != 2 || shape[1] != 3 {
    raise NpzError("NPZ 'coords' array must have shape (n, 3)")
  }
  let n = shape[0]
  let coord_values = coords.to_doubles()
  if coord_values.length() < n * 3 {
    raise NpzError("NPZ 'coords' payload is shorter than n * 3")
  }
  let names = npz_string_annotation(archive, "atom_name", n, "")
  let res_names = npz_string_annotation(archive, "res_name", n, "UNK")
  let chain_ids = npz_string_annotation(archive, "chain_id", n, " ")
  let res_ids = npz_int_annotation(archive, "res_id", n, 1)
  let elements = npz_string_annotation(archive, "element", n, "")
  let occupancies = npz_double_annotation(archive, "occupancy", n, 1.0)
  let b_factors = npz_double_annotation(archive, "b_factor", n, 0.0)
  let _altlocs = npz_string_annotation(archive, "altloc", n, " ")
  let atoms : Array[Atom] = Array(capacity=n)
  for i = 0; i < n; i = i + 1 {
    atoms.push(
      Atom::new(
        name=names[i],
        coord=Vector3::new(
          coord_values[i * 3],
          coord_values[i * 3 + 1],
          coord_values[i * 3 + 2],
        ),
        resname=res_names[i],
        chainid=npz_first_char(chain_ids[i]),
        resseq=res_ids[i],
        occupancy=occupancies[i],
        bfactor=b_factors[i],
        element=elements[i],
        charge=0,
      ),
    )
  }
  let array = AtomArray::from_atoms(atoms)
  match archive.get("hetero") {
    Some(arr) => {
      let raw = arr.to_ints()
      let values : Array[AtomAnnotationValue] = Array(capacity=n)
      for i = 0; i < n; i = i + 1 {
        let flag = i < raw.length() && raw[i] != 0
        values.push(AnnotationBool(flag))
      }
      array.annotations["hetero"] = values
    }
    None => ()
  }
  match archive.get("atom_id") {
    Some(arr) => {
      let raw = arr.to_ints()
      let values : Array[AtomAnnotationValue] = Array(capacity=n)
      for i = 0; i < n; i = i + 1 {
        let value = if i < raw.length() { raw[i] } else { i + 1 }
        values.push(AnnotationInt(value))
      }
      array.annotations["atom_id"] = values
    }
    None => ()
  }
  match archive.get("ins_code") {
    Some(arr) => {
      let raw = arr.to_strings()
      let values : Array[AtomAnnotationValue] = Array(capacity=n)
      for i = 0; i < n; i = i + 1 {
        let code = if i < raw.length() { npz_first_char(raw[i]) } else { ' ' }
        values.push(AnnotationChar(code))
      }
      array.annotations["ins_code"] = values
    }
    None => ()
  }
  match archive.get("box") {
    Some(box_arr) => {
      let vectors = box_arr.to_doubles()
      if vectors.length() >= 9 {
        array.box = Some(
          BiotiteBox::from_vectors(
            [vectors[0], vectors[1], vectors[2]],
            [vectors[3], vectors[4], vectors[5]],
            [vectors[6], vectors[7], vectors[8]],
          ),
        )
      }
    }
    None => ()
  }
  array
}

///|
/// Save an `AtomArray` as NPZ content.
pub fn npz_save_atom_array(array : AtomArray) -> String {
  let n = array.len()
  let coords : Array[Double] = Array(capacity=n * 3)
  for coord in array.coords {
    coords.push(coord.x)
    coords.push(coord.y)
    coords.push(coord.z)
  }
  let altitude : Array[String] = Array(capacity=n)
  for code in array.altlocs {
    altitude.push(code.to_string())
  }
  let chains : Array[String] = Array(capacity=n)
  for code in array.chain_ids {
    chains.push(code.to_string())
  }
  let entries : Array[(String, String)] = [
    ("coords", npy_build_float32([n, 3], coords)),
    ("atom_name", npy_build_unicode([n], array.names)),
    ("res_name", npy_build_unicode([n], array.res_names)),
    ("chain_id", npy_build_unicode([n], chains)),
    ("res_id", npy_build_int32([n], array.res_ids)),
    ("element", npy_build_unicode([n], array.elements)),
    ("b_factor", npy_build_float32([n], array.b_factors)),
    ("occupancy", npy_build_float32([n], array.occupancies)),
    ("altloc", npy_build_unicode([n], altitude)),
  ]
  match npz_annotation_ints(array, "hetero", n) {
    Some(values) => entries.push(("hetero", npy_build_int32([n], values)))
    None => ()
  }
  match npz_annotation_ints(array, "atom_id", n) {
    Some(values) => entries.push(("atom_id", npy_build_int32([n], values)))
    None => ()
  }
  match npz_annotation_chars(array, "ins_code", n) {
    Some(values) => entries.push(("ins_code", npy_build_unicode([n], values)))
    None => ()
  }
  let result = entries
  match array.box {
    Some(box) => {
      let vectors = box.vectors
      if vectors.length() >= 9 {
        result.push(("box", npy_build_float32([3, 3], vectors)))
      }
    }
    None => ()
  }
  npz_build(result)
}
