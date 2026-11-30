// ============================================================================
// csi_write — serialize a CsiIndex back to the on-disk CSI byte format.
// Inverse of `parse_csi`; `l_meta` is written as zero (no auxiliary data).
// ============================================================================

///|
fn csiw_u32(buf : StringBuilder, v : Int32) -> Unit {
  buf.write_char((v & 0xFF).to_uint16().unsafe_to_char())
  buf.write_char(((v >> 8) & 0xFF).to_uint16().unsafe_to_char())
  buf.write_char(((v >> 16) & 0xFF).to_uint16().unsafe_to_char())
  buf.write_char(((v >> 24) & 0xFF).to_uint16().unsafe_to_char())
}

///|
fn csiw_u64(buf : StringBuilder, v : Int64) -> Unit {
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
/// Serialize a `CsiIndex` to CSI bytes (magic `CSI\x01` + min_shift/n_lvls +
/// per-reference bins + trailing n_no_coor). Round-trips with `parse_csi`.
pub fn serialize_csi(index : CsiIndex) -> String {
  let buf = StringBuilder()
  buf.write_char('C'.to_int().to_uint16().unsafe_to_char())
  buf.write_char('S'.to_int().to_uint16().unsafe_to_char())
  buf.write_char('I'.to_int().to_uint16().unsafe_to_char())
  let one : Int32 = 1
  buf.write_char(one.to_uint16().unsafe_to_char())
  csiw_u32(buf, index.min_shift)
  csiw_u32(buf, index.n_lvls)
  csiw_u32(buf, 0) // l_meta
  csiw_u32(buf, index.references.length())
  for reference in index.references {
    let keys : Array[Int32] = []
    for b in reference.bins {
      keys.push(b.bin)
    }
    keys.sort_by(fn(a, b) { if a < b { -1 } else if a > b { 1 } else { 0 } })
    csiw_u32(buf, keys.length())
    for key in keys {
      let mut found : CsiBin? = None
      for b in reference.bins {
        if b.bin == key {
          found = Some(b)
          break
        }
      }
      match found {
        Some(b) => {
          csiw_u32(buf, b.bin)
          csiw_u64(buf, b.loffset)
          csiw_u32(buf, b.chunks.length())
          for c in b.chunks {
            csiw_u64(buf, c.chunk_beg)
            csiw_u64(buf, c.chunk_end)
          }
        }
        None => ()
      }
    }
  }
  csiw_u64(buf, index.n_no_coor)
  buf.to_string()
}
