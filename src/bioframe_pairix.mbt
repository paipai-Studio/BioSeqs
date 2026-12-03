/// bioframe_pairix.mbt — Bioframe pairix reading bridge.
///
/// Bioframe equivalent: `bioframe.read_pairix`. Queries a 4DN `.pairs`-style
/// text body by a 2D region on (chrom1, start1-end1) × (chrom2, start2-end2).
///
/// The pairix `.px2` index (`index_data`) shares Tabix's binary header layout
/// (magic + u32 fields + NUL-terminated sequence names). Its sequence-name
/// dictionary is parsed and used to gate contigs. Per-chunk BGZF offsets are
/// not used to seek — the text body is already decompressed in memory (the same
/// model as the in-memory Tabix reader in this project) — so matching lines are
/// still found by a linear scan. An empty or unparseable index falls back to a
/// pure linear scan.

///|
fn px2_u32(data : String, pos : Int32) -> Int32 {
  (data.unsafe_get(pos).to_int() & 0xFF) |
  ((data.unsafe_get(pos + 1).to_int() & 0xFF) << 8) |
  ((data.unsafe_get(pos + 2).to_int() & 0xFF) << 16) |
  ((data.unsafe_get(pos + 3).to_int() & 0xFF) << 24)
}

///|
/// Extract the sequence-name dictionary from a pairix `.px2` index header.
/// Returns `[]` when the bytes are too short or not a well-formed header, so
/// callers transparently fall back to a linear scan.
fn pairix_index_names(index_data : String) -> Array[String] {
  let len = index_data.length()
  if len < 36 {
    return []
  }
  let n_ref = px2_u32(index_data, 4)
  let l_nm = px2_u32(index_data, 32)
  if n_ref <= 0 || l_nm <= 0 || 36 + l_nm > len {
    return []
  }
  let names : Array[String] = []
  let mut cur = StringBuilder()
  let mut printable = true
  for i = 0; i < l_nm; i = i + 1 {
    let byte = index_data.unsafe_get(36 + i).to_int() & 0xFF
    if byte == 0 {
      let name = cur.to_string()
      if name.length() == 0 {
        printable = false
      }
      names.push(name)
      cur = StringBuilder()
    } else if byte < 0x20 || byte > 0x7E {
      printable = false
    } else {
      cur.write_char(byte.to_uint16().unsafe_to_char())
    }
  }
  if !printable || names.length() != n_ref {
    return []
  }
  names
}

///|
/// Read pair records overlapping the given 2D region.
/// Returns `(chrom1, start1, end1, chrom2, start2, end2)` tuples.
pub fn bf_read_pairix(
  index_data : String,
  content : String,
  chrom1 : String,
  start1~ : Int32 = 0,
  end1~ : Int32 = 2147483647,
  chrom2~ : String? = None,
  start2~ : Int32 = 0,
  end2~ : Int32 = 2147483647,
) -> Array[(String, Int32, Int32, String, Int32, Int32)] {
  let out : Array[(String, Int32, Int32, String, Int32, Int32)] = Array(
    capacity=0,
  )
  let names : Array[String] = if index_data.length() > 0 {
    pairix_index_names(index_data)
  } else {
    []
  }
  let gate : Map[String, Bool] = Map([])
  for n in names {
    gate.set(n, true)
  }
  if names.length() > 0 {
    if gate.get(chrom1) is None {
      return out
    }
    if chrom2 is Some(target) && gate.get(target) is None {
      return out
    }
  }
  for line in content.split("\n") {
    let text = line.to_owned()
    if text.length() == 0 {
      continue
    }
    if text.unsafe_get(0).unsafe_to_char() == '#' {
      continue
    }
    let fields = text.split("\t").to_array()
    if fields.length() < 6 {
      continue
    }
    let c1 = fields[0].to_owned()
    let s1 = parse_int(fields[1].to_owned())
    let e1 = parse_int(fields[2].to_owned())
    let c2 = fields[3].to_owned()
    let s2 = parse_int(fields[4].to_owned())
    let e2 = parse_int(fields[5].to_owned())
    if c1 != chrom1 || !(s1 < end1 && start1 < e1) {
      continue
    }
    if chrom2 is Some(target) {
      if c2 != target || !(s2 < end2 && start2 < e2) {
        continue
      }
    }
    out.push((c1, s1, e1, c2, s2, e2))
  }
  out
}
