/// bioframe_pairix.mbt — Bioframe pairix reading bridge.
///
/// Bioframe equivalent: `bioframe.read_pairix`. Queries a 4DN `.pairs`-style
/// text body by a 2D region on (chrom1, start1-end1) × (chrom2, start2-end2).
///
/// The pairix `.px2` index chunks are not used; matching lines are found by a
/// linear scan (consistent with the in-memory Tabix model in this project).
/// `index_data` is accepted for API parity and ignored.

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
  let _ = index_data
  let out : Array[(String, Int32, Int32, String, Int32, Int32)] = Array(
    capacity=0,
  )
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
