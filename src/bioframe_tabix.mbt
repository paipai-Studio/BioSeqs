/// bioframe_tabix.mbt — Bioframe tabix reading bridge.
///
/// Bioframe equivalent: `bioframe.read_tabix`. Takes the raw `.tbi` index
/// bytes plus the already-decompressed text content and returns matching
/// lines for a region.

///|
/// Read tabix-indexed text lines overlapping `[start, end)` on `chrom`.
/// `index_data` is the raw `.tbi` byte string; `content` is the decompressed
/// text body (header/comment lines are filtered by the index metadata).
pub fn bf_read_tabix(
  index_data : String,
  content : String,
  chrom : String,
  start~ : Int32 = 0,
  end~ : Int32 = 2147483647,
) -> Array[String] raise TabixError {
  let index = parse_tabix(index_data)
  let file = TabixFile::from_text(index, content)
  file.fetch(chrom, start, end)
}

///|
/// Read tabix-indexed lines using a `chrom:start-end` region string.
pub fn bf_read_tabix_region(
  index_data : String,
  content : String,
  region : String,
) -> Array[String] raise TabixError {
  let index = parse_tabix(index_data)
  let file = TabixFile::from_text(index, content)
  file.fetch_region(region)
}
