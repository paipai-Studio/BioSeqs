/// bioframe_bed12.mbt — BED12 block (exon) expansion.

///|
/// Expand BED12 `blockSizes` / `blockStarts` into exon intervals.
/// `blockStarts` are relative to the BED12 `start`; output is half-open.
pub fn bf_bed12_expand(
  chrom : String,
  start : Int32,
  block_sizes : Array[Int32],
  block_starts : Array[Int32],
) -> Array[BedInterval] {
  let n = if block_sizes.length() < block_starts.length() {
    block_sizes.length()
  } else {
    block_starts.length()
  }
  let out : Array[BedInterval] = Array(capacity=n)
  for i = 0; i < n; i = i + 1 {
    let s = start + block_starts[i]
    let e = s + block_sizes[i]
    if e > s {
      out.push(BedInterval::new(chrom, s, e))
    }
  }
  out
}
