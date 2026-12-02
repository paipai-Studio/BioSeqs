/// bioframe_bed12_fold.mbt — BED12 block (exon) folding.

///|
/// Fold exon blocks back into relative BED12 `blockSizes` / `blockStarts`.
/// Only blocks on `chrom` are considered; they are sorted by start.
pub fn bf_bed12_fold(
  chrom : String,
  start : Int32,
  blocks : Array[BedInterval],
) -> (Array[Int32], Array[Int32]) {
  let sorted : Array[BedInterval] = Array(capacity=blocks.length())
  for b in blocks {
    if b.chrom == chrom && b.end > b.start {
      sorted.push(b)
    }
  }
  sorted.sort_by(fn(a, b) {
    if a.start < b.start {
      -1
    } else if a.start > b.start {
      1
    } else if a.end < b.end {
      -1
    } else if a.end > b.end {
      1
    } else {
      0
    }
  })
  let sizes : Array[Int32] = Array(capacity=sorted.length())
  let rel_starts : Array[Int32] = Array(capacity=sorted.length())
  for b in sorted {
    sizes.push(b.end - b.start)
    rel_starts.push(b.start - start)
  }
  (sizes, rel_starts)
}
