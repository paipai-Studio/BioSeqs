/// bioframe_merge.mbt — DataFrame-style merge and close (gap-tolerant merge)
/// Items 1, 4: bf_merge, bf_close

///|
/// Result of a merge operation: merged interval + cluster_id of source intervals.
pub struct BfMergeResult {
  chrom : String
  start : Int32
  end : Int32
  cluster_id : Int32
  n_merged : Int32 // how many source intervals were merged into this one
  sources : Array[Int32] // input indices; populated when how="outer"
}

///|
/// Merge overlapping or book-ended intervals.
/// Returns merged intervals with cluster IDs.
/// If gap > 0, intervals within `gap` bp are also merged (like bedtools merge -d).
/// `min_dist` overrides `gap` when non-negative.
/// `how="outer"` populates `sources` with the input indices of each cluster;
/// `how="inner"` leaves `sources` empty for a lighter result.
pub fn bf_merge(
  intervals : Array[BedInterval],
  gap~ : Int32 = 0,
  min_dist~ : Int32 = -1,
  how~ : String = "inner",
) -> Array[BfMergeResult] {
  if intervals.length() == 0 {
    return Array(capacity=0)
  }
  let effective_gap = if min_dist >= 0 { min_dist } else { gap }
  let keep_sources = how == "outer"
  let indexed : Array[(BedInterval, Int32)] = Array(capacity=intervals.length())
  for i = 0; i < intervals.length(); i = i + 1 {
    indexed.push((intervals[i], i))
  }
  indexed.sort_by(fn(x, y) {
    let a = x.0
    let b = y.0
    if a.chrom < b.chrom {
      -1
    } else if a.chrom > b.chrom {
      1
    } else if a.start < b.start {
      -1
    } else if a.start > b.start {
      1
    } else if a.end < b.end {
      -1
    } else if a.end > b.end {
      1
    } else if x.1 < y.1 {
      -1
    } else if x.1 > y.1 {
      1
    } else {
      0
    }
  })
  let results : Array[BfMergeResult] = Array(capacity=0)
  let mut cur_chrom = indexed[0].0.chrom
  let mut cur_start = indexed[0].0.start
  let mut cur_end = indexed[0].0.end
  let mut cluster_id = 0
  let mut n_merged = 1
  let mut sources : Array[Int32] = [indexed[0].1]
  for i = 1; i < indexed.length(); i = i + 1 {
    let iv = indexed[i].0
    if iv.chrom == cur_chrom && iv.start <= cur_end + effective_gap {
      if iv.end > cur_end {
        cur_end = iv.end
      }
      n_merged = n_merged + 1
      sources.push(indexed[i].1)
    } else {
      sources.sort()
      results.push(BfMergeResult::{
        chrom: cur_chrom,
        start: cur_start,
        end: cur_end,
        cluster_id,
        n_merged,
        sources: if keep_sources {
          sources.copy()
        } else {
          []
        },
      })
      cluster_id = cluster_id + 1
      cur_chrom = iv.chrom
      cur_start = iv.start
      cur_end = iv.end
      n_merged = 1
      sources = [indexed[i].1]
    }
  }
  sources.sort()
  results.push(BfMergeResult::{
    chrom: cur_chrom,
    start: cur_start,
    end: cur_end,
    cluster_id,
    n_merged,
    sources: if keep_sources {
      sources.copy()
    } else {
      []
    },
  })
  results
}

///|
/// Close: merge intervals within a specified gap distance.
/// This is a convenience wrapper around bf_merge with gap.
/// Unlike bf_merge(gap=0) which only merges overlapping/book-ended,
/// bf_close(gap=d) merges intervals that are up to d bp apart.
pub fn bf_close(
  intervals : Array[BedInterval],
  gap~ : Int32 = 0,
) -> Array[BfMergeResult] {
  bf_merge(intervals, gap~)
}
