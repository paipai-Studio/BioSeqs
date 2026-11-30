///|
/// Tests for pysam-compatible pileup options: stepper, flag_filter,
/// ignore_overlaps, ignore_orphans, min_base_quality and max_depth.

///|
let opts_sam : String = "@HD\tVN:1.6\tSO:coordinate\n" +
  "@SQ\tSN:chr1\tLN:100\n" +
  "p1\t99\tchr1\t1\t60\t4M\t=\t1\t4\tACGT\tIIII\n" +
  "p1\t147\tchr1\t1\t60\t4M\t=\t1\t-4\tACGT\t!!!!\n" +
  "orphan\t1\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n" +
  "dup\t1024\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n" +
  "sec\t256\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n"

///|
fn opts_bam() -> @src.BamFile {
  @src.sam_to_bam(opts_sam)
}

///|
test "pileup_options_no_filter" {
  let bam = opts_bam()
  let cols = bam.pileup(
    "chr1",
    0,
    4,
    stepper="all",
    ignore_overlaps=false,
    ignore_orphans=false,
    min_base_quality=0,
  )
  assert_eq(cols[0].pileups.length(), 5)
}

///|
test "pileup_options_samtools_stepper" {
  let bam = opts_bam()
  let cols = bam.pileup(
    "chr1",
    0,
    4,
    stepper="samtools",
    ignore_overlaps=false,
    ignore_orphans=true,
    min_base_quality=0,
  )
  // duplicate (0x400), secondary (0x100) and orphan (paired, not proper)
  // are dropped by the samtools stepper.
  assert_eq(cols[0].pileups.length(), 2)
}

///|
test "pileup_options_ignore_orphans" {
  let bam = opts_bam()
  let cols = bam.pileup(
    "chr1",
    0,
    4,
    stepper="all",
    ignore_overlaps=false,
    ignore_orphans=true,
    min_base_quality=0,
  )
  assert_eq(cols[0].pileups.length(), 4)
}

///|
test "pileup_options_ignore_overlaps" {
  let bam = opts_bam()
  let cols = bam.pileup(
    "chr1",
    0,
    4,
    stepper="all",
    ignore_overlaps=true,
    ignore_orphans=false,
    min_base_quality=0,
  )
  // The two mates share qname p1; the higher-quality (IIII) read wins.
  assert_eq(cols[0].pileups.length(), 4)
  let kept = cols[0].pileups[0]
  let r = bam.records[kept.record_index]
  assert_eq(r.qual.unsafe_get(0).to_int() - 33, 40)
}

///|
test "pileup_options_min_base_quality" {
  let bam = opts_bam()
  let cols = bam.pileup(
    "chr1",
    0,
    4,
    stepper="all",
    ignore_overlaps=false,
    ignore_orphans=false,
    min_base_quality=30,
  )
  assert_eq(cols[0].pileups.length(), 4)
}

///|
test "pileup_options_max_depth" {
  let bam = opts_bam()
  let cols = bam.pileup(
    "chr1",
    0,
    4,
    stepper="all",
    ignore_overlaps=false,
    ignore_orphans=false,
    min_base_quality=0,
    max_depth=2,
  )
  assert_eq(cols[0].pileups.length(), 2)
}
