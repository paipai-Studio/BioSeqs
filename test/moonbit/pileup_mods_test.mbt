///|
/// Tests for base-modification (MM/ML) annotations in pileup columns.

///|
test "pileup_modified_bases_from_mm_ml" {
  let sam = "@HD\tVN:1.6\tSO:coordinate\n" +
    "@SQ\tSN:chr1\tLN:1000\n" +
    "r1\t0\tchr1\t101\t60\t8M\t*\t0\t0\tACGTACGT\tIIIIIIII\t" +
    "MM:Z:C+m,0,0;\tML:B:C,200,100\n"
  let bam = @src.sam_to_bam(sam)
  let mods = bam.pileup_modified_bases(
    "chr1",
    100,
    110,
    ignore_overlaps=false,
    ignore_orphans=false,
    min_base_quality=0,
  )
  assert_eq(mods.length(), 2)
  assert_eq(mods[0].reference_pos, 101)
  assert_eq(mods[0].query_position, 1)
  assert_eq(mods[0].canonical, 'C')
  assert_eq(mods[0].code, 'm')
  assert_eq(mods[0].qual, 200)
  assert_eq(mods[1].reference_pos, 105)
  assert_eq(mods[1].query_position, 5)
  assert_eq(mods[1].qual, 100)
}

///|
test "pileup_modified_bases_without_tags_is_empty" {
  let sam = "@HD\tVN:1.6\tSO:coordinate\n" +
    "@SQ\tSN:chr1\tLN:1000\n" +
    "r1\t0\tchr1\t101\t60\t8M\t*\t0\t0\tACGTACGT\tIIIIIIII\n"
  let bam = @src.sam_to_bam(sam)
  let mods = bam.pileup_modified_bases(
    "chr1",
    100,
    110,
    ignore_overlaps=false,
    ignore_orphans=false,
    min_base_quality=0,
  )
  assert_eq(mods.length(), 0)
}
