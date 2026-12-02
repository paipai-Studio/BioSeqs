///|
/// Tests for BAM → sparse bedGraph / bigWig conversion.

///|
/// Real pysam-generated BAM fixture (same as bam_test.mbt):
/// read1 8M @100, read2 4M1I @200 (duplicate), read3 6M @300.
let bf_bam_bedgraph_fixture = "QkFNAR8AAABASEQJVk46MS42CkBTUQlTTjpjaHIxCUxOOjEwMDAKAQAAAAUAAABjaHIxAOgDAABNAAAAAAAAAGQAAAAGPEkSAQADAAgAAAD//////////wAAAAByZWFkMQCAAAAAEkgSSAAAAAAAAAAATk1pAAAAAE1EWjgAQVNpCAAAAFhTQStXAAAAAAAAAMgAAAAGFEkSAgAABgUAAAD//////////wAAAAByZWFkMgBAAAAAEQAAABJIEAAAAAAATk1pAQAAAEFTZgAAkEBSR1pncnAxAFhBQkMDAAAAAQIDRQAAAAAAAAAsAQAABihJEgEAEAAGAAAA//////////8AAAAAcmVhZDMAYAAAAP///wAAAAAAAE1DYwFTQ0P6U0lz/f9VSVNg6g=="

///|
test "bf_bam_to_bedgraph: defaults exclude duplicate reads" {
  let bam = @src.parse_bam_base64(bf_bam_bedgraph_fixture)
  let segs = @src.bf_bam_to_bedgraph(bam)
  assert_eq(segs.length(), 2)
  assert_eq(segs[0].chrom, "chr1")
  assert_eq(segs[0].start, 100)
  assert_eq(segs[0].end_, 108)
  assert_eq(segs[0].depth, 1)
  assert_eq(segs[1].start, 300)
  assert_eq(segs[1].end_, 306)
  assert_eq(segs[1].depth, 1)
}

///|
test "bf_bam_to_bedgraph: include_duplicates adds read2" {
  let bam = @src.parse_bam_base64(bf_bam_bedgraph_fixture)
  let segs = @src.bf_bam_to_bedgraph(bam, include_duplicates=true)
  assert_eq(segs.length(), 3)
  assert_eq(segs[0].start, 100)
  assert_eq(segs[1].start, 200)
  assert_eq(segs[1].end_, 204)
  assert_eq(segs[2].start, 300)
}

///|
test "bf_bam_to_bedgraph: min_mapq filters low-quality reads" {
  let bam = @src.parse_bam_base64(bf_bam_bedgraph_fixture)
  let segs = @src.bf_bam_to_bedgraph(bam, min_mapq=50)
  assert_eq(segs.length(), 1)
  assert_eq(segs[0].start, 100)
  assert_eq(segs[0].depth, 1)
}

///|
test "bf_bam_to_bigwig: produces non-empty bytes" {
  let bam = @src.parse_bam_base64(bf_bam_bedgraph_fixture)
  let bytes = @src.bf_bam_to_bigwig(bam, [("chr1", 1000)]) catch {
    _ => Array(capacity=0)
  }
  assert_true(bytes.length() > 0)
}

///|
test "bf_bam_to_bedgraph: strand filter" {
  let bam = @src.parse_bam_base64(bf_bam_bedgraph_fixture)
  let plus = @src.bf_bam_to_bedgraph(bam, strand="+")
  assert_eq(plus.length(), 1)
  assert_eq(plus[0].start, 100)
  let minus = @src.bf_bam_to_bedgraph(bam, strand="-")
  assert_eq(minus.length(), 1)
  assert_eq(minus[0].start, 300)
}

///|
test "bf_bam_to_bedgraph: read group filter" {
  let bam = @src.parse_bam_base64(bf_bam_bedgraph_fixture)
  let rg = @src.bf_bam_to_bedgraph(
    bam,
    include_duplicates=true,
    read_group="grp1",
  )
  assert_eq(rg.length(), 1)
  assert_eq(rg[0].start, 200)
  assert_eq(rg[0].end_, 204)
}
