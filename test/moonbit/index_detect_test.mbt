///|
/// Tests for index magic detection and the index write → parse → fetch loop.

///|
test "index_format_magic" {
  assert_eq(@src.index_format("BAI\u{1}"), "bai")
  assert_eq(@src.index_format("TBI\u{1}"), "tbi")
  assert_eq(@src.index_format("CSI\u{1}"), "csi")
  assert_eq(@src.index_format("XXXX"), "unknown")
}

///|
test "bai_write_parse_fetch_loop" {
  let sam = "@HD\tVN:1.6\tSO:coordinate\n" +
    "@SQ\tSN:chr1\tLN:1000\n" +
    "r1\t0\tchr1\t101\t60\t4M\t*\t0\t0\tACGT\tIIII\n" +
    "r2\t0\tchr1\t201\t60\t4M\t*\t0\t0\tTTTT\tIIII\n"
  let bam = @src.sam_to_bam(sam)
  let bgzf = bam.to_bgzf_bytes() catch { _ => abort("to bgzf") }
  let bai = @src.build_bai_from_bgzf(bgzf) catch { _ => abort("build bai") }
  let bytes = @src.serialize_bai(bai)
  assert_eq(@src.index_format(bytes), "bai")
  let idx = @src.BamIndexedFile::open(bgzf, bytes) catch { _ => abort("open") }
  let recs = idx.fetch("chr1", 200, 210) catch { _ => abort("fetch") }
  assert_eq(recs.length(), 1)
  assert_eq(recs[0].qname, "r2")
}

///|
test "tbi_write_parse_fetch_loop" {
  let vcf = "##fileformat=VCFv4.2\n" +
    "##contig=<ID=chr1,length=1000>\n" +
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
    "chr1\t100\t.\tA\tC\t30\tPASS\t.\n" +
    "chr1\t200\t.\tG\tT\t40\tPASS\t.\n"
  let bgzf = @src.tabix_compress(vcf) catch { _ => abort("compress") }
  let bytes = @src.tabix_index(bgzf) catch { _ => abort("index") }
  assert_eq(@src.index_format(bytes), "tbi")
  let idx = @src.VcfIndexedFile::open(bgzf, bytes) catch { _ => abort("open") }
  let recs = idx.fetch("chr1", 190, 210) catch { _ => abort("fetch") }
  assert_eq(recs.length(), 1)
  assert_eq(recs[0].pos, 200)
}

///|
test "csi_write_parse_fetch_loop" {
  let raw = bcf_fixture()
  let bgzf = @src.bgzf_compress(raw) catch { _ => abort("compress") }
  let bytes = @src.csi_index(bgzf) catch { _ => abort("index") }
  assert_eq(@src.index_format(bytes), "csi")
  let idx = @src.BcfIndexedFile::open(bgzf, bytes) catch { _ => abort("open") }
  let recs = idx.fetch("chr1", 100, 110) catch { _ => abort("fetch") }
  assert_eq(recs.length(), 1)
  assert_eq(recs[0].chrom, "chr1")
}
