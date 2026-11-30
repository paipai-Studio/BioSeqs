///|
/// Tests for indexed BAM random access: real BAI chunks drive BGZF virtual
/// offset seeks, and `build_bai_from_bgzf` emits matching real offsets.

///|
fn indexed_test_bgzf() -> String {
  let sam = "@HD\tVN:1.6\tSO:coordinate\n" +
    "@SQ\tSN:chr1\tLN:1000\n" +
    "r1\t0\tchr1\t101\t60\t8M\t*\t0\t0\tACGTACGT\tIIIIIIII\n" +
    "r2\t0\tchr1\t201\t60\t8M\t*\t0\t0\tTTTTAAAA\tIIIIIIII\n" +
    "r3\t0\tchr1\t501\t60\t8M\t*\t0\t0\tGGGGCCCC\tIIIIIIII\n"
  let bam = @src.sam_to_bam(sam)
  bam.to_bgzf_bytes() catch {
    _ => abort("to_bgzf_bytes failed")
  }
}

///|
test "bam_indexed_fetch_region" {
  let bgzf = indexed_test_bgzf()
  let bai = @src.build_bai_from_bgzf(bgzf) catch {
    _ => abort("build_bai_from_bgzf failed")
  }
  let idx = @src.BamIndexedFile::open(bgzf, @src.serialize_bai(bai)) catch {
    _ => abort("BamIndexedFile::open failed")
  }
  assert_eq(idx.references().length(), 1)
  assert_eq(idx.references()[0].name, "chr1")
  let r2 = idx.fetch("chr1", 200, 210) catch { _ => abort("fetch failed") }
  assert_eq(r2.length(), 1)
  assert_eq(r2[0].qname, "r2")
  assert_eq(r2[0].pos, 200)
}

///|
test "bam_indexed_fetch_all_and_empty" {
  let bgzf = indexed_test_bgzf()
  let bai = @src.build_bai_from_bgzf(bgzf) catch {
    _ => abort("build_bai_from_bgzf failed")
  }
  let idx = @src.BamIndexedFile::open(bgzf, @src.serialize_bai(bai)) catch {
    _ => abort("BamIndexedFile::open failed")
  }
  let all = idx.fetch("chr1", 0, 1000) catch { _ => abort("fetch all failed") }
  assert_eq(all.length(), 3)
  let none = idx.fetch("chr1", 900, 950) catch {
    _ => abort("fetch empty failed")
  }
  assert_eq(none.length(), 0)
  let missing = idx.fetch("chrX", 0, 100) catch {
    _ => abort("fetch missing failed")
  }
  assert_eq(missing.length(), 0)
}

///|
test "bam_bai_real_offsets_roundtrip" {
  let bgzf = indexed_test_bgzf()
  let bai = @src.build_bai_from_bgzf(bgzf) catch {
    _ => abort("build_bai_from_bgzf failed")
  }
  assert_eq(bai.n_ref, 1)
  assert_eq(bai.references.length(), 1)
  let bytes = @src.serialize_bai(bai)
  let parsed = @src.parse_bai(bytes) catch { _ => abort("parse_bai failed") }
  assert_eq(parsed.n_ref, 1)
  let q = @src.bai_query(parsed, 0, 0, 1000) catch {
    _ => abort("bai_query failed")
  }
  assert_true(q.chunks.length() > 0)
  assert_true(q.chunks[0].chunk_beg > 0L)
  assert_true(q.chunks[0].chunk_end > q.chunks[0].chunk_beg)
}
