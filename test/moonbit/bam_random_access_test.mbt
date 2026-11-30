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

///|
fn indexed_many_bgzf() -> String {
  let sb = StringBuilder()
  let bases = ['A', 'C', 'G', 'T']
  let qual50 = StringBuilder()
  for i = 0; i < 50; i = i + 1 {
    qual50.write_char('I')
  }
  for i = 0; i < 5000; i = i + 1 {
    let seq = StringBuilder()
    let mut state = 12345 + i
    for _j = 0; _j < 50; _j = _j + 1 {
      state = (state * 1103515245 + 12345) & 0x7FFFFFFF
      seq.write_char(bases[(state >> 16) % 4])
    }
    sb.write_string(
      "r" +
      i.to_string() +
      "\t0\tchr1\t" +
      (1 + i * 50).to_string() +
      "\t60\t50M\t*\t0\t0\t" +
      seq.to_string() +
      "\t" +
      qual50.to_string() +
      "\n",
    )
  }
  let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:300000\n" +
    sb.to_string()
  @src.sam_to_bam(sam).to_bgzf_bytes() catch {
    _ => ""
  }
}

///|
test "bam_indexed_multi_block_fetch" {
  let bgzf = indexed_many_bgzf()
  assert_true(bgzf.length() > 65536)
  let bai = @src.build_bai_from_bgzf(bgzf) catch { _ => abort("bai") }
  let idx = @src.BamIndexedFile::open(bgzf, @src.serialize_bai(bai)) catch {
    _ => abort("open")
  }
  let recs = idx.fetch("chr1", 1000, 1100) catch { _ => abort("fetch") }
  assert_true(recs.length() > 0)
  assert_true(recs[0].pos < 1100)
  let all = idx.fetch_all() catch { _ => abort("fetch_all") }
  assert_eq(all.length(), 5000)
}
