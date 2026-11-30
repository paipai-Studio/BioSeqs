///|
/// Tests for bgzip FASTA random access through `.fai` + `.gzi`.

///|
let gzi_fasta_text : String = ">chr1\n" +
  "ACGTACGT\n" +
  "ACGTACGT\n" +
  ">chr2\n" +
  "TTTTAAAA\n"

///|
test "gzi_parse_and_build" {
  let bgzf = @src.bgzf_compress(gzi_fasta_text) catch { _ => abort("compress") }
  let gzi = @src.build_gzi_from_bgzf(bgzf) catch { _ => abort("build gzi") }
  let entries = @src.parse_gzi(gzi) catch { _ => abort("parse gzi") }
  assert_true(entries.length() > 0)
  assert_eq(entries[0].compressed_offset, 0L)
  assert_eq(entries[0].uncompressed_offset, 0)
}

///|
test "gzi_fasta_fetch_across_lines" {
  let index = @src.build_fai(gzi_fasta_text)
  let fai = @src.write_fai(index)
  let bgzf = @src.bgzf_compress(gzi_fasta_text) catch { _ => abort("compress") }
  let gzi = @src.build_gzi_from_bgzf(bgzf) catch { _ => abort("build gzi") }
  let fa = @src.GziFasta::open(bgzf, fai, gzi) catch { _ => abort("open") }
  let sub = fa.fetch("chr1", 6, 12) catch { _ => abort("fetch") }
  assert_eq(sub, "GTACGT")
  let full = fa.fetch("chr2", 0, 8) catch { _ => abort("fetch2") }
  assert_eq(full, "TTTTAAAA")
  let whole = fa.fetch("chr1", 0, 16) catch { _ => abort("fetch3") }
  assert_eq(whole, "ACGTACGTACGTACGT")
}

///|
test "gzi_fasta_invalid_interval" {
  let index = @src.build_fai(gzi_fasta_text)
  let fai = @src.write_fai(index)
  let bgzf = @src.bgzf_compress(gzi_fasta_text) catch { _ => abort("compress") }
  let gzi = @src.build_gzi_from_bgzf(bgzf) catch { _ => abort("build gzi") }
  let fa = @src.GziFasta::open(bgzf, fai, gzi) catch { _ => abort("open") }
  let bad = try {
    ignore(fa.fetch("chr1", 10, 5))
    false
  } catch {
    GziError(_) => true
  }
  assert_true(bad)
}

///|
test "gzi_fasta_fetch_all" {
  let index = @src.build_fai(gzi_fasta_text)
  let fai = @src.write_fai(index)
  let bgzf = @src.bgzf_compress(gzi_fasta_text) catch { _ => abort("compress") }
  let gzi = @src.build_gzi_from_bgzf(bgzf) catch { _ => abort("build gzi") }
  let fa = @src.GziFasta::open(bgzf, fai, gzi) catch { _ => abort("open") }
  let whole = fa.fetch_all("chr1") catch { _ => abort("fetch_all") }
  assert_eq(whole, "ACGTACGTACGTACGT")
}

///|
/// Compiled FASTA split across two BGZF streams is fetched by global coordinate.
test "gzi_multi_stream_fetch" {
  let part1 = ">chr1\nACGTACGT\nACGTACGT\n"
  let part2 = ">chr2\nTTTTAAAA\n"
  let s1 = @src.bgzf_compress(part1) catch { _ => abort("compress1") }
  let s2 = @src.bgzf_compress(part2) catch { _ => abort("compress2") }
  let multi = s1 + s2
  let full = part1 + part2
  let fai = @src.write_fai(@src.build_fai(full))
  let gzi = @src.build_gzi_from_bgzf(multi) catch { _ => abort("build gzi") }
  let fa = @src.GziFasta::open(multi, fai, gzi) catch { _ => abort("open") }
  let one = fa.fetch("chr1", 2, 10) catch { _ => abort("fetch1") }
  assert_eq(one, "GTACGTAC")
  let two = fa.fetch("chr2", 0, 8) catch { _ => abort("fetch2") }
  assert_eq(two, "TTTTAAAA")
  let all = fa.fetch_all("chr2") catch { _ => abort("fetch_all") }
  assert_eq(all, "TTTTAAAA")
}

///|
/// A single stream split into multiple BGZF blocks fetches across block edges.
test "gzi_multiblock_fetch" {
  let seq = String::make(200000, 'A')
  let text = ">big\n" + seq + "\n"
  let fai = @src.write_fai(@src.build_fai(text))
  let bgzf = @src.bgzf_compress(text) catch { _ => abort("compress") }
  let gzi = @src.build_gzi_from_bgzf(bgzf) catch { _ => abort("build gzi") }
  let fa = @src.GziFasta::open(bgzf, fai, gzi) catch { _ => abort("open") }
  let sub = fa.fetch("big", 100000, 100010) catch { _ => abort("fetch") }
  assert_eq(sub, "AAAAAAAAAA")
  let whole = fa.fetch_all("big") catch { _ => abort("fetch_all") }
  assert_eq(whole.length(), 200000)
  assert_eq(whole.unsafe_get(0), 'A')
}
