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
