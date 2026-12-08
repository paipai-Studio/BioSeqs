///|
/// Tests for F1: tabix column parsing (`bf_read_tabix_table`), pairix
/// structural-index gating and the extended digest enzyme table.

///|
let f1_bed : String = "#chrom\tstart\tend\tname\n" +
  "chr1\t100\t200\tprobe_a\n" +
  "chr1\t500\t700\tprobe_b\n" +
  "chr2\t50\t150\tprobe_c\n"

///|
fn f1_index_of(content : String) -> String {
  let lines : Array[String] = []
  for l in content.split("\n") {
    if l.length() == 0 || l.unsafe_get(0).unsafe_to_char() == '#' {
      continue
    }
    lines.push(l.to_owned())
  }
  let idx = @src.build_tabix_index(lines, 1, 2, col_end=3)
  @src.serialize_tabix(idx)
}

///|
test "F1: bf_read_tabix_table parses BED columns" {
  let idx = f1_index_of(f1_bed)
  let table = @src.bf_read_tabix_table(idx, f1_bed, "chr1") catch {
    _ => abort("tabix table")
  }
  assert_eq(table.chrom, ["chr1", "chr1"])
  assert_eq(table.start, [100, 500])
  assert_eq(table.end, [200, 700])
  // Column names come from the header line; extra columns keep their text.
  assert_eq(table.extra_names, ["name"])
  assert_eq(table.extra.length(), 2)
  assert_eq(table.extra[0], ["probe_a"])
  assert_eq(table.extra[1], ["probe_b"])
}

///|
test "F1: bf_read_tabix_table region filter and defaults" {
  let idx = f1_index_of(f1_bed)
  let table = @src.bf_read_tabix_table(idx, f1_bed, "chr1", start=400, end=800) catch {
    _ => abort("tabix table region")
  }
  assert_eq(table.chrom, ["chr1"])
  assert_eq(table.start, [500])
  // Header-less content falls back to the standard BED names.
  let bare = "chr1\t10\t20\tfoo\n"
  let idx2 = f1_index_of(bare)
  let t2 = @src.bf_read_tabix_table(idx2, bare, "chr1") catch {
    _ => abort("tabix table bare")
  }
  assert_eq(t2.start, [10])
  assert_eq(t2.extra_names, ["name"])
}

///|
test "F1: digest recognizes the extended enzyme table" {
  let recs : Array[(String, String)] = [("chr1", "AAATTAATTAAAA")]
  // PacI cuts TTAATTAA^TAA at 3 bp into the site: 3 + 3 = 6.
  let pac = @src.bf_digest(recs, "PacI")
  assert_eq(pac.length(), 2)
  assert_eq(pac[0].start, 0)
  assert_eq(pac[0].end, 6)
  assert_eq(pac[1].start, 6)
  assert_eq(pac[1].end, 13)
  // HhaI (GCGC^C) cuts after three bases of the site.
  let hha = @src.bf_digest([("chr1", "TTTGCGCAAA")], "HhaI")
  assert_eq(hha.length(), 2)
  assert_eq(hha[0].end, 6)
  // An isoschizomer alias resolves to the same site.
  let cfo = @src.bf_digest([("chr1", "TTTGCGCAAA")], "CfoI")
  assert_eq(cfo.length(), 2)
  assert_eq(cfo[0].end, hha[0].end)
}

///|
test "F1: unknown digest enzyme stays empty" {
  let recs : Array[(String, String)] = [("chr1", "ACGT")]
  assert_eq(@src.bf_digest(recs, "NoSuchEnzyme").length(), 0)
}
