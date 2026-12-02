///|
/// Tests for the N3b Bioframe tabix reader (`bf_read_tabix`).

///|
/// Independently generated .tbi fixture (chr1/chr2, seq=1, beg=2, end=0).
let n3b_tbi_base64 = "VEJJAQIAAAACAAAAAQAAAAIAAAAAAAAAIwAAAAAAAAAKAAAAY2hyMQBjaHIyAAEAAAAAAAAAAQAAADIAAAAAAAAAPAAAAAAAAAABAAAAMgAAAAAAAAABAAAAAAAAAAEAAABGAAAAAAAAAFAAAAAAAAAAAQAAAEYAAAAAAAAA"

///|
let n3b_tabix_content = "chr1\t10\t20\nchr1\t100\t110\nchr2\t5\t15\n"

///|
test "bf_read_tabix: region query filters by contig and interval" {
  let index = @src.base64_decode(n3b_tbi_base64)
  let rows = @src.bf_read_tabix(
    index,
    n3b_tabix_content,
    "chr1",
    start=0,
    end=50,
  ) catch {
    _ => abort("tabix query")
  }
  assert_eq(rows.length(), 1)
  assert_eq(rows[0], "chr1\t10\t20")
  let later = @src.bf_read_tabix(
    index,
    n3b_tabix_content,
    "chr1",
    start=90,
    end=120,
  ) catch {
    _ => abort("tabix query 2")
  }
  assert_eq(later.length(), 1)
  assert_eq(later[0], "chr1\t100\t110")
}

///|
test "bf_read_tabix: default end returns all contig lines" {
  let index = @src.base64_decode(n3b_tbi_base64)
  let rows = @src.bf_read_tabix(index, n3b_tabix_content, "chr1") catch {
    _ => abort("tabix default end")
  }
  assert_eq(rows.length(), 2)
  let chr2 = @src.bf_read_tabix(index, n3b_tabix_content, "chr2") catch {
    _ => abort("tabix chr2")
  }
  assert_eq(chr2.length(), 1)
  assert_eq(chr2[0], "chr2\t5\t15")
  let missing = @src.bf_read_tabix(index, n3b_tabix_content, "chr3") catch {
    _ => abort("tabix chr3")
  }
  assert_eq(missing.length(), 0)
}

///|
test "bf_read_tabix_region: chrom:start-end form" {
  let index = @src.base64_decode(n3b_tbi_base64)
  let rows = @src.bf_read_tabix_region(index, n3b_tabix_content, "chr1:100-200") catch {
    _ => abort("tabix region string")
  }
  assert_eq(rows.length(), 1)
  assert_eq(rows[0], "chr1\t100\t110")
}
