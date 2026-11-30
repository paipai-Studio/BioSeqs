///|
/// Tests for the incremental record readers behind parse_bam/parse_vcf/parse_bcf.

///|
let lazy_vcf_text : String = "##fileformat=VCFv4.2\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
  "chr1\t10\t.\tA\tC\t30\tPASS\t.\tGT\t0/1\n" +
  "chr1\t20\t.\tG\tT\t30\tPASS\t.\tGT\t1/1\n"

///|
test "bam_bytes_reader_matches_parse_bam" {
  let raw = @src.base64_decode(test_bam_base64)
  let parsed = @src.parse_bam(raw) catch { _ => abort("parse_bam") }
  let reader = @src.BamBytesReader::open(raw) catch { _ => abort("open") }
  assert_eq(
    reader.header().references.length(),
    parsed.header.references.length(),
  )
  let count = try {
    let mut c = 0
    while true {
      match reader.next() {
        Some(rec) => {
          assert_eq(rec.qname, parsed.records[c].qname)
          c = c + 1
        }
        None => break
      }
    }
    c
  } catch {
    _ => -1
  }
  assert_eq(count, parsed.records.length())
}

///|
test "vcf_text_reader_matches_parse_vcf" {
  let parsed = @src.parse_vcf(lazy_vcf_text)
  let reader = @src.VcfTextReader::open(lazy_vcf_text)
  assert_eq(reader.samples(), ["S1"])
  assert_eq(reader.meta_headers().length(), 1)
  let first = match reader.next() {
    Some(r) => r
    None => abort("first record")
  }
  assert_eq(first.chrom, "chr1")
  assert_eq(first.pos, 10)
  let second = match reader.next() {
    Some(r) => r
    None => abort("second record")
  }
  assert_eq(second.pos, 20)
  assert_true(reader.next() is None)
  assert_eq(parsed.records.length(), 2)
  assert_eq(parsed.records[1].pos, second.pos)
}

///|
test "bcf_bytes_reader_matches_parse_bcf" {
  let raw = bcf_fixture()
  let parsed = @src.parse_bcf(raw) catch { _ => abort("parse_bcf") }
  let reader = @src.BcfBytesReader::open(raw) catch { _ => abort("open") }
  assert_eq(reader.header().sample_names.length(), 1)
  let count = try {
    let mut c = 0
    while true {
      match reader.next() {
        Some(rec) => {
          assert_eq(rec.pos, parsed.records[c].pos)
          c = c + 1
        }
        None => break
      }
    }
    c
  } catch {
    _ => -1
  }
  assert_eq(count, 2)
  assert_eq(parsed.records.length(), 2)
}

///|
test "bcf_bytes_reader_stops_before_corrupt_tail" {
  let raw = bcf_fixture() + @src.base64_decode("AAAAAA==")
  let parse_raised = try {
    ignore(@src.parse_bcf(raw))
    false
  } catch {
    _ => true
  }
  assert_true(parse_raised)
  let reader = @src.BcfBytesReader::open(raw) catch { _ => abort("open") }
  let a = reader.next() catch { _ => None }
  let b = reader.next() catch { _ => None }
  assert_true(a is Some(_))
  assert_true(b is Some(_))
}
