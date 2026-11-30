///|
/// Streaming readers for large BAM/VCF/BCF inputs: header once, then one
/// record at a time instead of materializing every record.

///|
fn[T] stream_is_none(x : T?) -> Bool {
  match x {
    Some(_) => false
    None => true
  }
}

///|
test "bam_record_reader_yields_records" {
  let sam = "@HD\tVN:1.6\tSO:coordinate\n" +
    "@SQ\tSN:chr1\tLN:1000\n" +
    "r1\t0\tchr1\t101\t60\t4M\t*\t0\t0\tACGT\tIIII\n" +
    "r2\t0\tchr1\t201\t60\t4M\t*\t0\t0\tTTTT\tIIII\n" +
    "r3\t0\tchr1\t301\t60\t4M\t*\t0\t0\tGGGG\tIIII\n"
  let bgzf = @src.sam_to_bam(sam).to_bgzf_bytes() catch {
    _ => abort("to bgzf")
  }
  let reader = @src.BamRecordReader::open(bgzf) catch { _ => abort("open") }
  assert_eq(reader.header().references.length(), 1)
  let r1 = reader.next() catch { _ => abort("next1") }
  match r1 {
    Some(r) => assert_eq(r.qname, "r1")
    None => abort("expected r1")
  }
  let r2 = reader.next() catch { _ => abort("next2") }
  match r2 {
    Some(r) => assert_eq(r.qname, "r2")
    None => abort("expected r2")
  }
  let r3 = reader.next() catch { _ => abort("next3") }
  match r3 {
    Some(r) => assert_eq(r.qname, "r3")
    None => abort("expected r3")
  }
  assert_true(stream_is_none(reader.next() catch { _ => abort("next4") }))
}

///|
test "vcf_record_reader_yields_records" {
  let text = "##fileformat=VCFv4.2\n" +
    "##contig=<ID=chr1,length=1000>\n" +
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
    "chr1\t100\t.\tA\tC\t30\tPASS\t.\n" +
    "chr1\t200\t.\tG\tT\t40\tPASS\t.\n"
  let bgzf = @src.tabix_compress(text) catch { _ => abort("compress") }
  let reader = @src.VcfRecordReader::open(bgzf) catch { _ => abort("open") }
  let r1 = reader.next() catch { _ => abort("next1") }
  match r1 {
    Some(r) => assert_eq(r.pos, 100)
    None => abort("expected first VCF record")
  }
  let r2 = reader.next() catch { _ => abort("next2") }
  match r2 {
    Some(r) => assert_eq(r.pos, 200)
    None => abort("expected second VCF record")
  }
  assert_true(stream_is_none(reader.next() catch { _ => abort("next3") }))
}

///|
test "bcf_record_reader_yields_records" {
  let bgzf = @src.bgzf_compress(bcf_fixture()) catch { _ => abort("compress") }
  let reader = @src.BcfRecordReader::open(bgzf) catch { _ => abort("open") }
  let r1 = reader.next() catch { _ => abort("next1") }
  match r1 {
    Some(r) => assert_eq(r.chrom, "chr1")
    None => abort("expected first BCF record")
  }
  let r2 = reader.next() catch { _ => abort("next2") }
  match r2 {
    Some(r) => assert_eq(r.chrom, "chr2")
    None => abort("expected second BCF record")
  }
  assert_true(stream_is_none(reader.next() catch { _ => abort("next3") }))
}
