///|
/// Tests for P3: `samtools view -C` CRAM output via `bam_to_cram`.

///|
/// Base64-encoded raw BAM (read1/read2/read3 on chr1 at 100/200/300).
let p3_bam_base64 = "QkFNAR8AAABASEQJVk46MS42CkBTUQlTTjpjaHIxCUxOOjEwMDAKAQAAAAUAAABjaHIxAOgDAABNAAAAAAAAAGQAAAAGPEkSAQADAAgAAAD//////////wAAAAByZWFkMQCAAAAAEkgSSAAAAAAAAAAATk1pAAAAAE1EWjgAQVNpCAAAAFhTQStXAAAAAAAAAMgAAAAGFEkSAgAABgUAAAD//////////wAAAAByZWFkMgBAAAAAEQAAABJIEAAAAAAATk1pAQAAAEFTZgAAkEBSR1pncnAxAFhBQkMDAAAAAQIDRQAAAAAAAAAsAQAABihJEgEAEAAGAAAA//////////8AAAAAcmVhZDMAYAAAAP///wAAAAAAAE1DYwFTQ0P6U0lz/f9VSVNg6g=="

///|
let p3_sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\nread1\t0\tchr1\t101\t60\t4M\t*\t0\t0\tACGT\tIIII\nread2\t0\tchr1\t201\t60\t4M\t*\t0\t0\tACGT\tIIII\n"

///|
test "P3: samtools view -C emits CRAM that round-trips" {
  let cram_bytes = @src.samtools_run(["view", "-C"], p3_sam) catch {
    _ => abort("samtools view -C")
  }
  assert_true(@src.is_cram_magic(cram_bytes))
  let cram = @src.parse_cram(cram_bytes) catch { _ => abort("parse_cram") }
  assert_eq(cram.records.length(), 2)
  assert_eq(cram.records[0].read_features.read_name, "read1")
  assert_eq(cram.records[1].read_features.read_name, "read2")
}

///|
test "P3: bam_to_cram preserves record positions" {
  let bam = @src.parse_bam(@src.base64_decode(p3_bam_base64)) catch {
    _ => abort("parse_bam")
  }
  let cram = @src.bam_to_cram(bam)
  assert_eq(cram.records[0].pos, 100)
  assert_eq(cram.records[1].pos, 200)
  assert_eq(cram.records[2].pos, 300)
  assert_eq(cram.header.references.length(), 1)
  assert_eq(cram.header.references[0].name, "chr1")
  let bytes = cram.to_cram_bytes()
  let back = @src.parse_cram(bytes) catch { _ => abort("parse_cram direct") }
  assert_eq(back.records.length(), 3)
}

///|
let p3_tagged_sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\nread1\t0\tchr1\t101\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:1\tRG:Z:grp\n"

///|
test "D: samtools view -C preserves BAM tags" {
  let cram_bytes = @src.samtools_run(["view", "-C"], p3_tagged_sam) catch {
    _ => abort("samtools view -C tagged")
  }
  let cram = @src.parse_cram(cram_bytes) catch {
    _ => abort("parse_cram tagged")
  }
  let tags = cram.records[0].read_features.tags
  assert_eq(tags.length(), 2)
  assert_eq(tags[0].key, "NM")
  assert_eq(tags[0].value, "1")
  assert_eq(tags[1].key, "RG")
  assert_eq(tags[1].value, "grp")
}

///|
test "D: bam_to_cram fills reference MD5 from FASTA" {
  let bam = @src.parse_bam(@src.base64_decode(p3_bam_base64)) catch {
    _ => abort("parse_bam md5")
  }
  let cram = @src.bam_to_cram(bam, reference=Some(">chr1\nACGTACGT\n"))
  assert_eq(cram.header.references[0].md5, @src.md5_hex("ACGTACGT"))
}

///|
/// Real BAM produced by `samtools view -b -o real.bam real.sam` (samtools 1.21),
/// then base64-encoded. SAM: r1 flag 0 @101 4M ACGT IIII (NM:i:1, RG:Z:grp);
/// r2 flag 16 @201 2S2M AACC #!!! (XS:i:-3).
let samtools_real_bam_base64 = "H4sIBAAAAAAA/wYAQkMCAJEAc3L0ZaxiYGBw8HDhDPOzMtQz4wz2t0rOzy9KycxLLEnlcggO5Az2s0rOKDLk9AEqMDAw4HIIcOf0dLEqTswtyc/PKeYM8EOwwYYYGXI6+8DFFMoyU8sVdJMUdPMVilITc/SSEnMhDKAKLkag7axADLKB4QUzAwMAfrq9d5MAAAAfiwgEAAAAAAD/BgBCQwIAYgCzYICAFCBmtvEUYgTSLED8HwpAckWGDA5ASshDAwj8fJ0Zg9yj0osKGEyhek+A9Mp5CjExCGDqNWJQAVIKQCyoxAQkI4KT/wIAVi+MrXUAAAAfiwgEAAAAAAD/BgBCQwIAGwADAAAAAAAAAAAA"

///|
test "T: parse_bam matches samtools 1.21 real BAM" {
  let bam = @src.parse_bam_from_bgzf(
    @src.base64_decode(samtools_real_bam_base64),
  ) catch {
    _ => abort("parse_bam_from_bgzf real")
  }
  assert_eq(bam.records.length(), 2)
  let r1 = bam.records[0]
  assert_eq(r1.qname, "r1")
  assert_eq(r1.flag, 0)
  assert_eq(r1.pos, 100)
  assert_eq(r1.mapq, 60)
  assert_eq(r1.seq, "ACGT")
  assert_eq(r1.qual, "IIII")
  assert_eq(r1.cigar.length(), 1)
  assert_eq(r1.cigar[0].length, 4)
  assert_eq(r1.tags.length(), 2)
  assert_eq(r1.tags[0].name, "NM")
  assert_eq(r1.tags[1].name, "RG")
  let r2 = bam.records[1]
  assert_eq(r2.qname, "r2")
  assert_eq(r2.flag, 16)
  assert_eq(r2.pos, 200)
  assert_eq(r2.mapq, 30)
  assert_eq(r2.seq, "AACC")
  assert_eq(r2.cigar.length(), 2)
  assert_eq(r2.cigar[0].length, 2)
  assert_eq(r2.tags.length(), 1)
  assert_eq(r2.tags[0].name, "XS")
}

///|
test "5: gzip compress/decompress round-trip" {
  let text = "hello gzip 0123456789 ABCDEF"
  let gz = @src.gzip_compress(text)
  let back = @src.gzip_decompress(gz) catch { _ => abort("gzip_decompress") }
  assert_eq(back, text)
}

///|
test "2: gzip LZ77 actually shrinks compressible data" {
  let sb = StringBuilder()
  for _ in 0..<50 {
    sb.write_string("ACGTACGTACGT")
  }
  let raw = sb.to_string()
  let gz = @src.gzip_compress(raw)
  assert_true(gz.length() < raw.length())
  let back = @src.gzip_decompress(gz) catch { _ => abort("gzip_decompress lz") }
  assert_eq(back, raw)
}

///|
test "5: CRAM gzip-compressed records round-trip" {
  let bam = @src.parse_bam(@src.base64_decode(p3_bam_base64)) catch {
    _ => abort("parse_bam gz")
  }
  let cram = @src.bam_to_cram(bam, compression=@src.cram_compression_gzip())
  let bytes = cram.to_cram_bytes()
  let back = @src.parse_cram(bytes) catch { _ => abort("parse_cram gz") }
  assert_true(@src.cram_is_gzip(back.header.compression))
  assert_eq(back.records.length(), cram.records.length())
  for i = 0; i < back.records.length(); i = i + 1 {
    assert_eq(back.records[i].pos, cram.records[i].pos)
    assert_eq(
      back.records[i].read_features.read_name,
      cram.records[i].read_features.read_name,
    )
    assert_eq(
      back.records[i].read_features.sequence,
      cram.records[i].read_features.sequence,
    )
  }
}

///|
/// First 261 bytes (magic/version/file id + file-header gzip block) of a real
/// CRAM 3.0 written by `samtools view -C -T ref.fa` (samtools 1.21).
let real_cram_v3_head_base64 : String = "Q1JBTQMAcmVhbC5jcmFtAAAAAAAAAAAAAABLAQAAAAAAAAAAAgIAgNfFey6tAQAAgMyBJR+LCAAAAAAAAP+NjtEKgjAYhevy9ynWA6ht5opdSQUVlFlWt7LNSYK2mlKvnyQZddXd4XD4zjfo93rBcg6nkGGHQrxlUmuT5hdeKyuIdxCHTJ4NhnUzoLDxmU/FeMSpT4SnUpJRPCTUExMhRsTDdCzhuGeu0bp2p7mO1a1yk7q8JtI1KnMybgXRAlZzVvGy1rqoIAo/+WVBMMzWXYfuuXogWyBbI6N44QhetqFZ/MIc/IWLon/QM2QfUCvXnUjzfhG8tJ6rXnVJJQEAAO21/PQA"

///|
test "4a: parse real samtools CRAM 3.0 container header" {
  let data = @src.base64_decode(real_cram_v3_head_base64)
  let h = @src.parse_cram_v3_header(data) catch { _ => abort("cram v3 header") }
  assert_eq(h.major, 3)
  assert_eq(h.minor, 0)
  assert_true(h.file_id.has_prefix("real.cram"))
  // SAM header decoded from the gzip-framed block; ref table not yet decoded.
  assert_true(h.sam_header.contains("@SQ\tSN:chr1\tLN:16"))
  assert_eq(h.references.length(), 0)
}

///|
test "7: gzip_decompress_member returns consumed length" {
  let sb = StringBuilder()
  for _ in 0..<40 {
    sb.write_string("ACGTACGTACGT")
  }
  let raw = sb.to_string()
  let gz = @src.gzip_compress(raw)
  let with_tail = gz + "TAILBYTES"
  let (out, consumed) = @src.gzip_decompress_member(with_tail, 4096) catch {
    _ => abort("gzip member")
  }
  assert_eq(out, raw)
  assert_eq(consumed, gz.length())
}

///|
test "3a: CRAM 3 header references from @SQ" {
  let data = @src.base64_decode(real_cram_v3_head_base64)
  let h = @src.parse_cram_v3_header_full(data) catch {
    _ => abort("cram v3 header full")
  }
  // Real samtools 1.21 CRAM header carries @SQ SN:chr1 LN:16.
  assert_eq(h.references.length(), 1)
  assert_eq(h.references[0].0, "chr1")
  assert_eq(h.references[0].1, 16)
}

///|
fn cram_test_u8(sb : StringBuilder, v : Int32) -> Unit {
  sb.write_char((v & 0xFF).to_uint16().unsafe_to_char())
}

///|
fn cram_test_u32(sb : StringBuilder, v : Int32) -> Unit {
  cram_test_u8(sb, v & 0xFF)
  cram_test_u8(sb, (v >> 8) & 0xFF)
  cram_test_u8(sb, (v >> 16) & 0xFF)
  cram_test_u8(sb, (v >> 24) & 0xFF)
}

///|
fn cram_test_itf8(sb : StringBuilder, v : Int32) -> Unit {
  let buf : Array[Int32] = []
  @src.itf8_encode(v, buf)
  for b in buf {
    cram_test_u8(sb, b)
  }
}

///|
/// Minimal CRAM 3 payload holding only the canonical 38-byte EOF container.
fn cram_test_eof_only() -> String {
  let sb = StringBuilder()
  sb.write_string("CRAM")
  cram_test_u8(sb, 3)
  cram_test_u8(sb, 0)
  for _ in 0..<20 {
    cram_test_u8(sb, 0)
  }
  cram_test_u32(sb, 15)
  // ref_seq_id = -1 as canonical 5-byte ITF-8 FF FF FF FF 0F
  cram_test_u8(sb, 0xFF)
  cram_test_u8(sb, 0xFF)
  cram_test_u8(sb, 0xFF)
  cram_test_u8(sb, 0xFF)
  cram_test_u8(sb, 0x0F)
  cram_test_itf8(sb, 4542278)
  cram_test_itf8(sb, 0)
  cram_test_itf8(sb, 0)
  cram_test_itf8(sb, 0)
  cram_test_itf8(sb, 0)
  cram_test_itf8(sb, 1)
  cram_test_itf8(sb, 0)
  cram_test_u32(sb, 0)
  cram_test_u8(sb, 0)
  cram_test_u8(sb, 1)
  cram_test_itf8(sb, 0)
  cram_test_itf8(sb, 6)
  cram_test_itf8(sb, 6)
  for _ in 0..<6 {
    cram_test_u8(sb, 0)
  }
  cram_test_u32(sb, 0)
  sb.to_string()
}

///|
test "3b: real samtools CRAM 3 container/block framing" {
  let data = @src.base64_decode(real_cram_v3_head_base64)
  let cs = @src.parse_cram_v3_containers(data) catch {
    _ => abort("containers")
  }
  assert_eq(cs.length(), 1)
  assert_eq(cs[0].length, 331)
  assert_eq(cs[0].ref_seq_id, 0)
  assert_eq(cs[0].landmarks.length(), 2)
  assert_eq(cs[0].landmarks[0], 0)
  assert_eq(cs[0].landmarks[1], 215)
  // Only the first block fits in the 261-byte captured prefix.
  assert_eq(cs[0].blocks.length(), 1)
  assert_eq(cs[0].blocks[0].compression_method, 1)
  assert_eq(cs[0].blocks[0].content_type, 0)
  assert_eq(cs[0].blocks[0].compressed_size, 204)
  assert_eq(cs[0].blocks[0].raw_size, 293)
  assert_eq(cs[0].blocks[0].data_offset, 52)
}

///|
test "3b: synthetic CRAM 3 EOF container framing" {
  let cs = @src.parse_cram_v3_containers(cram_test_eof_only()) catch {
    _ => abort("eof")
  }
  assert_eq(cs.length(), 1)
  assert_eq(cs[0].length, 15)
  assert_eq(cs[0].ref_seq_id, -1)
  assert_eq(cs[0].start, 4542278)
  assert_eq(cs[0].blocks.length(), 1)
  assert_eq(cs[0].blocks[0].compression_method, 0)
  assert_eq(cs[0].blocks[0].content_type, 1)
  assert_eq(cs[0].blocks[0].compressed_size, 6)
  assert_eq(cs[0].blocks[0].raw_size, 6)
}

///|
test "3b: CRAM parse rejects too-short / bad magic" {
  let short_raised = try {
    ignore(@src.parse_cram_v3_containers("CRAM"))
    false
  } catch {
    @src.CramError(_) => true
  }
  assert_true(short_raised)
  let sb = StringBuilder()
  sb.write_string("XXXX")
  for _ in 0..<22 {
    cram_test_u8(sb, 0)
  }
  let magic_raised = try {
    ignore(@src.parse_cram_v3_containers(sb.to_string()))
    false
  } catch {
    @src.CramError(_) => true
  }
  assert_true(magic_raised)
}
