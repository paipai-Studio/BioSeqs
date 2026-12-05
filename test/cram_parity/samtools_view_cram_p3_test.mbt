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

///|
fn cram_test_bytes(bytes : Array[Int32]) -> String {
  let sb = StringBuilder()
  for b in bytes {
    cram_test_u8(sb, b)
  }
  sb.to_string()
}

///|
/// Write one CRAM block (header + payload + zero CRC) and return its total
/// byte length so container headers can reference landmark offsets.
fn cram_test_block(
  sb : StringBuilder,
  codec : Int32,
  ctype : Int32,
  cid : Int32,
  comp_len : Int32,
  raw_len : Int32,
  payload : String,
) -> Int32 {
  let hs = StringBuilder()
  cram_test_u8(hs, codec)
  cram_test_u8(hs, ctype)
  cram_test_itf8(hs, cid)
  cram_test_itf8(hs, comp_len)
  cram_test_itf8(hs, raw_len)
  let header = hs.to_string()
  sb.write_string(header)
  sb.write_string(payload)
  let crc = StringBuilder()
  cram_test_u32(crc, 0)
  sb.write_string(crc.to_string())
  header.length() + payload.length() + 4
}

///|
test "3c: synthetic data container compression/slice headers" {
  // compression header payload mirroring the real samtools layout:
  // pmap (RN=1, AP=1, TD empty, SM 5B) + encoding map (BF external 0x0B,
  // AP beta) + empty tag map.
  let ch : Array[Int32] = [
    0x12, 0x04, 0x52, 0x4E, 0x01, 0x41, 0x50, 0x01, 0x54, 0x44, 0x01, 0x00, 0x53,
    0x4D, 0x1B, 0x87, 0x4B, 0x93, 0x1B, 0x0C, 0x02, 0x42, 0x46, 0x01, 0x01, 0x0B,
    0x41, 0x50, 0x07, 0x02, 0x00, 0x01, 0x01, 0x00,
  ]
  // slice header payload: ref=0 start=10 span=14 nrec=2 rc=0 bases=0 nblk=2
  // ids=[8,11] embedded=-1 md5 zeros.
  let sh : Array[Int32] = [
    0x00, 0x0A, 0x0E, 0x02, 0x00, 0x00, 0x02, 0x08, 0x0B, 0xFF, 0xFF, 0xFF, 0xFF,
    0x0F, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00,
  ]
  let ch_payload = cram_test_bytes(ch)
  let gz = @src.gzip_compress(ch_payload)
  let blocks = StringBuilder()
  let b1 = cram_test_block(
    blocks,
    1,
    1,
    0,
    gz.length(),
    ch_payload.length(),
    gz,
  )
  let b2 = cram_test_block(
    blocks,
    0,
    2,
    0,
    sh.length(),
    sh.length(),
    cram_test_bytes(sh),
  )
  let b3 = cram_test_block(blocks, 0, 5, 0, 0, 0, "")
  let b4 = cram_test_block(
    blocks,
    0,
    4,
    0x0B,
    6,
    6,
    cram_test_bytes([0, 1, 2, 3, 4, 5]),
  )
  let sb = StringBuilder()
  sb.write_string("CRAM")
  cram_test_u8(sb, 3)
  cram_test_u8(sb, 0)
  for _ in 0..<20 {
    cram_test_u8(sb, 0)
  }
  cram_test_u32(sb, b1 + b2 + b3 + b4)
  cram_test_itf8(sb, 0) // ref_seq_id
  cram_test_itf8(sb, 10) // alignment_start
  cram_test_itf8(sb, 14) // alignment_span
  cram_test_itf8(sb, 2) // num_records
  cram_test_u8(sb, 0) // record_counter (ltf8 zero)
  cram_test_u8(sb, 8) // bases (ltf8)
  cram_test_itf8(sb, 4) // num_blocks
  cram_test_itf8(sb, 1) // num_landmarks
  cram_test_itf8(sb, b1) // landmark -> slice header block offset
  cram_test_u32(sb, 0) // container crc
  sb.write_string(blocks.to_string())
  let data = sb.to_string()
  let cs = @src.parse_cram_v3_containers(data) catch {
    _ => abort("containers")
  }
  assert_eq(cs.length(), 1)
  assert_eq(cs[0].length, b1 + b2 + b3 + b4)
  assert_eq(cs[0].blocks.length(), 4)
  assert_eq(cs[0].blocks[0].compression_method, 1)
  assert_eq(cs[0].blocks[1].block_offset, b1 + 43)
  let slices = @src.parse_cram_v3_slices(data, cs[0]) catch {
    _ => abort("slices")
  }
  assert_eq(slices.length(), 1)
  let s = slices[0]
  assert_eq(s.ref_seq_id, 0)
  assert_eq(s.alignment_start, 10)
  assert_eq(s.alignment_span, 14)
  assert_eq(s.num_records, 2)
  assert_eq(s.record_counter, 0)
  assert_eq(s.num_blocks, 2)
  assert_eq(s.block_content_ids.length(), 2)
  assert_eq(s.block_content_ids[0], 8)
  assert_eq(s.block_content_ids[1], 0x0B)
  assert_eq(s.embedded_ref_block_id, -1)
  assert_eq(s.reference_md5.length(), 16)
  // gzip block payload decompresses back to the compression header bytes.
  let out = @src.cram_block_payload(data, cs[0].blocks[0]) catch {
    _ => abort("gzip payload")
  }
  assert_eq(out, ch_payload)
  let ch_parsed = @src.parse_cram_v3_compression_header(ch_payload) catch {
    _ => abort("compression header")
  }
  assert_true(ch_parsed.read_names_included)
  assert_true(ch_parsed.ap_delta)
  assert_true(ch_parsed.reference_required)
  assert_eq(ch_parsed.substitution_matrix.length(), 5)
  assert_eq(ch_parsed.substitution_matrix[0], 0x1B)
  // TD holds one empty tag combination (a single \0 separator byte).
  assert_eq(ch_parsed.tag_dictionary.length(), 1)
  assert_eq(ch_parsed.tag_dictionary.unsafe_get(0).to_int() & 0xFF, 0)
  assert_eq(ch_parsed.data_series.length(), 2)
  assert_eq(ch_parsed.data_series[0].0, "BF")
  assert_eq(ch_parsed.data_series[0].1.codec, 1)
  assert_eq(ch_parsed.data_series[0].1.params.length(), 1)
  assert_eq(ch_parsed.data_series[0].1.params.unsafe_get(0).to_int(), 0x0B)
  assert_eq(ch_parsed.data_series[1].0, "AP")
  assert_eq(ch_parsed.data_series[1].1.codec, 7)
  assert_eq(ch_parsed.data_series[1].1.params.length(), 2)
  assert_eq(ch_parsed.tag_encodings.length(), 0)
}

///|
test "3c: EOF compression header parses empty maps" {
  let eof = cram_test_bytes([0x01, 0x00, 0x01, 0x00, 0x01, 0x00])
  let ch = @src.parse_cram_v3_compression_header(eof) catch {
    _ => abort("eof header")
  }
  assert_eq(ch.data_series.length(), 0)
  assert_eq(ch.tag_encodings.length(), 0)
  assert_eq(ch.substitution_matrix.length(), 0)
  assert_eq(ch.tag_dictionary, "")
}

///|
test "3c: rejection cases" {
  // unknown preservation map key
  let bad_key = cram_test_bytes([
    0x05, 0x01, 0x58, 0x58, 0x00, 0x01, 0x00, 0x01, 0x00,
  ])
  let key_raised = try {
    ignore(@src.parse_cram_v3_compression_header(bad_key))
    false
  } catch {
    @src.CramError(_) => true
  }
  assert_true(key_raised)
  // multi-reference slice header (-2) is not supported
  let multi = cram_test_bytes([
    0xFF, 0xFF, 0xFF, 0xFF, 0x0E, 0x00, 0x00, 0x00, 0x00, 0x00, 0xFF, 0xFF, 0xFF,
    0xFF, 0x0F, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00,
  ])
  let multi_raised = try {
    ignore(@src.parse_cram_v3_slice_header(multi))
    false
  } catch {
    @src.CramError(_) => true
  }
  assert_true(multi_raised)
  // optional slice header tags are not supported
  let legal = cram_test_bytes([
    0x00, 0x0A, 0x0E, 0x02, 0x00, 0x02, 0x08, 0x0B, 0xFF, 0xFF, 0xFF, 0xFF, 0x0F,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00,
  ])
  let tags_raised = try {
    ignore(@src.parse_cram_v3_slice_header(legal))
    false
  } catch {
    @src.CramError(_) => true
  }
  assert_true(tags_raised)
  // unsupported block compression method surfaces through parse_cram_v3_slices
  let blocks4 = StringBuilder()
  let c1 = cram_test_block(
    blocks4,
    0,
    1,
    0,
    6,
    6,
    cram_test_bytes([0x01, 0x00, 0x01, 0x00, 0x01, 0x00]),
  )
  let c2 = cram_test_block(blocks4, 4, 2, 0, 2, 2, "XY")
  let sb4 = StringBuilder()
  sb4.write_string("CRAM")
  cram_test_u8(sb4, 3)
  cram_test_u8(sb4, 0)
  for _ in 0..<20 {
    cram_test_u8(sb4, 0)
  }
  cram_test_u32(sb4, c1 + c2)
  cram_test_itf8(sb4, 0)
  cram_test_itf8(sb4, 0)
  cram_test_itf8(sb4, 0)
  cram_test_itf8(sb4, 0)
  cram_test_u8(sb4, 0)
  cram_test_u8(sb4, 0)
  cram_test_itf8(sb4, 2)
  cram_test_itf8(sb4, 1)
  cram_test_itf8(sb4, c1)
  cram_test_u32(sb4, 0)
  sb4.write_string(blocks4.to_string())
  let cs4 = @src.parse_cram_v3_containers(sb4.to_string()) catch {
    _ => abort("containers4")
  }
  let slices4_raised = try {
    ignore(@src.parse_cram_v3_slices(sb4.to_string(), cs4[0]))
    false
  } catch {
    @src.CramError(_) => true
  }
  assert_true(slices4_raised)
}

///|
test "3c-2a: real-record series decode parity" {
  // Real pmap bytes from the samtools 1.21 mapped container plus an encoding
  // map mirroring its series: EXTERNAL for BF/AP/MQ/FN, zero-bit HUFFMAN
  // constants for CF/RL, BYTE_ARRAY_STOP for RN.
  let ch_payload = cram_test_bytes([
    0x12, 0x04, 0x52, 0x4E, 0x01, 0x41, 0x50, 0x01, 0x54, 0x44, 0x01, 0x00, 0x53,
    0x4D, 0x1B, 0x87, 0x4B, 0x93, 0x1B, 0x2B, 0x07, 0x42, 0x46, 0x01, 0x01, 0x0F,
    0x41, 0x50, 0x01, 0x01, 0x11, 0x4D, 0x51, 0x01, 0x01, 0x13, 0x46, 0x4E, 0x01,
    0x01, 0x1A, 0x43, 0x46, 0x03, 0x04, 0x01, 0x03, 0x01, 0x00, 0x52, 0x4C, 0x03,
    0x04, 0x01, 0x04, 0x01, 0x00, 0x52, 0x4E, 0x05, 0x02, 0x00, 0x0B, 0x01, 0x00,
  ])
  // Real external payloads from the same container.
  let external = [
    (15, cram_test_bytes([0x00, 0x10])),
    (17, cram_test_bytes([0x00, 0x0A])),
    (19, cram_test_bytes([0x3C, 0x1E])),
    (26, cram_test_bytes([0x04, 0x02])),
    (12, cram_test_bytes([0x28, 0x28, 0x28, 0x28, 0x28, 0x28, 0x28, 0x28])),
    (11, cram_test_bytes([0x72, 0x31, 0x00, 0x72, 0x32, 0x00])),
  ]
  let ch = @src.parse_cram_v3_compression_header(ch_payload) catch {
    _ => abort("ch")
  }
  let bf = @src.cram_decode_int_series(ch, "BF", 2, "", external) catch {
    _ => abort("BF")
  }
  assert_eq(bf.length(), 2)
  assert_eq(bf[0], 0)
  assert_eq(bf[1], 16)
  let ap = @src.cram_decode_int_series(ch, "AP", 2, "", external) catch {
    _ => abort("AP")
  }
  assert_eq(ap.length(), 2)
  assert_eq(ap[0], 0)
  assert_eq(ap[1], 10)
  // AP delta against the slice alignment-start 10 -> positions 10 and 20.
  assert_eq(ap[0] + 10, 10)
  assert_eq(ap[1] + 10, 20)
  let mq = @src.cram_decode_int_series(ch, "MQ", 2, "", external) catch {
    _ => abort("MQ")
  }
  assert_eq(mq.length(), 2)
  assert_eq(mq[0], 60)
  assert_eq(mq[1], 30)
  let fn_series = @src.cram_decode_int_series(ch, "FN", 2, "", external) catch {
    _ => abort("FN")
  }
  assert_eq(fn_series.length(), 2)
  assert_eq(fn_series[0], 4)
  assert_eq(fn_series[1], 2)
  let cf = @src.cram_decode_int_series(ch, "CF", 2, "", external) catch {
    _ => abort("CF")
  }
  assert_eq(cf.length(), 2)
  assert_eq(cf[0], 3)
  assert_eq(cf[1], 3)
  let rl = @src.cram_decode_int_series(ch, "RL", 2, "", external) catch {
    _ => abort("RL")
  }
  assert_eq(rl.length(), 2)
  assert_eq(rl[0], 4)
  assert_eq(rl[1], 4)
  let rn = @src.cram_decode_byte_series(ch, "RN", 2, "", external) catch {
    _ => abort("RN")
  }
  assert_eq(rn.length(), 2)
  assert_eq(rn[0], "r1")
  assert_eq(rn[1], "r2")
}

///|
test "3c-2a: BETA codec bitstream and rejections" {
  // AP as BETA: offset 0, 8 bits per value; core carries 0x00 0x0A -> 0, 10.
  let ch_payload = cram_test_bytes([
    0x12, 0x04, 0x52, 0x4E, 0x01, 0x41, 0x50, 0x01, 0x54, 0x44, 0x01, 0x00, 0x53,
    0x4D, 0x1B, 0x87, 0x4B, 0x93, 0x1B, 0x07, 0x01, 0x41, 0x50, 0x06, 0x02, 0x00,
    0x08, 0x01, 0x00,
  ])
  let ch = @src.parse_cram_v3_compression_header(ch_payload) catch {
    _ => abort("ch")
  }
  let core = cram_test_bytes([0x00, 0x0A])
  let ap = @src.cram_decode_int_series(ch, "AP", 2, core, []) catch {
    _ => abort("AP")
  }
  assert_eq(ap.length(), 2)
  assert_eq(ap[0], 0)
  assert_eq(ap[1], 10)
  // unknown series key
  let unknown = try {
    ignore(@src.cram_decode_int_series(ch, "XX", 2, core, []))
    false
  } catch {
    @src.CramError(_) => true
  }
  assert_true(unknown)
  // huffman with non-zero bit lengths is rejected for now
  let ch2 = cram_test_bytes([
    0x12, 0x04, 0x52, 0x4E, 0x01, 0x41, 0x50, 0x01, 0x54, 0x44, 0x01, 0x00, 0x53,
    0x4D, 0x1B, 0x87, 0x4B, 0x93, 0x1B, 0x0B, 0x01, 0x42, 0x46, 0x03, 0x06, 0x02,
    0x01, 0x00, 0x02, 0x02, 0x08, 0x01, 0x00,
  ])
  let ch2_parsed = @src.parse_cram_v3_compression_header(ch2) catch {
    _ => abort("ch2")
  }
  let huff = try {
    ignore(@src.cram_decode_int_series(ch2_parsed, "BF", 2, "", []))
    false
  } catch {
    @src.CramError(_) => true
  }
  assert_true(huff)
}

///|
test "3c-2b: rANS4x8 order-0 decodes real samtools blocks" {
  // AP series block (cid=17) from a real samtools 1.21 CRAM: order 0,
  // csize 24, dsize 2000, freq table {0:2, 1:4093}.
  let ap = @src.cram_rans_decode(
    cram_test_bytes([
      0x00, 0x18, 0x00, 0x00, 0x00, 0xd0, 0x07, 0x00, 0x00, 0x00, 0x02, 0x01, 0x00,
      0x8f, 0xfd, 0x00, 0x00, 0x00, 0xc4, 0x05, 0x79, 0xa3, 0xb8, 0x00, 0x79, 0xa3,
      0xb8, 0x00, 0x79, 0xa3, 0xb8, 0x00, 0xd9,
    ]),
  ) catch {
    _ => abort("AP rANS")
  }
  assert_eq(ap.length(), 2000)
  // The raw bytes are ITF8-encoded AP deltas: one 0 then 1999 ones, matching
  // reads placed at positions 1..2000.
  let mut zeros = 0
  let mut ones = 0
  let mut i = 0
  while i < ap.length() {
    let b = ap.unsafe_get(i).to_int() & 0xFF
    if b == 0 {
      zeros = zeros + 1
    } else if b == 1 {
      ones = ones + 1
    } else {
      abort("unexpected AP delta byte")
    }
    i = i + 1
  }
  assert_eq(zeros, 1)
  assert_eq(ones, 1999)
  // Decode the deltas and rebuild the position walk against slice start 1.
  let mut pos = 1
  let mut p = 0
  let mut k = 0
  while p < ap.length() {
    let (d, p2) = @src.itf8_decode(ap, p)
    pos = pos + d
    assert_eq(pos, k + 1)
    p = p2
    k = k + 1
  }
  assert_eq(pos, 2000)
  // QS series block (cid=12): order 0, csize 32, dsize 304950, all bases 'I'.
  let qs = @src.cram_rans_decode(
    cram_test_bytes([
      0x00, 0x20, 0x00, 0x00, 0x00, 0x36, 0xa7, 0x04, 0x00, 0x28, 0x8f, 0xff, 0x00,
      0x3b, 0xc4, 0x9d, 0x03, 0x3b, 0xc4, 0x9d, 0x03, 0x5f, 0x8a, 0x9d, 0x03, 0x5f,
      0x8a, 0x9d, 0x03, 0x39, 0x39, 0x39, 0x39, 0xb3, 0xb3, 0xb3, 0xb3, 0x1b, 0x1b,
      0x1b, 0x1b,
    ]),
  ) catch {
    _ => abort("QS rANS")
  }
  assert_eq(qs.length(), 304950)
  let mut others = 0
  let mut i = 0
  while i < qs.length() {
    if (qs.unsafe_get(i).to_int() & 0xFF) != 0x28 {
      others = others + 1
    }
    i = i + 1
  }
  assert_eq(others, 0)
}

///|
test "3c-2b: BYTE_ARRAY_LEN with BETA lengths and external values" {
  let ch_payload = cram_test_bytes([
    0x12, 0x04, 0x52, 0x4E, 0x01, 0x41, 0x50, 0x01, 0x54, 0x44, 0x01, 0x00, 0x53,
    0x4D, 0x1B, 0x87, 0x4B, 0x93, 0x1B, 0x0C, 0x01, 0x49, 0x4E, 0x04, 0x07, 0x06,
    0x02, 0x00, 0x08, 0x01, 0x01, 0x15, 0x01, 0x00,
  ])
  let ch = @src.parse_cram_v3_compression_header(ch_payload) catch {
    _ => abort("ch")
  }
  // Lengths via BETA over the core bitstream: 8-bit values 0 and 3.
  let core = cram_test_bytes([0x00, 0x03])
  // Values via EXTERNAL block 0x15.
  let external = [(21, cram_test_bytes([0xAA, 0xBB, 0xCC]))]
  let out = @src.cram_decode_byte_series(ch, "IN", 2, core, external) catch {
    _ => abort("IN")
  }
  assert_eq(out.length(), 2)
  assert_eq(out[0], "")
  assert_eq(out[1].length(), 3)
  assert_eq(out[1].unsafe_get(0).to_int() & 0xFF, 0xAA)
  assert_eq(out[1].unsafe_get(1).to_int() & 0xFF, 0xBB)
  assert_eq(out[1].unsafe_get(2).to_int() & 0xFF, 0xCC)
}

///|
test "3c-2c: rANS order-1 decodes the real FC block" {
  // FC feature-codes block (cid=27) from the real samtools 1.21 CRAM:
  // order 1 with three contexts (nul, 'B', 'X'); the decoded 176220 feature
  // bytes split into 'B' (bases, matching the BA block size) and 'X'
  // (substitutions, matching the BS block size) exactly.
  let fc = @src.cram_rans_decode(
    cram_test_bytes([
      0x01, 0x3F, 0x01, 0x00, 0x00, 0x5C, 0xB0, 0x02, 0x00, 0x00, 0x42, 0x87, 0xFF,
      0x58, 0x88, 0x00, 0x00, 0x42, 0x42, 0x8F, 0xFC, 0x58, 0x03, 0x00, 0x58, 0x42,
      0x05, 0x58, 0x8F, 0xFA, 0x00, 0x00, 0xEE, 0x59, 0x09, 0x24, 0x95, 0x08, 0xCA,
      0x00, 0xBF, 0x97, 0x5C, 0x44, 0xBF, 0x97, 0x5C, 0x44, 0x81, 0x7E, 0xD8, 0x8A,
      0x8A, 0x72, 0xE1, 0x1E, 0x1E, 0xEF, 0x24, 0xA7, 0xBA, 0x1B, 0x1B, 0xE2, 0xAE,
      0xBB, 0xBB, 0xD4, 0xBC, 0xFC, 0x36, 0x17, 0x00, 0x7A, 0x7D, 0xD9, 0xA9, 0xEE,
      0x80, 0xE6, 0x79, 0xC8, 0xB8, 0xDD, 0xA1, 0xFC, 0xC3, 0xCD, 0xE8, 0x4C, 0x30,
      0xAA, 0xBC, 0x10, 0x4E, 0x88, 0x63, 0x5E, 0x2B, 0x10, 0xE8, 0x24, 0x3A, 0x87,
      0xDA, 0x70, 0x24, 0xA0, 0xEB, 0xBC, 0x6D, 0xA6, 0x49, 0x73, 0xD0, 0xF2, 0xC3,
      0xBC, 0xCF, 0xB5, 0xA2, 0xB5, 0x7F, 0xB5, 0x36, 0x60, 0x19, 0x6B, 0xD4, 0x61,
      0xFE, 0x9A, 0xD8, 0x24, 0xBC, 0x73, 0x54, 0x07, 0x05, 0x7D, 0x7A, 0xD9, 0x60,
      0xBD, 0x8A, 0x67, 0x2E, 0x1B, 0x8A, 0x46, 0x6B, 0x7D, 0xCE, 0x10, 0x09, 0xC2,
      0x98, 0x21, 0xD7, 0xFC, 0x56, 0x91, 0xCC, 0xA5, 0x4C, 0x23, 0x3C, 0xD7, 0x71,
      0x94, 0x40, 0x38, 0xDB, 0x6A, 0x1C, 0xB3, 0x95, 0xB6, 0xE8, 0x39, 0xA1, 0xA1,
      0x5C, 0xF5, 0x74, 0x61, 0x6D, 0x63, 0x0A, 0x3C, 0xEB, 0x7C, 0x54, 0x52, 0x16,
      0x23, 0x14, 0xDE, 0xBA, 0xE0, 0xEA, 0x44, 0xFD, 0xDB, 0x18, 0x10, 0x91, 0x9D,
      0xD3, 0xF0, 0x76, 0x78, 0x9F, 0x5E, 0x7C, 0x62, 0xCD, 0x13, 0xB4, 0x06, 0x5C,
      0x69, 0x49, 0x88, 0x4D, 0xA5, 0x94, 0x3B, 0x71, 0x3E, 0x78, 0x12, 0x86, 0x46,
      0xEE, 0xC2, 0x6E, 0x38, 0x1F, 0xC7, 0x30, 0x08, 0xB2, 0xDC, 0xAE, 0x64, 0xBC,
      0xC2, 0x1E, 0xC0, 0x11, 0x1F, 0x73, 0x78, 0xA2, 0xAA, 0xF7, 0xAC, 0x72, 0x85,
      0x61, 0xE2, 0x73, 0xFC, 0x06, 0x14, 0x34, 0x3B, 0x1E, 0xA8, 0x1D, 0x99, 0xFC,
      0xAC, 0xE2, 0x28, 0x3D, 0xA5, 0x69, 0xA5, 0x71, 0xC8, 0x98, 0xC2, 0xF9, 0xB7,
      0xDE, 0x31, 0x80, 0x34, 0xFE, 0x5D, 0x41, 0xEC, 0x90, 0xF7, 0xD5, 0x62, 0x2D,
      0x2A, 0xC4, 0xF6, 0xF8, 0xAD, 0xAD, 0x64, 0xA5, 0x26, 0x4A, 0x46, 0xE4, 0x4D,
      0x2D, 0x42, 0x63, 0xE1, 0xF2, 0x3F, 0x05, 0x45, 0x45, 0x45, 0xA4, 0xAF, 0x2C,
      0x2C, 0x2C, 0x34,
    ]),
  ) catch {
    _ => abort("FC rANS")
  }
  assert_eq(fc.length(), 176220)
  let mut bs = 0
  let mut xs = 0
  let mut i = 0
  while i < fc.length() {
    let b = fc.unsafe_get(i).to_int() & 0xFF
    if b == 0x42 {
      bs = bs + 1
    } else if b == 0x58 {
      xs = xs + 1
    } else {
      abort("unexpected FC symbol")
    }
    i = i + 1
  }
  assert_eq(bs, 104950)
  assert_eq(xs, 71270)
  assert_eq(fc.unsafe_get(0).to_int() & 0xFF, 0x58)
}

///|
test "3c-2c: canonical huffman decode" {
  // symbols [0, 1] with lengths [1, 1]: codeword 0 -> 0, codeword 1 -> 1.
  // Core bitstream byte 0x40 = bits 0,1 (MSB first).
  let core = cram_test_bytes([0x40])
  let out = @src.cram_decode_int_encoding(
    3,
    cram_test_bytes([0x02, 0x00, 0x01, 0x02, 0x01, 0x01]),
    "BF",
    2,
    core,
    [],
  ) catch {
    _ => abort("huffman")
  }
  assert_eq(out.length(), 2)
  assert_eq(out[0], 0)
  assert_eq(out[1], 1)
}

///|
test "3c-2c: parse_cram_v3_records assembles real rANS AP positions" {
  let ch_payload = cram_test_bytes([
    0x12, 0x04, 0x52, 0x4E, 0x01, 0x41, 0x50, 0x01, 0x54, 0x44, 0x01, 0x00, 0x53,
    0x4D, 0x1B, 0x87, 0x4B, 0x93, 0x1B, 0x3A, 0x07, 0x42, 0x46, 0x03, 0x04, 0x01,
    0x00, 0x01, 0x00, 0x43, 0x46, 0x03, 0x04, 0x01, 0x03, 0x01, 0x00, 0x52, 0x4C,
    0x03, 0x04, 0x01, 0x64, 0x01, 0x00, 0x4D, 0x51, 0x03, 0x04, 0x01, 0x3C, 0x01,
    0x00, 0x41, 0x50, 0x01, 0x01, 0x11, 0x52, 0x47, 0x03, 0x08, 0x01, 0xFF, 0xFF,
    0xFF, 0xFF, 0x0F, 0x01, 0x00, 0x52, 0x49, 0x03, 0x04, 0x01, 0x00, 0x01, 0x00,
    0x01, 0x00,
  ])
  // The real AP rANS block (cid=17): 2000 ITF8 deltas, one 0 then 1999 ones.
  let ap_rans = cram_test_bytes([
    0x00, 0x18, 0x00, 0x00, 0x00, 0xd0, 0x07, 0x00, 0x00, 0x00, 0x02, 0x01, 0x00,
    0x8f, 0xfd, 0x00, 0x00, 0x00, 0xc4, 0x05, 0x79, 0xa3, 0xb8, 0x00, 0x79, 0xa3,
    0xb8, 0x00, 0x79, 0xa3, 0xb8, 0x00, 0xd9,
  ])
  let blocks = StringBuilder()
  let b1 = cram_test_block(
    blocks,
    0,
    1,
    0,
    ch_payload.length(),
    ch_payload.length(),
    ch_payload,
  )
  let sh_sb = StringBuilder()
  cram_test_u8(sh_sb, 0)
  cram_test_itf8(sh_sb, 1)
  cram_test_itf8(sh_sb, 2000)
  cram_test_itf8(sh_sb, 2000)
  cram_test_u8(sh_sb, 0)
  cram_test_u8(sh_sb, 0)
  cram_test_itf8(sh_sb, 1)
  cram_test_itf8(sh_sb, 0x11)
  cram_test_itf8(sh_sb, -1)
  for i = 0; i < 16; i = i + 1 {
    cram_test_u8(sh_sb, 0)
  }
  let sh_payload = sh_sb.to_string()
  let b2 = cram_test_block(
    blocks,
    0,
    2,
    0,
    sh_payload.length(),
    sh_payload.length(),
    sh_payload,
  )
  let b3 = cram_test_block(blocks, 4, 4, 0x11, ap_rans.length(), 2000, ap_rans)
  let sb = StringBuilder()
  sb.write_string("CRAM")
  cram_test_u8(sb, 3)
  cram_test_u8(sb, 0)
  for _ in 0..<20 {
    cram_test_u8(sb, 0)
  }
  cram_test_u32(sb, b1 + b2 + b3)
  cram_test_itf8(sb, 0)
  cram_test_itf8(sb, 1)
  cram_test_itf8(sb, 2000)
  cram_test_itf8(sb, 2000)
  cram_test_u8(sb, 0)
  cram_test_itf8(sb, 2000)
  cram_test_itf8(sb, 3)
  cram_test_itf8(sb, 1)
  cram_test_itf8(sb, b1)
  cram_test_u32(sb, 0)
  sb.write_string(blocks.to_string())
  let reference = StringBuilder()
  for i = 0; i < 2200; i = i + 1 {
    reference.write_char('A')
  }
  let recs = @src.parse_cram_v3_records(sb.to_string(), reference.to_string()) catch {
    _ => abort("records")
  }
  assert_eq(recs.length(), 2000)
  assert_eq(recs[0].seq.length(), 100)
  assert_eq(recs[0].seq.unsafe_get(0).to_int() & 0xFF, 65)
  assert_eq(recs[0].qual.length(), 100)
  assert_eq(recs[0].qual.unsafe_get(0).to_int() & 0xFF, 63)
  assert_eq(recs[0].pos, 1)
  assert_eq(recs[1].pos, 2)
  assert_eq(recs[999].pos, 1000)
  assert_eq(recs[1999].pos, 2000)
  assert_eq(recs[0].flag, 0)
  assert_eq(recs[0].len, 100)
  assert_eq(recs[0].mapq, 60)
  assert_eq(recs[1999].mapq, 60)
  assert_eq(recs[0].ri, 0)
  assert_eq(recs[0].name, "")
}

///|
test "3c-2d: SEQ/QUAL recovery against samtools golden" {
  // Real blocks extracted from a samtools 1.21 CRAM (10 reads, 100M, random
  // quality 63-72): AP (raw, 10B), FP (rANS, 136B/736), BS (rANS, 179B/736),
  // QS (gzip, 533B/1000). FC is a zero-bit HUFFMAN constant 'X'.
  let ap = @src.base64_decode("AAEBAQEBAQEBAQ==")
  let fp = @src.base64_decode(
    "AH8AAADgAgAAAYt6AgKDgIDkIQCN76Irg+8eAVsomQRFmI93mht/gP15Aq5WKr34tQfBhHXEsYqiueIlM3LMdBn7u6l6tf37Qm5kI/ZbPC682sDr/p1BGAekGd7H90CSgPH695TosGB2CQJ9l19m2Mbs8PFy967HEfo/oG58xDIylNtPVGqqcA==",
  )
  let bs = @src.base64_decode(
    "AKoAAADgAgAAAIU3AQGFnIUsABLWnAU+hUoFe9tAC73LPgOjW/ZKfugorH5oKYFSNbMPgjqYljF7+1SiI0SmYmmJSn58kzPBzShL1NWBKg0XvAj1mi1SVp57tELeZ6t987rKG8WYj/RK4SHXYo0MRwdGZ8XoNfszrd8ITrA4EE7dbGv27oEsQRxWTUU4j9gpdgwZem/UzznPmZrDnIzpXjb2kHT667yX+GPsQRDQ0rNF+5I=",
  )
  let qs = @src.base64_decode(
    "H4sIAAAAAAAC/wXBBwEAMAgDMAnAOOX6t7mEr09AawlxIbW7WTp79YptcOvZcvdWZuScpM/mfGp7nso0+9LGe3thurPvUT03XR61gte2PjU7sMjzln7sbgint+432bQ36UGm43vr6MbkvXjqQW5V4y0bJwk6zyzictkQUrcXZgOYN8w6VPVxP+PGtLzXoZ2DVN6nz0SpIUoEbamd4KXUiDAh3eBlD84qEplUfozxzMk3gJzGdTBVzmtREJzfHgfXSlwrWn0jXkD8XaJPlnVm3W6gS9q6mRUrgTDDwONsX7/0t+M6QWktfGrt8mRwBpyu6G2M9tpwsMzb6vIdGI+TgsOqS9O3jOsF5cEuX3FtXGs5C5EG84Z7s7mVmtQF8zI7d9sIKAErdtsa32vSVOPEk4q3bAvj0Xzji9nMKlBebSuJ9uiZkaykzBTLVMTkZNRdVqVtmQRHlI4mGVgjiGyVa5cz4ZGYPoqbrGcZEAqeW2tGCb2OAFLMzo63y0aE9DZ6ZToi6Zj0raATzqNPmZ7XZDDvRYIK+VrUKe2lSxXDGMAA5BtUbtpkw/ZGO15qXzyW5ZDr4Km1smZAT1e6r0vG8PiNvAkypMVA8pjVuwM+vslixREFk9tBpYw4zinxDMqOGOhmJQu7jcFGXsJBRNI2gZA8iF2aePZqGhaITo0ls2JPnevtogytmczXlPEBLaTXkugDAAA=",
  )
  let reference = "AAGCCCAATAAACCACTCTGACTGGCCGAATAGGGATATAGGCAACGACATGTGCGGCGACCCTTGCGACAGTGACGCTTTCGCCGTTGCCTAAACCTATTTGAAGGAGTCTAGCAGCCGCAGTAAGGCACAATACCTCGTCCGTGTTACCAGACCAAACAAGACGTCCTCTTCAATGTTTAAATGACCCTCTCGTCATA"
  let ch_payload = cram_test_bytes([
    0x12, 0x04, 0x52, 0x4E, 0x01, 0x41, 0x50, 0x01, 0x54, 0x44, 0x01, 0x00, 0x53,
    0x4D, 0x1B, 0x87, 0x4B, 0x93, 0x1B, 0x4A, 0x0B, 0x46, 0x4E, 0x01, 0x01, 0x1A,
    0x46, 0x50, 0x01, 0x01, 0x1C, 0x46, 0x43, 0x03, 0x04, 0x01, 0x58, 0x01, 0x00,
    0x42, 0x53, 0x01, 0x01, 0x1F, 0x51, 0x53, 0x01, 0x01, 0x0C, 0x41, 0x50, 0x01,
    0x01, 0x11, 0x42, 0x46, 0x03, 0x04, 0x01, 0x00, 0x01, 0x00, 0x43, 0x46, 0x03,
    0x04, 0x01, 0x03, 0x01, 0x00, 0x52, 0x4C, 0x03, 0x04, 0x01, 0x64, 0x01, 0x00,
    0x4D, 0x51, 0x03, 0x04, 0x01, 0x3C, 0x01, 0x00, 0x52, 0x49, 0x03, 0x04, 0x01,
    0x00, 0x01, 0x00, 0x01, 0x00,
  ])
  let blocks = StringBuilder()
  let b1 = cram_test_block(
    blocks,
    0,
    1,
    0,
    ch_payload.length(),
    ch_payload.length(),
    ch_payload,
  )
  let sh_sb = StringBuilder()
  cram_test_u8(sh_sb, 0)
  cram_test_itf8(sh_sb, 1)
  cram_test_itf8(sh_sb, 109)
  cram_test_itf8(sh_sb, 10)
  cram_test_u8(sh_sb, 0)
  cram_test_u8(sh_sb, 0)
  cram_test_itf8(sh_sb, 5)
  cram_test_itf8(sh_sb, 26)
  cram_test_itf8(sh_sb, 17)
  cram_test_itf8(sh_sb, 28)
  cram_test_itf8(sh_sb, 31)
  cram_test_itf8(sh_sb, 12)
  cram_test_itf8(sh_sb, -1)
  for i = 0; i < 16; i = i + 1 {
    cram_test_u8(sh_sb, 0)
  }
  let sh_payload = sh_sb.to_string()
  let b2 = cram_test_block(
    blocks,
    0,
    2,
    0,
    sh_payload.length(),
    sh_payload.length(),
    sh_payload,
  )
  let fn_payload = cram_test_bytes([
    0x4B, 0x4D, 0x48, 0x46, 0x49, 0x53, 0x4A, 0x44, 0x4A, 0x46,
  ])
  let b3 = cram_test_block(
    blocks,
    0,
    4,
    26,
    fn_payload.length(),
    10,
    fn_payload,
  )
  let b4 = cram_test_block(blocks, 0, 4, 0x11, ap.length(), 10, ap)
  let b5 = cram_test_block(blocks, 4, 4, 0x1C, fp.length(), 736, fp)
  let b6 = cram_test_block(blocks, 4, 4, 0x1F, bs.length(), 736, bs)
  let b7 = cram_test_block(blocks, 1, 4, 0x0C, qs.length(), 1000, qs)
  let sb = StringBuilder()
  sb.write_string("CRAM")
  cram_test_u8(sb, 3)
  cram_test_u8(sb, 0)
  for _ in 0..<20 {
    cram_test_u8(sb, 0)
  }
  cram_test_u32(sb, b1 + b2 + b3 + b4 + b5 + b6 + b7)
  cram_test_itf8(sb, 0)
  cram_test_itf8(sb, 1)
  cram_test_itf8(sb, 109)
  cram_test_itf8(sb, 10)
  cram_test_u8(sb, 0)
  cram_test_itf8(sb, 1000)
  cram_test_itf8(sb, 7)
  cram_test_itf8(sb, 1)
  cram_test_itf8(sb, b1)
  cram_test_u32(sb, 0)
  sb.write_string(blocks.to_string())
  let recs = @src.parse_cram_v3_records(sb.to_string(), reference) catch {
    @src.CramError(msg) => {
      println("RECORDS_ERR=" + msg)
      let z : Array[@src.CramV3Record] = []
      z
    }
  }
  assert_eq(recs.length(), 10)
  assert_eq(recs[0].pos, 1)
  assert_eq(recs[9].pos, 10)
  assert_eq(recs[0].len, 100)
  assert_eq(recs[0].mapq, 60)
  let r1seq = "AAACCTTTCTACTATGTGTTCCGCAAGAATCAACAACTACAATGGCGCGTCGTGAATAACGCGACGGCTGAGACGAACGGCGCGTGAATGAAGCGCTTAA"
  let r1qual = "1>;>280=598262045>><=0>53:3:15<8>=69;2>>3=2<<2>602;>5<>6<:=;<342<;16=0=733=>754=<=330:3654=1<45:86:="
  assert_eq(recs[0].seq, r1seq)
  assert_eq(recs[0].qual, r1qual)
}

///|
test "3c-2d: samtools consensus majority parity" {
  let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:40\n" +
    "r1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTTACGTA\tIIIIIIIIII\n" +
    "r2\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTTACGTA\tIIIIIIIIII\n" +
    "r3\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTTACGTA\tIIIIIIIIII\n" +
    "r4\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTTACGTA\tIIIIIIIIII\n"
  let out = @src.samtools_run(["consensus"], sam) catch {
    _ => abort("consensus")
  }
  assert_eq(out, ">chr1\nACGTTACGTA\n")
}

///|
test "3c-2e: B base feature with interleaved QS qualities" {
  // Synthetic container: 5 reads of 10bp, each with two features — one 'B'
  // base feature at read position 1 and one 'X' substitution at position 4.
  // QS stream = 5 feature quality bytes first, then 5x10 main qualities
  // (spec DecodeMappedRead order). BB is BYTE_ARRAY_LEN with per-record
  // elements; FC is BYTE_ARRAY_STOP; BS is EXTERNAL (code 0 -> row A 'C').
  let reference = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"
  let ch_payload = cram_test_bytes([
    0x12, 0x04, 0x52, 0x4E, 0x01, 0x41, 0x50, 0x01, 0x54, 0x44, 0x01, 0x00, 0x53,
    0x4D, 0x1B, 0x87, 0x4B, 0x93, 0x1B, 0x52, 0x0C, 0x46, 0x4E, 0x01, 0x01, 0x1A,
    0x46, 0x50, 0x01, 0x01, 0x1C, 0x46, 0x43, 0x05, 0x02, 0x00, 0x0B, 0x42, 0x53,
    0x01, 0x01, 0x1F, 0x42, 0x42, 0x04, 0x06, 0x01, 0x01, 0x2A, 0x01, 0x01, 0x25,
    0x51, 0x53, 0x01, 0x01, 0x0C, 0x41, 0x50, 0x01, 0x01, 0x11, 0x42, 0x46, 0x03,
    0x04, 0x01, 0x00, 0x01, 0x00, 0x43, 0x46, 0x03, 0x04, 0x01, 0x03, 0x01, 0x00,
    0x52, 0x4C, 0x03, 0x04, 0x01, 0x0A, 0x01, 0x00, 0x4D, 0x51, 0x03, 0x04, 0x01,
    0x3C, 0x01, 0x00, 0x52, 0x49, 0x03, 0x04, 0x01, 0x00, 0x01, 0x00, 0x01, 0x00,
  ])
  let blocks = StringBuilder()
  let b1 = cram_test_block(
    blocks,
    0,
    1,
    0,
    ch_payload.length(),
    ch_payload.length(),
    ch_payload,
  )
  let sh_sb = StringBuilder()
  cram_test_u8(sh_sb, 0)
  cram_test_itf8(sh_sb, 1)
  cram_test_itf8(sh_sb, 14)
  cram_test_itf8(sh_sb, 5)
  cram_test_u8(sh_sb, 0)
  cram_test_u8(sh_sb, 0)
  cram_test_itf8(sh_sb, 8)
  cram_test_itf8(sh_sb, 26)
  cram_test_itf8(sh_sb, 28)
  cram_test_itf8(sh_sb, 11)
  cram_test_itf8(sh_sb, 31)
  cram_test_itf8(sh_sb, 42)
  cram_test_itf8(sh_sb, 37)
  cram_test_itf8(sh_sb, 12)
  cram_test_itf8(sh_sb, 17)
  cram_test_itf8(sh_sb, -1)
  for i = 0; i < 16; i = i + 1 {
    cram_test_u8(sh_sb, 0)
  }
  let sh_payload = sh_sb.to_string()
  let b2 = cram_test_block(
    blocks,
    0,
    2,
    0,
    sh_payload.length(),
    sh_payload.length(),
    sh_payload,
  )
  let fn_payload = cram_test_bytes([0x02, 0x02, 0x02, 0x02, 0x02])
  let b3 = cram_test_block(blocks, 0, 4, 26, fn_payload.length(), 5, fn_payload)
  let fp_payload = cram_test_bytes([
    0x01, 0x03, 0x01, 0x03, 0x01, 0x03, 0x01, 0x03, 0x01, 0x03,
  ])
  let b4 = cram_test_block(
    blocks,
    0,
    4,
    28,
    fp_payload.length(),
    10,
    fp_payload,
  )
  let fc_payload = cram_test_bytes([
    0x42, 0x58, 0x42, 0x58, 0x42, 0x58, 0x42, 0x58, 0x42, 0x58, 0x00,
  ])
  let b5 = cram_test_block(
    blocks,
    0,
    4,
    11,
    fc_payload.length(),
    10,
    fc_payload,
  )
  let bs_payload = cram_test_bytes([0x00, 0x00, 0x00, 0x00, 0x00])
  let b6 = cram_test_block(blocks, 0, 4, 31, bs_payload.length(), 5, bs_payload)
  let bb_len = cram_test_bytes([0x01, 0x01, 0x01, 0x01, 0x01])
  let bb_val = cram_test_bytes([0x47, 0x47, 0x47, 0x47, 0x47])
  let b7 = cram_test_block(blocks, 0, 4, 42, bb_len.length(), 5, bb_len)
  let b8 = cram_test_block(blocks, 0, 4, 37, bb_val.length(), 5, bb_val)
  let qs_payload = cram_test_bytes([
    49, 50, 51, 52, 53, 65, 65, 65, 65, 65, 66, 66, 66, 66, 66, 67, 67, 67, 67, 67,
    68, 68, 68, 68, 68, 69, 69, 69, 69, 69, 70, 70, 70, 70, 70, 71, 71, 71, 71, 71,
    72, 72, 72, 72, 72, 73, 73, 73, 73, 73, 74, 74, 74, 74, 74,
  ])
  let b9 = cram_test_block(
    blocks,
    0,
    4,
    12,
    qs_payload.length(),
    55,
    qs_payload,
  )
  let ap_payload = cram_test_bytes([0x00, 0x00, 0x00, 0x00, 0x00])
  let b10 = cram_test_block(
    blocks,
    0,
    4,
    17,
    ap_payload.length(),
    5,
    ap_payload,
  )
  let sb = StringBuilder()
  sb.write_string("CRAM")
  cram_test_u8(sb, 3)
  cram_test_u8(sb, 0)
  for _ in 0..<20 {
    cram_test_u8(sb, 0)
  }
  cram_test_u32(sb, b1 + b2 + b3 + b4 + b5 + b6 + b7 + b8 + b9 + b10)
  cram_test_itf8(sb, 0)
  cram_test_itf8(sb, 1)
  cram_test_itf8(sb, 14)
  cram_test_itf8(sb, 5)
  cram_test_u8(sb, 0)
  cram_test_itf8(sb, 55)
  cram_test_itf8(sb, 10)
  cram_test_itf8(sb, 1)
  cram_test_itf8(sb, b1)
  cram_test_u32(sb, 0)
  sb.write_string(blocks.to_string())
  let recs = @src.parse_cram_v3_records(sb.to_string(), reference) catch {
    @src.CramError(msg) => {
      println("RECORDS_ERR=" + msg)
      let z : Array[@src.CramV3Record] = []
      z
    }
  }
  assert_eq(recs.length(), 5)
  assert_eq(recs[0].pos, 1)
  assert_eq(recs[4].pos, 1)
  // B base feature: explicit base 'G' (0x47) at read position 1.
  assert_eq(recs[0].seq.unsafe_get(0).to_int() & 0xFF, 71)
  // X substitution: ref 'A' bs 0 -> 'C' (row A "CGTN") at read position 4.
  assert_eq(recs[0].seq.unsafe_get(3).to_int() & 0xFF, 67)
  // B feature quality (49) overrides the main quality at that position.
  assert_eq(recs[0].qual.unsafe_get(0).to_int() & 0xFF, 82)
  // Main quality for read 0 starts after all 5 feature quality bytes (65+33).
  assert_eq(recs[0].qual.unsafe_get(1).to_int() & 0xFF, 98)
  assert_eq(recs[4].qual.unsafe_get(9).to_int() & 0xFF, 107)
}

///|
test "3c-2f: 'I'/'D' features rebuild CIGAR against samtools golden" {
  // Real blocks extracted from a samtools 1.21 CRAM (5 reads, CIGAR
  // 10M2I20M5D60M, ~50% substitutions): CH (raw 186B), SH (raw 36B),
  // RN (raw, 5 names), QS (gzip 263B/460), IN (raw, 5 elements), AP (raw,
  // 5 deltas), FN (raw, 5 counts), FC (gzip 40B/355), FP (rANS 84B/355),
  // BS (rANS 101B/345). The BB blocks (cid 42/37) referenced by the
  // encoding map are absent because the reads contain no 'B' features.
  let ch_payload = @src.base64_decode(
    "EgRSTgFBUAFURAEAU00bh0uTG4CjFkJGAwQBAAEAQ0YDBAEDAQBSTAMEAVwBAEFQAQERUkcDCAH/////DwEATUYDBAEAAQBOUwMIAf////8PAQBOUAMEAQABAFRTAwQBAAEAVEwDBAEAAQBGTgEBGkZDAQEbRlABARxCUwEBH0lOBQIADURMAwQBBQEAQkIEBgEBKgEBJU1RAwQBPAEAUk4FAgALUVMBAQxSSQMEAQABAFNDBQIADgEA",
  )
  let sh_payload = @src.base64_decode(
    "AAFjBQAJCAsMDREaGxwf/////w9di0FZsEXkgVV6tCd9xUUt",
  )
  let rn = @src.base64_decode("cjEAcjIAcjMAcjQAcjUA")
  let qs = @src.base64_decode(
    "H4sIAAAAAAAC/wXBBwEAMAgDMAlQ/hn+bS5pyr6N15ht2qGd8XZZB58uPzuVrjhJbWf0EmcR1Dm0IP0SG8tjNSk77j5OIlTiQvUeMW+omKlELgybZnVHcLivg7aS3+5ljWN3pPIBzo2kMekVp6Z7XTvxIi+CqbX7wDrBp9G5aHrhOc0nwfcCF2ephgqPjO67zDy4l940Kkz0AlFpV0O8relSckA5r3mHpN8g+2kZlxW10hEqRAY8OG6aVntuKlcEeez2pLMxQgVBkqJ9+3pOUoutEFVuW+SlRJn+fIl0WNVW31MDcSbzGwPZmcKTMZdq3lV2N50dvLSo5Fetdjof+Eya/MwBAAA=",
  )
  let ins = @src.base64_decode("Q0EAQUEAR0cAVFQAQ0cA")
  let ap = @src.base64_decode("AAEBAQE=")
  let fnb = @src.base64_decode("S0hCQkw=")
  let fc = @src.base64_decode(
    "H4sIAAAAAAAC/4uIgADPCHTgEkEu8KSFMXTWT8VgAQBoJ+GyYwEAAA==",
  )
  let fp = @src.base64_decode(
    "AEsAAABjAQAAACIBBIw4gtaAli4LADEBbQSyLMIDszqqBA4aCQN7FtiAxRIP4nIt+jErLholVKmsorDoKuMKYmRML03c3BrpA3YIdPQNmDZQLI4u",
  )
  let bs = @src.base64_decode(
    "AFwAAABZAQAAAITHAQGFVYXjABCC3gHAM2d6THNrRMj+kQAzaUl/cETdGYCBNUVQuWs9xlnKQhLkQ5mHLAqh52B4BOksozgEEvMaqO+M7qpp3XTtn2K0mWMS9Oxo83YXT4F+vIg=",
  )
  let blocks = StringBuilder()
  let b1 = cram_test_block(
    blocks,
    0,
    1,
    0,
    ch_payload.length(),
    186,
    ch_payload,
  )
  let b2 = cram_test_block(blocks, 0, 2, 0, sh_payload.length(), 36, sh_payload)
  let b3 = cram_test_block(blocks, 0, 4, 11, rn.length(), 15, rn)
  let b4 = cram_test_block(blocks, 1, 4, 12, qs.length(), 460, qs)
  let b5 = cram_test_block(blocks, 0, 4, 13, ins.length(), 15, ins)
  let b6 = cram_test_block(blocks, 0, 4, 17, ap.length(), 5, ap)
  let b7 = cram_test_block(blocks, 0, 4, 26, fnb.length(), 5, fnb)
  let b8 = cram_test_block(blocks, 1, 4, 27, fc.length(), 355, fc)
  let b9 = cram_test_block(blocks, 4, 4, 28, fp.length(), 355, fp)
  let b10 = cram_test_block(blocks, 4, 4, 31, bs.length(), 345, bs)
  let sb = StringBuilder()
  sb.write_string("CRAM")
  cram_test_u8(sb, 3)
  cram_test_u8(sb, 0)
  for _ in 0..<20 {
    cram_test_u8(sb, 0)
  }
  cram_test_u32(sb, b1 + b2 + b3 + b4 + b5 + b6 + b7 + b8 + b9 + b10)
  cram_test_itf8(sb, 0)
  cram_test_itf8(sb, 1)
  cram_test_itf8(sb, 99)
  cram_test_itf8(sb, 5)
  cram_test_u8(sb, 0)
  cram_test_itf8(sb, 460)
  cram_test_itf8(sb, 10)
  cram_test_itf8(sb, 1)
  cram_test_itf8(sb, b1)
  cram_test_u32(sb, 0)
  sb.write_string(blocks.to_string())
  let reference = "GGCCCAGTCCAGATCCTCGGAAGTCCCAACTAACGAATAAGTAGATCCTTCTAAATAGTAGTATACGAATGTAATCAACATATTACCGCACCCAACTTTGATTGGGTCATAAACAAACATCATGTTTCTGGAGGCGGTTTGTGAGACCGACAAACGCGATAGAGTAATCTTATAAATCAGGCAAATACTCGGTCCTTTCTACGGGTCGCGGCCGCGTGGTCATAGGCAGTTTTATGTTTCTTTGAGGTTAATGGGAGGCATCCATGGGAGCCGTATATCCATATAAAAGTTGTACGCACC"
  let recs = @src.parse_cram_v3_records(sb.to_string(), reference) catch {
    @src.CramError(msg) => {
      println("RECORDS_ERR=" + msg)
      let z : Array[@src.CramV3Record] = []
      z
    }
  }
  assert_eq(recs.length(), 5)
  // Golden values from `samtools view` of the original CRAM (samtools 1.21).
  let g_name : Array[String] = ["r1", "r2", "r3", "r4", "r5"]
  let g_pos : Array[Int32] = [1, 2, 3, 4, 5]
  let g_cigar : Array[String] = [
    "10M2I20M5D60M", "10M2I20M5D60M", "10M2I20M5D60M", "10M2I20M5D60M", "10M2I20M5D60M",
  ]
  let g_seq : Array[String] = [
    "CGGGAACGTTCATTTTTAGCATCGGGGTGGCAAACATACTCTCGGCAGTTCTTTCCAAACAGTGTAGTATACGTCACGGAGGACGGTCTGGC",
    "TAACGCCGTCAAAATGTGCCTATTTTGGAACGAAGGATTCTGAAGTGGGAGGGACATTAGTATGCCCATTATTGGAAACTGACTGTGTATTT",
    "GCTGAAACTAGGATACCAATGAGGTTGGATTACAGAAAGTTATCCGTTGAACCCCTCACGCCGGATATGGCACAGTCGAGGAAAACGAATCT",
    "TATCACCAGCTTTGCGCTTTAGATGGGCTTAACTCATACCAGTCATATACGGAGGTCGGATTAGTAGGAGACAACATTGTTTAGTGCGCGCA",
    "GATGAAGTAGCGTGTTAAATATAAACTACCTACAGCGTTTAAACAGGACAACACTGGTGAAAACACTGGGTTTGTAGTAACTGGAGGGGTCT",
  ]
  let g_qual : Array[String] = [
    ":08:><7=:2;<:0<;0<;;6:63<621>4<1=5>43:97>384:612:<01890246174923:=82<7<1;59;83<;666;60330936",
    "309==011<743554378<252<8559>>026266<620<981=<<>89;62<<;398=2261:280;53:<360:0>=:9<;7=78>7710",
    ":4::>214;71>47:8<2:0=768;:1>371>=72>7>58452976787::>>888>26694>;:297534>727985>9;01<:486393>",
    "22961<56:7386>;28:=49519590:40>029733;21;2>1:0;:45=6543>9023=165=3:8:2;3092328042:6<:>:;>384",
    "9159279965<9069400886=6<004;1445<4==452018811=;5205>5426812;>8456:995>>;:8:71<0<2981=9:45>4;",
  ]
  for r = 0; r < 5; r = r + 1 {
    assert_eq(recs[r].name, g_name[r])
    assert_eq(recs[r].pos, g_pos[r])
    assert_eq(recs[r].len, 92)
    assert_eq(recs[r].mapq, 60)
    assert_eq(recs[r].flag, 0)
    assert_eq(recs[r].cigar, g_cigar[r])
    assert_eq(recs[r].seq, g_seq[r])
    assert_eq(recs[r].qual, g_qual[r])
  }
}
