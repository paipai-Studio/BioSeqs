///|
/// Test BGZF decompression functionality.

///|
/// Test bgzf_decompress with empty data.
test "bgzf_decompress_empty" {
  let result = @src.bgzf_decompress("")
  assert_eq(result, "")
}

///|
/// Test is_bgzf function.
test "bgzf_is_bgzf" {
  let bgzf_magic = "\u{1f}\u{8b}\u{08}\u{04}"
  assert_true(@src.is_bgzf(bgzf_magic))

  let not_bgzf = "BAM\u{01}"
  assert_true(!@src.is_bgzf(not_bgzf))
}

///|
/// The 51-byte stored block + 28-byte EOF block produced by the Biopython
/// reference implementation for the 20-byte payload "Hello BGZF\nLine two\n".
fn bgzf_reference_block() -> String {
  // 51-byte data block (stored DEFLATE)
  "\u{1f}\u{8b}\u{08}\u{04}\u{00}\u{00}\u{00}\u{00}\u{00}\u{ff}\u{06}\u{00}\u{42}\u{43}\u{02}\u{00}\u{32}\u{00}\u{01}\u{14}\u{00}\u{eb}\u{ff}\u{48}\u{65}\u{6c}\u{6c}\u{6f}\u{20}\u{42}\u{47}\u{5a}\u{46}\u{0a}\u{4c}\u{69}\u{6e}\u{65}\u{20}\u{74}\u{77}\u{6f}\u{0a}\u{90}\u{ef}\u{cb}\u{4d}\u{14}\u{00}\u{00}\u{00}" +
  // 28-byte canonical EOF block
  "\u{1f}\u{8b}\u{08}\u{04}\u{00}\u{00}\u{00}\u{00}\u{00}\u{ff}\u{06}\u{00}\u{42}\u{43}\u{02}\u{00}\u{1b}\u{00}\u{03}\u{00}\u{00}\u{00}\u{00}\u{00}\u{00}\u{00}\u{00}\u{00}"
}

///|
/// Our stored-block writer must produce byte-identical output to the
/// Biopython reference for the same payload.
test "bgzf_compress_matches_reference_bytes" {
  let compressed = @src.bgzf_compress("Hello BGZF\nLine two\n") catch {
    _ => ""
  }
  assert_eq(compressed, bgzf_reference_block())
  assert_eq(compressed.length(), 79)
}

///|
/// Decompress the reference block back to the original payload.
test "bgzf_decompress_reference_block" {
  let result = @src.bgzf_decompress(bgzf_reference_block()) catch { _ => "" }
  assert_eq(result, "Hello BGZF\nLine two\n")
}

///|
/// Compress then decompress round-trips arbitrary text.
test "bgzf_compress_decompress_roundtrip" {
  let text = ">seq1 desc\nACGTACGTACGT\n>seq2\nNNNNACGT\n"
  let compressed = @src.bgzf_compress(text) catch { _ => "" }
  assert_true(@src.is_bgzf(compressed))
  let restored = @src.bgzf_decompress(compressed) catch { _ => "" }
  assert_eq(restored, text)
}

///|
/// Data larger than one block (max payload 65505 bytes) is split into
/// multiple blocks and round-trips losslessly.
test "bgzf_compress_large_multiblock" {
  let size = 140000
  let big = String::make(size, 'A')
  let compressed = @src.bgzf_compress(big) catch { _ => "" }
  let blocks = @src.bgzf_blocks(compressed) catch { _ => [] }
  // 65505 + 65505 + 8990 = 140000, then the 28-byte EOF block.
  assert_eq(blocks.length(), 4)
  assert_eq(blocks[0].data_length, 65505)
  // Fixed-Huffman compression makes the on-disk block smaller than 64 KiB.
  assert_true(blocks[0].block_length < 65536)
  assert_true(compressed.length() < big.length() / 10)
  assert_eq(blocks[1].data_length, 65505)
  assert_eq(blocks[2].data_length, 8990)
  assert_eq(blocks[3].data_length, 0)
  let restored = @src.bgzf_decompress(compressed) catch { _ => "" }
  assert_eq(restored.length(), size)
  assert_eq(restored, big)
}

///|
/// bgzf_blocks reports the metadata of the reference stream correctly.
test "bgzf_blocks_reference" {
  let blocks = @src.bgzf_blocks(bgzf_reference_block()) catch { _ => [] }
  assert_eq(blocks.length(), 2)
  assert_eq(blocks[0].start_offset, 0)
  assert_eq(blocks[0].block_length, 51)
  assert_eq(blocks[0].data_offset, 0)
  assert_eq(blocks[0].data_length, 20)
  assert_eq(blocks[1].start_offset, 51)
  assert_eq(blocks[1].block_length, 28)
  assert_eq(blocks[1].data_offset, 20)
  assert_eq(blocks[1].data_length, 0)
}

///|
/// Virtual offsets pack/unpack as (block offset << 16 | within-block offset).
test "bgzf_virtual_offset" {
  let voff = @src.bgzf_make_virtual_offset(51, 12)
  assert_eq(voff, (51L << 16) | 12L)
  let (coff, uoff) = @src.bgzf_split_virtual_offset(voff)
  assert_eq(coff, 51)
  assert_eq(uoff, 12)
  // Offset 0 within block 0 is just the within-block offset.
  let (c0, u0) = @src.bgzf_split_virtual_offset(
    @src.bgzf_make_virtual_offset(0, 5),
  )
  assert_eq(c0, 0)
  assert_eq(u0, 5)
}

///|
/// BgzfReader read(size), readline, tell and seek over a single block.
test "bgzf_reader_read_readline_seek" {
  try {
    let reader = @src.BgzfReader::new(bgzf_reference_block())
    // read(size)
    let head = reader.read(size=6)
    assert_eq(head, "Hello ")
    let (c1, u1) = @src.bgzf_split_virtual_offset(reader.tell())
    assert_eq(c1, 0)
    assert_eq(u1, 6)
    // Seek back to the position and read the rest.
    reader.seek(@src.bgzf_make_virtual_offset(0, 6))
    let rest = reader.read()
    assert_eq(rest, "BGZF\nLine two\n")

    // Fresh reader for line reading.
    let lines = @src.BgzfReader::new(bgzf_reference_block())
    assert_eq(lines.readline(), "Hello BGZF\n")
    assert_eq(lines.readline(), "Line two\n")
    assert_eq(lines.readline(), "")
  } catch {
    @src.BgzfError(_) => assert_true(false)
    _ => assert_true(false)
  }
}

///|
/// BgzfReader reads across block boundaries and seeks into later blocks.
test "bgzf_reader_multiblock" {
  let size = 140000
  let big = String::make(size, 'A')
  try {
    let compressed = @src.bgzf_compress(big)
    let blocks = @src.bgzf_blocks(compressed)

    // Reading across the first block boundary.
    let reader = @src.BgzfReader::new(compressed)
    let part = reader.read(size=70000)
    assert_eq(part.length(), 70000)
    let (coff, uoff) = @src.bgzf_split_virtual_offset(reader.tell())
    assert_eq(coff, blocks[1].start_offset)
    assert_eq(uoff, 70000 - 65505)
    assert_eq(reader.read().length(), size - 70000)

    // Seek into the second block and read 10 bytes.
    let reader2 = @src.BgzfReader::new(compressed)
    reader2.seek(@src.bgzf_make_virtual_offset(blocks[1].start_offset, 100))
    let chunk = reader2.read(size=10)
    assert_eq(chunk.length(), 10)
    assert_eq(chunk, "AAAAAAAAAA")

    // Seek into the final (short) block.
    let reader3 = @src.BgzfReader::new(compressed)
    reader3.seek(@src.bgzf_make_virtual_offset(blocks[2].start_offset, 5))
    assert_eq(reader3.read().length(), 8990 - 5)
  } catch {
    @src.BgzfError(_) => assert_true(false)
    _ => assert_true(false)
  }
}

///|
/// Seeking to an unknown compressed offset raises.
test "bgzf_reader_seek_bad_offset" {
  let raised = try {
    let reader = @src.BgzfReader::new(bgzf_reference_block())
    reader.seek(@src.bgzf_make_virtual_offset(999999, 0))
    false
  } catch {
    _ => true
  }
  assert_true(raised)
}

///|
/// Writing to a closed writer raises.
test "bgzf_writer_write_after_close" {
  let raised = try {
    let writer = @src.BgzfWriter::new()
    writer.write("x")
    writer.close()
    writer.write("y")
    false
  } catch {
    _ => true
  }
  assert_true(raised)
}

///|
/// tell() on a writer reflects buffered bytes before flushing.
test "bgzf_writer_tell" {
  try {
    let writer = @src.BgzfWriter::new()
    writer.write("abc")
    let (coff, uoff) = @src.bgzf_split_virtual_offset(writer.tell())
    assert_eq(coff, 0)
    assert_eq(uoff, 3)
    writer.close()
    // After close everything is flushed to blocks: the virtual offset is
    // the end of the compressed file (31 overhead + 3 payload = 34 byte
    // block, then the 28 byte EOF marker = 62 bytes total).
    let (c2, u2) = @src.bgzf_split_virtual_offset(writer.tell())
    assert_eq(c2, 62)
    assert_eq(u2, 0)
  } catch {
    @src.BgzfError(_) => assert_true(false)
    _ => assert_true(false)
  }
}

///|
/// Dynamic-Huffman blocks round-trip and beat fixed Huffman on repetitive data.
test "bgzf_dynamic_huffman_roundtrip_and_ratio" {
  let unit = "ACGTACGTACGTACGTACGTACGTACGTACGT\n"
  let text = unit.repeat(2000)
  let compressed = @src.bgzf_compress(text) catch { _ => "" }
  let restored = @src.bgzf_decompress(compressed) catch { _ => "" }
  assert_eq(restored, text)
  assert_true(compressed.length() < text.length() / 20)
  let blocks = @src.bgzf_blocks(compressed) catch { _ => [] }
  assert_true(blocks.length() > 0)
  // First DEFLATE payload byte follows the 18-byte BGZF header:
  // BFINAL=1 in bit 0, BTYPE=10 in bits 1-2.
  let first = compressed.unsafe_get(18).to_int() & 0xFF
  assert_eq((first >> 1) & 0x03, 2)
}

///|
/// A concatenation of two BGZF streams is scanned as one block table.
test "bgzf_blocks_multi_stream" {
  let part1 = ">chr1\nACGTACGT\nACGTACGT\n"
  let part2 = ">chr2\nTTTTAAAA\n"
  let s1 = @src.bgzf_compress(part1) catch { _ => "" }
  let s2 = @src.bgzf_compress(part2) catch { _ => "" }
  let multi = s1 + s2
  let blocks = @src.bgzf_blocks(multi) catch { _ => [] }
  assert_eq(blocks.length(), 4)
  assert_eq(blocks[0].data_length, part1.length())
  assert_eq(blocks[1].data_length, 0)
  assert_eq(blocks[2].start_offset, s1.length())
  assert_eq(blocks[2].data_offset, part1.length())
  assert_eq(blocks[2].data_length, part2.length())
  assert_eq(blocks[3].data_length, 0)
}

///|
/// BgzfReader reads across the empty EOF block into the next stream.
test "bgzf_reader_multi_stream_read" {
  let part1 = ">chr1\nACGTACGT\n"
  let part2 = ">chr2\nTTTTAAAA\n"
  let s1 = @src.bgzf_compress(part1) catch { _ => "" }
  let s2 = @src.bgzf_compress(part2) catch { _ => "" }
  try {
    let reader = @src.BgzfReader::new(s1 + s2)
    let all = reader.read()
    assert_eq(all, part1 + part2)
    let again = @src.BgzfReader::new(s1 + s2)
    let line1 = again.readline()
    let line2 = again.readline()
    let line3 = again.readline()
    let line4 = again.readline()
    assert_eq(line1, ">chr1\n")
    assert_eq(line2, "ACGTACGT\n")
    assert_eq(line3, ">chr2\n")
    assert_eq(line4, "TTTTAAAA\n")
  } catch {
    _ => assert_true(false)
  }
}
