// ============================================================================
// bam_stream — record-by-record BAM reader for large BGZF files.
//
// `BamRecordReader` parses the header once and then yields one record at a
// time, so callers do not need to materialize every record in memory.
// ============================================================================

///|
pub struct BamRecordReader {
  reader : BgzfReader
  header : BamHeader
}

///|
/// Open a streaming reader over BGZF BAM bytes.
pub fn BamRecordReader::open(
  bgzf_data : String,
) -> BamRecordReader raise BamIndexedError {
  let (reader, header) = bam_indexed_read_header(bgzf_data)
  BamRecordReader::{ reader, header, }
}

///|
/// Header parsed at open time.
pub fn BamRecordReader::header(self : BamRecordReader) -> BamHeader {
  self.header
}

///|
/// Current virtual offset (for index builders).
pub fn BamRecordReader::tell(self : BamRecordReader) -> Int64 {
  self.reader.tell()
}

///|
/// Return the next record, or `None` at EOF.
pub fn BamRecordReader::next(
  self : BamRecordReader,
) -> BamRecord? raise BamIndexedError {
  let bs_bytes = self.reader.read(size=4) catch {
    _ => raise BamIndexedError("Cannot read BAM record size")
  }
  if bs_bytes.length() < 4 {
    return None
  }
  let block_size = bam_indexed_i32(bs_bytes)
  if block_size < 0 {
    return None
  }
  let body = self.reader.read(size=block_size) catch {
    _ => raise BamIndexedError("Cannot read BAM record body")
  }
  if body.length() < block_size {
    return None
  }
  let record_data = bs_bytes + body
  let parsed = parse_bam_record(record_data, 4, record_data.length()) catch {
    _ => raise BamIndexedError("Invalid BAM record")
  }
  Some(parsed.0)
}
