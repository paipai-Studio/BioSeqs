// ============================================================================
// bam_indexed — BAM random access through a real BAI index.
//
// `BamIndexedFile::open` reads only the BAM header from the BGZF stream (not
// the records). `fetch` converts BAI chunks into BGZF virtual offsets and
// seeks directly to them, so a region query does not scan the whole file.
//
// `build_bai_from_bgzf` walks the stream once and emits a BAI with real
// virtual offsets, suitable for `serialize_bai` and later random access.
// ============================================================================

///|
pub suberror BamIndexedError {
  BamIndexedError(String)
}

///|
/// An indexed BAM reader over an in-memory BGZF stream.
pub struct BamIndexedFile {
  header : BamHeader
  data : String
  index : BaiIndex
}

///|
fn bam_indexed_i32(s : String) -> Int32 {
  if s.length() < 4 {
    return 0
  }
  let b0 = s.unsafe_get(0).to_int() & 0xFF
  let b1 = s.unsafe_get(1).to_int() & 0xFF
  let b2 = s.unsafe_get(2).to_int() & 0xFF
  let b3 = s.unsafe_get(3).to_int() & 0xFF
  b0 | (b1 << 8) | (b2 << 16) | (b3 << 24)
}

///|
fn bam_indexed_read_header(
  data : String,
) -> (BgzfReader, BamHeader) raise BamIndexedError {
  let reader = BgzfReader::new(data) catch {
    _ => raise BamIndexedError("Cannot open BGZF stream")
  }
  let magic = reader.read(size=4) catch {
    _ => raise BamIndexedError("Cannot read BAM magic")
  }
  if magic.length() < 4 ||
    magic.unsafe_get(0).to_int() != 0x42 ||
    magic.unsafe_get(1).to_int() != 0x41 ||
    magic.unsafe_get(2).to_int() != 0x4D ||
    magic.unsafe_get(3).to_int() != 0x01 {
    raise BamIndexedError("Not a BAM stream")
  }
  let l_text_bytes = reader.read(size=4) catch {
    _ => raise BamIndexedError("Cannot read BAM header length")
  }
  let l_text = bam_indexed_i32(l_text_bytes)
  if l_text < 0 {
    raise BamIndexedError("Invalid BAM header length")
  }
  let text = reader.read(size=l_text) catch {
    _ => raise BamIndexedError("Cannot read BAM header text")
  }
  let n_ref_bytes = reader.read(size=4) catch {
    _ => raise BamIndexedError("Cannot read BAM reference count")
  }
  let n_ref = bam_indexed_i32(n_ref_bytes)
  if n_ref < 0 {
    raise BamIndexedError("Invalid BAM reference count")
  }
  let refs : FixedArray[BamReference] = FixedArray::make(n_ref, BamReference::{
    name: "",
    length: 0,
  })
  for i = 0; i < n_ref; i = i + 1 {
    let ln_bytes = reader.read(size=4) catch {
      _ => raise BamIndexedError("Cannot read reference name length")
    }
    let l_name = bam_indexed_i32(ln_bytes)
    if l_name < 1 {
      raise BamIndexedError("Invalid reference name length")
    }
    let name = reader.read(size=l_name - 1) catch {
      _ => raise BamIndexedError("Cannot read reference name")
    }
    let _nul = reader.read(size=1) catch {
      _ => raise BamIndexedError("Cannot read reference name terminator")
    }
    let lr_bytes = reader.read(size=4) catch {
      _ => raise BamIndexedError("Cannot read reference length")
    }
    refs[i] = BamReference::{ name, length: bam_indexed_i32(lr_bytes), }
  }
  (reader, BamHeader::{ text, references: refs, })
}

///|
/// Open an indexed BAM from BGZF bytes plus BAI bytes. Only the header is
/// materialized; records stay on the (seekable) BGZF stream.
pub fn BamIndexedFile::open(
  bgzf_data : String,
  bai_data : String,
) -> BamIndexedFile raise BamIndexedError {
  let index = parse_bai(bai_data) catch {
    _ => raise BamIndexedError("Invalid BAI index")
  }
  let (_, header) = bam_indexed_read_header(bgzf_data)
  BamIndexedFile::{ header, data: bgzf_data, index, }
}

///|
/// Reference names declared by the BAM header.
pub fn BamIndexedFile::references(
  self : BamIndexedFile,
) -> FixedArray[BamReference] {
  self.header.references
}

///|
/// Fetch records overlapping the half-open region [start, stop) using the
/// BAI chunks and BGZF virtual-offset seeks. Mirrors `pysam.AlignmentFile.fetch`.
pub fn BamIndexedFile::fetch(
  self : BamIndexedFile,
  contig : String,
  start : Int32,
  stop : Int32,
) -> Array[BamRecord] raise BamIndexedError {
  let mut ref_id = -1
  for j = 0; j < self.header.references.length(); j = j + 1 {
    if self.header.references[j].name == contig {
      ref_id = j
      break
    }
  }
  if ref_id < 0 {
    return []
  }
  let query = bai_query(self.index, ref_id, start, stop) catch {
    _ => raise BamIndexedError("BAI query failed")
  }
  let reader = BgzfReader::new(self.data) catch {
    _ => raise BamIndexedError("Cannot open BGZF stream")
  }
  let records : Array[BamRecord] = Array(capacity=16)
  let seen : Map[Int64, Bool] = Map([])
  for chunk in query.chunks {
    reader.seek(chunk.chunk_beg) catch {
      _ => raise BamIndexedError("Cannot seek to BAI chunk")
    }
    while true {
      let vo = reader.tell()
      if vo >= chunk.chunk_end {
        break
      }
      let bs_bytes = reader.read(size=4) catch {
        _ => raise BamIndexedError("Cannot read BAM record size")
      }
      if bs_bytes.length() < 4 {
        break
      }
      let block_size = bam_indexed_i32(bs_bytes)
      if block_size < 0 {
        break
      }
      let body = reader.read(size=block_size) catch {
        _ => raise BamIndexedError("Cannot read BAM record body")
      }
      if body.length() < block_size {
        break
      }
      let rec_data = bs_bytes + body
      let parsed = parse_bam_record(rec_data, 4, rec_data.length()) catch {
        _ => break
      }
      let rec = parsed.0
      if rec.ref_id == ref_id &&
        rec.pos < stop &&
        rec.get_end() + 1 > start &&
        !seen.get(vo).unwrap_or(false) {
        seen[vo] = true
        records.push(rec)
      }
    }
  }
  records
}

///|
/// Walk a BGZF BAM once and build a BAI with real virtual offsets.
///
/// Records are consumed through `BamRecordReader`; the per-record bookkeeping
/// lives in `BaiIndexBuilder`, which can also be driven incrementally.
pub fn build_bai_from_bgzf(
  bgzf_data : String,
) -> BaiIndex raise BamIndexedError {
  let reader = BamRecordReader::open(bgzf_data) catch {
    _ => raise BamIndexedError("Cannot open BAM stream")
  }
  let builder = BaiIndexBuilder::new(reader.header())
  while true {
    let vo_beg = reader.tell()
    let next = reader.next() catch { _ => break }
    match next {
      Some(rec) => builder.add(rec, vo_beg, reader.tell())
      None => break
    }
  }
  builder.finish()
}

///|
/// Read every record in file order, ignoring the index. This mirrors
/// `AlignmentFile.fetch(until_eof=True)` for in-memory BGZF BAM.
pub fn BamIndexedFile::fetch_all(
  self : BamIndexedFile,
) -> Array[BamRecord] raise BamIndexedError {
  let reader = BamRecordReader::open(self.data) catch {
    _ => raise BamIndexedError("Cannot open BAM stream")
  }
  let out : Array[BamRecord] = Array(capacity=64)
  while true {
    let next = reader.next() catch {
      _ => raise BamIndexedError("Cannot read BAM record")
    }
    match next {
      Some(rec) => out.push(rec)
      None => break
    }
  }
  out
}
