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
/// Chunks are merged per bin when adjacent; the linear index records the
/// first record virtual offset covering each 16 kb window.
pub fn build_bai_from_bgzf(
  bgzf_data : String,
) -> BaiIndex raise BamIndexedError {
  let (reader, header) = bam_indexed_read_header(bgzf_data)
  let n_ref = header.references.length()
  let ref_bins : Array[Map[Int32, Array[BaiChunk]]] = Array(capacity=n_ref)
  let ref_linear : Array[Array[Int64]] = Array(capacity=n_ref)
  let ref_filled : Array[Array[Bool]] = Array(capacity=n_ref)
  for i = 0; i < n_ref; i = i + 1 {
    ref_bins.push(Map([]))
    let n_windows = (header.references[i].length >> 14) + 1
    ref_linear.push(Array::make(n_windows, 0L))
    ref_filled.push(Array::make(n_windows, false))
  }
  let mut no_coor = 0L
  while true {
    let vo_beg = reader.tell()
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
    let vo_end = reader.tell()
    if rec.ref_id < 0 ||
      rec.ref_id >= n_ref ||
      rec.pos < 0 ||
      rec.cigar.length() == 0 {
      no_coor = no_coor + 1L
      continue
    }
    let bin_chunks = ref_bins[rec.ref_id]
    let bin = rec.bin
    match bin_chunks.get(bin) {
      Some(list) =>
        if list.length() > 0 && list[list.length() - 1].chunk_end == vo_beg {
          let last = list[list.length() - 1]
          list[list.length() - 1] = BaiChunk::{
            chunk_beg: last.chunk_beg,
            chunk_end: vo_end,
          }
        } else {
          list.push(BaiChunk::{ chunk_beg: vo_beg, chunk_end: vo_end, })
        }
      None =>
        bin_chunks[bin] = [BaiChunk::{ chunk_beg: vo_beg, chunk_end: vo_end, }]
    }
    let linear = ref_linear[rec.ref_id]
    let filled = ref_filled[rec.ref_id]
    let mut iv = rec.pos >> 14
    let end_iv = rec.get_end() >> 14
    while iv <= end_iv && iv < linear.length() {
      if !filled[iv] {
        linear[iv] = vo_beg
        filled[iv] = true
      }
      iv = iv + 1
    }
  }
  let references : Array[BaiReference] = Array(capacity=n_ref)
  for i = 0; i < n_ref; i = i + 1 {
    references.push(BaiReference::{ bins: ref_bins[i], linear: ref_linear[i], })
  }
  BaiIndex::{ n_ref, references, n_no_coor: Some(no_coor), }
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
