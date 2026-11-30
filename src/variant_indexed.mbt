// ============================================================================
// variant_indexed — unified VCF/BCF opening plus indexed region access.
//
// Unindexed: `open_variant` auto-detects VCF text, BCF bytes, and their BGZF
// containers. Indexed: `VcfIndexedFile` / `BcfIndexedFile` use tabix/CSI
// chunks with real BGZF virtual offsets (built by the `*_from_bgzf` helpers).
// ============================================================================

///|
pub suberror VariantIndexedError {
  VariantIndexedError(String)
}

///|
/// A variant record from either a VCF or a BCF source.
pub enum VariantRecord {
  VcfRecord(VcfRecord)
  BcfRecord(BcfRecord)
}

///|
/// Auto-detected, unindexed variant source.
pub enum VariantSource {
  Vcf(VcfFile)
  Bcf(BcfFile)
}

///|
fn vi_i32(s : String) -> Int32 {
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
fn vi_is_bgzf(data : String) -> Bool {
  data.length() >= 2 &&
  data.unsafe_get(0).to_int() == 0x1F &&
  data.unsafe_get(1).to_int() == 0x8B
}

///|
fn vi_is_bcf(data : String) -> Bool {
  data.length() >= 5 &&
  data.unsafe_get(0).to_int() == 0x42 &&
  data.unsafe_get(1).to_int() == 0x43 &&
  data.unsafe_get(2).to_int() == 0x46 &&
  data.unsafe_get(3).to_int() == 0x02 &&
  data.unsafe_get(4).to_int() == 0x02
}

///|
fn vi_is_tbi(data : String) -> Bool {
  data.length() >= 4 &&
  data.unsafe_get(0).to_int() == 0x54 &&
  data.unsafe_get(1).to_int() == 0x42 &&
  data.unsafe_get(2).to_int() == 0x49 &&
  data.unsafe_get(3).to_int() == 0x01
}

///|
fn vi_strip_eol(line : String) -> String {
  let mut end = line.length()
  if end > 0 && line.unsafe_get(end - 1).to_int() == '\n'.to_int() {
    end = end - 1
  }
  if end > 0 && line.unsafe_get(end - 1).to_int() == '\r'.to_int() {
    end = end - 1
  }
  line[0:end].to_owned()
}

///|
fn vi_read(
  reader : BgzfReader,
  size : Int32,
) -> String raise VariantIndexedError {
  reader.read(size~) catch {
    _ => raise VariantIndexedError("BGZF read failed")
  }
}

///|
/// Auto-detect and parse VCF text, BCF bytes, or their BGZF containers.
pub fn open_variant(data : String) -> VariantSource? {
  if vi_is_bgzf(data) {
    let dec = bgzf_decompress(data) catch { _ => return None }
    return open_variant(dec)
  }
  if vi_is_bcf(data) {
    let parsed = parse_bcf(data) catch { _ => return None }
    return Some(VariantSource::Bcf(parsed))
  }
  if data.length() > 0 && data.unsafe_get(0).to_int() == '#'.to_int() {
    return Some(VariantSource::Vcf(parse_vcf(data)))
  }
  None
}

///|
/// Fetch records overlapping [start, stop) using the unified 1-based VCF
/// convention.
pub fn VariantSource::fetch(
  self : VariantSource,
  contig : String,
  start : Int32,
  stop : Int32,
) -> Array[VariantRecord] {
  let out : Array[VariantRecord] = Array(capacity=0)
  match self {
    Vcf(file) =>
      for rec in file.fetch_region(contig, start, stop) {
        out.push(VariantRecord::VcfRecord(rec))
      }
    Bcf(file) =>
      for rec in file.records {
        if rec.chrom == contig &&
          rec.pos + 1 < stop &&
          rec.pos + rec.rlen >= start {
          out.push(VariantRecord::BcfRecord(rec))
        }
      }
  }
  out
}

///|
/// Read an indexed VCF from BGZF bytes plus a tabix index.
pub struct VcfIndexedFile {
  data : String
  index : TabixIndex
  samples : Array[String]
}

///|
/// Read only the VCF header lines and remember the sample names.
fn vi_read_vcf_header(
  reader : BgzfReader,
) -> Array[String] raise VariantIndexedError {
  let samples : Array[String] = []
  while true {
    let vo = reader.tell()
    let line = reader.readline() catch {
      _ => raise VariantIndexedError("Cannot read VCF header")
    }
    if line.length() == 0 {
      break
    }
    let text = vi_strip_eol(line)
    if text.length() == 0 {
      continue
    }
    if text.unsafe_get(0).to_int() != '#'.to_int() {
      // Leave the reader positioned at the first data line.
      reader.seek(vo) catch {
        _ => raise VariantIndexedError("Cannot rewind to VCF data")
      }
      break
    }
    if text.length() > 1 && text.unsafe_get(1).to_int() != '#'.to_int() {
      let fields = text.split("\t").to_array()
      let mut i = 9
      while i < fields.length() {
        samples.push(fields[i].to_owned())
        i = i + 1
      }
    }
  }
  samples
}

///|
/// Open an indexed VCF from BGZF bytes + tabix bytes.
pub fn VcfIndexedFile::open(
  bgzf_data : String,
  tbi_data : String,
) -> VcfIndexedFile raise VariantIndexedError {
  let index = parse_tabix(tbi_data) catch {
    _ => raise VariantIndexedError("Invalid tabix index")
  }
  let reader = BgzfReader::new(bgzf_data) catch {
    _ => raise VariantIndexedError("Cannot open BGZF stream")
  }
  let samples = vi_read_vcf_header(reader)
  VcfIndexedFile::{ data: bgzf_data, index, samples, }
}

///|
/// Open an indexed VCF with an already parsed tabix index.
pub fn VcfIndexedFile::open_with_index(
  bgzf_data : String,
  index : TabixIndex,
) -> VcfIndexedFile raise VariantIndexedError {
  let reader = BgzfReader::new(bgzf_data) catch {
    _ => raise VariantIndexedError("Cannot open BGZF stream")
  }
  let samples = vi_read_vcf_header(reader)
  VcfIndexedFile::{ data: bgzf_data, index, samples, }
}

///|
/// Fetch VCF records overlapping the 1-based half-open region.
pub fn VcfIndexedFile::fetch(
  self : VcfIndexedFile,
  contig : String,
  start : Int32,
  stop : Int32,
) -> Array[VcfRecord] raise VariantIndexedError {
  let mut ref_id = -1
  for i = 0; i < self.index.names.length(); i = i + 1 {
    if self.index.names[i] == contig {
      ref_id = i
      break
    }
  }
  if ref_id < 0 {
    return []
  }
  let beg0 = if start > 0 { start - 1 } else { 0 }
  let query = tabix_query(self.index, ref_id, beg0, stop) catch {
    _ => raise VariantIndexedError("tabix query failed")
  }
  let reader = BgzfReader::new(self.data) catch {
    _ => raise VariantIndexedError("Cannot open BGZF stream")
  }
  let out : Array[VcfRecord] = Array(capacity=8)
  let seen : Map[Int64, Bool] = Map([])
  for chunk in query.chunks {
    reader.seek(chunk.chunk_beg) catch {
      _ => raise VariantIndexedError("Cannot seek to tabix chunk")
    }
    while true {
      let vo = reader.tell()
      if vo >= chunk.chunk_end {
        break
      }
      let line = reader.readline() catch {
        _ => raise VariantIndexedError("Cannot read VCF line")
      }
      if line.length() == 0 {
        break
      }
      let text = vi_strip_eol(line)
      if text.length() == 0 || text.unsafe_get(0).to_int() == '#'.to_int() {
        continue
      }
      let fields = text.split("\t").to_array()
      if fields.length() < self.index.col_beg {
        continue
      }
      let chrom = fields[self.index.col_seq - 1].to_owned()
      if chrom != contig {
        continue
      }
      let pos = parse_int(fields[self.index.col_beg - 1].to_owned())
      if pos < start || pos >= stop {
        continue
      }
      let parsed = parse_vcf_record(text, self.samples)
      if parsed is Some(rec) && !seen.get(vo).unwrap_or(false) {
        seen[vo] = true
        out.push(rec)
      }
    }
  }
  out
}

///|
/// Read an indexed BCF from BGZF bytes plus a CSI index.
pub struct BcfIndexedFile {
  data : String
  header : BcfHeader
  index : CsiIndex
}

///|
fn vi_read_bcf_header(
  reader : BgzfReader,
) -> BcfHeader raise VariantIndexedError {
  let magic = vi_read(reader, 5)
  if magic.length() < 5 || !vi_is_bcf(magic) {
    raise VariantIndexedError("Not a BCF stream")
  }
  let lt_bytes = vi_read(reader, 4)
  let l_text = vi_i32(lt_bytes)
  if l_text < 0 {
    raise VariantIndexedError("Invalid BCF header length")
  }
  let text = vi_read(reader, l_text)
  let header_bytes = magic + lt_bytes + text
  parse_bcf_header(header_bytes) catch {
    _ => raise VariantIndexedError("Invalid BCF header")
  }
}

///|
/// Open an indexed BCF from BGZF bytes + CSI bytes.
pub fn BcfIndexedFile::open(
  bgzf_data : String,
  csi_data : String,
) -> BcfIndexedFile raise VariantIndexedError {
  let index = parse_csi(csi_data) catch {
    _ => raise VariantIndexedError("Invalid CSI index")
  }
  let reader = BgzfReader::new(bgzf_data) catch {
    _ => raise VariantIndexedError("Cannot open BGZF stream")
  }
  let header = vi_read_bcf_header(reader)
  BcfIndexedFile::{ data: bgzf_data, header, index, }
}

///|
/// Open an indexed BCF with an already parsed CSI index.
pub fn BcfIndexedFile::open_with_index(
  bgzf_data : String,
  index : CsiIndex,
) -> BcfIndexedFile raise VariantIndexedError {
  let reader = BgzfReader::new(bgzf_data) catch {
    _ => raise VariantIndexedError("Cannot open BGZF stream")
  }
  let header = vi_read_bcf_header(reader)
  BcfIndexedFile::{ data: bgzf_data, header, index, }
}

///|
/// Fetch BCF records overlapping the 1-based half-open region.
pub fn BcfIndexedFile::fetch(
  self : BcfIndexedFile,
  contig : String,
  start : Int32,
  stop : Int32,
) -> Array[BcfRecord] raise VariantIndexedError {
  let mut rid = -1
  for i = 0; i < self.header.contig_names.length(); i = i + 1 {
    if self.header.contig_names[i] == contig {
      rid = i
      break
    }
  }
  if rid < 0 {
    return []
  }
  let beg0 = if start > 0 { start - 1 } else { 0 }
  let query = csi_query(self.index, rid, beg0, stop) catch {
    _ => raise VariantIndexedError("CSI query failed")
  }
  let reader = BgzfReader::new(self.data) catch {
    _ => raise VariantIndexedError("Cannot open BGZF stream")
  }
  let out : Array[BcfRecord] = Array(capacity=8)
  let seen : Map[Int64, Bool] = Map([])
  for chunk in query.chunks {
    reader.seek(chunk.chunk_beg) catch {
      _ => raise VariantIndexedError("Cannot seek to CSI chunk")
    }
    while true {
      let vo = reader.tell()
      if vo >= chunk.chunk_end {
        break
      }
      let head = vi_read(reader, 8)
      if head.length() < 8 {
        break
      }
      let l_shared = vi_i32(head[0:4].to_owned())
      let l_indiv = vi_i32(head[4:8].to_owned())
      if l_shared < 24 || l_indiv < 0 {
        break
      }
      let rest = vi_read(reader, l_shared + l_indiv)
      if rest.length() < l_shared + l_indiv {
        break
      }
      let record_data = head + rest
      let parsed = bcf_parse_record(record_data, 0, self.header) catch {
        _ => break
      }
      let rec = parsed.0
      if rec.chrom == contig &&
        rec.pos + 1 < stop &&
        rec.pos + rec.rlen >= start &&
        !seen.get(vo).unwrap_or(false) {
        seen[vo] = true
        out.push(rec)
      }
    }
  }
  out
}

///|
/// A unified indexed variant source.
pub enum VariantIndexedFile {
  Vcf(VcfIndexedFile)
  Bcf(BcfIndexedFile)
}

///|
/// Open an indexed variant source by sniffing the index magic. The data must
/// be a BGZF stream (VCF.gz or BCF.gz).
pub fn open_indexed_variant(
  bgzf_data : String,
  index_data : String,
) -> VariantIndexedFile? {
  if vi_is_tbi(index_data) {
    let f = VcfIndexedFile::open(bgzf_data, index_data) catch {
      _ => return None
    }
    return Some(VariantIndexedFile::Vcf(f))
  }
  if is_csi_magic(index_data) {
    let f = BcfIndexedFile::open(bgzf_data, index_data) catch {
      _ => return None
    }
    return Some(VariantIndexedFile::Bcf(f))
  }
  None
}

///|
/// Fetch from a unified indexed source with the 1-based VCF convention.
pub fn VariantIndexedFile::fetch(
  self : VariantIndexedFile,
  contig : String,
  start : Int32,
  stop : Int32,
) -> Array[VariantRecord] raise VariantIndexedError {
  let out : Array[VariantRecord] = Array(capacity=0)
  match self {
    Vcf(file) =>
      for rec in file.fetch(contig, start, stop) {
        out.push(VariantRecord::VcfRecord(rec))
      }
    Bcf(file) =>
      for rec in file.fetch(contig, start, stop) {
        out.push(VariantRecord::BcfRecord(rec))
      }
  }
  out
}

///|
/// Pysam `tabix_compress`: BGZF-compress in-memory text.
pub fn tabix_compress(data : String) -> String raise BgzfError {
  bgzf_compress(data)
}

///|
/// Pysam `tabix_index`: build and serialize a tabix index from BGZF text.
pub fn tabix_index(bgzf_data : String) -> String raise VariantIndexedError {
  serialize_tabix(build_tabix_index_from_bgzf(bgzf_data))
}

///|
/// Build and serialize a CSI index from a BGZF BCF stream.
pub fn csi_index(bgzf_data : String) -> String raise VariantIndexedError {
  serialize_csi(build_csi_from_bgzf(bgzf_data))
}

///|
/// Build a tabix index with real BGZF virtual offsets by scanning the
/// compressed stream line by line.
pub fn build_tabix_index_from_bgzf(
  bgzf_data : String,
  col_seq~ : Int32 = 1,
  col_beg~ : Int32 = 2,
  col_end~ : Int32 = 0,
  meta~ : Char = '#',
  skip~ : Int32 = 0,
  format~ : Int32 = 2,
) -> TabixIndex raise VariantIndexedError {
  let reader = BgzfReader::new(bgzf_data) catch {
    _ => raise VariantIndexedError("Cannot open BGZF stream")
  }
  let names : Array[String] = []
  let name_to_id : Map[String, Int32] = Map([])
  let ref_bins : Array[Map[Int32, Array[BaiChunk]]] = []
  let ref_linear : Array[Array[Int64]] = []
  let mut header_skip = skip
  while true {
    let vo_beg = reader.tell()
    let line = reader.readline() catch {
      _ => raise VariantIndexedError("Cannot read tabix line")
    }
    if line.length() == 0 {
      break
    }
    let vo_end = reader.tell()
    let text = vi_strip_eol(line)
    if text.length() == 0 {
      continue
    }
    if header_skip > 0 || text.unsafe_get(0).to_int() == meta.to_int() {
      header_skip = header_skip - 1
      continue
    }
    let fields = text.split("\t").to_array()
    let need = if col_end > col_beg { col_end } else { col_beg }
    if fields.length() < need || fields.length() < col_seq {
      continue
    }
    let seq_name = fields[col_seq - 1].to_owned()
    let s = parse_int(fields[col_beg - 1].to_owned())
    let e = if col_end > 0 && col_end <= fields.length() {
      parse_int(fields[col_end - 1].to_owned())
    } else {
      s
    }
    let ref_id = match name_to_id.get(seq_name) {
      Some(id) => id
      None => {
        let id = names.length()
        names.push(seq_name)
        name_to_id[seq_name] = id
        ref_bins.push(Map([]))
        ref_linear.push([])
        id
      }
    }
    let bins = ref_bins[ref_id]
    let reg_end = if e > s { e } else { s + 1 }
    for bin in bai_reg2bins(s, reg_end) {
      match bins.get(bin) {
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
          bins[bin] = [BaiChunk::{ chunk_beg: vo_beg, chunk_end: vo_end, }]
      }
    }
    let linear = ref_linear[ref_id]
    let last = if e > s { e - 1 } else { s }
    let mut iv = s >> 14
    let end_iv = last >> 14
    while iv <= end_iv {
      while linear.length() <= iv {
        linear.push(0L)
      }
      if linear[iv] == 0L {
        linear[iv] = vo_beg
      }
      iv = iv + 1
    }
  }
  let references : Array[BaiReference] = Array(capacity=names.length())
  for i = 0; i < names.length(); i = i + 1 {
    references.push(BaiReference::{ bins: ref_bins[i], linear: ref_linear[i], })
  }
  TabixIndex::{
    n_ref: names.length(),
    format,
    col_seq,
    col_beg,
    col_end,
    meta: meta.to_int(),
    skip,
    names,
    references,
  }
}

///|
/// Build a CSI index with real offsets by scanning a BGZF BCF stream.
pub fn build_csi_from_bgzf(
  bgzf_data : String,
  min_shift~ : Int32 = 14,
  n_lvls~ : Int32 = 5,
) -> CsiIndex raise VariantIndexedError {
  let reader = BgzfReader::new(bgzf_data) catch {
    _ => raise VariantIndexedError("Cannot open BGZF stream")
  }
  let header = vi_read_bcf_header(reader)
  let n_ref = header.contig_names.length()
  let ref_bins : Array[Map[Int32, Array[CsiChunk]]] = Array(capacity=n_ref)
  let ref_loffset : Array[Map[Int32, Int64]] = Array(capacity=n_ref)
  for i = 0; i < n_ref; i = i + 1 {
    ref_bins.push(Map([]))
    ref_loffset.push(Map([]))
  }
  let mut n_no_coor = 0L
  while true {
    let vo_beg = reader.tell()
    let head = vi_read(reader, 8)
    if head.length() < 8 {
      break
    }
    let l_shared = vi_i32(head[0:4].to_owned())
    let l_indiv = vi_i32(head[4:8].to_owned())
    if l_shared < 24 || l_indiv < 0 {
      break
    }
    let rest = vi_read(reader, l_shared + l_indiv)
    if rest.length() < l_shared + l_indiv {
      break
    }
    let vo_end = reader.tell()
    let record_data = head + rest
    let parsed = bcf_parse_record(record_data, 0, header) catch { _ => break }
    let rec = parsed.0
    if rec.rid < 0 || rec.rid >= n_ref {
      n_no_coor = n_no_coor + 1L
      continue
    }
    let bins = ref_bins[rec.rid]
    let loffsets = ref_loffset[rec.rid]
    let reg_end = rec.pos + rec.rlen
    for bin in csi_reg2bins(rec.pos, reg_end, min_shift, n_lvls) {
      match bins.get(bin) {
        Some(list) =>
          if list.length() > 0 && list[list.length() - 1].chunk_end == vo_beg {
            let last = list[list.length() - 1]
            list[list.length() - 1] = CsiChunk::{
              chunk_beg: last.chunk_beg,
              chunk_end: vo_end,
            }
          } else {
            list.push(CsiChunk::{ chunk_beg: vo_beg, chunk_end: vo_end, })
          }
        None =>
          bins[bin] = [CsiChunk::{ chunk_beg: vo_beg, chunk_end: vo_end, }]
      }
      if !loffsets.contains(bin) {
        loffsets[bin] = vo_beg
      }
    }
  }
  let references : Array[CsiReference] = Array(capacity=n_ref)
  for i = 0; i < n_ref; i = i + 1 {
    let bins_map = ref_bins[i]
    let loffsets = ref_loffset[i]
    let keys : Array[Int32] = []
    for (k, _) in bins_map {
      keys.push(k)
    }
    keys.sort_by(fn(a, b) { if a < b { -1 } else if a > b { 1 } else { 0 } })
    let bins : Array[CsiBin] = Array(capacity=keys.length())
    for k in keys {
      bins.push(CsiBin::{
        bin: k,
        loffset: loffsets.get(k).unwrap_or(0L),
        chunks: bins_map.get(k).unwrap_or([]),
      })
    }
    references.push(CsiReference::{ bins, })
  }
  CsiIndex::{ min_shift, n_lvls, n_no_coor, references, }
}

///|
/// Streaming VCF reader over BGZF bytes (one record at a time).
pub struct VcfRecordReader {
  reader : BgzfReader
  samples : Array[String]
}

///|
pub fn VcfRecordReader::open(
  bgzf_data : String,
) -> VcfRecordReader raise VariantIndexedError {
  let reader = BgzfReader::new(bgzf_data) catch {
    _ => raise VariantIndexedError("Cannot open BGZF stream")
  }
  let samples = vi_read_vcf_header(reader)
  VcfRecordReader::{ reader, samples, }
}

///|
pub fn VcfRecordReader::samples(self : VcfRecordReader) -> Array[String] {
  self.samples
}

///|
pub fn VcfRecordReader::next(
  self : VcfRecordReader,
) -> VcfRecord? raise VariantIndexedError {
  while true {
    let line = self.reader.readline() catch {
      _ => raise VariantIndexedError("Cannot read VCF line")
    }
    if line.length() == 0 {
      return None
    }
    let text = vi_strip_eol(line)
    if text.length() == 0 || text.unsafe_get(0).to_int() == '#'.to_int() {
      continue
    }
    match parse_vcf_record(text, self.samples) {
      Some(rec) => return Some(rec)
      None => ()
    }
  }
  None
}

///|
/// Streaming BCF reader over BGZF bytes (one record at a time).
pub struct BcfRecordReader {
  reader : BgzfReader
  header : BcfHeader
}

///|
pub fn BcfRecordReader::open(
  bgzf_data : String,
) -> BcfRecordReader raise VariantIndexedError {
  let reader = BgzfReader::new(bgzf_data) catch {
    _ => raise VariantIndexedError("Cannot open BGZF stream")
  }
  let header = vi_read_bcf_header(reader)
  BcfRecordReader::{ reader, header, }
}

///|
pub fn BcfRecordReader::header(self : BcfRecordReader) -> BcfHeader {
  self.header
}

///|
pub fn BcfRecordReader::next(
  self : BcfRecordReader,
) -> BcfRecord? raise VariantIndexedError {
  let head = vi_read(self.reader, 8)
  if head.length() < 8 {
    return None
  }
  let l_shared = vi_i32(head[0:4].to_owned())
  let l_indiv = vi_i32(head[4:8].to_owned())
  if l_shared < 24 || l_indiv < 0 {
    return None
  }
  let rest = vi_read(self.reader, l_shared + l_indiv)
  if rest.length() < l_shared + l_indiv {
    return None
  }
  let parsed = bcf_parse_record(head + rest, 0, self.header) catch {
    _ => raise VariantIndexedError("Invalid BCF record")
  }
  Some(parsed.0)
}
