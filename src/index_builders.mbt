// ============================================================================
// index_builders — incremental builders for BAI / tabix / CSI indexes.
//
// The `build_*_from_bgzf` helpers used to inline their bin/linear bookkeeping.
// These builders expose the same update rules as a reusable `add(record,
// vo_beg, vo_end)` step plus `finish()`, so a caller can append records from
// one or more streamed payloads without a second scan of the data.
// ============================================================================

///|
/// Incremental BAI builder. `add` mirrors htslib's per-record binning: chunks
/// are merged when adjacent, and the linear index keeps the first virtual
/// offset covering each 16 kb window.
pub struct BaiIndexBuilder {
  n_ref : Int32
  ref_bins : Array[Map[Int32, Array[BaiChunk]]]
  ref_linear : Array[Array[Int64]]
  ref_filled : Array[Array[Bool]]
  mut n_no_coor : Int64
}

///|
pub fn BaiIndexBuilder::new(header : BamHeader) -> BaiIndexBuilder {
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
  BaiIndexBuilder::{ n_ref, ref_bins, ref_linear, ref_filled, n_no_coor: 0L, }
}

///|
/// Add one record with its virtual offset span. Records without coordinates
/// are counted in `n_no_coor`.
pub fn BaiIndexBuilder::add(
  self : BaiIndexBuilder,
  rec : BamRecord,
  vo_beg : Int64,
  vo_end : Int64,
) -> Unit {
  if rec.ref_id < 0 ||
    rec.ref_id >= self.n_ref ||
    rec.pos < 0 ||
    rec.cigar.length() == 0 {
    self.n_no_coor = self.n_no_coor + 1L
    return
  }
  let bin_chunks = self.ref_bins[rec.ref_id]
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
  let linear = self.ref_linear[rec.ref_id]
  let filled = self.ref_filled[rec.ref_id]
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

///|
pub fn BaiIndexBuilder::finish(self : BaiIndexBuilder) -> BaiIndex {
  let references : Array[BaiReference] = Array(capacity=self.n_ref)
  for i = 0; i < self.n_ref; i = i + 1 {
    references.push(BaiReference::{
      bins: self.ref_bins[i],
      linear: self.ref_linear[i],
    })
  }
  BaiIndex::{ n_ref: self.n_ref, references, n_no_coor: Some(self.n_no_coor), }
}

///|
/// Incremental tabix builder. `add` takes an already parsed sequence name and
/// half-open interval; the caller keeps header/skip filtering.
pub struct TabixIndexBuilder {
  format : Int32
  col_seq : Int32
  col_beg : Int32
  col_end : Int32
  meta : Int32
  skip : Int32
  names : Array[String]
  name_to_id : Map[String, Int32]
  ref_bins : Array[Map[Int32, Array[BaiChunk]]]
  ref_linear : Array[Array[Int64]]
}

///|
pub fn TabixIndexBuilder::new(
  format~ : Int32 = 2,
  col_seq~ : Int32 = 1,
  col_beg~ : Int32 = 2,
  col_end~ : Int32 = 0,
  meta~ : Char = '#',
  skip~ : Int32 = 0,
) -> TabixIndexBuilder {
  TabixIndexBuilder::{
    format,
    col_seq,
    col_beg,
    col_end,
    meta: meta.to_int(),
    skip,
    names: [],
    name_to_id: Map([]),
    ref_bins: [],
    ref_linear: [],
  }
}

///|
pub fn TabixIndexBuilder::add(
  self : TabixIndexBuilder,
  seq_name : String,
  s : Int32,
  e : Int32,
  vo_beg : Int64,
  vo_end : Int64,
) -> Unit {
  let ref_id = match self.name_to_id.get(seq_name) {
    Some(id) => id
    None => {
      let id = self.names.length()
      self.names.push(seq_name)
      self.name_to_id[seq_name] = id
      self.ref_bins.push(Map([]))
      self.ref_linear.push([])
      id
    }
  }
  let bins = self.ref_bins[ref_id]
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
      None => bins[bin] = [BaiChunk::{ chunk_beg: vo_beg, chunk_end: vo_end, }]
    }
  }
  let linear = self.ref_linear[ref_id]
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

///|
pub fn TabixIndexBuilder::finish(self : TabixIndexBuilder) -> TabixIndex {
  let references : Array[BaiReference] = Array(capacity=self.names.length())
  for i = 0; i < self.names.length(); i = i + 1 {
    references.push(BaiReference::{
      bins: self.ref_bins[i],
      linear: self.ref_linear[i],
    })
  }
  TabixIndex::{
    n_ref: self.names.length(),
    format: self.format,
    col_seq: self.col_seq,
    col_beg: self.col_beg,
    col_end: self.col_end,
    meta: self.meta,
    skip: self.skip,
    names: self.names,
    references,
  }
}

///|
/// Incremental CSI builder. `add` computes bins from the record's interval and
/// keeps the per-bin loffset (first chunk start), matching htslib's CSI.
pub struct CsiIndexBuilder {
  n_ref : Int32
  min_shift : Int32
  n_lvls : Int32
  ref_bins : Array[Map[Int32, Array[CsiChunk]]]
  ref_loffset : Array[Map[Int32, Int64]]
  mut n_no_coor : Int64
}

///|
pub fn CsiIndexBuilder::new(
  header : BcfHeader,
  min_shift~ : Int32 = 14,
  n_lvls~ : Int32 = 5,
) -> CsiIndexBuilder {
  let n_ref = header.contig_names.length()
  let ref_bins : Array[Map[Int32, Array[CsiChunk]]] = Array(capacity=n_ref)
  let ref_loffset : Array[Map[Int32, Int64]] = Array(capacity=n_ref)
  for i = 0; i < n_ref; i = i + 1 {
    ref_bins.push(Map([]))
    ref_loffset.push(Map([]))
  }
  CsiIndexBuilder::{
    n_ref,
    min_shift,
    n_lvls,
    ref_bins,
    ref_loffset,
    n_no_coor: 0L,
  }
}

///|
pub fn CsiIndexBuilder::add(
  self : CsiIndexBuilder,
  rec : BcfRecord,
  vo_beg : Int64,
  vo_end : Int64,
) -> Unit {
  if rec.rid < 0 || rec.rid >= self.n_ref {
    self.n_no_coor = self.n_no_coor + 1L
    return
  }
  let bins = self.ref_bins[rec.rid]
  let loffsets = self.ref_loffset[rec.rid]
  let reg_end = rec.pos + rec.rlen
  for bin in csi_reg2bins(rec.pos, reg_end, self.min_shift, self.n_lvls) {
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
      None => bins[bin] = [CsiChunk::{ chunk_beg: vo_beg, chunk_end: vo_end, }]
    }
    if !loffsets.contains(bin) {
      loffsets[bin] = vo_beg
    }
  }
}

///|
pub fn CsiIndexBuilder::finish(self : CsiIndexBuilder) -> CsiIndex {
  let references : Array[CsiReference] = Array(capacity=self.n_ref)
  for i = 0; i < self.n_ref; i = i + 1 {
    let bins_map = self.ref_bins[i]
    let loffsets = self.ref_loffset[i]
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
  CsiIndex::{
    min_shift: self.min_shift,
    n_lvls: self.n_lvls,
    n_no_coor: self.n_no_coor,
    references,
  }
}
