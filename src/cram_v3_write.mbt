///|
/// Standard CRAM 3.0 writer — stage 1.
///
/// Produces a genuine CRAM 3.0 stream that `samtools view` reads back
/// correctly (validated out-of-tree against samtools 1.21). Stage-1 scope:
///   * only reference-matching, M-only reads (SEQ must equal the reference
///     window; no X/I/D/S/H/N/P read features are emitted yet),
///   * read names (RN) and base qualities (QS) are written; tags are dropped,
///   * one data container per reference id, one slice per container.
/// Reads outside this scope raise `CramError` instead of being mis-encoded.
///
/// The compression header, EOF marker block and EOF container are the fixed
/// byte templates emitted by samtools 1.21.

///|
fn v3_eof_marker() -> Array[Int32] {
  Array::make(104, 0)
}

///|
fn v3_ch_payload() -> Array[Int32] {
  [
    0x12, 0x04, 0x52, 0x4E, 0x01, 0x41, 0x50, 0x01, 0x54, 0x44, 0x01, 0x00, 0x53,
    0x4D, 0x1B, 0x87, 0x4B, 0x93, 0x1B, 0x80, 0x89, 0x12, 0x42, 0x46, 0x03, 0x04,
    0x01, 0x00, 0x01, 0x00, 0x43, 0x46, 0x03, 0x04, 0x01, 0x03, 0x01, 0x00, 0x52,
    0x4C, 0x01, 0x01, 0x15, 0x41, 0x50, 0x01, 0x01, 0x17, 0x52, 0x47, 0x03, 0x08,
    0x01, 0xFF, 0xFF, 0xFF, 0xFF, 0x0F, 0x01, 0x00, 0x4D, 0x46, 0x03, 0x04, 0x01,
    0x00, 0x01, 0x00, 0x4E, 0x53, 0x03, 0x08, 0x01, 0xFF, 0xFF, 0xFF, 0xFF, 0x0F,
    0x01, 0x00, 0x4E, 0x50, 0x03, 0x04, 0x01, 0x00, 0x01, 0x00, 0x54, 0x53, 0x03,
    0x04, 0x01, 0x00, 0x01, 0x00, 0x54, 0x4C, 0x03, 0x04, 0x01, 0x00, 0x01, 0x00,
    0x46, 0x4E, 0x03, 0x04, 0x01, 0x00, 0x01, 0x00, 0x49, 0x4E, 0x05, 0x02, 0x00,
    0x0D, 0x42, 0x42, 0x04, 0x06, 0x01, 0x01, 0x2A, 0x01, 0x01, 0x25, 0x4D, 0x51,
    0x01, 0x01, 0x16, 0x52, 0x4E, 0x05, 0x02, 0x00, 0x0B, 0x51, 0x53, 0x01, 0x01,
    0x0C, 0x52, 0x49, 0x03, 0x04, 0x01, 0x00, 0x01, 0x00, 0x53, 0x43, 0x05, 0x02,
    0x00, 0x0E, 0x01, 0x00,
  ]
}

///|
fn v3_eof_container() -> Array[Int32] {
  [
    0x0F, 0x00, 0x00, 0x00, 0xFF, 0xFF, 0xFF, 0xFF, 0x0F, 0xE0, 0x45, 0x4F, 0x46,
    0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x05, 0xBD, 0xD9, 0x4F, 0x00, 0x01, 0x00,
    0x06, 0x06, 0x01, 0x00, 0x01, 0x00, 0x01, 0x00, 0xEE, 0x63, 0x01, 0x4B,
  ]
}

///|
fn v3_u8(sb : StringBuilder, v : Int32) -> Unit {
  sb.write_char((v & 0xFF).to_uint16().unsafe_to_char())
}

///|
fn v3_u32_le(sb : StringBuilder, v : Int32) -> Unit {
  v3_u8(sb, v)
  v3_u8(sb, v >> 8)
  v3_u8(sb, v >> 16)
  v3_u8(sb, v >> 24)
}

///|
fn v3_itf8(sb : StringBuilder, v : Int32) -> Unit {
  if v >= 0 && v < 0x80 {
    v3_u8(sb, v)
  } else if v >= 0 && v < 0x4000 {
    v3_u8(sb, 0x80 | (v >> 8))
    v3_u8(sb, v)
  } else if v >= 0 && v < 0x200000 {
    v3_u8(sb, 0xC0 | (v >> 16))
    v3_u8(sb, v >> 8)
    v3_u8(sb, v)
  } else if v >= 0 && v < 0x10000000 {
    v3_u8(sb, 0xE0 | (v >> 24))
    v3_u8(sb, v >> 16)
    v3_u8(sb, v >> 8)
    v3_u8(sb, v)
  } else {
    v3_u8(sb, 0xF0 | ((v >> 28) & 0x0F))
    v3_u8(sb, v >> 20)
    v3_u8(sb, v >> 12)
    v3_u8(sb, v >> 4)
    v3_u8(sb, (v & 0x0F) << 4)
  }
}

///|
fn v3_ltf8(sb : StringBuilder, v : Int32) -> Unit {
  if v >= 0 && v < 0x80 {
    v3_u8(sb, v)
  } else if v >= 0 && v < 0x4000 {
    v3_u8(sb, 0x80 | (v >> 8))
    v3_u8(sb, v)
  } else if v >= 0 && v < 0x200000 {
    v3_u8(sb, 0xC0 | (v >> 16))
    v3_u8(sb, v >> 8)
    v3_u8(sb, v)
  } else {
    v3_u8(sb, 0xE0 | (v >> 24))
    v3_u8(sb, v >> 16)
    v3_u8(sb, v >> 8)
    v3_u8(sb, v)
  }
}

///|
fn v3_append_bytes(sb : StringBuilder, bytes : Array[Int32]) -> Unit {
  for b in bytes {
    v3_u8(sb, b)
  }
}

///|
fn v3_block(
  comp_method : Int32,
  content_type : Int32,
  content_id : Int32,
  payload : String,
  raw_size : Int32,
) -> String {
  let body = StringBuilder()
  v3_u8(body, comp_method)
  v3_u8(body, content_type)
  v3_itf8(body, content_id)
  v3_itf8(body, payload.length())
  v3_itf8(body, raw_size)
  body.write_string(payload)
  let bs = body.to_string()
  let out = StringBuilder()
  out.write_string(bs)
  v3_u32_le(out, crc32(bs))
  out.to_string()
}

///|
fn v3_container_header(
  length : Int32,
  ref_seq_id : Int32,
  start : Int32,
  span : Int32,
  nrec : Int32,
  counter : Int32,
  bases : Int32,
  nblocks : Int32,
  landmarks : Array[Int32],
) -> String {
  let b = StringBuilder()
  v3_u32_le(b, length)
  v3_itf8(b, ref_seq_id)
  v3_itf8(b, start)
  v3_itf8(b, span)
  v3_itf8(b, nrec)
  v3_ltf8(b, counter)
  v3_ltf8(b, bases)
  v3_itf8(b, nblocks)
  v3_itf8(b, landmarks.length())
  for x in landmarks {
    v3_itf8(b, x)
  }
  let bs = b.to_string()
  let out = StringBuilder()
  out.write_string(bs)
  v3_u32_le(out, crc32(bs))
  out.to_string()
}

///|
fn v3_upper(s : String) -> String {
  let sb = StringBuilder()
  let mut i = 0
  while i < s.length() {
    let ch = s.unsafe_get(i).unsafe_to_char()
    if ch >= 'a' && ch <= 'z' {
      sb.write_char((ch.to_int() - 32).to_uint16().unsafe_to_char())
    } else {
      sb.write_char(ch)
    }
    i = i + 1
  }
  sb.to_string()
}

///|
fn v3_slice_md5(
  refseq : String,
  start : Int32,
  span : Int32,
) -> Array[Int32] raise CramError {
  if start < 1 || span < 0 || start - 1 + span > refseq.length() {
    raise CramError("bam_to_cram_v3: slice window outside reference")
  }
  let window = StringBuilder()
  let mut i = start - 1
  while i < start - 1 + span {
    window.write_char(refseq.unsafe_get(i).unsafe_to_char())
    i = i + 1
  }
  cram_md5(v3_upper(window.to_string()))
}

///|
fn v3_cigar_all_match(rec : BamRecord) -> Bool {
  let mut ok = true
  let mut i = 0
  while i < rec.cigar.length() {
    let op = rec.cigar[i].op
    if op != BamCigarOp::Match && op != BamCigarOp::Equal {
      ok = false
    }
    i = i + 1
  }
  ok
}

///|
fn v3_ref_consumed(rec : BamRecord) -> Int32 {
  let mut n = 0
  let mut i = 0
  while i < rec.cigar.length() {
    let e = rec.cigar[i]
    if e.op == BamCigarOp::Match || e.op == BamCigarOp::Equal {
      n = n + e.length
    }
    i = i + 1
  }
  n
}

///|
/// Write a standard CRAM 3.0 stream from a BAM file (stage-1 subset).
pub fn bam_to_cram_v3(
  bam : BamFile,
  reference~ : String,
) -> String raise CramError {
  let ref_seqs : Map[String, String] = Map([])
  for r in parse_fasta(reference) {
    ref_seqs.set(r.id, v3_upper(r.seq.to_string()))
  }
  let out = StringBuilder()
  // ---- file definition (CRAM 3.0, 20-byte file id) ----
  out.write_string("CRAM")
  v3_u8(out, 3)
  v3_u8(out, 0)
  let mut fi = 0
  while fi < 20 {
    v3_u8(out, 0)
    fi = fi + 1
  }
  // ---- SAM header container ----
  let htext = v3_augment_header(bam, ref_seqs)
  let raw_hdr = StringBuilder()
  let htext_nl = if htext.length() == 0 ||
    htext.unsafe_get(htext.length() - 1).unsafe_to_char() != '\n' {
    htext + "\n"
  } else {
    htext
  }
  v3_u32_le(raw_hdr, htext_nl.length())
  raw_hdr.write_string(htext_nl)
  let hdr_raw = raw_hdr.to_string()
  let hdr_gz = gzip_compress(hdr_raw)
  let b0 = v3_block(1, 0, 0, hdr_gz, hdr_raw.length())
  let eof_payload = StringBuilder()
  v3_append_bytes(eof_payload, v3_eof_marker())
  let b1 = v3_block(0, 0, 0, eof_payload.to_string(), 104)
  let hdr_len = b0.length() + b1.length()
  out.write_string(
    v3_container_header(hdr_len, 0, 0, 0, 0, 0, 0, 2, [0, b0.length()]),
  )
  out.write_string(b0)
  out.write_string(b1)
  // ---- data containers, one per reference id ----
  let ch_sb = StringBuilder()
  v3_append_bytes(ch_sb, v3_ch_payload())
  let ch_block = v3_block(0, 1, 0, ch_sb.to_string(), v3_ch_payload().length())
  let nref = bam.header.references.length()
  let mut rid = 0
  while rid < nref {
    let reads : Array[BamRecord] = []
    for rec in bam.records {
      if rec.ref_id == rid && !rec.is_unmapped() {
        reads.push(rec)
      }
    }
    if reads.length() > 0 {
      let refname = bam.header.references[rid].name
      let refseq = match ref_seqs.get(refname) {
        Some(s) => s
        None =>
          raise CramError("bam_to_cram_v3: reference \{refname} not provided")
      }
      let mut mn0 = -1
      let mut max_end = -1
      let mut total_bases = 0
      let mut prev_pos0 = -1
      let names = StringBuilder()
      let quals = StringBuilder()
      let rl_vals = StringBuilder()
      let mq_vals = StringBuilder()
      let ap_vals = StringBuilder()
      for rec in reads {
        if rec.flag != 0 {
          raise CramError(
            "bam_to_cram_v3: only flag==0 (forward mapped) reads supported",
          )
        }
        if !v3_cigar_all_match(rec) {
          raise CramError("bam_to_cram_v3: only M-only reads supported")
        }
        if rec.tags.length() > 0 {
          raise CramError("bam_to_cram_v3: tags not supported yet")
        }
        let rc = v3_ref_consumed(rec)
        if rc != rec.seq.length() {
          raise CramError("bam_to_cram_v3: read/reference length mismatch")
        }
        if rec.pos < 0 || rec.pos + rc > refseq.length() {
          raise CramError("bam_to_cram_v3: read outside reference")
        }
        let mut k = 0
        while k < rc {
          let rb = refseq.unsafe_get(rec.pos + k).to_int() & 0xFF
          let sb_ = rec.seq.unsafe_get(k).to_int() & 0xFF
          if (rb | 0x20) != (sb_ | 0x20) {
            raise CramError(
              "bam_to_cram_v3: read SEQ differs from reference (feature unsupported)",
            )
          }
          k = k + 1
        }
        if prev_pos0 >= 0 && rec.pos < prev_pos0 {
          raise CramError("bam_to_cram_v3: reads must be coordinate-sorted")
        }
        if mn0 < 0 {
          mn0 = rec.pos
        }
        let end1 = rec.pos + rc
        if end1 > max_end {
          max_end = end1
        }
        total_bases = total_bases + rc
        let ap = if prev_pos0 < 0 { rec.pos - mn0 } else { rec.pos - prev_pos0 }
        v3_itf8(ap_vals, ap)
        prev_pos0 = rec.pos
        v3_itf8(rl_vals, rc)
        v3_itf8(mq_vals, rec.mapq)
        names.write_string(rec.qname)
        v3_u8(names, 0)
        let mut q = 0
        while q < rec.qual.length() {
          let qv = (rec.qual.unsafe_get(q).to_int() & 0xFF) - 33
          v3_u8(quals, qv)
          q = q + 1
        }
      }
      let start = mn0 + 1
      let span = max_end - start + 1
      let md5 = v3_slice_md5(refseq, start, span)
      let sh = StringBuilder()
      v3_itf8(sh, rid)
      v3_itf8(sh, start)
      v3_itf8(sh, span)
      v3_itf8(sh, reads.length())
      v3_ltf8(sh, 0)
      v3_itf8(sh, 6)
      v3_itf8(sh, 5)
      v3_itf8(sh, 21)
      v3_itf8(sh, 22)
      v3_itf8(sh, 23)
      v3_itf8(sh, 11)
      v3_itf8(sh, 12)
      v3_u8(sh, 0xFF)
      v3_u8(sh, 0xFF)
      v3_u8(sh, 0xFF)
      v3_u8(sh, 0xFF)
      v3_u8(sh, 0x0F)
      v3_append_bytes(sh, md5)
      let sh_str = sh.to_string()
      let sh_block = v3_block(0, 2, 0, sh_str, sh_str.length())
      let core_block = v3_block(0, 5, 0, "", 0)
      let rl_str = rl_vals.to_string()
      let mq_str = mq_vals.to_string()
      let ap_str = ap_vals.to_string()
      let rn_str = names.to_string()
      let qs_str = quals.to_string()
      let rl_block = v3_block(0, 4, 21, rl_str, rl_str.length())
      let mq_block = v3_block(0, 4, 22, mq_str, mq_str.length())
      let ap_block = v3_block(0, 4, 23, ap_str, ap_str.length())
      let rn_block = v3_block(0, 4, 11, rn_str, rn_str.length())
      let qs_block = v3_block(0, 4, 12, qs_str, qs_str.length())
      let blocks = ch_block +
        sh_block +
        core_block +
        rl_block +
        mq_block +
        ap_block +
        rn_block +
        qs_block
      out.write_string(
        v3_container_header(
          blocks.length(),
          rid,
          start,
          span,
          reads.length(),
          0,
          total_bases,
          8,
          [ch_block.length()],
        ),
      )
      out.write_string(blocks)
    }
    rid = rid + 1
  }
  // ---- EOF container ----
  let eofc = StringBuilder()
  v3_append_bytes(eofc, v3_eof_container())
  out.write_string(eofc.to_string())
  out.to_string()
}

///|
fn v3_md5_hex(bytes : Array[Int32]) -> String {
  let hexchars = "0123456789abcdef"
  let sb = StringBuilder()
  for b in bytes {
    sb.write_char(hexchars.unsafe_get((b >> 4) & 0xF).unsafe_to_char())
    sb.write_char(hexchars.unsafe_get(b & 0xF).unsafe_to_char())
  }
  sb.to_string()
}

///|
/// Rebuild the SAM header with @SQ lines (with M5 = uppercase reference MD5)
/// derived from the BAM references, so samtools can associate the external
/// reference when decoding SEQ. Non-@SQ lines from the original header text
/// are preserved.
fn v3_augment_header(bam : BamFile, ref_seqs : Map[String, String]) -> String {
  let out = StringBuilder()
  for line in bam.header.text.split("\n").to_array() {
    let ls = line.to_owned()
    if ls.length() == 0 {
      continue
    }
    if ls.has_prefix("@SQ") {
      continue
    }
    out.write_string(ls)
    out.write_char('\n')
  }
  for r in bam.header.references {
    out.write_string("@SQ\tSN:" + r.name + "\tLN:" + r.length.to_string())
    match ref_seqs.get(r.name) {
      Some(seq) => out.write_string("\tM5:" + v3_md5_hex(cram_md5(seq)))
      None => ()
    }
    out.write_char('\n')
  }
  out.to_string()
}
