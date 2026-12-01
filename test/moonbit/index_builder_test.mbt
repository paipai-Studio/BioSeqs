///|
/// Tests for the incremental BAI / tabix / CSI builders. Each builder must
/// produce byte-identical indexes to the `build_*_from_bgzf` helpers, and must
/// accept records in multiple batches (append semantics).

///|
fn index_builder_strip_eol(s : String) -> String {
  let mut end = s.length()
  while end > 0 {
    let c = s.unsafe_get(end - 1).to_int()
    if c == '\n'.to_int() || c == '\r'.to_int() {
      end = end - 1
    } else {
      break
    }
  }
  s[0:end].to_owned()
}

///|
test "bai_builder_matches_streaming_build" {
  let raw = @src.base64_decode(test_bam_base64)
  let bgzf = @src.bgzf_compress(raw) catch { _ => abort("compress") }
  let expected = @src.serialize_bai(
    @src.build_bai_from_bgzf(bgzf) catch {
      _ => abort("build_bai")
    },
  )
  let reader = @src.BamRecordReader::open(bgzf) catch { _ => abort("open") }
  let builder = @src.BaiIndexBuilder::new(reader.header())
  let recs : Array[@src.BamRecord] = []
  let begs : Array[Int64] = []
  let ends : Array[Int64] = []
  try {
    while true {
      let vo_beg = reader.tell()
      match reader.next() {
        Some(rec) => {
          recs.push(rec)
          begs.push(vo_beg)
          ends.push(reader.tell())
        }
        None => break
      }
    }
  } catch {
    _ => abort("read")
  }
  let half = recs.length() / 2
  for i = 0; i < half; i = i + 1 {
    builder.add(recs[i], begs[i], ends[i])
  }
  for i = half; i < recs.length(); i = i + 1 {
    builder.add(recs[i], begs[i], ends[i])
  }
  assert_eq(@src.serialize_bai(builder.finish()), expected)
}

///|
test "tabix_builder_matches_streaming_build" {
  let text = "##fileformat=VCFv4.2\n" +
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
    "chr1\t100\t.\tA\tC\t30\tPASS\t.\n" +
    "chr1\t200\t.\tG\tT\t30\tPASS\t.\n"
  let bgzf = @src.bgzf_compress(text) catch { _ => abort("compress") }
  let expected = @src.serialize_tabix(
    @src.build_tabix_index_from_bgzf(bgzf, format=2) catch {
      _ => abort("build_tabix")
    },
  )
  let reader = @src.BgzfReader::new(bgzf) catch { _ => abort("open") }
  let builder = @src.TabixIndexBuilder::new(format=2, col_seq=1, col_beg=2)
  try {
    while true {
      let vo_beg = reader.tell()
      let line = reader.readline()
      if line.length() == 0 {
        break
      }
      let vo_end = reader.tell()
      let t = index_builder_strip_eol(line)
      if t.length() == 0 || t.unsafe_get(0).to_int() == '#'.to_int() {
        continue
      }
      let fields = t.split("\t").to_array()
      let s = if fields[1].to_owned() == "100" { 100 } else { 200 }
      builder.add(fields[0].to_owned(), s, s, vo_beg, vo_end)
    }
  } catch {
    _ => abort("read")
  }
  assert_eq(@src.serialize_tabix(builder.finish()), expected)
}

///|
test "csi_builder_matches_streaming_build" {
  let raw = bcf_fixture()
  let bgzf = @src.bgzf_compress(raw) catch { _ => abort("compress") }
  let expected = @src.serialize_csi(
    @src.build_csi_from_bgzf(bgzf) catch {
      _ => abort("build_csi")
    },
  )
  let reader = @src.BcfRecordReader::open(bgzf) catch { _ => abort("open") }
  let builder = @src.CsiIndexBuilder::new(reader.header())
  let recs : Array[@src.BcfRecord] = []
  let begs : Array[Int64] = []
  let ends : Array[Int64] = []
  try {
    while true {
      let vo_beg = reader.tell()
      match reader.next() {
        Some(rec) => {
          recs.push(rec)
          begs.push(vo_beg)
          ends.push(reader.tell())
        }
        None => break
      }
    }
  } catch {
    _ => abort("read")
  }
  // Append one record per "batch" to exercise the incremental interface.
  for i = 0; i < recs.length(); i = i + 1 {
    builder.add(recs[i], begs[i], ends[i])
  }
  assert_eq(@src.serialize_csi(builder.finish()), expected)
}
