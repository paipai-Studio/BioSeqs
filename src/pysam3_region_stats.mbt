/// pysam3_region_stats.mbt — HTS 区段统计: count_coverage + idxstats.
///
/// 对应 pysam:
/// - `AlignmentFile.count_coverage(contig, start, stop, quality_threshold)` —
///   区段内逐参考位点的 ACGT 四通道覆盖度矩阵 (碱基质量阈值过滤);
/// - `AlignmentFile.get_index_statistics()` — 每参考序列的
///   mapped/unmapped/paired 计数 (samtools idxstats 语义) + 星号行.
///
/// 数据模型: 轻量自持 read 结构 `Pysam3RegionRead` (pub(all), 测试/demo
/// 可直接构造), 另提供 BamRecord 适配器 (`pysam3_count_coverage_from_bam`
/// / `pysam3_index_statistics`) 供 BAM 栈调用.
///
/// CIGAR op 编码 (与 Pysam3PileupAlign.cigar_ops 一致):
/// 0=M 1=I 2=D 3=N 4=S 5=H 6=P 7== 8=X.
///
/// 诚实声明 (与 pysam 真实现的差距):
/// - count_coverage 的 read 回调仅支持质量阈值过滤 (pysam 支持
///   read_callback/arms 任意回调);
/// - 逐位走查 O(∑read span), 无 BAQ/deep_coverage 加速;
/// - N 碱基不计入四通道 (pysam 同语义);
/// - idxstats 的 unmapped 星号行统计为教学级 (真 samtools 依赖索引
///   元数据, 此处从 reads 直接统计);
/// - 筛查/教学级定位.

// ---------------------------------------------------------------------------
// 数据模型
// ---------------------------------------------------------------------------

///|
/// 区段统计用的轻量 read (测试/demo 直接构造).
pub(all) struct Pysam3RegionRead {
  /// 参考下标 (0-based; -1 = 未比对/星号).
  ref_id : Int32
  /// 参考左端 (0-based).
  pos : Int32
  /// BAM flag.
  flag : Int32
  /// read 碱基 (存储方向, 与 CIGAR 对齐).
  seq : String
  /// 碱基质量 (Phred+33, 与 seq 等长).
  qual : String
  /// CIGAR 操作列表 ((op, len)).
  cigar_ops : Array[(Int32, Int32)]
}

///|
/// ACGT 四通道逐位覆盖度矩阵.
pub(all) struct Pysam3CoverageMatrix {
  /// 区段起点 (0-based).
  start : Int32
  /// 区段长度.
  length : Int32
  /// A 通道逐位计数.
  a : Array[Int32]
  /// C 通道逐位计数.
  c : Array[Int32]
  /// G 通道逐位计数.
  g : Array[Int32]
  /// T 通道逐位计数.
  t : Array[Int32]
  /// 参与统计的 reads 数 (有贡献碱基的).
  reads_used : Int32
}

///|
/// 单参考序列的 idxstats 条目.
pub(all) struct Pysam3IndexStat {
  /// 参考序列名 ("*" 为星号行).
  ref_name : String
  /// 参考长度 (星号行 0).
  ref_len : Int32
  /// 比对上的 reads 数 (flag 无 UNMAP).
  mapped : Int32
  /// 未比对的 reads 数 (flag 有 UNMAP).
  unmapped : Int32
  /// 成对 reads 数 (flag 有 PAIRED).
  paired : Int32
}

// ---------------------------------------------------------------------------
// count_coverage
// ---------------------------------------------------------------------------

///|
/// 单碱基 → 通道下标 (A=0/C=1/G=2/T=3; 其余 -1 不计).
fn pysam3_base_channel(base : String) -> Int32 {
  if base == "A" || base == "a" {
    0
  } else if base == "C" || base == "c" {
    1
  } else if base == "G" || base == "g" {
    2
  } else if base == "T" || base == "t" {
    3
  } else {
    -1
  }
}

///|
/// 单 read 的 CIGAR 走查: 对 [start, end) 区段内的参考位点累加四通道.
/// 返回该 read 是否有贡献.
fn pysam3_coverage_walk(
  read : Pysam3RegionRead,
  start : Int32,
  end_ : Int32,
  quality_threshold : Int32,
  a : Array[Int32],
  c : Array[Int32],
  g : Array[Int32],
  t : Array[Int32],
) -> Bool {
  if bam_flag_has(read.flag, BAM_FUNMAP) {
    return false
  }
  let mut contributed = false
  let mut ref_pos = read.pos
  let mut read_idx = 0
  let channels : Array[Array[Int32]] = [a, c, g, t]
  let n_pairs = read.cigar_ops.length()
  let mut ci = 0
  while ci < n_pairs {
    let (op, oplen) = read.cigar_ops[ci]
    match op {
      0 => {
        // M: 逐位比对 (ref 与 read 均消耗)
        let mut j = 0
        while j < oplen {
          if ref_pos >= start && ref_pos < end_ {
            if read_idx < read.seq.length() {
              let base = read.seq
                .unsafe_get(read_idx)
                .unsafe_to_char()
                .to_string()
              let ch = pysam3_base_channel(base)
              if ch >= 0 {
                // 质量阈值过滤 (Phred+33)
                let mut pass = true
                if read_idx < read.qual.length() {
                  let q = read.qual.unsafe_get(read_idx).to_int() - 33
                  if q < quality_threshold {
                    pass = false
                  }
                }
                if pass {
                  channels[ch][ref_pos - start] = channels[ch][ref_pos - start] +
                    1
                  contributed = true
                }
              }
            }
          }
          ref_pos = ref_pos + 1
          read_idx = read_idx + 1
          j = j + 1
        }
      }
      7 => {
        // = 同 M
        let mut j = 0
        while j < oplen {
          if ref_pos >= start && ref_pos < end_ {
            if read_idx < read.seq.length() {
              let base = read.seq
                .unsafe_get(read_idx)
                .unsafe_to_char()
                .to_string()
              let ch = pysam3_base_channel(base)
              if ch >= 0 {
                let mut pass = true
                if read_idx < read.qual.length() {
                  let q = read.qual.unsafe_get(read_idx).to_int() - 33
                  if q < quality_threshold {
                    pass = false
                  }
                }
                if pass {
                  channels[ch][ref_pos - start] = channels[ch][ref_pos - start] +
                    1
                  contributed = true
                }
              }
            }
          }
          ref_pos = ref_pos + 1
          read_idx = read_idx + 1
          j = j + 1
        }
      }
      8 => {
        // X 同 M
        let mut j = 0
        while j < oplen {
          if ref_pos >= start && ref_pos < end_ {
            if read_idx < read.seq.length() {
              let base = read.seq
                .unsafe_get(read_idx)
                .unsafe_to_char()
                .to_string()
              let ch = pysam3_base_channel(base)
              if ch >= 0 {
                let mut pass = true
                if read_idx < read.qual.length() {
                  let q = read.qual.unsafe_get(read_idx).to_int() - 33
                  if q < quality_threshold {
                    pass = false
                  }
                }
                if pass {
                  channels[ch][ref_pos - start] = channels[ch][ref_pos - start] +
                    1
                  contributed = true
                }
              }
            }
          }
          ref_pos = ref_pos + 1
          read_idx = read_idx + 1
          j = j + 1
        }
      }
      1 =>
        // I: 仅消耗 read
        read_idx = read_idx + oplen
      4 =>
        // S: 仅消耗 read
        read_idx = read_idx + oplen
      2 =>
        // D: 仅消耗 ref
        ref_pos = ref_pos + oplen
      3 =>
        // N: 仅消耗 ref
        ref_pos = ref_pos + oplen
      _ => ()
      // H/P: 无消耗
    }
    ci = ci + 1
  }
  contributed
}

///|
/// count_coverage (pysam 同语义): 区段 [start, end) 内逐参考位点的
/// ACGT 四通道覆盖度矩阵. 碱基质量 < `quality_threshold` 的不计入;
/// N 碱基不计入; 未比对 reads 跳过.
pub fn pysam3_count_coverage(
  reads : Array[Pysam3RegionRead],
  start~ : Int32,
  end~ : Int32,
  quality_threshold~ : Int32 = 15,
) -> Pysam3CoverageMatrix? {
  let n = end - start
  if n <= 0 {
    return None
  }
  let a : Array[Int32] = Array::make(n.to_int(), 0)
  let c : Array[Int32] = Array::make(n.to_int(), 0)
  let g : Array[Int32] = Array::make(n.to_int(), 0)
  let t : Array[Int32] = Array::make(n.to_int(), 0)
  let mut reads_used = 0
  for read in reads {
    let contributed = pysam3_coverage_walk(
      read, start, end, quality_threshold, a, c, g, t,
    )
    if contributed {
      reads_used = reads_used + 1
    }
  }
  Some(Pysam3CoverageMatrix::{ start, length: n, a, c, g, t, reads_used, })
}

///|
/// 区段覆盖度摘要文本 (每通道总数).
pub fn Pysam3CoverageMatrix::channel_totals(
  self : Pysam3CoverageMatrix,
) -> (Int32, Int32, Int32, Int32) {
  let mut sa = 0
  let mut sc = 0
  let mut sg = 0
  let mut st = 0
  let mut i = 0
  while i < self.length {
    sa = sa + self.a[i]
    sc = sc + self.c[i]
    sg = sg + self.g[i]
    st = st + self.t[i]
    i = i + 1
  }
  (sa, sc, sg, st)
}

// ---------------------------------------------------------------------------
// get_index_statistics (idxstats 语义)
// ---------------------------------------------------------------------------

///|
/// idxstats 统计: 每参考序列的 mapped/unmapped/paired 计数 + 星号行
/// (ref_id 越界与 -1 的未比对 reads). 行序与 header.references 一致,
/// 星号行追加在末尾 (samtools idxstats 惯例).
pub fn pysam3_index_statistics_from_reads(
  reads : Array[Pysam3RegionRead],
  refs~ : Array[(String, Int32)],
) -> Array[Pysam3IndexStat] {
  let n_refs = refs.length()
  // 不可变 record — 用可变计数数组累加, 最后构造 Pysam3IndexStat
  let mapped : Array[Int32] = Array::make((n_refs + 1).to_int(), 0)
  let unmapped : Array[Int32] = Array::make((n_refs + 1).to_int(), 0)
  let paired : Array[Int32] = Array::make((n_refs + 1).to_int(), 0)
  for read in reads {
    let rid = read.ref_id
    // rid 越界/-1 → 归入星号行 (下标 n_refs)
    let row_idx = if rid < 0 || rid >= n_refs { n_refs } else { rid }
    if bam_flag_has(read.flag, BAM_FUNMAP) {
      unmapped[row_idx] = unmapped[row_idx] + 1
    } else {
      mapped[row_idx] = mapped[row_idx] + 1
    }
    if bam_flag_has(read.flag, BAM_FPAIRED) {
      paired[row_idx] = paired[row_idx] + 1
    }
  }
  let out : Array[Pysam3IndexStat] = []
  let mut i = 0
  while i <= n_refs {
    let (name, length) = if i < n_refs {
      let (nm, ln) = refs[i]
      (nm, ln)
    } else {
      ("*", 0)
    }
    out.push(Pysam3IndexStat::{
      ref_name: name,
      ref_len: length,
      mapped: mapped[i],
      unmapped: unmapped[i],
      paired: paired[i],
    })
    i = i + 1
  }
  out
}

///|
/// idxstats 文本 (samtools idxstats 格式: name\tlen\tmapped\tunmapped).
pub fn Pysam3IndexStat::to_text(stats : Array[Pysam3IndexStat]) -> String {
  let sb = StringBuilder()
  for st in stats {
    sb.write_string(st.ref_name)
    sb.write_char('\t')
    sb.write_string(st.ref_len.to_string())
    sb.write_char('\t')
    sb.write_string(st.mapped.to_string())
    sb.write_char('\t')
    sb.write_string(st.unmapped.to_string())
    sb.write_char('\n')
  }
  sb.to_string()
}

// ---------------------------------------------------------------------------
// BamRecord 适配器 (BAM 栈 → 轻量结构)
// ---------------------------------------------------------------------------

///|
/// BamRecord → Pysam3RegionRead (CIGAR 元素转 (op, len) 数值编码).
fn pysam3_bam_to_region_read(record : BamRecord) -> Pysam3RegionRead {
  let cigar : Array[(Int32, Int32)] = Array(
    capacity=record.cigar.length().to_int(),
  )
  let mut i = 0
  while i < record.cigar.length().to_int() {
    let el = record.cigar[i]
    // BamCigarOp → 数值编码 (M0 I1 D2 N3 S4 H5 P6 =7 X8)
    let code : Int32 = match el.op {
      BamCigarOp::Match => 0
      BamCigarOp::Insert => 1
      BamCigarOp::Delete => 2
      BamCigarOp::Skip => 3
      BamCigarOp::SoftClip => 4
      BamCigarOp::HardClip => 5
      BamCigarOp::Pad => 6
      BamCigarOp::Equal => 7
      BamCigarOp::Diff => 8
    }
    cigar.push((code, el.length))
    i = i + 1
  }
  Pysam3RegionRead::{
    ref_id: record.ref_id,
    pos: record.pos,
    flag: record.flag,
    seq: record.seq,
    qual: record.qual,
    cigar_ops: cigar,
  }
}

///|
/// count_coverage (BamRecord 适配): BAM 栈 reads → 轻量结构 → 区段矩阵.
pub fn pysam3_count_coverage_from_bam(
  records : Array[BamRecord],
  start~ : Int32,
  end~ : Int32,
  quality_threshold~ : Int32 = 15,
) -> Pysam3CoverageMatrix? {
  let reads : Array[Pysam3RegionRead] = Array(
    capacity=records.length().to_int(),
  )
  for r in records {
    reads.push(pysam3_bam_to_region_read(r))
  }
  pysam3_count_coverage(reads, start~, end~, quality_threshold~)
}

///|
/// idxstats (BamRecord 适配).
pub fn pysam3_index_statistics(
  records : Array[BamRecord],
  header~ : BamHeader,
) -> Array[Pysam3IndexStat] {
  let reads : Array[Pysam3RegionRead] = Array(
    capacity=records.length().to_int(),
  )
  for r in records {
    reads.push(pysam3_bam_to_region_read(r))
  }
  let refs : Array[(String, Int32)] = []
  let mut i = 0
  while i < header.references.length().to_int() {
    let r = header.references[i]
    refs.push((r.name, r.length))
    i = i + 1
  }
  pysam3_index_statistics_from_reads(reads, refs~)
}
