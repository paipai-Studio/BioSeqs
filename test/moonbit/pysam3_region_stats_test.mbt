///|
/// Tests for pysam3_region_stats: count_coverage (CIGAR walk, quality
/// threshold, N skip) and idxstats (mapped/unmapped/paired + star row).

// --- helpers -----------------------------------------------------------------

///|
/// 构造单 read (全 M CIGAR, 无质量过滤).
fn stp_test_read(
  pos : Int32,
  seq : String,
  qual~ : String = "",
  cigar~ : Array[(Int32, Int32)]? = None,
  flag~ : Int32 = 0,
  ref_id~ : Int32 = 0,
) -> @src.Pysam3RegionRead {
  // cigar None → 单段全 M (长度 = seq 长度)
  let ops : Array[(Int32, Int32)] = match cigar {
    Some(ops) => ops
    None => [(0, seq.length())]
  }
  let qual_full = if qual == "" {
    // 全 Q20 (char = 20 + 33 = '5')
    let sb = StringBuilder()
    let mut i = 0
    while i < seq.length() {
      sb.write_string("5")
      i = i + 1
    }
    sb.to_string()
  } else {
    qual
  }
  @src.Pysam3RegionRead::{
    ref_id,
    pos,
    flag,
    seq,
    qual: qual_full,
    cigar_ops: ops,
  }
}

// --- count_coverage ----------------------------------------------------------

///|
test "pysam3_count_coverage_basic" {
  // 单 read 全 M 覆盖 [0,10): 每位各通道 1 次
  let reads : Array[@src.Pysam3RegionRead] = [
    stp_test_read(0, "ACGTACGTAC"),
  ]
  let m = @src.pysam3_count_coverage(reads, start=0, end=10).unwrap()
  assert_eq(m.length, 10)
  assert_eq(m.reads_used, 1)
  // A 在 pos0/pos4/pos8 → 3; C 在 pos1/5/9 → 3; G pos2/6 → 2; T pos3/7 → 2
  assert_eq(m.a[0], 1)
  assert_eq(m.c[1], 1)
  assert_eq(m.g[2], 1)
  assert_eq(m.t[3], 1)
  assert_eq(m.a[4], 1)
  let (sa, sc, sg, st) = m.channel_totals()
  assert_eq(sa, 3)
  assert_eq(sc, 3)
  assert_eq(sg, 2)
  assert_eq(st, 2)
}

///|
test "pysam3_count_coverage_two_reads_overlap" {
  // 两 read 重叠 [0,5): 同碱基叠加 → 每位 2
  let reads : Array[@src.Pysam3RegionRead] = [
    stp_test_read(0, "AAAAA"),
    stp_test_read(0, "AAAAA"),
  ]
  let m = @src.pysam3_count_coverage(reads, start=0, end=5).unwrap()
  let mut i = 0
  while i < 5 {
    assert_eq(m.a[i], 2)
    i = i + 1
  }
  assert_eq(m.reads_used, 2)
}

///|
test "pysam3_count_coverage_cigar_deletion" {
  // CIGAR 2M3D5M: D 区段 [2,5) 无计数, ref_pos 跳过
  let reads : Array[@src.Pysam3RegionRead] = [
    stp_test_read(
      0,
      "ACGTA",
      cigar=Some([(0, 2), (2, 3), (0, 5)]),
    ),
  ]
  let m = @src.pysam3_count_coverage(reads, start=0, end=10).unwrap()
  assert_eq(m.length, 10)
  // [0,2) 有 A 计数
  assert_eq(m.a[0], 1)
  assert_eq(m.c[1], 1)
  // [2,5) (D 区) 无计数
  assert_eq(m.a[2], 0)
  assert_eq(m.a[3], 0)
  // [5,10) 有 G 计数 (seq "ACGTA" 后 5 位 = G T A? seq=ACGTA: read_idx 2..=6 →
  // seq[2]=G seq[3]=T seq[4]=A + 越界 (CIGAR M5 > seq 剩余 3) — 边界防护:
  // read_idx >= seq.length() 不计
  assert_eq(m.g[5], 1)
  // read 消耗尽后 [8,10) 无计数
  assert_eq(m.a[8], 0)
}

///|
test "pysam3_count_coverage_quality_threshold" {
  // qual "5" = Q20; threshold 25 → 全部过滤
  let reads : Array[@src.Pysam3RegionRead] = [
    stp_test_read(0, "AAAAA"),
  ]
  let m = @src.pysam3_count_coverage(reads, start=0, end=5, quality_threshold=25).unwrap()
  assert_eq(m.reads_used, 0)
  assert_eq(m.a[0], 0)
  // threshold 15 → 保留 (Q20 >= 15)
  let m2 = @src.pysam3_count_coverage(reads, start=0, end=5, quality_threshold=15).unwrap()
  assert_eq(m2.a[0], 1)
}

///|
test "pysam3_count_coverage_n_skipped" {
  // N 碱基不计入四通道
  let reads : Array[@src.Pysam3RegionRead] = [
    stp_test_read(0, "ANANA"),
  ]
  let m = @src.pysam3_count_coverage(reads, start=0, end=5).unwrap()
  assert_eq(m.a[0], 1)
  assert_eq(m.c[1], 0)
  assert_eq(m.a[2], 1)
  assert_eq(m.t[4], 0)
}

///|
test "pysam3_count_coverage_soft_clip_and_offset" {
  // SoftClip 消耗 read 不消耗 ref: 4S6M → ref [0,6) 只统计 M 部分
  let reads : Array[@src.Pysam3RegionRead] = [
    stp_test_read(0, "AAAACCCCCC", cigar=Some([(4, 4), (0, 6)])),
  ]
  let m = @src.pysam3_count_coverage(reads, start=0, end=6).unwrap()
  assert_eq(m.length, 6)
  assert_eq(m.a[0], 0)
  assert_eq(m.c[2], 1)
  // 插入区段外: read pos=2, 6M 覆盖 [2,8) — [0,2) 无计数
  let reads2 : Array[@src.Pysam3RegionRead] = [
    stp_test_read(2, "CCCCCC", cigar=Some([(0, 6)])),
  ]
  let m2 = @src.pysam3_count_coverage(reads2, start=0, end=6).unwrap()
  assert_eq(m2.a[0], 0)
  assert_eq(m2.c[4], 1)
  // read 覆盖 [2,8) 超出区段 [0,6) — 截断后 g[5]=0 (read 剩余部分不计)
  assert_eq(m2.g[5], 0)
}

///|
test "pysam3_count_coverage_edge_cases" {
  // 空区段 → None
  let reads : Array[@src.Pysam3RegionRead] = [stp_test_read(0, "AAAAA")]
  assert_true(@src.pysam3_count_coverage(reads, start=5, end=5) is None)
  // 未比对 read (FUNMAP) 跳过
  let unmapped = stp_test_read(0, "AAAAA", flag=4)
  let reads2 : Array[@src.Pysam3RegionRead] = [unmapped]
  let m = @src.pysam3_count_coverage(reads2, start=0, end=5).unwrap()
  assert_eq(m.reads_used, 0)
  assert_eq(m.a[0], 0)
}

// --- idxstats ----------------------------------------------------------------

///|
test "pysam3_index_statistics_basic" {
  // 2 参考序列: chr1 len 100, chr2 len 50
  let refs : Array[(String, Int32)] = [("chr1", 100), ("chr2", 50)]
  let reads : Array[@src.Pysam3RegionRead] = [
    stp_test_read(0, "AAAAA", ref_id=0),
    stp_test_read(0, "AAAAA", ref_id=0),
    stp_test_read(10, "AAAAA", ref_id=0),
    stp_test_read(0, "AAAAA", ref_id=1, flag=4),
    stp_test_read(0, "AAAAA", ref_id=1),
  ]
  let stats = @src.pysam3_index_statistics_from_reads(reads, refs=refs)
  assert_eq(stats.length(), 3)
  // chr1: mapped 3, unmapped 0, paired 0
  assert_eq(stats[0].ref_name, "chr1")
  assert_eq(stats[0].ref_len, 100)
  assert_eq(stats[0].mapped, 3)
  assert_eq(stats[0].unmapped, 0)
  // chr2: mapped 1, unmapped 1
  assert_eq(stats[1].mapped, 1)
  assert_eq(stats[1].unmapped, 1)
  // 星号行
  assert_eq(stats[2].ref_name, "*")
  assert_eq(stats[2].mapped, 0)
}

///|
test "pysam3_index_statistics_paired_and_star" {
  let refs : Array[(String, Int32)] = [("chr1", 100)]
  let reads : Array[@src.Pysam3RegionRead] = [
    stp_test_read(0, "AAAAA", ref_id=0, flag=1),        // paired
    stp_test_read(0, "AAAAA", ref_id=0, flag=1 | 4),    // paired + unmapped
    stp_test_read(0, "AAAAA", ref_id=-1, flag=4),       // 星号 unmapped
  ]
  let stats = @src.pysam3_index_statistics_from_reads(reads, refs=refs)
  assert_eq(stats.length(), 2)
  // chr1: paired 2, mapped 1, unmapped 1
  assert_eq(stats[0].paired, 2)
  assert_eq(stats[0].mapped, 1)
  assert_eq(stats[0].unmapped, 1)
  // 星号行: unmapped 1
  assert_eq(stats[1].ref_name, "*")
  assert_eq(stats[1].unmapped, 1)
}

///|
test "pysam3_index_statistics_to_text" {
  let refs : Array[(String, Int32)] = [("chr1", 100)]
  let reads : Array[@src.Pysam3RegionRead] = [
    stp_test_read(0, "AAAAA", ref_id=0),
  ]
  let stats = @src.pysam3_index_statistics_from_reads(reads, refs=refs)
  let text = @src.Pysam3IndexStat::to_text(stats)
  // samtools idxstats 格式: name\tlen\tmapped\tunmapped
  assert_true(text.contains("chr1\t100\t1\t0\n"))
  assert_true(text.contains("*\t0\t0\t0\n"))
}

// --- BamRecord adapter (编译覆盖; 构造走 parse 流程) -------------------------

///|
test "pysam3_bam_adapter_smoke" {
  // 适配器入口以空输入冒烟 (BamRecord 构造需 parse 流程, 跨包受限)
  let reads : Array[@src.BamRecord] = []
  let m = @src.pysam3_count_coverage_from_bam(reads, start=0, end=10)
  assert_eq(m.unwrap().reads_used, 0)
  let stats = @src.pysam3_index_statistics([], header=@src.BamHeader::from_text(""))
  // 无参考 header → 仅星号行
  assert_eq(stats.length(), 1)
  assert_eq(stats[0].ref_name, "*")
}
