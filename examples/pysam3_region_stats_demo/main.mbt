///|
/// pysam3_region_stats demo — HTS 区段统计: count_coverage + idxstats.
///
/// 场景: 合成 BAM reads (fixture 生成, 数据不出本机) 的区段覆盖度矩阵
/// 与 idxstats 统计 — 对应 pysam count_coverage / get_index_statistics.

///|
/// 合成一条 read: CIGAR 走查测试用 (seq 由 CIGAR 推导: M=A、D 跳过).
fn stp_demo_read(
  pos : Int32,
  seq : String,
  cigar_ops : Array[(Int32, Int32)],
  flag~ : Int32 = 0,
  ref_id~ : Int32 = 0,
) -> @src.Pysam3RegionRead {
  @src.Pysam3RegionRead::{
    ref_id,
    pos,
    flag,
    seq,
    qual: "5", // 占位 (走查按长度, 质量阈值 15 以下才过滤 — "5"=Q20 ✓)
    cigar_ops,
  }
}

///|
fn main {
  println("=== 1. count_coverage (region [10, 30)) ===")
  // 两条 read 覆盖 chr1 区段 [10, 30):
  // read A: pos=10, 20M (全 A)
  // read B: pos=18, 4M8D8M (碱基 C 段—D 区 [22,30) 跳过)
  let reads : Array[@src.Pysam3RegionRead] = [
    stp_demo_read(10, "AAAAAAAAAAAAAAAAAAAA", [(0, 20)]),
    stp_demo_read(18, "CCCCCCCC", [(0, 4), (2, 8), (0, 8)]),
  ]
  let m = @src.pysam3_count_coverage(
    reads,
    start=10,
    end=30,
    quality_threshold=10,
  ).unwrap()
  println("region [10,30): length=\{m.length} reads_used=\{m.reads_used}")
  let (ta, tc, tg, tt) = m.channel_totals()
  println("channel totals: A=\{ta} C=\{tc} G=\{tg} T=\{tt}")
  // 逐位摘要 (前 12 位)
  let mut i = 10
  while i < 22 {
    let k = i - 10
    println("  pos \{i}: A=\{m.a[k]} C=\{m.c[k]} G=\{m.g[k]} T=\{m.t[k]}")
    i = i + 1
  }

  println("\n=== 2. idxstats (samtools idxstats semantics) ===")
  let refs : Array[(String, Int32)] = [
    ("chr1", 100),
    ("chr2", 80),
    ("chrM", 20),
  ]
  let all_reads : Array[@src.Pysam3RegionRead] = [
    stp_demo_read(0, "AAAAA", [(0, 5)], ref_id=0),
    stp_demo_read(20, "CCCCC", [(0, 5)], ref_id=0),
    stp_demo_read(40, "GGGGG", [(0, 5)], ref_id=0, flag=1),
    stp_demo_read(0, "AAAAA", [(0, 5)], ref_id=1),
    stp_demo_read(10, "TTTTT", [(0, 5)], ref_id=1, flag=1),
    stp_demo_read(0, "AAAAA", [(0, 5)], ref_id=1, flag=1 | 4),
    stp_demo_read(0, "AAAAA", [(0, 5)], ref_id=-1, flag=4),
  ]
  let stats = @src.pysam3_index_statistics_from_reads(all_reads, refs~)
  println(@src.Pysam3IndexStat::to_text(stats))
  // idxstats 文本逐行 (星号行 = 未比对无参考)

  println("=== 3. BamRecord adapter smoke (parse 流程衔接) ===")
  let empty : Array[@src.BamRecord] = []
  match @src.pysam3_count_coverage_from_bam(empty, start=0, end=10) {
    Some(m) => println("from_bam: reads_used=\{m.reads_used} (空输入)")
    None => println("from_bam: None")
  }
  let stats2 = @src.pysam3_index_statistics(
    [],
    header=@src.BamHeader::from_text(""),
  )
  println(
    "idxstats (empty header): \{stats2.length()} rows (星号行=\{stats2[0].ref_name})",
  )
}
