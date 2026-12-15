///|
/// Tests for variant_effect（第 43 项，SnpEff/VEP 教学级对照）——
/// SNV 注解（错义/同义/无义）/移码/HGVS/区间注释映射/容错。

///|
/// CDS fixture："ATGAAATTTGGGCCCTAT"——密码子 [ATG(M), AAA(K), TTT(F),
/// GGG(G), CCC(P), TAT(Y)]，18 nt。
fn vep_fixture_cds() -> String {
  "ATGAAATTTGGGCCCTAT"
}

// --- SNV 注解（错义/同义/无义）------------------------------------------------

///|
test "vep_annotate_snv_missense" {
  // pos=4（密码子 1=AAA 的偏移 1）alt='C'：AAA→ACA → K→T 错义
  let r = @src.vep_annotate_snv(vep_fixture_cds(), 4, 'C').unwrap()
  match r.kind {
    Missense => ()
    _ => fail("expect Missense")
  }
  assert_eq(r.hgvs_c, "c.5A>C")
  assert_eq(r.hgvs_p, "p.Lys2Thr")
  assert_eq(r.codon_ref, "AAA")
  assert_eq(r.codon_alt, "ACA")
  assert_eq(r.codon_offset, 1)
  assert_eq(r.aa_pos, 2)
  assert_eq(r.aa_ref, "K")
  assert_eq(r.aa_alt, "T")
}

///|
test "vep_annotate_snv_synonymous" {
  // pos=5（密码子 1=AAA 的偏移 2）alt='G'：AAA→AAG → K→K 同义
  let r = @src.vep_annotate_snv(vep_fixture_cds(), 5, 'G').unwrap()
  match r.kind {
    Synonymous => ()
    _ => fail("expect Synonymous")
  }
  assert_eq(r.hgvs_c, "c.6A>G")
  assert_eq(r.hgvs_p, "p.Lys2Lys")
}

///|
test "vep_annotate_snv_nonsense" {
  // pos=3（密码子 1=AAA 的偏移 0）alt='T'：AAA→TAA → K→Ter 无义
  let r = @src.vep_annotate_snv(vep_fixture_cds(), 3, 'T').unwrap()
  match r.kind {
    Nonsense => ()
    _ => fail("expect Nonsense")
  }
  assert_eq(r.hgvs_c, "c.4A>T")
  assert_eq(r.hgvs_p, "p.Lys2Ter")
  // 无义时 aa_alt 为空串（终止不归属氨基酸）
  assert_eq(r.aa_alt, "")
}

// --- 移码 ----------------------------------------------------------------------

///|
test "vep_annotate_frameshift_del" {
  // del 1bp → 移码（net=-1 % 3 ≠ 0）
  let r = @src.vep_annotate_frameshift(vep_fixture_cds(), 3).unwrap()
  match r.kind {
    Frameshift => ()
    _ => fail("expect Frameshift")
  }
  assert_eq(r.hgvs_c, "c.4del")
  assert_true(r.aa_ref == "")
}

///|
test "vep_annotate_frameshift_dup_and_inframe" {
  // dup 1bp → 移码（net=+1）
  let r = @src.vep_annotate_frameshift(
    vep_fixture_cds(),
    3,
    ref_len=1,
    dup=true,
  ).unwrap()
  match r.kind {
    Frameshift => ()
    _ => fail("expect Frameshift")
  }
  assert_eq(r.hgvs_c, "c.4dup")
  // del 3bp（3 的倍数）→ 非 3 倍数检查 → Other（教学级不展开氨基酸）
  let r3 = @src.vep_annotate_frameshift(vep_fixture_cds(), 3, ref_len=3).unwrap()
  match r3.kind {
    Other => ()
    _ => fail("expect Other")
  }
  assert_eq(r3.hgvs_c, "c.4del3")
}

// --- HGVS / 区间注释映射 ---------------------------------------------------------

///|
test "vep_hgvs_genomic" {
  assert_eq(@src.vep_hgvs_genomic(100, "A", "G"), "g.100A>G")
}

///|
test "vep_region_classify_anchors" {
  let exons = [(10, 20), (30, 40)]
  // exon 内
  assert_eq(@src.vep_region_classify(15, exons=exons), "exon")
  assert_eq(@src.vep_region_classify(10, exons=exons), "exon")
  assert_eq(@src.vep_region_classify(40, exons=exons), "exon")
  // intron（两 exon 之间）
  assert_eq(@src.vep_region_classify(25, exons=exons), "intron")
  // upstream / downstream
  assert_eq(@src.vep_region_classify(5, exons=exons), "upstream")
  assert_eq(@src.vep_region_classify(45, exons=exons), "downstream")
  // 空 exons → intergenic
  let empty : Array[(Int32, Int32)] = []
  assert_eq(@src.vep_region_classify(15, exons=empty), "intergenic")
}

// --- 容错 ---------------------------------------------------------------------

///|
test "vep_annotate_snv_edge_cases" {
  let cds = vep_fixture_cds()
  // pos 越界 → None
  assert_true(@src.vep_annotate_snv(cds, 999, 'A') is None)
  assert_true(@src.vep_annotate_snv(cds, -1, 'A') is None)
  // ref == alt 非变异 → None
  assert_true(@src.vep_annotate_snv(cds, 0, 'A') is None)
  // 非 ACGT 碱基（N）→ None
  let cds_n = "NTGAAATTTGGGCCCTAT"
  assert_true(@src.vep_annotate_snv(cds_n, 0, 'G') is None)
}