///|
/// Tests for pysam3_variant_header: VariantHeader record iteration /
/// removal / normalized rewrite / reheader / record↔header reference
/// validation (第 16 项).

// --- fixture -----------------------------------------------------------------

///|
/// VCF with a fully declared header (2 INFO / 1 FILTER / 1 FORMAT / 1 contig
/// / 1 sample) and two records.
fn vh_fixture_vcf() -> String {
  let lines = [
    "##fileformat=VCFv4.2", "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total Depth\">",
    "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency\">", "##FILTER=<ID=LowQual,Description=\"Low quality\">",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">", "##contig=<ID=chr1,length=1000>",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1", "chr1\t100\t.\tA\tG\t.\tPASS\tDP=10\tGT\t0/1",
    "chr1\t200\t.\tG\tA\t.\tLowQual\tDP=3\tGT\t1/1",
  ]
  let sb = StringBuilder()
  for i = 0; i < lines.length(); i = i + 1 {
    if i > 0 {
      sb.write_char('\n')
    }
    sb.write_string(lines[i])
  }
  sb.to_string()
}

// --- record iteration ---------------------------------------------------------

///|
test "vh_records_all_and_filtered" {
  let vcf = @src.parse_vcf(vh_fixture_vcf())
  let header = vcf.header()
  // 全部 meta records: fileformat + 2 INFO + FILTER + FORMAT + contig = 6
  assert_eq(header.records().length(), 6)
  assert_eq(header.records(key="INFO").length(), 2)
  assert_eq(header.records(key="FILTER").length(), 1)
  assert_eq(header.records(key="contig").length(), 1)
  assert_eq(header.num_records(key="INFO"), 2)
  assert_eq(header.num_records(), 6)
  // 首条 record 为 fileformat
  assert_eq(header.records()[0].key, "fileformat")
  // INFO record 的 tags 可读 (parse 原样字面量, Description 带引号)
  let info_rec = header.records(key="INFO")[0]
  assert_eq(info_rec.tags.get("ID"), Some("DP"))
  assert_eq(info_rec.tags.get("Number"), Some("1"))
}

// --- to_lines / to_text (规范回写) --------------------------------------------

///|
test "vh_add_and_to_lines" {
  let header = @src.VariantHeader::new()
    .add_contig("chr2", 500)
    .add_info("DP", "1", "Integer", "Total Depth")
    .add_filter("LowQual", "Low quality")
    .add_sample("NA12878")
  let lines = header.to_lines()
  // fileformat 简单形式
  assert_eq(lines[0], "##fileformat=VCFv4.2")
  // contig 规范重建
  assert_true(lines.contains("##contig=<ID=chr2,length=500>"))
  // INFO 规范重建: ID 首位 + Description 引号包裹 (add_* 裸文本)
  assert_true(
    lines.contains(
      "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total Depth\">",
    ),
  )
  // FILTER 规范重建
  assert_true(
    lines.contains("##FILTER=<ID=LowQual,Description=\"Low quality\">"),
  )
  // add_sample 追加到 #CHROM 行
  let fh = header.fixed_header.unwrap()
  assert_eq(fh.columns[fh.columns.length() - 1], "NA12878")
  // to_text: 行数 = meta 数 (fileformat + contig + INFO + FILTER) + 尾随换行
  let text = header.to_text()
  assert_eq(header.to_lines().length(), 4)
  assert_true(text.has_prefix("##fileformat=VCFv4.2\n"))
  assert_true(text.has_suffix("\n"))
}

///|
test "vh_to_lines_parse_roundtrip" {
  // parse 产物 (value 非空原样字面量) 的 to_lines 与 VcfFile::to_string
  // 规则一致 — 输出串逐条相等
  let vcf = @src.parse_vcf(vh_fixture_vcf())
  let header = vcf.header()
  let lines = header.to_lines()
  assert_eq(lines.length(), 6)
  assert_eq(
    lines[1],
    "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total Depth\">",
  )
  assert_eq(lines[5], "##contig=<ID=chr1,length=1000>")
  // 二次解析: 拼回文本 → parse → INFO 子对象等值 (Description 原样带引号)
  let text2 = header.to_text() +
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t1\t.\tA\tG\t.\t.\t.\n"
  let vcf2 = @src.parse_vcf(text2)
  let info2 = vcf2.header().info()
  match info2.get("DP") {
    Some(tags) => {
      assert_eq(tags.get("Number"), Some("1"))
      assert_eq(tags.get("Description"), Some("\"Total Depth\""))
    }
    None => abort("DP missing after roundtrip")
  }
}

// --- remove (copy-on-write 删除) -----------------------------------------------

///|
test "vh_remove_info" {
  let vcf = @src.parse_vcf(vh_fixture_vcf())
  let header = vcf.header()
  let (h2, n) = header.remove_info("DP")
  assert_eq(n, 1)
  // 新 header: DP 消失, AF 保留
  assert_true(h2.info().get("DP") is None)
  assert_true(h2.info().get("AF") is Some(_))
  // 原 header 不受影响 (copy-on-write)
  assert_true(header.info().get("DP") is Some(_))
  assert_eq(h2.records().length(), 5)
  // 删除不存在的 ID → 0 且 header 等价
  let (h3, n0) = h2.remove_info("NOT_THERE")
  assert_eq(n0, 0)
  assert_eq(h3.records().length(), 5)
}

///|
test "vh_remove_filter_format_contig" {
  let vcf = @src.parse_vcf(vh_fixture_vcf())
  let header = vcf.header()
  let (h2, nf) = header.remove_filter("LowQual")
  assert_eq(nf, 1)
  assert_eq(h2.filters().length(), 0)
  let (h3, nfmt) = h2.remove_format("GT")
  assert_eq(nfmt, 1)
  assert_eq(h3.formats().length(), 0)
  let (h4, nc) = h3.remove_contig("chr1")
  assert_eq(nc, 1)
  assert_eq(h4.contigs().length(), 0)
  // 无匹配
  let (_, nf0) = h4.remove_filter("LowQual")
  assert_eq(nf0, 0)
  let (_, nc0) = h4.remove_contig("chrZ")
  assert_eq(nc0, 0)
}

///|
test "vh_remove_meta_simple" {
  let vcf = @src.parse_vcf(vh_fixture_vcf())
  let header = vcf.header()
  let (h2, n) = header.remove_meta("fileformat")
  assert_eq(n, 1)
  assert_eq(h2.records().length(), 5)
  assert_eq(h2.records()[0].key, "INFO")
  // 无匹配 key
  let (_, n0) = h2.remove_meta("reference")
  assert_eq(n0, 0)
}

// --- reheader (replace_header) -------------------------------------------------

///|
test "vh_replace_header" {
  let vcf = @src.parse_vcf(vh_fixture_vcf())
  // 从零构造 header (add_* 产物 value="")
  let new_header = @src.VariantHeader::new()
    .add_contig("chr9", 2000)
    .add_info("DP", "1", "Integer", "Depth after reheader")
    .add_sample("S1")
  let vcf2 = vcf.replace_header(new_header)
  // records 保留
  assert_eq(vcf2.records.length(), 2)
  // 桥修复验证: add_info 产物 (value="") 经 replace_header 后 to_string
  // 输出规范 ##INFO=<...> 串 (非 ##INFO=<> 丢描述)
  let text = vcf2.to_string()
  assert_true(
    text.contains(
      "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth after reheader\">",
    ),
  )
  assert_true(text.contains("##contig=<ID=chr9,length=2000>"))
  assert_true(!text.contains("##INFO=<>"))
  // 固定 header 已替换
  assert_eq(vcf2.get_sample_names()[0], "S1")
}

// --- validate_header_refs --------------------------------------------------------

///|
test "vh_validate_refs_undeclared" {
  // 两个 record 携带未声明的 FILTER/INFO/FORMAT 引用 — 报出去重标签
  let bad = "##fileformat=VCFv4.2\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\nchr1\t1\t.\tA\tG\t.\tLowQual\tDP=1;QA=2\tGT:AD\t0/1:3,4\nchr1\t2\t.\tA\tT\t.\tLowQual\tDP=2;QA=3\tGT:AD\t0/1:1,2\n"
  let vcf = @src.parse_vcf(bad)
  let refs = vcf.validate_header_refs()
  // 去重: LowQual/QA/AD 各报一次, 顺序 = 首次出现序
  assert_eq(refs.length(), 3)
  assert_eq(refs[0], "filter:LowQual")
  assert_eq(refs[1], "info:QA")
  assert_eq(refs[2], "format:AD")
}

///|
test "vh_validate_refs_clean" {
  // 全声明 + PASS → 空数组
  let vcf = @src.parse_vcf(vh_fixture_vcf())
  assert_eq(vcf.validate_header_refs().length(), 0)
}

// --- 视图独立性 -----------------------------------------------------------------

///|
test "vh_header_view_independence" {
  let vcf = @src.parse_vcf(vh_fixture_vcf())
  let n_before = vcf.num_meta_headers()
  let header = vcf.header()
  // 视图上 add_* 产生新 header, 不影响原 VcfFile
  let _ = header.add_info("XX", "1", "String", "extra")
  assert_eq(vcf.num_meta_headers(), n_before)
  // 视图上 remove_* 同样不影响原 VcfFile
  let (h2, n) = header.remove_info("DP")
  assert_eq(n, 1)
  assert_eq(h2.num_records(key="INFO"), 1)
  assert_eq(vcf.num_meta_headers(), n_before)
  // 原 VcfFile 的 INFO 子对象含 DP
  assert_true(vcf.header().info().get("DP") is Some(_))
}

///|
test "vh_contig_lengths_after_remove" {
  let vcf = @src.parse_vcf(vh_fixture_vcf())
  let header = vcf.header()
  assert_eq(header.contig_lengths().get("chr1"), Some(1000))
  let (h2, n) = header.remove_contig("chr1")
  assert_eq(n, 1)
  assert_eq(h2.contig_lengths().length(), 0)
  // 原 VcfFile 的 contig 查询不受影响
  assert_eq(vcf.get_tid("chr1"), 0)
}
