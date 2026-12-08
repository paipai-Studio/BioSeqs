///|
/// Tests for `bcftools query -f` format strings and the samtools
/// fixmate/markdup/reheader CLI wiring.

///|
let qf_vcf : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=1000>\n" +
  "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total depth\">\n" +
  "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n" +
  "chr1\t100\t.\tA\tC\t30\tPASS\tDP=5\tGT\t0/1\t0/0\n" +
  "chr1\t200\t.\tG\tT\t40\tq10\tDP=9\tGT\t1/1\t0/1\n"

///|
test "bcftools_query_format_strings" {
  let tabular = @src.bcftools_run(["query", "-f", "%CHROM\\t%POS\\n"], qf_vcf) catch {
    _ => abort("query -f")
  }
  assert_eq(tabular, "chr1\t100\nchr1\t200\n")
  let colon = @src.bcftools_run(["query", "-f", "%CHROM:%POS\\n"], qf_vcf) catch {
    _ => abort("query colon")
  }
  assert_eq(colon, "chr1:100\nchr1:200\n")
  let samples = @src.bcftools_run(
    ["query", "-f", "%CHROM\\t%POS\\t[%GT]\\n"],
    qf_vcf,
  ) catch {
    _ => abort("query samples")
  }
  assert_eq(samples, "chr1\t100\t0/1\t0/0\nchr1\t200\t1/1\t0/1\n")
  let info = @src.bcftools_run(["query", "-f", "%CHROM\\t%INFO/DP\\n"], qf_vcf) catch {
    _ => abort("query info")
  }
  assert_eq(info, "chr1\t5\nchr1\t9\n")
}

///|
test "bcftools_query_default_unchanged" {
  let out = @src.bcftools_run(["query"], qf_vcf) catch {
    _ => abort("query default")
  }
  assert_eq(out, "chr1\t100\tA\tC\nchr1\t200\tG\tT\n")
}

///|
test "samtools_cli_fixmate_markdup_reheader" {
  let fixed = @src.samtools_run(["fixmate"], cli_sam) catch {
    _ => abort("fixmate")
  }
  assert_true(fixed.contains("r1"))
  let marked = @src.samtools_run(["markdup"], cli_sam) catch {
    _ => abort("markdup")
  }
  assert_true(marked.contains("r1"))
  let header = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:2000\n"
  let reheadered = @src.samtools_run(["reheader"], cli_sam, header~) catch {
    _ => abort("reheader")
  }
  assert_true(reheadered.contains("LN:2000"))
  assert_true(!reheadered.contains("LN:1000"))
  assert_true(reheadered.contains("r1"))
}

///|
test "samtools_cli_reheader_requires_header" {
  let raised = try {
    ignore(@src.samtools_run(["reheader"], cli_sam))
    false
  } catch {
    @src.PysamCliError(_) => true
  }
  assert_true(raised)
}

///|
/// Richer fixture (FORMAT/DP defined) for the extended query placeholders:
/// bare tags in brackets, %END, %TYPE and the no-bracket %FORMAT fallback.
let qf2_vcf : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=200>\n" +
  "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total depth\">\n" +
  "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n" +
  "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n" +
  "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n" +
  "chr1\t10\t.\tA\tG\t50\tPASS\tDP=30\tGT:DP\t0/1:8\t1/1:10\n" +
  "chr1\t20\t.\tAC\tGT,AT\t50\tPASS\t.\tGT:DP\t0/1:5\t0/0:4\n" +
  "chr1\t30\t.\tATT\tA\t50\tPASS\tEND=40\tGT:DP\t0/1:3\t0/1:2\n"

///|
test "bcftools_query_end_type_brackets" {
  // %END = INFO/END, or POS + len(REF) - 1 when absent.
  let ends = @src.bcftools_run(["query", "-f", "%POS\\t%END\\n"], qf2_vcf) catch {
    _ => abort("query END")
  }
  assert_eq(ends, "10\t10\n20\t21\n30\t40\n")
  // %TYPE composes fixed-order classes over all ALTs.
  let types = @src.bcftools_run(["query", "-f", "%POS\\t%TYPE\\n"], qf2_vcf) catch {
    _ => abort("query TYPE")
  }
  assert_eq(types, "10\tSNP\n20\tMNP\n30\tINDEL\n")
  // Bare tags inside brackets read the sample's FORMAT field.
  let br = @src.bcftools_run(["query", "-f", "[%GT:%DP\\t]\\n"], qf2_vcf) catch {
    _ => abort("query brackets")
  }
  assert_eq(br, "0/1:8\t1/1:10\t\n0/1:5\t0/0:4\t\n0/1:3\t0/1:2\t\n")
  // %FORMAT/<KEY> without brackets renders the whole FORMAT area + "/KEY".
  let fb = @src.bcftools_run(
    ["query", "-f", "%CHROM\\t%POS\\t%FORMAT/DP\\n"],
    qf2_vcf,
  ) catch {
    _ => abort("query FORMAT fallback")
  }
  assert_eq(
    fb,
    "chr1\t10\tGT:DP\t0/1:8\t1/1:10/DP\n" +
    "chr1\t20\tGT:DP\t0/1:5\t0/0:4/DP\n" +
    "chr1\t30\tGT:DP\t0/1:3\t0/1:2/DP\n",
  )
}

///|
test "bcftools_query_undefined_tags_raise" {
  // %GT outside brackets is rejected with the bracket hint.
  let raised_gt = try {
    ignore(@src.bcftools_run(["query", "-f", "%GT\\n"], qf2_vcf))
    false
  } catch {
    @src.PysamCliError(msg) =>
      msg.contains("INFO/GT. FORMAT fields must be enclosed in square brackets")
  }
  assert_true(raised_gt)
  // Undefined INFO / FORMAT tags error out like bcftools.
  let raised_info = try {
    ignore(@src.bcftools_run(["query", "-f", "%INFO/FOO\\n"], qf2_vcf))
    false
  } catch {
    @src.PysamCliError(msg) =>
      msg.contains("no such tag defined in the VCF header: INFO/FOO")
  }
  assert_true(raised_info)
  let raised_fmt = try {
    ignore(@src.bcftools_run(["query", "-f", "[%FOO]\\n"], qf2_vcf))
    false
  } catch {
    @src.PysamCliError(msg) =>
      msg.contains("no such tag defined in the VCF header: FORMAT/FOO")
  }
  assert_true(raised_fmt)
  // Unknown %-directives are treated as INFO lookups by bcftools.
  let raised_unknown = try {
    ignore(@src.bcftools_run(["query", "-f", "%.3f\\n"], qf2_vcf))
    false
  } catch {
    @src.PysamCliError(msg) =>
      msg.contains("no such tag defined in the VCF header: INFO/.3f")
  }
  assert_true(raised_unknown)
  // A bare tag outside brackets reads site INFO.
  let info = @src.bcftools_run(["query", "-f", "%POS\\t%DP\\n"], qf2_vcf) catch {
    _ => abort("query bare info")
  }
  assert_eq(info, "10\t30\n20\t.\n30\t.\n")
}

///|
/// `bcftools call -m` golden from `bcftools mpileup -a QS | bcftools call -m`
/// (bcftools 1.21): the `<*>` allele is dropped, GT comes from the PL argmin,
/// PL/AD/QS are remapped, AC/AN/DP4 are injected and INFO/I16+QS consumed.
/// QUAL is passed through (bcftools recomputes it) and MQ is not emitted.
let call_mpileup_vcf : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=30>\n" +
  "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n" +
  "##INFO=<ID=I16,Number=.,Type=String,Description=\"I16\">\n" +
  "##INFO=<ID=QS,Number=R,Type=Float,Description=\"Sample support\">\n" +
  "##INFO=<ID=VDB,Number=1,Type=Float,Description=\"VDB\">\n" +
  "##INFO=<ID=SGB,Number=1,Type=Float,Description=\"SGB\">\n" +
  "##INFO=<ID=MQ0F,Number=1,Type=Float,Description=\"MQ0F\">\n" +
  "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">\n" +
  "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n" +
  "##FORMAT=<ID=QS,Number=R,Type=Float,Description=\"QS\">\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n" +
  "chr1\t10\t.\tC\tA,<*>\t0\t.\tDP=4;I16=0,0,4,0,0,0,160,6400,0,0,240,14400,0,0,0,0;QS=0,1,0;VDB=0.0058656;SGB=-0.556411;MQ0F=0\tPL:AD:QS\t122,12,0,122,12,122:0,4,0:0,160,0\n" +
  "chr1\t20\t.\tC\tG,<*>\t0\t.\tDP=4;I16=2,0,2,0,80,3200,80,3200,120,7200,120,7200,0,0,0,0;QS=0.5,0.5,0;VDB=0.02;SGB=-0.453602;RPBZ=0;MQBZ=0;BQBZ=0;SCBZ=0;MQ0F=0\tPL:AD:QS\t62,0,62,68,68,128:2,2,0:80,80,0\n" +
  "chr1\t40\t.\tC\t<*>\t0\t.\tDP=4;I16=4,0,0,0,160,6400,0,0,240,14400,0,0,0,0,0,0;QS=1,0;MQ0F=0\tPL:AD:QS\t0,12,122:4,0:160,0\n"

///|
test "bcftools_call_m_remaps_and_drops_unseen" {
  let out = @src.bcftools_run(["call"], call_mpileup_vcf) catch {
    _ => abort("call -m")
  }
  // pos10: hom-alt call, <*> removed, PL remapped 6->3 values.
  assert_true(out.contains("chr1\t10\t.\tC\tA\t"))
  assert_true(out.contains("GT:PL:AD:QS\t1/1:122,12,0:0,4:0,160\n"))
  // INFO key order follows the internal map (not bcftools' original order).
  assert_true(out.contains("AC=2"))
  assert_true(out.contains("AN=2"))
  assert_true(out.contains("DP4=0,0,4,0"))
  assert_true(out.contains("VDB=0.0058656"))
  assert_true(!out.contains("I16="))
  // pos20: het call.
  assert_true(out.contains("GT:PL:AD:QS\t0/1:62,0,62:2,2:80,80\n"))
  assert_true(out.contains("AC=1"))
  assert_true(out.contains("DP4=2,0,2,0"))
  // pos40: unseen allele only -> ref call collapses ALT to "." and drops PL.
  assert_true(out.contains("chr1\t40\t.\tC\t.\t"))
  assert_true(out.contains("GT:AD:QS\t0/0:4:160\n"))
  assert_true(out.contains("AN=2"))
  assert_true(out.contains("DP4=4,0,0,0"))
  assert_true(!out.contains("chr1\t40\t.\tC\t<*>"))
  // INFO/QS is consumed and dropped like I16.
  assert_true(!out.contains(";QS="))
}

///|
test "bcftools_call_v_filters_ref_sites" {
  let out = @src.bcftools_run(["call", "-v"], call_mpileup_vcf) catch {
    _ => abort("call -v")
  }
  assert_true(out.contains("chr1\t10\t.\tC\tA\t"))
  assert_true(out.contains("chr1\t20\t.\tC\tG\t"))
  assert_true(!out.contains("chr1\t40\t.\tC\t.\t"))
}

///|
test "bcftools_call_unseen_multiallelic_gt" {
  // PL over three alleles with the third unseen: genotypes touching <*> are
  // excluded from the argmin (0/2 vs 1/2 vs 2/2 of the trimmed set).
  let vcf = "##fileformat=VCFv4.2\n" +
    "##contig=<ID=chr1,length=100>\n" +
    "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">\n" +
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n" +
    "chr1\t10\t.\tA\tG,<*>\t0\tPASS\t.\tPL\t10,0,40,99,99,99\n"
  let out = @src.bcftools_run(["call"], vcf) catch { _ => abort("call unseen") }
  assert_true(out.contains("GT:PL\t0/1:10,0,40\n"))
  assert_true(out.contains("chr1\t10\t.\tA\tG\t"))
}
