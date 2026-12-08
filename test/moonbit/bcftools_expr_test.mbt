///|
/// C5: bcftools view -i/-e expression engine parity tests. Golden outputs
/// were produced with `bcftools view -H -i <expr>` (bcftools 1.21); the
/// assertions check the POS column of the kept records.

///|
let c5_vcf : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=1000>\n" +
  "##contig=<ID=chr2,length=1000>\n" +
  "##FILTER=<ID=PASS,Description=All>\n" +
  "##FILTER=<ID=LowQual,Description=low>\n" +
  "##INFO=<ID=DP,Number=1,Type=Integer,Description=Depth>\n" +
  "##INFO=<ID=AF,Number=A,Type=Float,Description=Allele Freq>\n" +
  "##FORMAT=<ID=GT,Number=1,Type=String,Description=Genotype>\n" +
  "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=Depth>\n" +
  "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=Phred>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n" +
  "chr1\t100\trs1\tA\tG\t50\tPASS\tDP=30;AF=0.5\tGT:DP:PL\t0/1:25:10,0,99\t1/1:60:99,30,0\n" +
  "chr1\t200\t.\tC\tT\t5\tLowQual\tDP=8;AF=0.9\tGT:DP:PL\t0/0:3:0,10,50\t./.:9:9,9,9\n" +
  "chr2\t300\trs2\tTA\tT\t30\tPASS\tDP=45;AF=0.1,0.8\tGT:DP:PL\t1/2:31:99,10,20,10,20,99\t0/1:12:20,0,99\n" +
  "chr2\t400\t.\tG\tGGG\t20\tPASS\tDP=22\tGT:DP:PL\t0/0:15:0,20,99\t0/1:28:30,0,99\n"

///|
/// Run `-i expr` and return the POS column of kept records, one per line.
fn c5_positions_i(expr : String) -> Array[String] {
  let out = @src.bcftools_run(["view", "-H", "-i", expr], c5_vcf) catch {
    _ => abort("view -i")
  }
  let poss : Array[String] = []
  for line in out.split("\n") {
    if line.length() == 0 || line.unsafe_get(0).to_int() == '#'.to_int() {
      continue
    }
    poss.push(line.split("\t").to_array()[1].to_owned())
  }
  poss
}

///|
/// Run `-e expr` and return the POS column of kept records.
fn c5_positions_e(expr : String) -> Array[String] {
  let out = @src.bcftools_run(["view", "-H", "-e", expr], c5_vcf) catch {
    _ => abort("view -e")
  }
  let poss : Array[String] = []
  for line in out.split("\n") {
    if line.length() == 0 || line.unsafe_get(0).to_int() == '#'.to_int() {
      continue
    }
    poss.push(line.split("\t").to_array()[1].to_owned())
  }
  poss
}

///|
fn c5_assert_poss(got : Array[String], want : Array[String]) -> Unit raise {
  assert_eq(got.length(), want.length())
  for i in 0..<want.length() {
    assert_eq(got[i], want[i])
  }
}

///|
test "c5_expr_qual_and_info" {
  c5_assert_poss(c5_positions_i("QUAL>10"), ["100", "300", "400"])
  c5_assert_poss(c5_positions_e("QUAL>10"), ["200"])
  c5_assert_poss(c5_positions_i("QUAL!=50"), ["200", "300", "400"])
  c5_assert_poss(c5_positions_i("INFO/DP>20"), ["100", "300", "400"])
  c5_assert_poss(c5_positions_i("INFO/XX>5"), [])
  c5_assert_poss(c5_positions_i("INFO/AF>0.7"), ["200", "300"])
  c5_assert_poss(c5_positions_i("INFO/AF[1]>0.7"), ["200", "300"])
}

///|
test "c5_expr_logic_and_parens" {
  c5_assert_poss(c5_positions_i("QUAL>10 && INFO/DP>20"), ["100", "300", "400"])
  c5_assert_poss(c5_positions_i("QUAL>10 || INFO/DP>40"), ["100", "300", "400"])
  c5_assert_poss(c5_positions_i("(QUAL>10) && (INFO/DP>40)"), ["300"])
  c5_assert_poss(c5_positions_i("!FILTER=\"PASS\""), [])
  c5_assert_poss(c5_positions_i("FILTER=\"PASS\" && QUAL>=20"), [
    "100", "300", "400",
  ])
}

///|
test "c5_expr_type_chrom_id_pos" {
  c5_assert_poss(c5_positions_i("TYPE=\"snp\""), ["100", "200"])
  c5_assert_poss(c5_positions_i("TYPE=\"indel\""), ["300", "400"])
  c5_assert_poss(c5_positions_i("TYPE!=\"snp\""), ["300", "400"])
  c5_assert_poss(c5_positions_i("CHROM=\"chr2\""), ["300", "400"])
  c5_assert_poss(c5_positions_i("ID=\"rs1\""), ["100"])
  c5_assert_poss(c5_positions_i("POS<150 || POS>350"), ["100", "400"])
  c5_assert_poss(c5_positions_i("STRLEN(REF)>1"), ["300"])
}

///|
test "c5_expr_fmt_aggregates" {
  c5_assert_poss(c5_positions_i("FMT/DP>20"), ["100", "300", "400"])
  c5_assert_poss(c5_positions_i("FMT/DP[0]>20"), ["100", "300"])
  c5_assert_poss(c5_positions_i("MIN(FMT/DP)>20"), ["100"])
  c5_assert_poss(c5_positions_i("MAX(FMT/DP)>=60"), ["100"])
  c5_assert_poss(c5_positions_i("AVG(FMT/DP)>15"), ["100", "300", "400"])
  c5_assert_poss(c5_positions_i("MEDIAN(FMT/DP)>15"), ["100", "300", "400"])
  c5_assert_poss(c5_positions_i("SUM(FMT/DP)>35"), ["100", "300", "400"])
  c5_assert_poss(c5_positions_i("QUAL/2>15"), ["100"])
  c5_assert_poss(c5_positions_i("QUAL*2>60"), ["100"])
}

///|
test "c5_expr_gt_and_counts" {
  c5_assert_poss(c5_positions_i("GT=\"het\""), ["100", "300", "400"])
  c5_assert_poss(c5_positions_i("GT=\"hom\""), ["100", "200", "400"])
  c5_assert_poss(c5_positions_i("GT=\"ref\""), ["200", "400"])
  c5_assert_poss(c5_positions_i("N_MISSING>0"), ["200"])
  c5_assert_poss(c5_positions_i("N_ALT>1"), [])
  c5_assert_poss(c5_positions_i("N_ALT==1"), ["100", "200", "300", "400"])
  c5_assert_poss(c5_positions_i("N_SAMPLES==2"), ["100", "200", "300", "400"])
}
