///|
/// Cross-target determinism (R2): these assertions use exact integer-valued
/// results, so `moon test` on native / wasm-gc / js must all agree.

///|
test "R2: bioframe merge and coverage are deterministic" {
  let intervals = [
    @src.BedInterval::new("chr1", 0, 10),
    @src.BedInterval::new("chr1", 5, 15),
    @src.BedInterval::new("chr1", 20, 25),
  ]
  let merged = @src.bf_merge(intervals)
  assert_eq(merged.length(), 2)
  let covered = @src.bf_coverage_per_interval(
    [@src.BedInterval::new("chr1", 0, 20)],
    [@src.BedInterval::new("chr1", 0, 5), @src.BedInterval::new("chr1", 10, 15)],
  )
  assert_eq(covered.length(), 1)
  assert_eq(covered[0], 10)
}

///|
test "R2: affine alignment score is deterministic" {
  let matrix = @src.parse_matrix(
    "A C G T\nA 1 -1 -1 -1\nC -1 1 -1 -1\nG -1 -1 1 -1\nT -1 -1 -1 1\n",
  ).unwrap()
  let al = @src.align_optimal_affine(
    "ACGT",
    "ACGT",
    matrix,
    gap_open=-2.0,
    gap_extend=-0.5,
  )
  assert_eq(al.score(), 4.0)
}

///|
test "R2: ITF-8 integer codec round-trips exactly" {
  let buf : Array[Int32] = []
  @src.itf8_encode(123456, buf)
  let bytes = StringBuilder()
  for b in buf {
    bytes.write_char(b.to_uint16().unsafe_to_char())
  }
  let (value, _) = @src.itf8_decode(bytes.to_string(), 0)
  assert_eq(value, 123456)
}

///|
test "R2: norm (multi-ALT/STR) is deterministic across targets" {
  let vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
    "chr1\t2\t.\tATAT\tAT\t60\tPASS\t.\n" +
    "chr1\t2\t.\tA\tAA,AAA\t60\tPASS\t.\n"
  let out = @src.vcf_norm_check_ref(@src.parse_vcf(vcf), ">chr1\nCATATATG\n")
  assert_eq(out.records.length(), 2)
  assert_eq(out.records[0].pos, 1)
  assert_eq(out.records[0].ref_seq, "CAT")
  assert_eq(out.records[0].alt[0], "C")
  assert_eq(out.records[1].pos, 1)
  assert_eq(out.records[1].ref_seq, "C")
  assert_eq(out.records[1].alt.length(), 2)
  assert_eq(out.records[1].alt[0], "CA")
  assert_eq(out.records[1].alt[1], "CAA")
}

///|
test "R2: CRAM round-trip is deterministic across targets" {
  let bam = @src.parse_bam(@src.base64_decode(p3_bam_base64)) catch {
    _ => abort("parse_bam")
  }
  let cram = @src.bam_to_cram(bam)
  let back = @src.parse_cram(cram.to_cram_bytes()) catch {
    _ => abort("parse_cram")
  }
  assert_eq(back.records.length(), cram.records.length())
  for i = 0; i < back.records.length(); i = i + 1 {
    assert_eq(back.records[i].pos, cram.records[i].pos)
    assert_eq(
      back.records[i].read_features.read_name,
      cram.records[i].read_features.read_name,
    )
    assert_eq(
      back.records[i].read_features.sequence,
      cram.records[i].read_features.sequence,
    )
  }
}
