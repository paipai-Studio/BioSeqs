///|
/// Tests for B-array tag subtypes (`B:c`, `B:C`, `B:s`, `B:S`, `B:i`, `B:f`)
/// across SAM text, BAM bytes and SAM text round-trips.

///|
let subtype_sam : String = "@HD\tVN:1.6\tSO:coordinate\n" +
  "@SQ\tSN:chr1\tLN:100\n" +
  "r1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\t" +
  "XX:B:c,-128,127\tYY:B:C,0,255\tZZ:B:s,-32768,32767\t" +
  "WW:B:S,0,65535\tVV:B:i,-1,2\tUU:B:f,1.5,-2.5\n"

///|
fn subtype_close(a : Double, b : Double) -> Bool {
  let d = if a > b { a - b } else { b - a }
  d < 1.0e-6
}

///|
fn subtype_check(rec : @src.BamRecord) -> Bool {
  let xx = match rec.get_tag("XX") {
    Some(@src.BamTagValue::Int8Array(a)) =>
      a.length() == 2 && a[0] == -128 && a[1] == 127
    _ => false
  }
  let yy = match rec.get_tag("YY") {
    Some(@src.BamTagValue::UInt8Array(a)) =>
      a.length() == 2 && a[0] == 0 && a[1] == 255
    _ => false
  }
  let zz = match rec.get_tag("ZZ") {
    Some(@src.BamTagValue::Int16Array(a)) =>
      a.length() == 2 && a[0] == -32768 && a[1] == 32767
    _ => false
  }
  let ww = match rec.get_tag("WW") {
    Some(@src.BamTagValue::UInt16Array(a)) =>
      a.length() == 2 && a[0] == 0 && a[1] == 65535
    _ => false
  }
  let vv = match rec.get_tag("VV") {
    Some(@src.BamTagValue::IntArray(a)) =>
      a.length() == 2 && a[0] == -1 && a[1] == 2
    _ => false
  }
  let uu = match rec.get_tag("UU") {
    Some(@src.BamTagValue::FloatArray(a)) =>
      a.length() == 2 && subtype_close(a[0], 1.5) && subtype_close(a[1], -2.5)
    _ => false
  }
  xx && yy && zz && ww && vv && uu
}

///|
test "bam_tag_subtypes_from_sam" {
  let bam = @src.sam_to_bam(subtype_sam)
  assert_eq(bam.records.length(), 1)
  assert_true(subtype_check(bam.records[0]))
}

///|
test "bam_tag_subtypes_bam_roundtrip" {
  let bam = @src.sam_to_bam(subtype_sam)
  let parsed = @src.parse_bam(bam.to_bam_bytes())
  assert_true(subtype_check(parsed.records[0]))
}

///|
test "bam_tag_subtypes_sam_roundtrip" {
  let bam = @src.sam_to_bam(subtype_sam)
  let sam = @src.bam_to_sam_text(bam)
  assert_true(sam.contains("XX:B:c,-128,127"))
  assert_true(sam.contains("YY:B:C,0,255"))
  assert_true(sam.contains("ZZ:B:s,-32768,32767"))
  assert_true(sam.contains("WW:B:S,0,65535"))
  assert_true(sam.contains("VV:B:i,-1,2"))
  let round = @src.sam_to_bam(sam)
  assert_true(subtype_check(round.records[0]))
}
