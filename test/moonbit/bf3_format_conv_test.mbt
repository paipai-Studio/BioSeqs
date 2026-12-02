///|
/// Regression tests for bf3_format_conv.mbt.

///|
test "bf3_bed_to_gff: BED6 becomes GFF3 with 1-based start" {
  let bed = [("chr1", 0, 10, "g1", 0.5, "+")]
  let gff = @src.bf3_bed_to_gff(bed)
  assert_eq(gff.length(), 1)
  assert_true(gff[0].contains("chr1\tBED\tregion\t1\t10"))
  assert_true(gff[0].contains("ID=g1;Name=g1"))
  assert_true(gff[0].contains("\t+\t."))
}

///|
test "bf3_gff_to_bed: GFF3 becomes BED6 with 0-based start" {
  let bed = @src.bf3_gff_to_bed([
    "chr1\tBED\tregion\t1\t10\t0.5\t+\t.\tID=g1;Name=g1", "# comment", "",
  ])
  assert_eq(bed.length(), 1)
  assert_eq(bed[0].0, "chr1")
  assert_eq(bed[0].1, 0)
  assert_eq(bed[0].2, 10)
  assert_eq(bed[0].3, "g1")
  assert_true((bed[0].4 - 0.5).abs() < 0.000001)
  assert_eq(bed[0].5, "+")
}

///|
test "bf3_bedgraph_to_bed: threshold keeps high values" {
  let bg = [("chr1", 0, 10, 1.0), ("chr1", 10, 20, 5.0)]
  let out = @src.bf3_bedgraph_to_bed(bg, 2.0)
  assert_eq(out.length(), 1)
  assert_eq(out[0].1, 10)
  assert_eq(out[0].2, 20)
  assert_true((out[0].3 - 5.0).abs() < 0.000001)
}

///|
test "bf3_bedgraph_to_bed_regions: merges adjacent above-threshold regions" {
  let bg = [("chr1", 0, 10, 4.0), ("chr1", 10, 20, 5.0), ("chr1", 30, 40, 1.0)]
  let out = @src.bf3_bedgraph_to_bed_regions(bg, 2.0)
  assert_eq(out.length(), 1)
  assert_eq(out[0].0, "chr1")
  assert_eq(out[0].1, 0)
  assert_eq(out[0].2, 20)
}

///|
test "bf3_ucsc_track_parse: quoted values and extra params" {
  let parsed = @src.bf3_ucsc_track_parse(
    "track name=\"myTrack\" description=\"My track\" visibility=2 color=255,0,0 custom=x",
  )
  match parsed {
    Some(track) => {
      assert_eq(track.name, "myTrack")
      assert_eq(track.description, "My track")
      assert_eq(track.visibility, "2")
      assert_eq(track.color, "255,0,0")
      match track.extra_params.get("custom") {
        Some(v) => assert_eq(v, "x")
        None => assert_true(false)
      }
    }
    None => assert_true(false)
  }
  assert_true(@src.bf3_ucsc_track_parse("browser position chr1") is None)
}
