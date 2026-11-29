///|
/// Tests for GFF3/GenBank annotation bridges.

///|
fn annotation_bridge_gff() -> String {
  "##gff-version 3\n" +
  "chr1\ttest\tgene\t1\t100\t.\t+\t.\tID=gene1;Name=abc\n" +
  "chr1\ttest\tCDS\t10\t90\t.\t-\t0\tID=cds1;Parent=gene1\n" +
  "##FASTA\n" +
  ">chr1\n" +
  "ACGTACGTACGTACGTACGT\n"
}

///|
fn annotation_bridge_genbank() -> String {
  "LOCUS       TEST             21 bp    DNA     linear   PRI 01-JAN-2000\n" +
  "FEATURES             Location/Qualifiers\n" +
  "     gene            1..21\n" +
  "                     /gene=\"abc\"\n" +
  "     CDS             3..20\n" +
  "                     /product=\"test protein\"\n" +
  "ORIGIN\n" +
  "        1 atgcatgcat gcatgcatgc t\n" +
  "//\n"
}

///|
test "annotation_bridge_gff_annotation" {
  let ann = @src.gff_parse_annotation(annotation_bridge_gff())
  assert_eq(@src.biotite3_annotation_count(ann), 2)
  let features = @src.biotite3_annotation_features(ann)
  assert_eq(@src.biotite3_feature_key(features[0]), "gene")
  let loc0 = @src.biotite3_feature_location(features[0])
  assert_eq(@src.biotite3_location_first(loc0), 0)
  assert_eq(@src.biotite3_location_last(loc0), 99)
  assert_eq(@src.biotite3_location_strand(loc0), 1)
  let quals0 = @src.biotite3_feature_quals(features[0])
  assert_true(quals0.contains(("ID", "gene1")))
  assert_true(quals0.contains(("Name", "abc")))
  assert_eq(@src.biotite3_feature_key(features[1]), "CDS")
  let loc1 = @src.biotite3_feature_location(features[1])
  assert_eq(@src.biotite3_location_first(loc1), 9)
  assert_eq(@src.biotite3_location_last(loc1), 89)
  assert_eq(@src.biotite3_location_strand(loc1), -1)
}

///|
test "annotation_bridge_gff_annotated_sequence" {
  match @src.gff_get_annotated_sequence(annotation_bridge_gff(), seqid="chr1") {
    Some(annotated) => {
      assert_eq(annotated.sequence.length(), 20)
      assert_eq(
        @src.biotite3_annotated_sequence_get_features(annotated, "gene").length(),
        1,
      )
    }
    None => fail("GFF with FASTA should produce an annotated sequence")
  }
}

///|
test "annotation_bridge_genbank_annotation" {
  let ann = @src.genbank_get_annotation(annotation_bridge_genbank())
  assert_eq(@src.biotite3_annotation_count(ann), 2)
  let features = @src.biotite3_annotation_features(ann)
  assert_eq(@src.biotite3_feature_key(features[0]), "gene")
  let loc0 = @src.biotite3_feature_location(features[0])
  assert_eq(@src.biotite3_location_first(loc0), 0)
  assert_eq(@src.biotite3_location_last(loc0), 20)
  assert_eq(@src.biotite3_location_strand(loc0), 1)
  assert_true(
    @src.biotite3_feature_quals(features[0]).contains(("gene", "abc")),
  )
  assert_eq(@src.biotite3_feature_key(features[1]), "CDS")
  assert_true(
    @src.biotite3_feature_quals(features[1]).contains(
      ("product", "test protein"),
    ),
  )
  let loc1 = @src.biotite3_feature_location(features[1])
  assert_eq(@src.biotite3_location_first(loc1), 2)
  assert_eq(@src.biotite3_location_last(loc1), 19)
}

///|
test "annotation_bridge_genbank_annotated_sequence" {
  match @src.genbank_get_annotated_sequence(annotation_bridge_genbank()) {
    Some(annotated) => {
      assert_eq(annotated.sequence.length(), 21)
      assert_eq(
        @src.biotite3_annotated_sequence_get_features(annotated, "CDS").length(),
        1,
      )
    }
    None => fail("GenBank text should produce an annotated sequence")
  }
}
