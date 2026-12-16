///|
/// Tests for the N1 Bioframe compatibility helpers.

///|
fn n1_interval(chrom : String, start : Int32, end : Int32) -> @src.BedInterval {
  @src.BedInterval::new(chrom, start, end)
}

///|
test "bf_to_bed: serializes BED3 rows" {
  let text = @src.bf_to_bed([
    n1_interval("chr1", 0, 10),
    n1_interval("chr2", 5, 20),
  ])
  assert_eq(text, "chr1\t0\t10\nchr2\t5\t20\n")
}

///|
test "bf_to_ucsc_colorstring: names, hex, and null" {
  assert_eq(@src.bf_to_ucsc_colorstring("red"), "255,0,0")
  assert_eq(@src.bf_to_ucsc_colorstring("tomato"), "255,99,71")
  assert_eq(@src.bf_to_ucsc_colorstring("#ff0000"), "255,0,0")
  assert_eq(@src.bf_to_ucsc_colorstring("#0f0"), "0,255,0")
  assert_eq(@src.bf_to_ucsc_colorstring("#ff000080"), "255,0,0")
  assert_eq(@src.bf_to_ucsc_colorstring(""), "0")
  assert_eq(@src.bf_to_ucsc_colorstring("none"), "0")
  assert_eq(@src.bf_to_ucsc_colorstring("not-a-color"), "0")
}

///|
test "bf_select_mask and indices: half-open window overlap" {
  let intervals = [
    n1_interval("chr1", 0, 10),
    n1_interval("chr1", 10, 20),
    n1_interval("chr1", 20, 30),
    n1_interval("chr2", 0, 10),
  ]
  let mask = @src.bf_select_mask(intervals, "chr1", 5, 15)
  assert_eq(mask.length(), 4)
  assert_true(mask[0])
  assert_true(mask[1])
  assert_false(mask[2])
  assert_false(mask[3])
  let indices = @src.bf_select_indices(intervals, "chr1", 5, 15)
  assert_eq(indices.length(), 2)
  assert_eq(indices[0], 0)
  assert_eq(indices[1], 1)
}

///|
test "bf_select_labels: filters annotated intervals" {
  let intervals = [n1_interval("chr1", 0, 10), n1_interval("chr1", 10, 20)]
  let view = @src.bf_make_viewframe_regions([
    ("left", "chr1", 0, 10),
    ("right", "chr1", 10, 20),
  ])
  let annotated = @src.bf_assign_labels(intervals, view)
  let selected = @src.bf_select_labels(annotated, ["right"])
  assert_eq(selected.length(), 1)
  assert_eq(selected[0].label(), "right")
  assert_eq(selected[0].interval().start, 10)
}

///|
test "bf_is_bedframe: rejects empty chromosome and empty span" {
  assert_true(@src.bf_is_bedframe([n1_interval("chr1", 0, 10)]))
  assert_true(@src.bf_is_bedframe([]))
  assert_false(@src.bf_is_bedframe([n1_interval("", 0, 10)]))
  assert_false(@src.bf_is_bedframe([n1_interval("chr1", 10, 10)]))
  assert_false(@src.bf_is_bedframe([n1_interval("chr1", -1, 10)]))
}

///|
test "bf_is_covering: complement of intervals is empty" {
  let view = [n1_interval("chr1", 0, 10), n1_interval("chr1", 10, 20)]
  assert_true(
    @src.bf_is_covering(
      [n1_interval("chr1", 0, 10), n1_interval("chr1", 10, 20)],
      view,
    ),
  )
  assert_false(@src.bf_is_covering([n1_interval("chr1", 0, 10)], view))
  assert_true(@src.bf_is_covering([n1_interval("chr1", 0, 20)], view))
}

///|
test "bf_is_tiling: non-overlapping covering contained" {
  let view = [n1_interval("chr1", 0, 20)]
  assert_true(
    @src.bf_is_tiling(
      [n1_interval("chr1", 0, 10), n1_interval("chr1", 10, 20)],
      view,
    ),
  )
  assert_false(
    @src.bf_is_tiling(
      [n1_interval("chr1", 0, 10), n1_interval("chr1", 5, 20)],
      view,
    ),
  )
  assert_false(@src.bf_is_tiling([n1_interval("chr1", 0, 5)], view))
  assert_false(@src.bf_is_tiling([n1_interval("chr1", 0, 30)], view))
}

///|
test "bf_is_chrom_dtype: name-level check" {
  assert_true(@src.bf_is_chrom_dtype("chr1"))
  assert_true(@src.bf_is_chrom_dtype("1"))
  assert_false(@src.bf_is_chrom_dtype(""))
  assert_false(@src.bf_is_chrom_dtype("chr 1"))
}

///|
test "bf_from_dict and bf_from_any: construct intervals" {
  let from_sizes = @src.bf_from_dict([("chr1", 1000), ("chr2", 500)])
  assert_eq(from_sizes.length(), 2)
  assert_eq(from_sizes[0].chrom, "chr1")
  assert_eq(from_sizes[0].start, 0)
  assert_eq(from_sizes[0].end, 1000)
  let from_rows = @src.bf_from_any([("chr1", 0, 10), ("chr2", 5, 20)])
  assert_eq(from_rows.length(), 2)
  assert_eq(from_rows[1].start, 5)
  assert_eq(from_rows[1].end, 20)
}

///|
test "bf_overlap_intervals_outer: inner and outer partitions" {
  let starts_a = [1, 3, 8, 12]
  let ends_a = [5, 8, 10, 14]
  let starts_b = [4, 10]
  let ends_b = [8, 11]
  let (inner_a, inner_b, outer_a, outer_b) = @src.bf_overlap_intervals_outer(
    starts_a, ends_a, starts_b, ends_b,
  )
  assert_eq(inner_a.length(), 2)
  assert_eq(inner_a[0], 0)
  assert_eq(inner_a[1], 1)
  assert_eq(inner_b[0], 0)
  assert_eq(inner_b[1], 0)
  assert_eq(outer_a.length(), 2)
  assert_eq(outer_a[0], 2)
  assert_eq(outer_a[1], 3)
  assert_eq(outer_b.length(), 1)
  assert_eq(outer_b[0], 1)
}

///|
test "bf_parse_region: chrom-only and interval forms" {
  match @src.bf_parse_region("chr1:100-200") {
    Some((chrom, start, end_)) => {
      assert_eq(chrom, "chr1")
      assert_eq(start, Some(99))
      assert_eq(end_, Some(200))
    }
    None => abort("chr1:100-200 should parse")
  }
  match @src.bf_parse_region("chr1") {
    Some((chrom, start, end_)) => {
      assert_eq(chrom, "chr1")
      assert_eq(start, None)
      assert_eq(end_, None)
    }
    None => abort("chr1 should parse")
  }
  match @src.bf_parse_region("") {
    Some(_) => abort("empty region should not parse")
    None => ()
  }
}

///|
test "bf_to_ucsc_colorstring_tuple: RGB and RGBA tuple forms" {
  assert_eq(@src.bf_to_ucsc_colorstring_tuple([1.0, 0.0, 0.0]), "255,0,0")
  assert_eq(@src.bf_to_ucsc_colorstring_tuple([0.0, 1.0, 0.0]), "0,255,0")
  assert_eq(@src.bf_to_ucsc_colorstring_tuple([0.0, 0.0, 1.0]), "0,0,255")
  assert_eq(@src.bf_to_ucsc_colorstring_tuple([0.5, 0.5, 0.5]), "127,127,127")
  assert_eq(@src.bf_to_ucsc_colorstring_tuple([1.0, 0.0, 0.0, 0.5]), "255,0,0")
}

///|
test "bf_to_ucsc_colorstring_tuple: malformed length maps to 0" {
  assert_eq(@src.bf_to_ucsc_colorstring_tuple([1.0, 0.0]), "0")
  assert_eq(@src.bf_to_ucsc_colorstring_tuple([]), "0")
}
