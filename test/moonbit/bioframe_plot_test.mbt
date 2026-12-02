///|
/// Tests for multi-track interval SVG and gene-model rendering.

///|
test "bf_plot_intervals: multi-track SVG with labels and titles" {
  let tracks = [
    @src.BfPlotTrack::new("A", "#ff0000", [
      @src.BedInterval::new("chr1", 10, 20),
      @src.BedInterval::new("chr1", 30, 40),
    ]),
    @src.BfPlotTrack::new("B", "#0000ff", [
      @src.BedInterval::new("chr1", 15, 35),
    ]),
  ]
  let svg = @src.bf_plot_intervals(tracks, "chr1:1-100")
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("</svg>"))
  assert_true(svg.contains(">A<"))
  assert_true(svg.contains(">B<"))
  assert_true(svg.contains("#ff0000"))
  assert_true(svg.contains("#0000ff"))
  assert_true(svg.contains("chr1:10-20"))
  assert_true(svg.contains("chr1:15-35"))
}

///|
test "bf_plot_intervals: bare chromosome uses interval max end" {
  let tracks = [
    @src.BfPlotTrack::new("A", "#333333", [
      @src.BedInterval::new("chr1", 0, 250),
    ]),
  ]
  let svg = @src.bf_plot_intervals(tracks, "chr1")
  assert_true(svg.contains("chr1:0-250"))
}

///|
test "bf_plot_intervals: labels are XML-escaped" {
  let tracks = [
    @src.BfPlotTrack::new("A&B", "#333333", [
      @src.BedInterval::new("chr1", 0, 10),
    ]),
  ]
  let svg = @src.bf_plot_intervals(tracks, "chr1:1-10")
  assert_true(svg.contains("A&amp;B"))
}

///|
test "bf_plot_genes: baseline, exons and strand" {
  let gene = @src.BfPlotGene::new(
    "G1",
    "chr1",
    0,
    100,
    [(0, 20), (40, 60)],
    strand="+",
  )
  let svg = @src.bf_plot_genes([gene], "chr1:1-100")
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("</svg>"))
  assert_true(svg.contains("G1"))
  assert_true(svg.contains("<line"))
  assert_true(svg.contains("#4c78a8"))
  assert_true(svg.contains("font-size=\"12\""))
}
