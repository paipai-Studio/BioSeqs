/// bioframe_plot.mbt — Multi-track interval SVG rendering.
///
/// `bf_plot_intervals` renders one row per track; `bf_plot_genes` renders a
/// simple gene model (baseline + exon blocks + strand arrow). Output is an SVG
/// string, so callers can embed it in HTML or save it without any I/O here.

///|
pub struct BfPlotTrack {
  label : String
  color : String
  intervals : Array[BedInterval]
}

///|
pub fn BfPlotTrack::new(
  label : String,
  color : String,
  intervals : Array[BedInterval],
) -> BfPlotTrack {
  { label, color, intervals, }
}

///|
pub fn BfPlotTrack::label(self : BfPlotTrack) -> String {
  self.label
}

///|
pub fn BfPlotTrack::color(self : BfPlotTrack) -> String {
  self.color
}

///|
pub fn BfPlotTrack::intervals(self : BfPlotTrack) -> Array[BedInterval] {
  self.intervals
}

///|
pub struct BfPlotGene {
  name : String
  chrom : String
  start : Int32
  end : Int32
  exons : Array[(Int32, Int32)]
  strand : String
}

///|
pub fn BfPlotGene::new(
  name : String,
  chrom : String,
  start : Int32,
  end_ : Int32,
  exons : Array[(Int32, Int32)],
  strand~ : String = ".",
) -> BfPlotGene {
  { name, chrom, start, end: end_, exons, strand, }
}

///|
fn bf_plot_escape(text : String) -> String {
  text
  .replace_all(old="&", new="&amp;")
  .replace_all(old="<", new="&lt;")
  .replace_all(old=">", new="&gt;")
}

///|
fn bf_plot_region_bounds(
  tracks : Array[BfPlotTrack],
  region : String,
) -> (String, Int32, Int32) {
  let (chrom, start_opt, end_opt) = bf_parse_region_string(region)
  let start = match start_opt {
    Some(s) => s
    None => 0
  }
  let mut end = match end_opt {
    Some(e) => e
    None => {
      let mut mx = start + 1000
      for t in tracks {
        for iv in t.intervals {
          if iv.chrom == chrom && iv.end > mx {
            mx = iv.end
          }
        }
      }
      mx
    }
  }
  if end <= start {
    end = start + 1
  }
  (chrom, start, end)
}

///|
/// Render multiple tracks of intervals as a stacked SVG.
pub fn bf_plot_intervals(
  tracks : Array[BfPlotTrack],
  region : String,
  width~ : Int32 = 800,
  track_height~ : Int32 = 20,
  gap~ : Int32 = 6,
  margin~ : Int32 = 40,
) -> String {
  let (chrom, region_start, region_end) = bf_plot_region_bounds(tracks, region)
  let span = region_end - region_start
  let plot_width = if width - margin * 2 > 0 { width - margin * 2 } else { 1 }
  let height = margin * 2 + tracks.length() * (track_height + gap)
  let sb = StringBuilder()
  sb.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\">\n",
  )
  sb.write_string(
    "<rect x=\"0\" y=\"0\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\" fill=\"#ffffff\"/>\n",
  )
  sb.write_string(
    "<text x=\"4\" y=\"" +
    (margin / 2).to_string() +
    "\" font-size=\"11\" fill=\"#333\">" +
    bf_plot_escape(chrom) +
    ":" +
    region_start.to_string() +
    "-" +
    region_end.to_string() +
    "</text>\n",
  )
  for ti = 0; ti < tracks.length(); ti = ti + 1 {
    let track = tracks[ti]
    let y = margin + ti * (track_height + gap)
    sb.write_string(
      "<text x=\"4\" y=\"" +
      (y + track_height - 4).to_string() +
      "\" font-size=\"11\" fill=\"#333\">" +
      bf_plot_escape(track.label) +
      "</text>\n",
    )
    for iv in track.intervals {
      if iv.chrom != chrom {
        continue
      }
      let s = if iv.start > region_start { iv.start } else { region_start }
      let e = if iv.end < region_end { iv.end } else { region_end }
      if e <= s {
        continue
      }
      let x = margin + (s - region_start) * plot_width / span
      let mut w = (e - s) * plot_width / span
      if w < 1 {
        w = 1
      }
      sb.write_string(
        "<rect x=\"" +
        x.to_string() +
        "\" y=\"" +
        y.to_string() +
        "\" width=\"" +
        w.to_string() +
        "\" height=\"" +
        track_height.to_string() +
        "\" fill=\"" +
        bf_plot_escape(track.color) +
        "\"><title>" +
        bf_plot_escape(chrom) +
        ":" +
        s.to_string() +
        "-" +
        e.to_string() +
        "</title></rect>\n",
      )
    }
  }
  sb.write_string("</svg>\n")
  sb.to_string()
}

///|
fn bf_plot_gene_bounds(
  genes : Array[BfPlotGene],
  region : String,
) -> (String, Int32, Int32) {
  let (chrom, start_opt, end_opt) = bf_parse_region_string(region)
  let start = match start_opt {
    Some(s) => s
    None => 0
  }
  let mut end = match end_opt {
    Some(e) => e
    None => {
      let mut mx = start + 1000
      for g in genes {
        if g.chrom == chrom && g.end > mx {
          mx = g.end
        }
      }
      mx
    }
  }
  if end <= start {
    end = start + 1
  }
  (chrom, start, end)
}

///|
/// Render a simple gene model (baseline, exon blocks, name, strand arrow).
pub fn bf_plot_genes(
  genes : Array[BfPlotGene],
  region : String,
  width~ : Int32 = 800,
  track_height~ : Int32 = 28,
  gap~ : Int32 = 6,
  margin~ : Int32 = 40,
) -> String {
  let (chrom, region_start, region_end) = bf_plot_gene_bounds(genes, region)
  let span = region_end - region_start
  let plot_width = if width - margin * 2 > 0 { width - margin * 2 } else { 1 }
  let height = margin * 2 + genes.length() * (track_height + gap)
  let sb = StringBuilder()
  sb.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\">\n",
  )
  sb.write_string(
    "<rect x=\"0\" y=\"0\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\" fill=\"#ffffff\"/>\n",
  )
  for gi = 0; gi < genes.length(); gi = gi + 1 {
    let g = genes[gi]
    if g.chrom != chrom {
      continue
    }
    let y = margin + gi * (track_height + gap)
    let s = if g.start > region_start { g.start } else { region_start }
    let e = if g.end < region_end { g.end } else { region_end }
    if e <= s {
      continue
    }
    let x = margin + (s - region_start) * plot_width / span
    let w = (e - s) * plot_width / span
    let mid_y = y + track_height / 2
    sb.write_string(
      "<line x1=\"" +
      x.to_string() +
      "\" y1=\"" +
      mid_y.to_string() +
      "\" x2=\"" +
      (x + w).to_string() +
      "\" y2=\"" +
      mid_y.to_string() +
      "\" stroke=\"#555\" stroke-width=\"2\"/>\n",
    )
    sb.write_string(
      "<text x=\"" +
      x.to_string() +
      "\" y=\"" +
      (y + 10).to_string() +
      "\" font-size=\"11\" fill=\"#333\">" +
      bf_plot_escape(g.name) +
      "</text>\n",
    )
    for exon in g.exons {
      let es = if exon.0 > region_start { exon.0 } else { region_start }
      let ee = if exon.1 < region_end { exon.1 } else { region_end }
      if ee <= es {
        continue
      }
      let ex = margin + (es - region_start) * plot_width / span
      let mut ew = (ee - es) * plot_width / span
      if ew < 1 {
        ew = 1
      }
      sb.write_string(
        "<rect x=\"" +
        ex.to_string() +
        "\" y=\"" +
        (y + track_height / 2 - 4).to_string() +
        "\" width=\"" +
        ew.to_string() +
        "\" height=\"8\" fill=\"#4c78a8\"/>\n",
      )
    }
    let arrow = if g.strand == "-" { "<" } else { ">" }
    sb.write_string(
      "<text x=\"" +
      (x + w - 8).to_string() +
      "\" y=\"" +
      (mid_y - 2).to_string() +
      "\" font-size=\"12\" fill=\"#555\">" +
      arrow +
      "</text>\n",
    )
  }
  sb.write_string("</svg>\n")
  sb.to_string()
}
