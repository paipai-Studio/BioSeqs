///|
/// biotite_graphics3.mbt — Biotite round 3: visualization (SVG output)
/// 8 features: plot_sequence_logo, plot_alignment_similarity_based,
/// plot_alignment_type_based, plot_dendrogram, plot_plasmid_map,
/// SymbolPlotter, FeaturePlotter, ColorScheme.

// #14 ColorScheme — color schemes for symbols
pub struct Biotite3ColorScheme {
  name : String
  symbol_colors : Array[(String, String)]
}

///|
pub fn biotite3_color_scheme(
  name : String,
  symbols : Array[String],
  colors : Array[String],
) -> Biotite3ColorScheme {
  let pairs = Array(capacity=symbols.length())
  for i in 0..<symbols.length() {
    let c = if i < colors.length() { colors[i] } else { "#808080" }
    pairs.push((symbols[i], c))
  }
  { name, symbol_colors: pairs, }
}

///|
pub fn biotite3_get_color_scheme(name : String) -> Biotite3ColorScheme {
  match name {
    "protein" =>
      biotite3_color_scheme(
        "protein",
        [
          "A", "R", "N", "D", "C", "E", "Q", "G", "H", "I", "L", "K", "M", "F", "P",
          "S", "T", "W", "Y", "V",
        ],
        [
          "#DB3333", "#DB3333", "#DB3333", "#DB3333", "#FFFF00", "#DB3333", "#DB3333",
          "#FFFFFF", "#DB3333", "#0000FF", "#0000FF", "#DB3333", "#0000FF", "#0000FF",
          "#FFFFFF", "#00FF00", "#00FF00", "#0000FF", "#00FF00", "#0000FF",
        ],
      )
    "nucleotide" =>
      biotite3_color_scheme("nucleotide", ["A", "C", "G", "T", "U"], [
        "#00FF00", "#0000FF", "#FFFF00", "#DB3333", "#DB3333",
      ])
    _ => biotite3_color_scheme("default", ["X"], ["#808080"])
  }
}

///|
pub fn biotite3_list_color_scheme_names() -> Array[String] {
  ["protein", "nucleotide"]
}

///|
pub fn biotite3_color_scheme_get(
  scheme : Biotite3ColorScheme,
  symbol : String,
) -> String {
  for i in 0..<scheme.symbol_colors.length() {
    if scheme.symbol_colors[i].0 == symbol {
      return scheme.symbol_colors[i].1
    }
  }
  "#808080"
}

// #15 plot_sequence_logo — SVG sequence logo

///|
pub fn biotite3_plot_sequence_logo(
  profile : Array[Array[Double]],
  alphabet : Array[String],
  height : Int32,
) -> String {
  let n_pos = profile.length()
  let col_width = 30
  let width = n_pos * col_width + 40
  let sb = StringBuilder()
  let _ = sb.write(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\">\n",
  )
  let _ = sb.write("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n")
  for pos in 0..<n_pos {
    let col = profile[pos]
    let mut y_offset = 0.0
    for sym_idx in 0..<col.length() {
      let freq = col[sym_idx]
      if freq > 0.01 {
        let sym = if sym_idx < alphabet.length() {
          alphabet[sym_idx]
        } else {
          "?"
        }
        let bar_height = freq * height.to_double() * 0.9
        let y = height.to_double() - bar_height - y_offset
        let _ = sb.write(
          "<rect x=\"" +
          (40 + pos * col_width).to_string() +
          "\" y=\"" +
          y.to_string() +
          "\" width=\"" +
          (col_width - 2).to_string() +
          "\" height=\"" +
          bar_height.to_string() +
          "\" fill=\"" +
          biotite3_get_color_scheme("nucleotide").symbol_colors[0].1 +
          "\" stroke=\"black\"/>\n",
        )
        let _ = sb.write(
          "<text x=\"" +
          (40 + pos * col_width + 14).to_string() +
          "\" y=\"" +
          (y + bar_height / 2.0).to_string() +
          "\" font-size=\"14\" text-anchor=\"middle\">" +
          sym +
          "</text>\n",
        )
        y_offset = y_offset + bar_height
      }
    }
  }
  let _ = sb.write("</svg>")
  sb.to_string()
}

// #16 plot_alignment_similarity_based — colored alignment by column similarity

///|
pub fn biotite3_plot_alignment_similarity_based(
  aligned : Array[String],
  names : Array[String],
) -> String {
  let sb = StringBuilder()
  let _ = sb.write("<table border=\"1\">\n")
  let seq_len = if aligned.length() > 0 { aligned[0].length() } else { 0 }
  for i in 0..<aligned.length() {
    let _ = sb.write("<tr><td>")
    let _ = sb.write(
      if i < names.length() {
        names[i]
      } else {
        "seq" + i.to_string()
      },
    )
    let _ = sb.write("</td><td>")
    for col in 0..<seq_len {
      if col < aligned[i].length() {
        let ch = aligned[i][col:col + 1].to_owned()
        let mut all_same = true
        for j in 0..<aligned.length() {
          if j != i && col < aligned[j].length() {
            let ch2 = aligned[j][col:col + 1].to_owned()
            if ch2 != ch {
              all_same = false
              break
            }
          }
        }
        let color = if all_same { "#00FF00" } else { "#FFFFFF" }
        let _ = sb.write(
          "<span style=\"background:" + color + "\">" + ch + "</span>",
        )
      }
    }
    let _ = sb.write("</td></tr>\n")
  }
  let _ = sb.write("</table>")
  sb.to_string()
}

// #17 plot_alignment_type_based — colored alignment by symbol type

///|
pub fn biotite3_plot_alignment_type_based(
  aligned : Array[String],
  names : Array[String],
  scheme : Biotite3ColorScheme,
) -> String {
  let sb = StringBuilder()
  let _ = sb.write("<table border=\"1\">\n")
  let seq_len = if aligned.length() > 0 { aligned[0].length() } else { 0 }
  for i in 0..<aligned.length() {
    let _ = sb.write("<tr><td>")
    let _ = sb.write(
      if i < names.length() {
        names[i]
      } else {
        "seq" + i.to_string()
      },
    )
    let _ = sb.write("</td><td>")
    for col in 0..<seq_len {
      if col < aligned[i].length() {
        let ch = aligned[i][col:col + 1].to_owned()
        let color = biotite3_color_scheme_get(scheme, ch)
        let _ = sb.write(
          "<span style=\"background:" + color + "\">" + ch + "</span>",
        )
      }
    }
    let _ = sb.write("</td></tr>\n")
  }
  let _ = sb.write("</table>")
  sb.to_string()
}

// #18 plot_dendrogram — dendrogram from tree (Newick-like)

///|
fn biotite3_count_leaves(clade : Clade) -> Int32 {
  if clade.clades.length() == 0 {
    1
  } else {
    let mut total = 0
    for child in clade.clades {
      total = total + biotite3_count_leaves(child)
    }
    total
  }
}

///|
fn biotite3_clade_depth(clade : Clade) -> Int32 {
  if clade.clades.length() == 0 {
    0
  } else {
    let mut maximum = 0
    for child in clade.clades {
      let child_depth = biotite3_clade_depth(child)
      if child_depth > maximum {
        maximum = child_depth
      }
    }
    maximum + 1
  }
}

///|
fn biotite3_layout_clade(
  clade : Clade,
  depth : Int32,
  x_step : Double,
  y_step : Double,
  top : Double,
  leaf_state : Array[Int32],
  sb : StringBuilder,
  color : String,
  font_size : Int32,
) -> (Double, Double) {
  let x = 20.0 + depth.to_double() * x_step
  if clade.clades.length() == 0 {
    let y = top + leaf_state[0].to_double() * y_step
    leaf_state[0] = leaf_state[0] + 1
    match clade.name {
      Some(name) =>
        sb.write_string(
          "<text x=\"" +
          (x + 4.0).to_string() +
          "\" y=\"" +
          (y + 3.0).to_string() +
          "\" font-size=\"" +
          font_size.to_string() +
          "\">" +
          name +
          "</text>\n",
        )
      None => ()
    }
    (x, y)
  } else {
    let mut sum_y = 0.0
    let mut count = 0
    let mut first_y = 0.0
    let mut last_y = 0.0
    for child in clade.clades {
      let (child_x, child_y) = biotite3_layout_clade(
        child,
        depth + 1,
        x_step,
        y_step,
        top,
        leaf_state,
        sb,
        color,
        font_size,
      )
      sb.write_string(
        "<line x1=\"" +
        x.to_string() +
        "\" y1=\"" +
        child_y.to_string() +
        "\" x2=\"" +
        child_x.to_string() +
        "\" y2=\"" +
        child_y.to_string() +
        "\" stroke=\"" +
        color +
        "\" stroke-width=\"2\"/>\n",
      )
      if count == 0 {
        first_y = child_y
      }
      last_y = child_y
      sum_y = sum_y + child_y
      count = count + 1
    }
    let y = sum_y / count.to_double()
    sb.write_string(
      "<line x1=\"" +
      x.to_string() +
      "\" y1=\"" +
      first_y.to_string() +
      "\" x2=\"" +
      x.to_string() +
      "\" y2=\"" +
      last_y.to_string() +
      "\" stroke=\"" +
      color +
      "\" stroke-width=\"2\"/>\n",
    )
    (x, y)
  }
}

///|
pub fn biotite3_plot_dendrogram(
  newick : String,
  width : Int32,
  height : Int32,
  color~ : String = "#333333",
  font_size~ : Int32 = 10,
) -> String {
  let sb = StringBuilder()
  sb.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\">\n",
  )
  sb.write_string("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n")
  match from_newick(newick) {
    Some(tree) => {
      let total = biotite3_count_leaves(tree.root)
      let depth = biotite3_clade_depth(tree.root)
      let x_step = if depth > 0 {
        (width.to_double() - 120.0) / depth.to_double()
      } else {
        0.0
      }
      let y_step = if total > 1 {
        (height.to_double() - 40.0) / (total - 1).to_double()
      } else {
        0.0
      }
      let state : Array[Int32] = [0]
      let _ = biotite3_layout_clade(
        tree.root,
        0,
        x_step,
        y_step,
        20.0,
        state,
        sb,
        color,
        font_size,
      )
    }
    None =>
      sb.write_string(
        "<text x=\"10\" y=\"20\" font-size=\"" +
        font_size.to_string() +
        "\">" +
        newick +
        "</text>\n",
      )
  }
  sb.write_string("</svg>")
  sb.to_string()
}

// #19 plot_plasmid_map — circular plasmid map

///|
pub fn biotite3_plot_plasmid_map(
  length : Int32,
  features : Array[(String, Int32, Int32, String)],
  radius : Int32,
  background~ : String = "white",
  ring_color~ : String = "black",
  font_size~ : Int32 = 10,
) -> String {
  let cx = radius + 50
  let cy = radius + 50
  let diameter = radius * 2
  let sb = StringBuilder()
  let _ = sb.write(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" +
    (diameter + 100).to_string() +
    "\" height=\"" +
    (diameter + 100).to_string() +
    "\">\n",
  )
  let _ = sb.write(
    "<rect width=\"100%\" height=\"100%\" fill=\"" + background + "\"/>\n",
  )
  let _ = sb.write(
    "<circle cx=\"" +
    cx.to_string() +
    "\" cy=\"" +
    cy.to_string() +
    "\" r=\"" +
    radius.to_string() +
    "\" fill=\"none\" stroke=\"" +
    ring_color +
    "\" stroke-width=\"2\"/>\n",
  )
  let _ = sb.write(
    "<text x=\"" +
    cx.to_string() +
    "\" y=\"" +
    cy.to_string() +
    "\" font-size=\"" +
    font_size.to_string() +
    "\" text-anchor=\"middle\">" +
    length.to_string() +
    " bp</text>\n",
  )
  for i in 0..<features.length() {
    let (name, start, stop, color) = features[i]
    let angle1 = start.to_double() / length.to_double() * 6.283185307179586
    let angle2 = stop.to_double() / length.to_double() * 6.283185307179586
    let x1 = cx.to_double() + radius.to_double() * @math.cos(angle1)
    let y1 = cy.to_double() + radius.to_double() * @math.sin(angle1)
    let x2 = cx.to_double() + radius.to_double() * @math.cos(angle2)
    let y2 = cy.to_double() + radius.to_double() * @math.sin(angle2)
    let _ = sb.write(
      "<path d=\"M " +
      x1.to_string() +
      " " +
      y1.to_string() +
      " A " +
      radius.to_string() +
      " " +
      radius.to_string() +
      " 0 0 1 " +
      x2.to_string() +
      " " +
      y2.to_string() +
      "\" fill=\"none\" stroke=\"" +
      color +
      "\" stroke-width=\"8\"/>\n",
    )
    let mid_angle = (angle1 + angle2) / 2.0
    let label_r = (radius + 20).to_double()
    let lx = cx.to_double() + label_r * @math.cos(mid_angle)
    let ly = cy.to_double() + label_r * @math.sin(mid_angle)
    let _ = sb.write(
      "<text x=\"" +
      lx.to_string() +
      "\" y=\"" +
      ly.to_string() +
      "\" font-size=\"" +
      font_size.to_string() +
      "\" text-anchor=\"middle\">" +
      name +
      "</text>\n",
    )
  }
  let _ = sb.write("</svg>")
  sb.to_string()
}

// #20 SymbolPlotter — abstract symbol drawing

///|
pub struct Biotite3SymbolPlotter {
  plotter_type : String
  color_scheme : Biotite3ColorScheme
}

///|
pub fn biotite3_symbol_plotter(
  plotter_type : String,
  scheme : Biotite3ColorScheme,
) -> Biotite3SymbolPlotter {
  { plotter_type, color_scheme: scheme, }
}

///|
pub fn biotite3_symbol_plotter_plot(
  plotter : Biotite3SymbolPlotter,
  symbol : String,
  x : Int32,
  y : Int32,
  size : Int32,
) -> String {
  let color = biotite3_color_scheme_get(plotter.color_scheme, symbol)
  "<rect x=\"" +
  x.to_string() +
  "\" y=\"" +
  y.to_string() +
  "\" width=\"" +
  size.to_string() +
  "\" height=\"" +
  size.to_string() +
  "\" fill=\"" +
  color +
  "\"/>\n<text x=\"" +
  (x + size / 2).to_string() +
  "\" y=\"" +
  (y + size / 2).to_string() +
  "\" font-size=\"" +
  (size / 2).to_string() +
  "\" text-anchor=\"middle\">" +
  symbol +
  "</text>"
}

// #21 FeaturePlotter — feature drawing

///|
pub struct Biotite3FeaturePlotter {
  feature_type : String
  color : String
}

///|
pub fn biotite3_feature_plotter(
  feature_type : String,
  color : String,
) -> Biotite3FeaturePlotter {
  { feature_type, color, }
}

///|
pub fn biotite3_feature_plotter_plot(
  plotter : Biotite3FeaturePlotter,
  start : Int32,
  stop : Int32,
  y : Int32,
  height : Int32,
) -> String {
  "<rect x=\"" +
  start.to_string() +
  "\" y=\"" +
  y.to_string() +
  "\" width=\"" +
  (stop - start).to_string() +
  "\" height=\"" +
  height.to_string() +
  "\" fill=\"" +
  plotter.color +
  "\" rx=\"3\"/>\n<text x=\"" +
  ((start + stop) / 2).to_string() +
  "\" y=\"" +
  (y + height / 2).to_string() +
  "\" font-size=\"10\" text-anchor=\"middle\">" +
  plotter.feature_type +
  "</text>"
}

///|
pub fn biotite3_coding_plotter() -> Biotite3FeaturePlotter {
  biotite3_feature_plotter("CDS", "#FF6600")
}

///|
pub fn biotite3_promoter_plotter() -> Biotite3FeaturePlotter {
  biotite3_feature_plotter("promoter", "#00CCFF")
}

///|
pub fn biotite3_terminator_plotter() -> Biotite3FeaturePlotter {
  biotite3_feature_plotter("terminator", "#FF0000")
}

///|
pub fn biotite3_rbs_plotter() -> Biotite3FeaturePlotter {
  biotite3_feature_plotter("RBS", "#00FF00")
}

///|
pub fn _biotite_graphics3_dummy() -> Unit {
  let _ = Biotite3ColorScheme::{ name: "", symbol_colors: [], }
  let _ = Biotite3SymbolPlotter::{
    plotter_type: "",
    color_scheme: biotite3_color_scheme("x", [], []),
  }
  let _ = Biotite3FeaturePlotter::{ feature_type: "", color: "", }
}

///|
pub fn biotite3_plot_alignment(
  aligned : Array[String],
  names~ : Array[String] = [],
) -> String {
  biotite3_plot_alignment_similarity_based(aligned, names)
}

///|
pub fn biotite3_plot_alignment_array(
  alignments : Array[Array[String]],
  names~ : Array[String] = [],
) -> String {
  let sb = StringBuilder()
  for i = 0; i < alignments.length(); i = i + 1 {
    sb.write_string("<div class=\"alignment\">")
    sb.write_string(
      biotite3_plot_alignment_similarity_based(alignments[i], names),
    )
    sb.write_string("</div>\n")
  }
  sb.to_string()
}

///|
pub struct Biotite3ArrayPlotter {
  names : Array[String]
}

///|
pub fn biotite3_array_plotter(
  names~ : Array[String] = [],
) -> Biotite3ArrayPlotter {
  { names, }
}

///|
pub fn Biotite3ArrayPlotter::plot(
  self : Biotite3ArrayPlotter,
  aligned : Array[String],
) -> String {
  biotite3_plot_alignment_similarity_based(aligned, self.names)
}

///|
pub fn Biotite3ArrayPlotter::plot_array(
  self : Biotite3ArrayPlotter,
  alignments : Array[Array[String]],
) -> String {
  biotite3_plot_alignment_array(alignments, names=self.names)
}

///|
pub fn biotite3_plot_feature_map(
  annotation : Biotite3Annotation,
  sequence_length : Int32,
  height~ : Int32 = 200,
) -> String {
  let width = if sequence_length > 0 { sequence_length * 8 + 40 } else { 400 }
  let sb = StringBuilder()
  sb.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\">\n",
  )
  sb.write_string("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n")
  sb.write_string(
    "<line x1=\"20\" y1=\"" +
    (height - 20).to_string() +
    "\" x2=\"" +
    (width - 20).to_string() +
    "\" y2=\"" +
    (height - 20).to_string() +
    "\" stroke=\"black\"/>\n",
  )
  for i = 0; i < annotation.features.length(); i = i + 1 {
    let feature = annotation.features[i]
    let start = if feature.loc.first < 0 { 0 } else { feature.loc.first }
    let stop = if feature.loc.last < start {
      start + 1
    } else {
      feature.loc.last + 1
    }
    let x = 20 + start * 8
    let w = if stop > start { (stop - start) * 8 } else { 8 }
    let y = 20 + i % 5 * 20
    let color = if feature.loc.strand < 0 {
      "#D55E00"
    } else if feature.loc.strand > 0 {
      "#0072B2"
    } else {
      "#999999"
    }
    sb.write_string(
      "<rect x=\"" +
      x.to_string() +
      "\" y=\"" +
      y.to_string() +
      "\" width=\"" +
      w.to_string() +
      "\" height=\"14\" fill=\"" +
      color +
      "\"/>\n",
    )
    sb.write_string(
      "<text x=\"" +
      x.to_string() +
      "\" y=\"" +
      (y + 32).to_string() +
      "\" font-size=\"10\">" +
      feature.key +
      "</text>\n",
    )
  }
  sb.write_string("</svg>\n")
  sb.to_string()
}

///|
pub struct Biotite3LetterPlotter {
  color : String
}

///|
pub fn biotite3_letter_plotter(
  color~ : String = "#FFFFFF",
) -> Biotite3LetterPlotter {
  { color, }
}

///|
pub fn Biotite3LetterPlotter::plot(
  self : Biotite3LetterPlotter,
  letter : String,
) -> String {
  "<span style=\"background:" + self.color + "\">" + letter + "</span>"
}

///|
pub fn biotite3_letter_similarity_plotter() -> Biotite3LetterPlotter {
  { color: "#00FF00", }
}

///|
pub fn biotite3_letter_type_plotter() -> Biotite3LetterPlotter {
  { color: "#DDDDDD", }
}

///|
fn biotite3_atom_color(element : String, fallback : String) -> String {
  match element {
    "C" => "#8C8C8C"
    "N" => "#3050F8"
    "O" => "#FF0D0D"
    "S" => "#FFFF30"
    "P" => "#FF8000"
    "H" => "#FFFFFF"
    _ => if fallback.length() > 0 { fallback } else { "#FF1493" }
  }
}

///|
pub fn biotite3_plot_atoms(
  array : AtomArray,
  width~ : Int32 = 600,
  height~ : Int32 = 600,
  radius~ : Double = 0.4,
  color~ : String = "",
  color_by_element~ : Bool = true,
  background~ : String = "white",
  angle_x~ : Double = 0.0,
  angle_y~ : Double = 0.0,
) -> String {
  let sb = StringBuilder()
  sb.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\">\n",
  )
  sb.write_string(
    "<rect width=\"100%\" height=\"100%\" fill=\"" + background + "\"/>\n",
  )
  let n = array.len()
  if n > 0 {
    let cos_x = @math.cos(angle_x)
    let sin_x = @math.sin(angle_x)
    let cos_y = @math.cos(angle_y)
    let sin_y = @math.sin(angle_y)
    let projected : Array[Vector3] = Array(capacity=n)
    for i = 0; i < n; i = i + 1 {
      let point = array.coords[i]
      let y1 = point.y * cos_x - point.z * sin_x
      let z1 = point.y * sin_x + point.z * cos_x
      let x2 = point.x * cos_y + z1 * sin_y
      let z2 = -point.x * sin_y + z1 * cos_y
      projected.push(Vector3::new(x2, y1, z2))
    }
    let mut center_x = 0.0
    let mut center_y = 0.0
    let mut min_x = 1.0e30
    let mut max_x = -1.0e30
    let mut min_y = 1.0e30
    let mut max_y = -1.0e30
    for i = 0; i < n; i = i + 1 {
      center_x = center_x + projected[i].x
      center_y = center_y + projected[i].y
    }
    center_x = center_x / n.to_double()
    center_y = center_y / n.to_double()
    for i = 0; i < n; i = i + 1 {
      let dx = projected[i].x - center_x
      let dy = projected[i].y - center_y
      min_x = if dx < min_x { dx } else { min_x }
      max_x = if dx > max_x { dx } else { max_x }
      min_y = if dy < min_y { dy } else { min_y }
      max_y = if dy > max_y { dy } else { max_y }
    }
    let span_x = max_x - min_x
    let span_y = max_y - min_y
    let span = if span_x > span_y { span_x } else { span_y }
    let canvas = if width < height { width } else { height }
    let scale = if span > 0.0 {
      (canvas.to_double() - 40.0) / span
    } else {
      1.0
    }
    let order : Array[Int32] = Array::make(n, 0)
    for i = 0; i < n; i = i + 1 {
      order[i] = i
    }
    order.sort_by(fn(a, b) {
      if projected[a].z < projected[b].z {
        -1
      } else if projected[a].z > projected[b].z {
        1
      } else {
        0
      }
    })
    let mut atom_radius = radius * scale
    if atom_radius < 1.0 {
      atom_radius = 1.0
    }
    for i = 0; i < n; i = i + 1 {
      let index = order[i]
      let px = width.to_double() / 2.0 + (projected[index].x - center_x) * scale
      let py = height.to_double() / 2.0 -
        (projected[index].y - center_y) * scale
      let fill = if color_by_element {
        biotite3_atom_color(array.elements[index], color)
      } else {
        color
      }
      sb.write_string(
        "<circle cx=\"" +
        px.to_string() +
        "\" cy=\"" +
        py.to_string() +
        "\" r=\"" +
        atom_radius.to_string() +
        "\" fill=\"" +
        fill +
        "\" fill-opacity=\"0.85\"/>\n",
      )
    }
  }
  sb.write_string("</svg>\n")
  sb.to_string()
}

///|
pub fn biotite3_plot_nucleotide_helix(
  array : AtomArray,
  width~ : Int32 = 400,
  height~ : Int32 = 800,
  color~ : String = "#0072B2",
  period~ : Int32 = 10,
) -> String {
  let sb = StringBuilder()
  sb.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\">\n",
  )
  sb.write_string("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n")
  let starts = array.get_residue_starts()
  let ends = array.get_residue_ends()
  let points : Array[(Double, Double)] = Array(capacity=starts.length())
  let count = starts.length()
  let amplitude = width.to_double() * 0.3
  let period_value = if period > 0 { period.to_double() } else { 10.0 }
  for r = 0; r < count; r = r + 1 {
    let mut index = starts[r]
    for i = starts[r]; i < ends[r]; i = i + 1 {
      let name = to_uppercase(array.names[i])
      if name == "P" || name == "C1'" {
        index = i
        break
      }
    }
    let phase = 2.0 * 3.141592653589793 * r.to_double() / period_value
    let x = width.to_double() / 2.0 + amplitude * @math.sin(phase)
    let y = if count > 1 {
      20.0 +
      r.to_double() * (height.to_double() - 40.0) / (count - 1).to_double()
    } else {
      height.to_double() / 2.0
    }
    let _ = array.coords[index]
    points.push((x, y))
  }
  if points.length() > 1 {
    let path = StringBuilder()
    for i = 0; i < points.length(); i = i + 1 {
      let (x, y) = points[i]
      if i == 0 {
        let _ = path.write_string("M ")
        let _ = path.write_string(x.to_string())
        let _ = path.write_char(' ')
        let _ = path.write_string(y.to_string())
      } else {
        let _ = path.write_string(" L ")
        let _ = path.write_string(x.to_string())
        let _ = path.write_char(' ')
        let _ = path.write_string(y.to_string())
      }
    }
    sb.write_string(
      "<path d=\"" +
      path.to_string() +
      "\" fill=\"none\" stroke=\"" +
      color +
      "\" stroke-width=\"3\"/>\n",
    )
  }
  for point in points {
    let (x, y) = point
    sb.write_string(
      "<circle cx=\"" +
      x.to_string() +
      "\" cy=\"" +
      y.to_string() +
      "\" r=\"3\" fill=\"" +
      color +
      "\"/>\n",
    )
  }
  sb.write_string("</svg>\n")
  sb.to_string()
}

///|
fn biotite3_residue_color(residue : Char) -> String {
  match residue {
    'D' | 'E' => "#E69F00"
    'K' | 'R' | 'H' => "#0072B2"
    'S' | 'T' | 'N' | 'Q' | 'C' | 'Y' => "#009E73"
    'A' | 'V' | 'L' | 'I' | 'M' | 'F' | 'W' | 'P' | 'G' => "#F0E442"
    '-' | '.' => "#DDDDDD"
    _ => "#999999"
  }
}

///|
pub fn biotite3_clepaps(
  aligned : Array[String],
  names~ : Array[String] = [],
  cell_size~ : Int32 = 12,
) -> String {
  let rows = aligned.length()
  let cols = if rows > 0 { aligned[0].length() } else { 0 }
  let label_width = 80
  let width = label_width + cols * cell_size + 10
  let height = rows * cell_size + 20
  let sb = StringBuilder()
  sb.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\">\n",
  )
  sb.write_string("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n")
  for r = 0; r < rows; r = r + 1 {
    let name = if r < names.length() { names[r] } else { (r + 1).to_string() }
    let text_y = 10 + r * cell_size + cell_size * 3 / 4
    sb.write_string(
      "<text x=\"4\" y=\"" +
      text_y.to_string() +
      "\" font-size=\"10\" font-family=\"monospace\">" +
      name +
      "</text>\n",
    )
    for c = 0; c < cols; c = c + 1 {
      let residue = if c < aligned[r].length() {
        aligned[r].unsafe_get(c).unsafe_to_char()
      } else {
        '-'
      }
      let x = label_width + c * cell_size
      let y = 10 + r * cell_size
      sb.write_string(
        "<rect x=\"" +
        x.to_string() +
        "\" y=\"" +
        y.to_string() +
        "\" width=\"" +
        cell_size.to_string() +
        "\" height=\"" +
        cell_size.to_string() +
        "\" fill=\"" +
        biotite3_residue_color(residue) +
        "\" stroke=\"white\"/>\n",
      )
      sb.write_string(
        "<text x=\"" +
        (x + cell_size / 4).to_string() +
        "\" y=\"" +
        (y + cell_size * 3 / 4).to_string() +
        "\" font-size=\"9\" font-family=\"monospace\">" +
        residue.to_string() +
        "</text>\n",
      )
    }
  }
  sb.write_string("</svg>\n")
  sb.to_string()
}
