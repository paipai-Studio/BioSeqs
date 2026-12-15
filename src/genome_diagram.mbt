///|
/// GenomeDiagram - Genome diagram data model for visualization.
/// Inspired by Biopython's Bio.Graphics.GenomeDiagram module.
/// Provides data structures for representing genome diagrams
/// with tracks, features, and styling for SVG output.

///|
/// FeatureShape: the shape used to draw a feature in the diagram.
pub enum FeatureShape {
  Rectangle
  Arrow
  Diamond
  CrossedArrow
  Terminators
}

///|
pub fn FeatureShape::to_string(self : FeatureShape) -> String {
  match self {
    Rectangle => "rectangle"
    Arrow => "arrow"
    Diamond => "diamond"
    CrossedArrow => "crossed_arrow"
    Terminators => "terminators"
  }
}

///|
pub fn FeatureShape::from_string(s : String) -> FeatureShape {
  match s {
    "arrow" => Arrow
    "diamond" => Diamond
    "crossed_arrow" => CrossedArrow
    "terminators" => Terminators
    _ => Rectangle
  }
}

///|
/// Helper to create a Rectangle shape.
pub fn gd_rectangle_shape() -> FeatureShape {
  Rectangle
}

///|
/// Helper to create an Arrow shape.
pub fn gd_arrow_shape() -> FeatureShape {
  Arrow
}

///|
/// Helper to create a Diamond shape.
pub fn gd_diamond_shape() -> FeatureShape {
  Diamond
}

///|
/// Helper to create a CrossedArrow shape.
pub fn gd_crossed_arrow_shape() -> FeatureShape {
  CrossedArrow
}

///|
/// Helper to create a Terminators shape.
pub fn gd_terminators_shape() -> FeatureShape {
  Terminators
}

///|
/// DiagramStyle: styling options for the diagram.
pub struct DiagramStyle {
  circular : Bool
  linear : Bool
  scale : Double
  border : Bool
  color_scheme : String
}

///|
pub fn DiagramStyle::new(
  circular~ : Bool = false,
  linear~ : Bool = true,
  scale~ : Double = 1.0,
  border~ : Bool = true,
  color_scheme~ : String = "default",
) -> DiagramStyle {
  DiagramStyle::{ circular, linear, scale, border, color_scheme, }
}

///|
pub fn DiagramStyle::circular(self : DiagramStyle) -> Bool {
  self.circular
}

///|
pub fn DiagramStyle::linear(self : DiagramStyle) -> Bool {
  self.linear
}

///|
pub fn DiagramStyle::scale(self : DiagramStyle) -> Double {
  self.scale
}

///|
pub fn DiagramStyle::border(self : DiagramStyle) -> Bool {
  self.border
}

///|
pub fn DiagramStyle::color_scheme(self : DiagramStyle) -> String {
  self.color_scheme
}

///|
pub fn DiagramStyle::set_circular(
  self : DiagramStyle,
  v : Bool,
) -> DiagramStyle {
  DiagramStyle::{ ..self, circular: v, linear: !v, }
}

///|
pub fn DiagramStyle::set_linear(self : DiagramStyle, v : Bool) -> DiagramStyle {
  DiagramStyle::{ ..self, linear: v, circular: !v, }
}

///|
pub fn DiagramStyle::set_scale(self : DiagramStyle, v : Double) -> DiagramStyle {
  DiagramStyle::{ ..self, scale: v, }
}

///|
pub fn DiagramStyle::set_border(self : DiagramStyle, v : Bool) -> DiagramStyle {
  DiagramStyle::{ ..self, border: v, }
}

///|
pub fn DiagramStyle::set_color_scheme(
  self : DiagramStyle,
  v : String,
) -> DiagramStyle {
  DiagramStyle::{ ..self, color_scheme: v, }
}

///|
/// DiagramFeature: a feature on the diagram (nucleotide level).
pub struct DiagramFeature {
  start : Int32
  end : Int32
  strand : String
  label : String
  color : String
  shape : FeatureShape
  depth : Int32
}

///|
pub fn DiagramFeature::new(
  start : Int32,
  end : Int32,
  strand~ : String = "+",
  label~ : String = "",
  color~ : String = "#45B7D1",
  shape~ : FeatureShape = Rectangle,
  depth~ : Int32 = 0,
) -> DiagramFeature {
  DiagramFeature::{ start, end, strand, label, color, shape, depth, }
}

///|
pub fn DiagramFeature::start(self : DiagramFeature) -> Int32 {
  self.start
}

///|
pub fn DiagramFeature::end(self : DiagramFeature) -> Int32 {
  self.end
}

///|
pub fn DiagramFeature::strand(self : DiagramFeature) -> String {
  self.strand
}

///|
pub fn DiagramFeature::label(self : DiagramFeature) -> String {
  self.label
}

///|
pub fn DiagramFeature::color(self : DiagramFeature) -> String {
  self.color
}

///|
pub fn DiagramFeature::shape(self : DiagramFeature) -> FeatureShape {
  self.shape
}

///|
pub fn DiagramFeature::depth(self : DiagramFeature) -> Int32 {
  self.depth
}

///|
pub fn DiagramFeature::with_color(
  self : DiagramFeature,
  color : String,
) -> DiagramFeature {
  DiagramFeature::{ ..self, color, }
}

///|
pub fn DiagramFeature::with_label(
  self : DiagramFeature,
  label : String,
) -> DiagramFeature {
  DiagramFeature::{ ..self, label, }
}

///|
pub fn DiagramFeature::with_depth(
  self : DiagramFeature,
  depth : Int32,
) -> DiagramFeature {
  DiagramFeature::{ ..self, depth, }
}

///|
pub fn DiagramFeature::overlaps(
  self : DiagramFeature,
  start : Int32,
  end : Int32,
) -> Bool {
  self.start < end && self.end > start
}

///|
pub fn DiagramFeature::length(self : DiagramFeature) -> Int32 {
  let diff = self.end - self.start
  if diff > 0 {
    diff
  } else {
    -diff
  }
}

///|
/// TrackFeature: a feature belonging to a track (amino acid level).
pub struct TrackFeature {
  start : Int32
  end : Int32
  strand : String
  label : String
  color : String
  shape : FeatureShape
}

///|
pub fn TrackFeature::new(
  start : Int32,
  end : Int32,
  strand~ : String = "+",
  label~ : String = "",
  color~ : String = "#FF6B6B",
  shape~ : FeatureShape = Rectangle,
) -> TrackFeature {
  TrackFeature::{ start, end, strand, label, color, shape, }
}

///|
pub fn TrackFeature::start(self : TrackFeature) -> Int32 {
  self.start
}

///|
pub fn TrackFeature::end(self : TrackFeature) -> Int32 {
  self.end
}

///|
pub fn TrackFeature::strand(self : TrackFeature) -> String {
  self.strand
}

///|
pub fn TrackFeature::label(self : TrackFeature) -> String {
  self.label
}

///|
pub fn TrackFeature::color(self : TrackFeature) -> String {
  self.color
}

///|
pub fn TrackFeature::shape(self : TrackFeature) -> FeatureShape {
  self.shape
}

///|
pub fn TrackFeature::with_color(
  self : TrackFeature,
  color : String,
) -> TrackFeature {
  TrackFeature::{ ..self, color, }
}

///|
pub fn TrackFeature::with_label(
  self : TrackFeature,
  label : String,
) -> TrackFeature {
  TrackFeature::{ ..self, label, }
}

///|
pub fn TrackFeature::length(self : TrackFeature) -> Int32 {
  let diff = self.end - self.start
  if diff > 0 {
    diff
  } else {
    -diff
  }
}

///|
/// Track: a track on the diagram containing track features.

///|
/// 曲线数据轨道 (Biopython GraphSet 对应: GC skew / AT 含量等逐位数值).
pub(all) struct DiagramGraph {
  /// (位置, 值) 数据点, 位置为基因组坐标.
  points : Array[(Double, Double)]
  /// 曲线颜色.
  color : String
  /// 是否填充曲线下方.
  fill : Bool
  /// 值域参考线 (0 或给定基线).
  baseline : Double
}

///|
pub struct Track {
  name : String
  features : Array[TrackFeature]
  is_labeled : Bool
  color_scheme : String
  graph : DiagramGraph?
}

///|
pub fn Track::new(
  name : String,
  is_labeled~ : Bool = true,
  color_scheme~ : String = "default",
) -> Track {
  Track::{ name, features: [], is_labeled, color_scheme, graph: None, }
}

///|
pub fn Track::name(self : Track) -> String {
  self.name
}

///|
pub fn Track::features(self : Track) -> Array[TrackFeature] {
  self.features
}

///|
pub fn Track::is_labeled(self : Track) -> Bool {
  self.is_labeled
}

///|
pub fn Track::color_scheme(self : Track) -> String {
  self.color_scheme
}

///|
pub fn Track::feature_count(self : Track) -> Int32 {
  self.features.length()
}

///|
pub fn Track::add_feature(self : Track, feature : TrackFeature) -> Track {
  let new_features : Array[TrackFeature] = []
  for f in self.features {
    new_features.push(f)
  }
  new_features.push(feature)
  Track::{ ..self, features: new_features, }
}

///|
pub fn Track::set_is_labeled(self : Track, v : Bool) -> Track {
  Track::{ ..self, is_labeled: v, }
}

///|
/// 设置曲线数据轨道 (GraphSet).
pub fn Track::set_graph(self : Track, graph : DiagramGraph) -> Track {
  Track::{
    name: self.name,
    features: self.features,
    is_labeled: self.is_labeled,
    color_scheme: self.color_scheme,
    graph: Some(graph),
  }
}

///|
/// 曲线数据 (无则 None).
pub fn Track::graph(self : Track) -> DiagramGraph? {
  self.graph
}

///|
pub fn Track::set_color_scheme(self : Track, v : String) -> Track {
  Track::{ ..self, color_scheme: v, }
}

///|
/// Diagram: the main genome diagram structure.
pub struct Diagram {
  tracks : Array[Track]
  features : Array[DiagramFeature]
  name : String
  start : Int32
  end : Int32
  style : DiagramStyle
}

///|
pub fn Diagram::new(name : String, start : Int32, end : Int32) -> Diagram {
  Diagram::{
    tracks: [],
    features: [],
    name,
    start,
    end,
    style: DiagramStyle::new(),
  }
}

///|
pub fn Diagram::name(self : Diagram) -> String {
  self.name
}

///|
pub fn Diagram::start(self : Diagram) -> Int32 {
  self.start
}

///|
pub fn Diagram::end(self : Diagram) -> Int32 {
  self.end
}

///|
pub fn Diagram::style(self : Diagram) -> DiagramStyle {
  self.style
}

///|
pub fn Diagram::tracks(self : Diagram) -> Array[Track] {
  self.tracks
}

///|
pub fn Diagram::features(self : Diagram) -> Array[DiagramFeature] {
  self.features
}

///|
pub fn Diagram::length(self : Diagram) -> Int32 {
  let diff = self.end - self.start
  if diff > 0 {
    diff
  } else {
    -diff
  }
}

///|
pub fn Diagram::track_count(self : Diagram) -> Int32 {
  self.tracks.length()
}

///|
pub fn Diagram::feature_count(self : Diagram) -> Int32 {
  let mut count = self.features.length()
  for track in self.tracks {
    count = count + track.feature_count()
  }
  count
}

///|
pub fn Diagram::with_style(self : Diagram, style : DiagramStyle) -> Diagram {
  Diagram::{ ..self, style, }
}

///|
/// 嵌入一个外部构造的 Track 实例 (可含曲线数据与自定义颜色/形状的
/// feature — 对应 Biopython 的 `diagram.draw(track)` 语义).
pub fn Diagram::add_track_object(self : Diagram, track : Track) -> Diagram {
  let new_tracks : Array[Track] = []
  for t in self.tracks {
    new_tracks.push(t)
  }
  new_tracks.push(track)
  Diagram::{ ..self, tracks: new_tracks, }
}

///|
pub fn Diagram::add_track(self : Diagram, track_name : String) -> Diagram {
  let track = Track::new(track_name)
  let new_tracks : Array[Track] = []
  for t in self.tracks {
    new_tracks.push(t)
  }
  new_tracks.push(track)
  Diagram::{ ..self, tracks: new_tracks, }
}

///|
pub fn Diagram::add_feature_to_diagram(
  self : Diagram,
  start : Int32,
  end : Int32,
  strand : String,
  label : String,
  shape : FeatureShape,
) -> Diagram {
  let feature = DiagramFeature::new(start, end, strand~, label~, shape~)
  let new_features : Array[DiagramFeature] = []
  for f in self.features {
    new_features.push(f)
  }
  new_features.push(feature)
  Diagram::{ ..self, features: new_features, }
}

///|
pub fn Diagram::add_feature_to_track(
  self : Diagram,
  track_name : String,
  start : Int32,
  end : Int32,
  strand : String,
  label : String,
) -> Diagram {
  let feature = TrackFeature::new(start, end, strand~, label~)
  let new_tracks : Array[Track] = []
  for track in self.tracks {
    if track.name == track_name {
      new_tracks.push(track.add_feature(feature))
    } else {
      new_tracks.push(track)
    }
  }
  Diagram::{ ..self, tracks: new_tracks, }
}

///|
pub fn Diagram::get_track_features(
  self : Diagram,
  track_name : String,
) -> Array[TrackFeature] {
  for track in self.tracks {
    if track.name == track_name {
      return track.features
    }
  }
  []
}

///|
pub fn Diagram::find_overlapping(
  self : Diagram,
  start : Int32,
  end : Int32,
) -> Array[DiagramFeature] {
  let result : Array[DiagramFeature] = []
  for feature in self.features {
    if feature.overlaps(start, end) {
      result.push(feature)
    }
  }
  result
}

///|
pub fn Diagram::label_features_auto(
  self : Diagram,
  min_size : Int32,
) -> Diagram {
  let new_features : Array[DiagramFeature] = []
  for feature in self.features {
    let f = if feature.length() > min_size && feature.label() == "" {
      feature.with_label("feature_" + feature.start.to_string())
    } else {
      feature
    }
    new_features.push(f)
  }
  Diagram::{ ..self, features: new_features, }
}

///|
pub fn Diagram::to_svg(self : Diagram, width : Int32, height : Int32) -> String {
  if self.style.circular() {
    return gd_circular_svg(self, width, height)
  }
  let len = self.length()
  if len == 0 {
    return ""
  }
  let w = width.to_double()
  let pad = 30.0
  let usable_w = w - 2.0 * pad
  let scale = usable_w / len.to_double()

  let svg = StringBuilder()
  svg.write_string("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"")
  svg.write_string(width.to_string())
  svg.write_string("\" height=\"")
  svg.write_string(height.to_string())
  svg.write_string("\" viewBox=\"0 0 ")
  svg.write_string(width.to_string())
  svg.write_string(" ")
  svg.write_string(height.to_string())
  svg.write_string("\">\n")

  if self.style.border {
    svg.write_string("<rect x=\"1\" y=\"1\" width=\"")
    svg.write_string((width - 2).to_string())
    svg.write_string("\" height=\"")
    svg.write_string((height - 2).to_string())
    svg.write_string("\" fill=\"none\" stroke=\"#333\" stroke-width=\"2\"/>\n")
  }

  let name_y = 18.0
  svg.write_string("<text x=\"")
  svg.write_string(pad.to_string())
  svg.write_string("\" y=\"")
  svg.write_string(name_y.to_string())
  svg.write_string(
    "\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#333\">",
  )
  svg.write_string(self.name)
  svg.write_string("</text>\n")

  let backbone_y = height.to_double() - pad
  svg.write_string("<line x1=\"")
  svg.write_string(pad.to_string())
  svg.write_string("\" y1=\"")
  svg.write_string(backbone_y.to_string())
  svg.write_string("\" x2=\"")
  svg.write_string((w - pad).to_string())
  svg.write_string("\" y2=\"")
  svg.write_string(backbone_y.to_string())
  svg.write_string("\" stroke=\"#666\" stroke-width=\"2\"/>\n")

  let tick_count = 5
  let tick_width = usable_w / tick_count.to_double()
  let mut ti = 0
  while ti <= tick_count {
    let x = pad + ti.to_double() * tick_width
    let pos = self.start +
      (ti.to_double() * len.to_double() / tick_count.to_double()).to_int()
    svg.write_string("<line x1=\"")
    svg.write_string(x.to_string())
    svg.write_string("\" y1=\"")
    svg.write_string((backbone_y - 5.0).to_string())
    svg.write_string("\" x2=\"")
    svg.write_string(x.to_string())
    svg.write_string("\" y2=\"")
    svg.write_string((backbone_y + 5.0).to_string())
    svg.write_string("\" stroke=\"#666\" stroke-width=\"1\"/>\n")
    svg.write_string("<text x=\"")
    svg.write_string(x.to_string())
    svg.write_string("\" y=\"")
    svg.write_string((backbone_y + 18.0).to_string())
    svg.write_string(
      "\" font-family=\"sans-serif\" font-size=\"10\" fill=\"#666\" text-anchor=\"middle\">",
    )
    svg.write_string(pos.to_string())
    svg.write_string("</text>\n")
    ti = ti + 1
  }

  let track_height = 20.0
  let track_gap = 5.0
  let top_tracks_y = name_y + 30.0

  let mut track_idx = 0
  for track in self.tracks {
    let ty = top_tracks_y + track_idx.to_double() * (track_height + track_gap)
    svg.write_string("<text x=\"")
    svg.write_string(pad.to_string())
    svg.write_string("\" y=\"")
    svg.write_string((ty + 12.0).to_string())
    svg.write_string(
      "\" font-family=\"sans-serif\" font-size=\"10\" fill=\"#555\">",
    )
    svg.write_string(track.name)
    svg.write_string("</text>\n")

    for feat in track.features {
      let fx = pad + (feat.start - self.start).to_double() * scale
      let mut fw = (feat.end - feat.start).to_double() * scale
      if fw < 1.0 {
        fw = 1.0
      }
      let fy = ty + 2.0
      let fh = track_height - 4.0
      let color = feat.color
      match feat.shape {
        Arrow => {
          let tip_x = fx + fw
          svg.write_string("<polygon points=\"")
          svg.write_string(fx.to_string())
          svg.write_string(",")
          svg.write_string(fy.to_string())
          svg.write_string(" ")
          svg.write_string((fx + fw * 0.7).to_string())
          svg.write_string(",")
          svg.write_string(fy.to_string())
          svg.write_string(" ")
          svg.write_string(tip_x.to_string())
          svg.write_string(",")
          svg.write_string((fy + fh / 2.0).to_string())
          svg.write_string(" ")
          svg.write_string((fx + fw * 0.7).to_string())
          svg.write_string(",")
          svg.write_string((fy + fh).to_string())
          svg.write_string(" ")
          svg.write_string(fx.to_string())
          svg.write_string(",")
          svg.write_string((fy + fh).to_string())
          svg.write_string("\" fill=\"")
          svg.write_string(color)
          svg.write_string("\" stroke=\"#333\" stroke-width=\"0.5\"/>\n")
        }
        _ => {
          svg.write_string("<rect x=\"")
          svg.write_string(fx.to_string())
          svg.write_string("\" y=\"")
          svg.write_string(fy.to_string())
          svg.write_string("\" width=\"")
          svg.write_string(fw.to_string())
          svg.write_string("\" height=\"")
          svg.write_string(fh.to_string())
          svg.write_string("\" fill=\"")
          svg.write_string(color)
          svg.write_string("\" stroke=\"#333\" stroke-width=\"0.5\"/>\n")
        }
      }
      if feat.label.length() > 0 && track.is_labeled {
        let label_x = fx + fw / 2.0
        svg.write_string("<text x=\"")
        svg.write_string(label_x.to_string())
        svg.write_string("\" y=\"")
        svg.write_string((fy + fh / 2.0 + 4.0).to_string())
        svg.write_string(
          "\" font-family=\"sans-serif\" font-size=\"9\" fill=\"#333\" text-anchor=\"middle\">",
        )
        svg.write_string(feat.label)
        svg.write_string("</text>\n")
      }
    }
    track_idx = track_idx + 1
  }

  let feat_start_y = top_tracks_y +
    track_idx.to_double() * (track_height + track_gap) +
    10.0
  let mut fi = 0
  for feat in self.features {
    let fx = pad + (feat.start - self.start).to_double() * scale
    let mut fw = (feat.end - feat.start).to_double() * scale
    if fw < 1.0 {
      fw = 1.0
    }
    let fy = feat_start_y + fi.to_double() * 18.0
    let fh = 14.0
    let color = feat.color
    let depth_offset = feat.depth.to_double() * 3.0
    match feat.shape {
      Arrow => {
        let tip_x = fx + fw
        svg.write_string("<polygon points=\"")
        svg.write_string(fx.to_string())
        svg.write_string(",")
        svg.write_string((fy + depth_offset).to_string())
        svg.write_string(" ")
        svg.write_string((fx + fw * 0.7).to_string())
        svg.write_string(",")
        svg.write_string((fy + depth_offset).to_string())
        svg.write_string(" ")
        svg.write_string(tip_x.to_string())
        svg.write_string(",")
        svg.write_string((fy + fh / 2.0 + depth_offset).to_string())
        svg.write_string(" ")
        svg.write_string((fx + fw * 0.7).to_string())
        svg.write_string(",")
        svg.write_string((fy + fh + depth_offset).to_string())
        svg.write_string(" ")
        svg.write_string(fx.to_string())
        svg.write_string(",")
        svg.write_string((fy + fh + depth_offset).to_string())
        svg.write_string("\" fill=\"")
        svg.write_string(color)
        svg.write_string("\" stroke=\"#333\" stroke-width=\"0.5\"/>\n")
      }
      Diamond => {
        let cx = fx + fw / 2.0
        let cy = fy + fh / 2.0 + depth_offset
        svg.write_string("<polygon points=\"")
        svg.write_string(cx.to_string())
        svg.write_string(",")
        svg.write_string((cy - fh / 2.0).to_string())
        svg.write_string(" ")
        svg.write_string((fx + fw).to_string())
        svg.write_string(",")
        svg.write_string(cy.to_string())
        svg.write_string(" ")
        svg.write_string(cx.to_string())
        svg.write_string(",")
        svg.write_string((cy + fh / 2.0).to_string())
        svg.write_string(" ")
        svg.write_string(fx.to_string())
        svg.write_string(",")
        svg.write_string(cy.to_string())
        svg.write_string("\" fill=\"")
        svg.write_string(color)
        svg.write_string("\" stroke=\"#333\" stroke-width=\"0.5\"/>\n")
      }
      CrossedArrow => {
        let tip_x = fx + fw
        svg.write_string("<line x1=\"")
        svg.write_string(fx.to_string())
        svg.write_string("\" y1=\"")
        svg.write_string((fy + depth_offset).to_string())
        svg.write_string("\" x2=\"")
        svg.write_string(tip_x.to_string())
        svg.write_string("\" y2=\"")
        svg.write_string((fy + fh / 2.0 + depth_offset).to_string())
        svg.write_string("\" stroke=\"")
        svg.write_string(color)
        svg.write_string("\" stroke-width=\"2\"/>\n")
        svg.write_string("<line x1=\"")
        svg.write_string(fx.to_string())
        svg.write_string("\" y1=\"")
        svg.write_string((fy + fh + depth_offset).to_string())
        svg.write_string("\" x2=\"")
        svg.write_string(tip_x.to_string())
        svg.write_string("\" y2=\"")
        svg.write_string((fy + fh / 2.0 + depth_offset).to_string())
        svg.write_string("\" stroke=\"")
        svg.write_string(color)
        svg.write_string("\" stroke-width=\"2\"/>\n")
      }
      Terminators => {
        svg.write_string("<line x1=\"")
        svg.write_string(fx.to_string())
        svg.write_string("\" y1=\"")
        svg.write_string((fy + depth_offset).to_string())
        svg.write_string("\" x2=\"")
        svg.write_string(fx.to_string())
        svg.write_string("\" y2=\"")
        svg.write_string((fy + fh + depth_offset).to_string())
        svg.write_string("\" stroke=\"")
        svg.write_string(color)
        svg.write_string("\" stroke-width=\"3\"/>\n")
        svg.write_string("<line x1=\"")
        svg.write_string((fx + fw).to_string())
        svg.write_string("\" y1=\"")
        svg.write_string((fy + depth_offset).to_string())
        svg.write_string("\" x2=\"")
        svg.write_string((fx + fw).to_string())
        svg.write_string("\" y2=\"")
        svg.write_string((fy + fh + depth_offset).to_string())
        svg.write_string("\" stroke=\"")
        svg.write_string(color)
        svg.write_string("\" stroke-width=\"3\"/>\n")
      }
      Rectangle => {
        svg.write_string("<rect x=\"")
        svg.write_string(fx.to_string())
        svg.write_string("\" y=\"")
        svg.write_string((fy + depth_offset).to_string())
        svg.write_string("\" width=\"")
        svg.write_string(fw.to_string())
        svg.write_string("\" height=\"")
        svg.write_string(fh.to_string())
        svg.write_string("\" fill=\"")
        svg.write_string(color)
        svg.write_string("\" stroke=\"#333\" stroke-width=\"0.5\"/>\n")
      }
    }
    if feat.label.length() > 0 {
      let label_x = fx + fw / 2.0
      svg.write_string("<text x=\"")
      svg.write_string(label_x.to_string())
      svg.write_string("\" y=\"")
      svg.write_string((fy + fh + depth_offset + 12.0).to_string())
      svg.write_string(
        "\" font-family=\"sans-serif\" font-size=\"9\" fill=\"#333\" text-anchor=\"middle\">",
      )
      svg.write_string(feat.label)
      svg.write_string("</text>\n")
    }
    fi = fi + 1
  }

  svg.write_string("</svg>\n")
  svg.to_string()
}

///|
/// Create a new diagram with the given name and coordinate range.
pub fn gd_create_diagram(name : String, start : Int32, end : Int32) -> Diagram {
  Diagram::new(name, start, end)
}

///|
/// Add a new track to the diagram.
pub fn gd_add_track(diagram : Diagram, track_name : String) -> Diagram {
  diagram.add_track(track_name)
}

///|
/// Add a diagram-level feature to the diagram.
pub fn gd_add_feature(
  diagram : Diagram,
  start : Int32,
  end : Int32,
  strand : String,
  label : String,
  shape : FeatureShape,
) -> Diagram {
  diagram.add_feature_to_diagram(start, end, strand, label, shape)
}

///|
/// Add a feature to a named track in the diagram.
pub fn gd_add_track_feature(
  diagram : Diagram,
  track_name : String,
  start : Int32,
  end : Int32,
  strand : String,
  label : String,
) -> Diagram {
  diagram.add_feature_to_track(track_name, start, end, strand, label)
}

///|
/// Set the diagram's style.
pub fn gd_set_style(diagram : Diagram, style : DiagramStyle) -> Diagram {
  diagram.with_style(style)
}

///|
/// Get all track features for a named track.
pub fn gd_get_features(
  diagram : Diagram,
  track_name : String,
) -> Array[TrackFeature] {
  diagram.get_track_features(track_name)
}

///|
/// Find all diagram features overlapping the given range.
pub fn gd_find_overlapping_features(
  diagram : Diagram,
  start : Int32,
  end : Int32,
) -> Array[DiagramFeature] {
  diagram.find_overlapping(start, end)
}

///|
/// Get the length of the diagram (end - start).
pub fn gd_diagram_length(diagram : Diagram) -> Int32 {
  diagram.length()
}

///|
/// Get the number of tracks in the diagram.
pub fn gd_track_count(diagram : Diagram) -> Int32 {
  diagram.track_count()
}

///|
/// Get the total number of features in the diagram.
pub fn gd_feature_count(diagram : Diagram) -> Int32 {
  diagram.feature_count()
}

///|
/// Generate an SVG string representation of the diagram.
pub fn gd_to_svg_string(
  diagram : Diagram,
  width : Int32,
  height : Int32,
) -> String {
  diagram.to_svg(width, height)
}

///|
/// Set the color of a diagram feature.
pub fn gd_set_feature_color(
  feature : DiagramFeature,
  color : String,
) -> DiagramFeature {
  feature.with_color(color)
}

///|
/// Auto-label features larger than min_size that have no label.
pub fn gd_label_features(diagram : Diagram, min_size : Int32) -> Diagram {
  diagram.label_features_auto(min_size)
}

// ---------------------------------------------------------------------------
// GC 曲线 (Biopython GraphSet 对应: GC skew / GC 含量)
// ---------------------------------------------------------------------------

///|
/// GC skew 滑窗曲线: 每窗口 (G-C)/(G+C), 无 G/C 的窗口为 0.
/// 返回 (窗口中心基因组坐标, skew 值).
pub fn gd_gc_skew(
  seq : String,
  window~ : Int32 = 200,
  step~ : Int32 = 100,
) -> Array[(Double, Double)] {
  gd_gc_stat_curve(seq, window~, step~, true)
}

///|
/// GC 含量滑窗曲线: 每窗口 GC 占比 [0,1].
pub fn gd_gc_content(
  seq : String,
  window~ : Int32 = 200,
  step~ : Int32 = 100,
) -> Array[(Double, Double)] {
  gd_gc_stat_curve(seq, window~, step~, false)
}

///|
/// GC 统计曲线内核: skew=true 时输出 (G-C)/(G+C), 否则输出 GC 比例.
fn gd_gc_stat_curve(
  seq : String,
  window~ : Int32,
  step~ : Int32,
  skew : Bool,
) -> Array[(Double, Double)] {
  let out : Array[(Double, Double)] = []
  let n = seq.length()
  if window <= 0 || step <= 0 || n == 0 {
    return out
  }
  let w = if window > n { n } else { window }
  let st = if step > n { n } else { step }
  let mut pos = 0
  while pos < n {
    let mut g = 0
    let mut c = 0
    let end = if pos + w < n { pos + w } else { n }
    let mut k = pos
    while k < end {
      match seq.unsafe_get(k).unsafe_to_char().to_string() {
        "G" => g = g + 1
        "C" => c = c + 1
        _ => ()
      }
      k = k + 1
    }
    let center = (pos + end).to_double() / 2.0
    let value = if skew {
      let denom = (g + c).to_double()
      if denom > 0.0 {
        (g - c).to_double() / denom
      } else {
        0.0
      }
    } else {
      let span = end - pos
      let denom = if span > 0 { span.to_double() } else { 1.0 }
      (g + c).to_double() / denom
    }
    out.push((center, value))
    pos = pos + st
  }
  out
}

///|
/// 环形布局 SVG: DiagramStyle.circular() 为 true 时由 to_svg 分派到此.
/// 轨道自外向内排列 (feature 弧段 stroke 环), 最外为刻度环, 曲线轨道以
/// 极坐标折线绘制 (值归一化到带内).
fn gd_circular_svg(self : Diagram, width : Int32, height : Int32) -> String {
  let sb = StringBuilder()
  let cx = width.to_double() / 2.0
  let cy = height.to_double() / 2.0
  let r_max = width.to_double().min(height.to_double()) / 2.0 - 42.0
  let len = self.length().to_double()
  if len <= 0.0 {
    sb.write_string("</svg>\n")
    return sb.to_string()
  }
  // 角度: start 位于 12 点方向, 顺时针
  let angle = fn(pos : Double) -> Double {
    -1.5707963267948966 +
    6.283185307179586 * (pos - self.start.to_double()) / len
  }
  let px = fn(angle : Double, radius : Double) -> Double {
    cx + radius * @math.cos(angle)
  }
  let py = fn(angle : Double, radius : Double) -> Double {
    cy + radius * @math.sin(angle)
  }
  // 刻度环 (外圈)
  let ring_r = r_max + 6.0
  sb.write_string(
    "<circle cx=\"" +
    cx.to_string() +
    "\" cy=\"" +
    cy.to_string() +
    "\" r=\"" +
    ring_r.to_string() +
    "\" fill=\"none\" stroke=\"#666\" stroke-width=\"1\"/>\n",
  )
  let ticks = 8
  let mut t = 0
  while t < ticks {
    let pos = self.start.to_double() + len * t.to_double() / ticks.to_double()
    let a = angle(pos)
    let x1 = px(a, ring_r)
    let y1 = py(a, ring_r)
    let x2 = px(a, ring_r + 6.0)
    let y2 = py(a, ring_r + 6.0)
    sb.write_string(
      "<line x1=\"" +
      x1.to_string() +
      "\" y1=\"" +
      y1.to_string() +
      "\" x2=\"" +
      x2.to_string() +
      "\" y2=\"" +
      y2.to_string() +
      "\" stroke=\"#666\" stroke-width=\"1\"/>\n" +
      "<text x=\"" +
      px(a, ring_r + 18.0).to_string() +
      "\" y=\"" +
      py(a, ring_r + 18.0).to_string() +
      "\" font-size=\"10\" fill=\"#333\" text-anchor=\"middle\">" +
      pos.to_int().to_string() +
      "</text>\n",
    )
    t = t + 1
  }
  // 轨道带自外向内
  let band = (r_max - 22.0) / self.tracks.length().to_double().max(1.0)
  let mut ti = 0
  for track in self.tracks {
    let r_mid = r_max - 14.0 - (ti.to_double() + 0.5) * band
    let half = band * 0.38
    // 轨道名: 顶部带起点角度处
    let a_name = angle(self.start.to_double() + len / 2.0)
    sb.write_string(
      "<text x=\"" +
      px(a_name, r_mid - half - 4.0).to_string() +
      "\" y=\"" +
      py(a_name, r_mid - half - 4.0).to_string() +
      "\" font-size=\"10\" fill=\"#555\" text-anchor=\"middle\">" +
      track.name +
      "</text>\n",
    )
    // 曲线轨道
    match track.graph {
      Some(g) => {
        let mut pts = ""
        let mut first = true
        for kv in g.points {
          let a = angle(kv.0)
          let v = kv.1 - g.baseline
          let rr = r_mid + v * (half / 1.5)
          if first {
            first = false
          } else {
            pts = pts + " "
          }
          pts = pts + px(a, rr).to_string() + "," + py(a, rr).to_string()
        }
        if g.fill {
          sb.write_string(
            "<polygon points=\"" +
            pts +
            "\" fill=\"" +
            g.color +
            "\" fill-opacity=\"0.25\" stroke=\"none\"/>\n",
          )
        }
        sb.write_string(
          "<polyline points=\"" +
          pts +
          "\" fill=\"none\" stroke=\"" +
          g.color +
          "\" stroke-width=\"1.2\"/>\n",
        )
      }
      None =>
        // feature 弧段 (stroke 环)
        for feat in track.features {
          let a1 = angle(feat.start.to_double())
          let a2 = angle(feat.end.to_double())
          let x1 = px(a1, r_mid)
          let y1 = py(a1, r_mid)
          let x2 = px(a2, r_mid)
          let y2 = py(a2, r_mid)
          let span = a2 - a1
          let large = if span > 3.141592653589793 { 1 } else { 0 }
          sb.write_string(
            "<path d=\"M " +
            x1.to_string() +
            " " +
            y1.to_string() +
            " A " +
            r_mid.to_string() +
            " " +
            r_mid.to_string() +
            " 0 " +
            large.to_string() +
            " 1 " +
            x2.to_string() +
            " " +
            y2.to_string() +
            "\" fill=\"none\" stroke=\"" +
            feat.color +
            "\" stroke-width=\"" +
            (half * 2.0).to_string() +
            "\"/>\n",
          )
          if feat.label.length() > 0 && track.is_labeled {
            let a_mid = angle(
              (feat.start.to_double() + feat.end.to_double()) / 2.0,
            )
            sb.write_string(
              "<text x=\"" +
              px(a_mid, r_mid + half + 3.0).to_string() +
              "\" y=\"" +
              py(a_mid, r_mid + half + 3.0).to_string() +
              "\" font-size=\"9\" fill=\"#333\" text-anchor=\"middle\">" +
              feat.label +
              "</text>\n",
            )
          }
        }
    }
    ti = ti + 1
  }
  // 图名
  sb.write_string(
    "<text x=\"" +
    cx.to_string() +
    "\" y=\"" +
    cy.to_string() +
    "\" font-size=\"12\" fill=\"#333\" text-anchor=\"middle\">" +
    self.name +
    "</text>\n",
  )
  sb.to_string()
}

///|
/// 环形布局下曲线轨道值归一化辅助 (供外部展示文本).
pub fn DiagramGraph::value_range(self : DiagramGraph) -> (Double, Double) {
  let mut lo = 1.0e30
  let mut hi = -1.0e30
  for kv in self.points {
    if kv.1 < lo {
      lo = kv.1
    }
    if kv.1 > hi {
      hi = kv.1
    }
  }
  if lo > hi {
    (0.0, 0.0)
  } else {
    (lo, hi)
  }
}

///|
/// GC skew / GC 含量 / 曲线轨道的演示样例 (合成基因组).
pub fn gd_demo_sequence(n : Int32) -> String {
  let bases = "ACGT"
  let out = StringBuilder()
  let mut i = 0
  while i < n {
    // 简单交替偏置模拟 lead/lag strand skew
    let bias = if i / 250 % 2 == 0 { 0 } else { 2 }
    let c = bases.unsafe_get((i + bias) % 4).unsafe_to_char().to_string()
    out.write_string(c)
    i = i + 1
  }
  out.to_string()
}
