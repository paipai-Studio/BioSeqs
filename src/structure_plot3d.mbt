// ============================================================================
// structure_plot3d — `plot_structure` (Biotite graphics subset).
//
// Renders a simple 2D SVG projection (x/y plane) of all atoms, colored by
// element. This is a schematic projection, not a 3D renderer.
// ============================================================================

///|
fn plot_structure_color(element : String) -> String {
  if element == "N" {
    "#3050F8"
  } else if element == "O" {
    "#FF0D0D"
  } else if element == "S" {
    "#FFFF30"
  } else if element == "P" {
    "#FF8000"
  } else if element == "H" {
    "#F0F0F0"
  } else {
    "#909090"
  }
}

///|
/// Render `array` as an SVG string using a 2D x/y projection.
pub fn plot_structure(
  array : AtomArray,
  width~ : Int32 = 400,
  height~ : Int32 = 400,
) -> String {
  let sb = StringBuilder()
  sb.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\">\n",
  )
  if array.len() == 0 {
    sb.write_string("</svg>\n")
    return sb.to_string()
  }
  let mut min_x = array.coords[0].x
  let mut max_x = min_x
  let mut min_y = array.coords[0].y
  let mut max_y = min_y
  for i = 1; i < array.len(); i = i + 1 {
    let c = array.coords[i]
    if c.x < min_x {
      min_x = c.x
    }
    if c.x > max_x {
      max_x = c.x
    }
    if c.y < min_y {
      min_y = c.y
    }
    if c.y > max_y {
      max_y = c.y
    }
  }
  let span_x = max_x - min_x
  let span_y = max_y - min_y
  let sx = if span_x > 0.0 { (width.to_double() - 40.0) / span_x } else { 1.0 }
  let sy = if span_y > 0.0 { (height.to_double() - 40.0) / span_y } else { 1.0 }
  for i = 0; i < array.len(); i = i + 1 {
    let c = array.coords[i]
    let cx = 20.0 + (c.x - min_x) * sx
    let cy = 20.0 + (c.y - min_y) * sy
    sb.write_string(
      "<circle cx=\"" +
      cx.to_string() +
      "\" cy=\"" +
      cy.to_string() +
      "\" r=\"3\" fill=\"" +
      plot_structure_color(array.elements[i]) +
      "\"/>\n",
    )
  }
  sb.write_string("</svg>\n")
  sb.to_string()
}
