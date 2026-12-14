///|
/// bf3_zoomify demo — cooler zoomify 多分辨率金字塔 (第 19 项): 三染色体
/// 合成 cooler → 金字塔 → 各级别统计 → overview 网格 + contact map 联动.

///|
fn main {
  // 三染色体 (chrA/chrB/chrC 各 8000bp = 8 bins): cis 幂律衰减 +
  // trans 弱接触.
  let c = @src.Cooler::new(1000)
  let names : Array[String] = ["chrA", "chrB", "chrC"]
  for name in names {
    ignore(c.add_chrom(name, 8000))
  }
  let offsets : Map[String, Int32] = Map([])
  let mut off = 0
  for name in names {
    offsets.set(name, off)
    off = off + 8
  }
  for name in names {
    let o = offsets.get(name).unwrap()
    for i = 0; i < 8; i = i + 1 {
      ignore(c.add_pixel(o + i, o + i, 40))
      for j = i + 1; j < 8; j = j + 1 {
        let d = j - i
        let v = 30.0 * @math.exp(-d.to_double() / 2.0)
        if v >= 1.0 {
          ignore(c.add_pixel(o + i, o + j, v.to_int()))
        }
      }
    }
  }
  // trans 弱接触
  for i = 0; i < 24; i = i + 1 {
    for j = i + 1; j < 24; j = j + 1 {
      match (c.bin_location(i), c.bin_location(j)) {
        (Some(a), Some(b)) =>
          if a.0 != b.0 {
            ignore(c.add_pixel(i, j, 2))
          }
        _ => ()
      }
    }
  }
  println("synthetic cooler: \{c.pixel_count()} pixels, \{c.bin_count()} bins")

  // 1. 金字塔
  let zoom = @src.cooler_zoomify(c)
  println("1. pyramid levels: \{zoom.n_levels()}")
  for i = 0; i < zoom.n_levels(); i = i + 1 {
    let lv = zoom.level(i)
    println(
      "   level \{i}: bin=\{zoom.bin_size_at(i)}bp bins=\{lv.bin_count()} pixels=\{lv.pixel_count()}",
    )
  }

  // 2. overview (染色体间 trans 网格)
  let svg_ov = @src.bf3_zoom_overview_svg(zoom, title="3-chrom overview")
  let grid_legend = svg_ov.contains("diagonal=cis")
  println("2. overview: \{svg_ov.length()} chars, grid legend=\{grid_legend}")

  // 3. 联动: base 级 chrA 区段 contact map (复用第 18 项 bf3_contactmap)
  let svg_cm = @src.bf3_contact_map_svg(zoom.base, "chrA", title="chrA base level")
  println("3. contact map (base): \{svg_cm.length()} chars")

  // 4. 区域像素跨级换算
  let px_base = zoom.get_region_pixels("chrA", 0, 8, level=0)
  let px_l1 = zoom.get_region_pixels("chrA", 0, 8, level=1)
  println("4. region pixels: base=\{px_base.length()} level1=\{px_l1.length()}")
}
