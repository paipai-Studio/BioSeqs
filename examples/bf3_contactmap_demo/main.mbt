///|
/// bf3_contactmap demo — Hi-C contact map SVG 热图 (第 18 项, cooler.show
/// 对照): 合成三 TAD cooler → insulation/boundary calling → dots →
/// 带叠加层热图渲染.

///|
fn main {
  // 合成 60-bin 染色体 (bin_size=1000, 60kb): TAD1 [0,20) TAD2 [22,40)
  // TAD3 [42,60), 边界 [20,22)/[40,42) 低接触, 2 个高值 dot.
  let c = @src.Cooler::new(1000)
  ignore(c.add_chrom("chr2", 60000))
  let pixel_list : Array[(Int32, Int32, Double)] = []
  // 对角自接触
  for i = 0; i < 60; i = i + 1 {
    pixel_list.push((i, i, 50.0))
  }
  // TAD 内幂律衰减 cis 接触
  let tad_lo : Array[Int32] = [0, 22, 42]
  let tad_hi : Array[Int32] = [20, 40, 60]
  for t = 0; t < 3; t = t + 1 {
    for i = tad_lo[t]; i < tad_hi[t]; i = i + 1 {
      for j = i + 1; j < tad_hi[t]; j = j + 1 {
        let d = j - i
        let v = 40.0 * @math.exp(-d.to_double() / 6.0)
        if v > 1.0 {
          pixel_list.push((i, j, v))
        }
      }
    }
  }
  // 2 个 loop dot (显著远距接触)
  pixel_list.push((5, 15, 90.0))
  pixel_list.push((45, 55, 85.0))
  for p in pixel_list {
    ignore(c.add_pixel(p.0, p.1, p.2.to_int()))
  }
  println("synthetic cooler: \{c.pixel_count()} pixels, \{c.bin_count()} bins")

  // 1. 基本热图 (fall, log2, 自动 vmax)
  let svg1 = @src.bf3_contact_map_svg(
    c,
    "chr2",
    title="TAD synthetic (fall/log2)",
  )
  let has_rect = svg1.contains("<rect")
  println("1. basic contact map: \{svg1.length()} chars, rects=\{has_rect}")

  // 2. ICE 平衡 + viridis
  let svg2 = @src.bf3_contact_map_svg(
    c,
    "chr2",
    balanced=true,
    colormap="viridis",
    title="ICE balanced (viridis)",
  )
  let top_vir = svg2.contains("#fde725")
  println("2. balanced+viridis: \{svg2.length()} chars, top color=#fde725 \{top_vir}")

  // 3. TAD 边界叠加 (insulation → boundary calling 全流程)
  let svg3 = @src.bf3_contact_map_with_tad_svg(
    c,
    "chr2",
    pixel_list,
    60000,
    1000,
    window_bins=3,
    min_strength=0.3,
    title="with TAD boundaries",
  )
  let has_dash = svg3.contains("stroke-dasharray")
  println("3. boundary overlay: \{svg3.length()} chars, dashed=\{has_dash}")

  // 4. dots 叠加
  let dots : Array[(Int32, Int32)] = [(5, 15), (45, 55)]
  let svg4 = @src.bf3_contact_map_svg(
    c,
    "chr2",
    dots=dots,
    title="with loop dots",
  )
  let has_circle = svg4.contains("<circle")
  println("4. dots overlay: \{svg4.length()} chars, circles=\{has_circle}")

  // 5. 色标与轴标注
  let auto_p95 = svg1.contains("auto vmax=p95")
  let axis_end = svg1.contains("60kb")
  println("5. scale: auto p95=\{auto_p95}, bp axis end=\{axis_end}")
}
