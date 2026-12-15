///|
/// bf3_compartment demo — Hi-C A/B compartment (第 17 项): 合成 A-B-A
/// 三区段 cooler → 幂迭代 PC1 → GC 符号校正 → A/B 轨道 SVG.

///|
fn main {
  // 合成 30-bin 染色体 (bin_size=1000): A [0,12) GC 0.55, B [12,22)
  // GC 0.35, A [22,30) GC 0.60 — 块内强接触, 跨块低背景.
  let c = @src.Cooler::new(1000)
  ignore(c.add_chrom("chr2", 30000))
  let gc : Array[Double] = []
  let layout : Array[(Int32, Int32, Double, Double)] = [
    (0, 12, 0.55, 15.0),
    (12, 22, 0.35, 15.0),
    (22, 30, 0.60, 15.0),
  ]
  for r in layout {
    let (lo, hi, g, base) = r
    for i = lo; i < hi; i = i + 1 {
      gc.push(g)
      ignore(c.add_pixel(i, i, base.to_int()))
    }
    for i = lo; i < hi; i = i + 1 {
      for j = i + 1; j < hi; j = j + 1 {
        let d = j - i
        let v = base * @math.exp(-d.to_double() / 3.0)
        if v >= 1.0 {
          ignore(c.add_pixel(i, j, v.to_int()))
        }
      }
    }
  }
  for i = 0; i < 30; i = i + 1 {
    for j = i + 1; j < 30; j = j + 1 {
      match c.get(i, j) {
        Some(_) => ()
        None => ignore(c.add_pixel(i, j, 1))
      }
    }
  }
  println("synthetic cooler: \{c.pixel_count()} pixels, \{c.bin_count()} bins")

  // 1. 无外部信号 (幂迭代符号)
  let comp1 = @src.bf3_compartment(c, "chr2")
  println(
    "1. no-gc track: converged=\{comp1.converged} iters=\{comp1.iterations}",
  )
  let ab : Array[String] = []
  for (bs, be, cc) in comp1.blocks {
    let kind = if cc > 0 { "A" } else { "B" }
    ab.push("\{kind}[\{bs * 1000}bp,\{be * 1000}bp)")
  }
  println("   blocks: \{ab.length()}")

  // 2. GC 符号校正 (A 区室 = 高 GC 惯例)
  let comp2 = @src.bf3_compartment(c, "chr2", gc_track=gc)
  let ab2 : Array[String] = []
  for (bs, be, cc) in comp2.blocks {
    let kind = if cc > 0 { "A" } else { "B" }
    ab2.push("\{kind}[\{bs * 1000}bp,\{be * 1000}bp)")
  }
  println("2. gc-corrected blocks: \{ab2.length()}")

  // 3. A/B 轨道 SVG
  let svg = @src.bf3_compartment_track_svg(
    comp2,
    title="synthetic A/B-A compartments",
  )
  let has_polyline = svg.contains("<polyline")
  let legend_a = svg.contains("#e5545b")
  let legend_b = svg.contains("#3b528b")
  println("3. track svg: \{svg.length()} chars, polyline=\{has_polyline}")
  println("   legend A=\{legend_a} B=\{legend_b}")
}
