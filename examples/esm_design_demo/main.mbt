///|
/// esm_design demo — ESM zero-shot 突变效应打分 + 饱和突变扫描.
///
/// 真实部署时 `EsmTokenScorer` 由宿主的 ESM-1v/ESM-2 推理提供
/// (masked 或完整序列前向的 20 AA log-prob); 本 demo 用两种离线
/// 打分器演示同一管道: 手工 fixture (形状演示) 与 BLOSUM62 代理
/// (log2 优势比语义). 数据不出本机.

///|
const DEMO_SEQ : String = "ACDEFGHIKLMNPQRSTVWY"

///|
fn main raise {
  println("=== 1. Zero-shot scoring (fixture scorer, Meier et al. 2021) ===")
  let scorer = @src.esm_sample_scorer()
  let variants = [(1, "V"), (5, "Y"), (8, "R")]
  let scores = @src.esm_marginal_scores(scorer, DEMO_SEQ, variants)
  println("strategy: \{@src.esm_strategy_name(@src.MaskedMarginal)}")
  for s in scores {
    let verdict = if s.score > 0.0 {
      "favorable"
    } else if s.score < 0.0 {
      "destabilizing"
    } else {
      "neutral"
    }
    println(
      "  \{s.wt_aa}\{s.pos}\{s.mut_aa}: score=\{s.score} nats (\{verdict})",
    )
  }

  println("\n=== 2. BLOSUM62 proxy scorer (offline pipeline validation) ===")
  println("note: the proxy needs the WT residue, so use the wild-type marginal")
  let proxy = @src.esm_blosum_proxy_scorer()
  let proxy_scores = @src.esm_marginal_scores(
    proxy,
    DEMO_SEQ,
    variants,
    strategy=@src.EsmScoringStrategy::WildTypeMarginal,
  )
  for s in proxy_scores {
    println(
      "  \{s.wt_aa}\{s.pos}\{s.mut_aa}: \{s.score} (BLOSUM half-bit proxy)",
    )
  }

  println("\n=== 3. Saturation scan (subset: positions 1/2/3, 20 AA each) ===")
  let matrix = @src.esm_saturate(
    proxy,
    DEMO_SEQ,
    positions=Some([1, 2, 3]),
    strategy=@src.EsmScoringStrategy::WildTypeMarginal,
  ) catch {
    _ => abort("scan should succeed")
  }
  println("scanned \{matrix.n_positions()} positions x 20 AA")
  for s in matrix.summarize() {
    println(
      "  \{s.pos} (\{s.wt_aa}): best \{s.best_aa}=\{s.best_score}  worst \{s.worst_aa}=\{s.worst_score}  mean=\{s.mean}",
    )
  }

  println(
    "\n=== 4. Design hits: best / worst variants (proxy: all <= 0 by construction) ===",
  )
  for v in matrix.top_variants(3) {
    println("  top   \{v.wt_aa}\{v.pos}\{v.mut_aa}: \{v.score}")
  }
  for v in matrix.bottom_variants(3) {
    println("  worst \{v.wt_aa}\{v.pos}\{v.mut_aa}: \{v.score}")
  }
  println(
    "deleterious (<= -1 nats): \{@src.esm_deleterious_variants(matrix).length()} variants",
  )

  println("\n=== 5. SVG rendering (sizes) ===")
  let svg_heat = @src.esm_plot_saturation_heatmap(matrix)
  let svg_profile = @src.esm_plot_position_profile(matrix, 1)
  println("saturation heatmap SVG : \{svg_heat.length()} bytes")
  println("position profile SVG   : \{svg_profile.length()} bytes")
}
