///|
/// Tests for esm_design: injected token scorers, zero-shot mutation
/// scoring (masked / wild-type marginal), saturation scanning, the
/// BLOSUM62 proxy scorer and the SVG renderings.

// --- fixtures ---------------------------------------------------------------

///|
/// Mask-aware scorer: returns distinct rows for masked vs unmasked
/// positions so the masking semantics can be observed.
fn esm_mask_aware_scorer() -> @src.EsmTokenScorer {
  let masked_row : Array[Double] = Array::make(20, -1.0)
  let normal_row : Array[Double] = Array::make(20, -3.0)
  @src.EsmTokenScorer::{
    logits: fn(seq : String, pos : Int32) -> Array[Double] {
      if pos >= 0 &&
        pos < seq.length() &&
        seq.unsafe_get(pos).unsafe_to_char() == '-' {
        masked_row
      } else {
        normal_row
      }
    },
  }
}

///|
const ESM_TEST_SEQ : String = "AGL"

// --- amino-acid table -------------------------------------------------------

///|
test "esm_amino_acids_table" {
  let aas = @src.esm_amino_acids()
  assert_eq(aas.length(), 20)
  assert_eq(aas[0], "A")
  assert_eq(aas[19], "V")
  assert_eq(@src.esm_aa_index("W"), 17)
  assert_eq(@src.esm_aa_index("X"), -1)
}

///|
test "esm_strategy_parse_and_name" {
  assert_eq(
    @src.esm_strategy_name(@src.EsmScoringStrategy::MaskedMarginal),
    "masked-marginal",
  )
  assert_eq(
    @src.esm_strategy_name(@src.EsmScoringStrategy::WildTypeMarginal),
    "wild-type-marginal",
  )
  assert_eq(
    @src.esm_strategy_name(
      @src.esm_strategy_from_str("wildtype") catch {
        _ => abort("wildtype should parse")
      },
    ),
    "wild-type-marginal",
  )
  assert_eq(
    @src.esm_strategy_name(
      @src.esm_strategy_from_str("Masked") catch {
        _ => abort("Masked should parse")
      },
    ),
    "masked-marginal",
  )
  let r = try {
    ignore(@src.esm_strategy_from_str("bogus"))
    false
  } catch {
    EsmDesignError(_) => true
  }
  assert_true(r)
}

// --- zero-shot scoring ------------------------------------------------------

///|
test "esm_zero_shot_score_masked_marginal" {
  // fixture scorer: position 0 (WT A) row has V=0.5, A=-2.0
  let score = @src.esm_zero_shot_score(
    @src.esm_sample_scorer(),
    ESM_TEST_SEQ,
    1,
    "V",
  ) catch {
    _ => abort("valid mutation should score")
  }
  assert_true(@moonbit.assert_close_e6(score, 0.5 - -2.0))
}

///|
test "esm_zero_shot_score_wildtype_marginal" {
  let score = @src.esm_zero_shot_score(
    @src.esm_sample_scorer(),
    ESM_TEST_SEQ,
    3,
    "F",
    strategy=@src.EsmScoringStrategy::WildTypeMarginal,
  ) catch {
    _ => abort("valid mutation should score")
  }
  // position 2 (WT L): F=0.2, L=-1.0
  assert_true(@moonbit.assert_close_e6(score, 0.2 - -1.0))
}

///|
test "esm_zero_shot_score_masking_semantics" {
  // under masked-marginal the scorer sees '-' at the target position
  let masked = @src.esm_zero_shot_score(
    esm_mask_aware_scorer(),
    ESM_TEST_SEQ,
    2,
    "R",
  ) catch {
    _ => abort("valid mutation should score")
  }
  // masked row is uniform (-1.0): score = -1 - -1 = 0
  assert_true(@moonbit.assert_close_e6(masked, 0.0))
  // wild-type marginal sees the real residue: uniform (-3.0), also 0
  let wt = @src.esm_zero_shot_score(
    esm_mask_aware_scorer(),
    ESM_TEST_SEQ,
    2,
    "R",
    strategy=@src.EsmScoringStrategy::WildTypeMarginal,
  ) catch {
    _ => abort("valid mutation should score")
  }
  assert_true(@moonbit.assert_close_e6(wt, 0.0))
}

///|
test "esm_zero_shot_score_validation" {
  let scorer = @src.esm_sample_scorer()
  let r1 = try {
    ignore(@src.esm_zero_shot_score(scorer, ESM_TEST_SEQ, 0, "V"))
    false
  } catch {
    EsmDesignError(_) => true
  }
  assert_true(r1)
  let r2 = try {
    ignore(@src.esm_zero_shot_score(scorer, ESM_TEST_SEQ, 4, "V"))
    false
  } catch {
    EsmDesignError(_) => true
  }
  assert_true(r2)
  // mutating to the wild-type residue is rejected
  let r3 = try {
    ignore(@src.esm_zero_shot_score(scorer, ESM_TEST_SEQ, 1, "A"))
    false
  } catch {
    EsmDesignError(_) => true
  }
  assert_true(r3)
  // non-standard residue in the sequence
  let r4 = try {
    ignore(@src.esm_zero_shot_score(scorer, "AGX", 1, "V"))
    false
  } catch {
    EsmDesignError(_) => true
  }
  assert_true(r4)
  // non-standard mutant
  let r5 = try {
    ignore(@src.esm_zero_shot_score(scorer, ESM_TEST_SEQ, 1, "B"))
    false
  } catch {
    EsmDesignError(_) => true
  }
  assert_true(r5)
}

///|
test "esm_marginal_scores_batch" {
  let scores = @src.esm_marginal_scores(
    @src.esm_sample_scorer(),
    ESM_TEST_SEQ,
    [(1, "V"), (2, "A"), (3, "F")],
  ) catch {
    _ => abort("valid variants should score")
  }
  assert_eq(scores.length(), 3)
  assert_eq(scores[0].pos, 1)
  assert_eq(scores[0].wt_aa, "A")
  assert_eq(scores[0].mut_aa, "V")
  assert_true(@moonbit.assert_close_e6(scores[0].score, 2.5))
  assert_eq(scores[1].wt_aa, "G")
  // uniform row: any mutation scores 0
  assert_true(@moonbit.assert_close_e6(scores[1].score, 0.0))
  assert_true(@moonbit.assert_close_e6(scores[2].score, 1.2))
}

// --- saturation scanning ----------------------------------------------------

///|
test "esm_saturate_full_scan" {
  let m = @src.esm_saturate(@src.esm_sample_scorer(), ESM_TEST_SEQ) catch {
    _ => abort("scan should succeed")
  }
  assert_eq(m.n_positions(), 3)
  assert_eq(m.aa_order.length(), 20)
  assert_true(@moonbit.assert_close_e6(m.score_at(1, "V").unwrap_or(0.0), 2.5))
  assert_true(m.score_at(4, "A") is None)
  let row = m.row(2)
  assert_eq(row.length(), 20)
  // WT residue is excluded from variant lists
  let all_gain = @src.esm_gain_variants(m, threshold=-100.0)
  let mut has_wt = false
  for v in all_gain {
    if v.pos == 1 && v.mut_aa == "A" {
      has_wt = true
    }
  }
  assert_true(!has_wt)
}

///|
test "esm_saturate_position_subset_sorted" {
  let m = @src.esm_saturate(
    @src.esm_sample_scorer(),
    ESM_TEST_SEQ,
    positions=Some([3, 1]),
  ) catch {
    _ => abort("scan should succeed")
  }
  assert_eq(m.n_positions(), 2)
  assert_eq(m.positions[0], 1)
  assert_eq(m.positions[1], 3)
  let r1 = try {
    ignore(
      @src.esm_saturate(
        @src.esm_sample_scorer(),
        ESM_TEST_SEQ,
        positions=Some([9]),
      ),
    )
    false
  } catch {
    EsmDesignError(_) => true
  }
  assert_true(r1)
}

///|
test "esm_saturation_summarize" {
  let m = @src.esm_saturate(@src.esm_sample_scorer(), ESM_TEST_SEQ) catch {
    _ => abort("scan should succeed")
  }
  let s = m.summarize()
  assert_eq(s.length(), 3)
  assert_eq(s[0].pos, 1)
  assert_eq(s[0].wt_aa, "A")
  assert_eq(s[0].best_aa, "V")
  assert_true(@moonbit.assert_close_e6(s[0].best_score, 2.5))
  assert_eq(s[2].wt_aa, "L")
  assert_eq(s[2].best_aa, "F")
  assert_true(@moonbit.assert_close_e6(s[2].best_score, 1.2))
}

///|
test "esm_saturation_top_bottom_variants" {
  let m = @src.esm_saturate(@src.esm_sample_scorer(), ESM_TEST_SEQ) catch {
    _ => abort("scan should succeed")
  }
  let top = m.top_variants(2)
  assert_eq(top.length(), 2)
  assert_eq(top[0].pos, 1)
  assert_eq(top[0].mut_aa, "V")
  assert_true(top[0].score >= top[1].score)
  let bottom = m.bottom_variants(1)
  assert_eq(bottom.length(), 1)
  assert_true(bottom[0].score <= top[0].score)
}

///|
test "esm_gain_and_deleterious_variants" {
  let m = @src.esm_saturate(@src.esm_sample_scorer(), ESM_TEST_SEQ) catch {
    _ => abort("scan should succeed")
  }
  let gains = @src.esm_gain_variants(m, threshold=1.0)
  assert_true(gains.length() >= 2)
  for v in gains {
    assert_true(v.score >= 1.0)
  }
  let del = @src.esm_deleterious_variants(m, threshold=-3.5)
  for v in del {
    assert_true(v.score <= -3.5)
  }
}

// --- BLOSUM62 proxy scorer --------------------------------------------------

///|
test "esm_blosum_proxy_scorer" {
  let scorer = @src.esm_blosum_proxy_scorer()
  // MaskedMarginal 下 proxy 必须报错 (mask 占位无法读出野生型)
  let masked_result = Some(@src.esm_zero_shot_score(scorer, "AKL", 1, "R")) catch {
    _ => None
  }
  assert_true(masked_result is None)
  // WildTypeMarginal 下语义正确: WT A at position 1:
  // logits[A] = 4/2 = 2.0, logits[R] = -1/2 = -0.5
  let score = @src.esm_zero_shot_score(
    scorer,
    "AKL",
    1,
    "R",
    strategy=WildTypeMarginal,
  ) catch {
    _ => abort("valid mutation should score")
  }
  assert_true(@moonbit.assert_close_e6(score, -0.5 - 2.0))
  // mutation to a conserved-like residue (A->V, BLOSUM62 = 0 for A-V? no:
  // A row: V = 0) scores (0 - 4)/2 = -2.0
  let score_v = @src.esm_zero_shot_score(
    scorer,
    "AKL",
    1,
    "V",
    strategy=WildTypeMarginal,
  ) catch {
    _ => abort("valid mutation should score")
  }
  assert_true(@moonbit.assert_close_e6(score_v, 0.0 - 2.0))
  // masked-marginal proxy: the proxy cannot read the WT residue from the
  // masked sequence's '-' — 现在受控 raise (此前静默回退 A 行产出错误打分)
  let masked_result = Some(@src.esm_zero_shot_score(scorer, "AKL", 1, "R")) catch {
    _ => None
  }
  assert_true(masked_result is None)
}

// --- SVG rendering ----------------------------------------------------------

///|
test "esm_plot_saturation_heatmap_svg" {
  let m = @src.esm_saturate(@src.esm_sample_scorer(), ESM_TEST_SEQ) catch {
    _ => abort("scan should succeed")
  }
  let svg = @src.esm_plot_saturation_heatmap(m)
  assert_true(svg.contains("<svg"))
  // 3 positions x 20 rows cells
  let rects = svg.split("<rect").count() - 1
  assert_eq(rects, 3 * 20)
  assert_true(svg.contains(">A</text>"))
  assert_true(svg.contains(">V</text>"))
  assert_true(svg.contains(">1</text>"))
}

///|
test "esm_plot_position_profile_svg" {
  let m = @src.esm_saturate(@src.esm_sample_scorer(), ESM_TEST_SEQ) catch {
    _ => abort("scan should succeed")
  }
  let svg = @src.esm_plot_position_profile(m, 1)
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("*"))
  assert_true(svg.contains("position 1 (WT A)"))
  // unscanned position renders an empty frame
  let empty = @src.esm_plot_position_profile(m, 9)
  assert_true(empty.contains("<svg"))
}

// --- P1 regression: blosum proxy rejects masked/invalid positions ------------

///|
/// blosum proxy 在 MaskedMarginal (mask 占位 '-') 下必须 raise 而非静默
/// 回退 A 行 (此前非 A 野生型位点打分全错: G->V 得 0.0 而非 -4.5)
fn sti_esm_proxy_masked_raises() -> Bool {
  let scorer = @src.esm_blosum_proxy_scorer()
  let r = @src.esm_zero_shot_score(scorer, "GKL", 1, "V") catch {
    _ => return true
  }
  let _ = r
  false
}

///|
test "esm_blosum_proxy_masked_position_raises" {
  assert_true(sti_esm_proxy_masked_raises())
  // WildTypeMarginal 下语义正确: G->V = (S(G,V)-S(G,G))/2 = (-3-6)/2 = -4.5
  let scorer = @src.esm_blosum_proxy_scorer()
  let s = @src.esm_zero_shot_score(
    scorer,
    "GKL",
    1,
    "V",
    strategy=WildTypeMarginal,
  ) catch {
    _ => abort("WT marginal should not raise")
  }
  assert_true(@moonbit.assert_close_e6(s, -4.5))
}

///|
test "esm_blosum_proxy_invalid_residue_raises" {
  let scorer = @src.esm_blosum_proxy_scorer()
  let result = Some(
    @src.esm_zero_shot_score(scorer, "GXL", 1, "V", strategy=WildTypeMarginal),
  ) catch {
    _ => None
  }
  assert_true(result is None)
}

// --- Minor regressions: dedup / deterministic ordering / BLOSUM62 fix -------

///|
test "esm_saturate_positions_dedup" {
  let scorer = esm_mask_aware_scorer()
  // [1,1,2] 集合语义 → 位点 1 只扫一次
  let m = @src.esm_saturate(scorer, "AKL", positions=Some([1, 1, 2])) catch {
    _ => abort("should saturate")
  }
  // 位点 1 的变体只出现一次 (此前重复)
  let mut pos1_count = 0
  for v in @src.esm_all_variants(m) {
    if v.pos == 1 {
      pos1_count = pos1_count + 1
    }
  }
  assert_eq(pos1_count, 19)
}

///|
test "esm_top_variants_total_order_deterministic" {
  // 同分变体的排序由 (score, pos, mut_aa) 全序决定 — 确定性输出
  let scorer = esm_mask_aware_scorer()
  let empty_pos : Array[Int32]? = Some([])
  let m = @src.esm_saturate(scorer, "AAA", positions=empty_pos) catch {
    _ => abort("should saturate")
  }
  let top = m.top_variants(60)
  // 全同分场景 (mask-aware 全 -1) 下 pos 与 mut_aa 严格递增
  let mut ok = true
  let mut i = 1
  while i < top.length() {
    let prev = top[i - 1]
    let cur = top[i]
    if cur.pos < prev.pos || (cur.pos == prev.pos && cur.mut_aa < prev.mut_aa) {
      ok = false
    }
    i = i + 1
  }
  assert_true(ok)
}

///|
test "blosum62_rd_pair_standard_value" {
  // R↔D 标准值 -2 (此前 -1)
  let m = @src.biopython_blosum62()
  assert_eq(m.score("R", "D"), -2)
  assert_eq(m.score("D", "R"), -2)
}

///|
test "blosum62_t_row_and_symmetry_snapshot" {
  // NCBI 标准 BLOSUM62 快照 (T 行 H/I 列此前 -2, V 行 H 列此前 -3)
  let m = @src.biopython_blosum62()
  // Biopython 权威值 (此前快照按错误强记忆断言 T-H/H-T/V-H/H-V)
  assert_eq(m.score("T", "H"), -2)
  assert_eq(m.score("H", "T"), -2)
  assert_eq(m.score("T", "I"), -1)
  assert_eq(m.score("I", "T"), -1)
  assert_eq(m.score("V", "H"), -3)
  assert_eq(m.score("H", "V"), -3)
  // 对角与常见替换抽查
  assert_eq(m.score("W", "W"), 11)
  assert_eq(m.score("C", "C"), 9)
  assert_eq(m.score("A", "A"), 4)
}

///|
test "pam30_authoritative_snapshot" {
  // NCBI/Biopython 权威 PAM30 (2026-12-13 重写, 此前为 simplified 杜撰矩阵)
  let m = @src.biopython_pam30()
  assert_eq(m.name, "PAM30")
  // 对角: A=6 R=8 N=8 D=8 C=10 Q=8 E=8 G=6 H=9 I=8 L=7 K=7 M=11 F=9 P=8 S=6 T=6 W=13 Y=10 V=7
  assert_eq(m.score("A", "A"), 6)
  assert_eq(m.score("C", "C"), 10)
  assert_eq(m.score("W", "W"), 13)
  assert_eq(m.score("H", "H"), 9)
  assert_eq(m.score("M", "M"), 11)
  assert_eq(m.score("R", "R"), 8)
  // 常见替换抽查
  assert_eq(m.score("F", "W"), -4)
  assert_eq(m.score("W", "F"), -4)
  assert_eq(m.score("C", "Y"), -4)
  assert_eq(m.score("Y", "C"), -4)
  assert_eq(m.score("T", "V"), -3)
  assert_eq(m.score("V", "T"), -3)
  assert_eq(m.score("C", "S"), -3)
  assert_eq(m.score("S", "C"), -3)
  // 全矩阵对称性 (20x20 全 190 对)
  let aa = @src.esm_amino_acids()
  let mut asym = 0
  let mut i = 0
  while i < 20 {
    let mut j = i + 1
    while j < 20 {
      if m.score(aa[i], aa[j]) != m.score(aa[j], aa[i]) {
        asym = asym + 1
      }
      j = j + 1
    }
    i = i + 1
  }
  assert_eq(asym, 0)
}
