/// esm_design.mbt — ESM 嵌入 + zero-shot 突变效应打分 + 饱和突变扫描.
///
/// 蛋白质语言模型 (PLM) 驱动的序列设计与突变效应预测:
///
/// 1. 注入式 token 打分器: 真实 ESM-1v/ESM-2 推理由宿主提供
///    (`EsmTokenScorer.logits(seq, pos)` 返回 20 个 AA 的 log-prob,
///    0-based 位置), 本模块只做解析 / 聚合 / 可视化, 完全离线可测;
/// 2. zero-shot 打分 (Meier et al. 2021, Science 374:1281):
///    WildType-Marginal 与 Masked-Marginal 两种策略, 分数 =
///    log p(mut) - log p(wt);
/// 3. 饱和突变扫描 (DMS): 每位点 × 20 AA 全枚举 → 矩阵, 支持
///    top/bottom 变体、逐位汇总、增益/有害热区提取;
/// 4. BLOSUM62 代理打分器: 形状兼容的离线代理 (BLOSUM 矩阵即
///    log2 优势比), 用于无 PLM 环境的管道验证 —— 诚实声明:
///    非真实 ESM 推理, 打分分辨率与 PLM 无可比性;
/// 5. SVG: 饱和矩阵热图 (20 AA 行 × 位点列, 发散色标) 与单位点
///    profile 条形图.
///
/// 筛查/教学级定位, 不作真实 DMS 实验替代.

// ---------------------------------------------------------------------------
// 错误与氨基酸表
// ---------------------------------------------------------------------------

///|
pub suberror EsmDesignError {
  EsmDesignError(String)
}

///|
fn[T] esm_fail(msg : String) -> T raise EsmDesignError {
  raise EsmDesignError(msg)
}

///|
/// 标准 20 氨基酸单字母表 (BLOSUM62 矩阵顺序, 全模块统一).
pub fn esm_amino_acids() -> Array[String] {
  [
    "A", "R", "N", "D", "C", "Q", "E", "G", "H", "I", "L", "K", "M", "F", "P", "S",
    "T", "W", "Y", "V",
  ]
}

///|
/// 单字母索引 (BLOSUM62 顺序); 非标准字符返回 -1.
pub fn esm_aa_index(aa : String) -> Int32 {
  let aas = esm_amino_acids()
  for i = 0; i < aas.length(); i = i + 1 {
    if aas[i] == aa {
      return i
    }
  }
  -1
}

///|
/// 校验序列: 非空且全部为标准 20 AA 大写单字母.
fn esm_validate_sequence(seq : String) -> Unit raise EsmDesignError {
  if seq.length() == 0 {
    esm_fail("Empty sequence")
  }
  for i = 0; i < seq.length(); i = i + 1 {
    let c = seq.unsafe_get(i).unsafe_to_char().to_string()
    if esm_aa_index(c) < 0 {
      esm_fail(
        "Non-standard amino acid '" + c + "' at position " + (i + 1).to_string(),
      )
    }
  }
}

///|
/// 校验位置 (1-based) 与野生型残基一致性; 返回 0-based 索引.
fn esm_check_position(
  wt_seq : String,
  pos : Int32,
  mut_aa : String,
) -> Int32 raise EsmDesignError {
  if pos < 1 || pos > wt_seq.length() {
    esm_fail(
      "Position " +
      pos.to_string() +
      " out of range (1-" +
      wt_seq.length().to_string() +
      ")",
    )
  }
  let idx = pos - 1
  let wt_aa = wt_seq.unsafe_get(idx).unsafe_to_char().to_string()
  if esm_aa_index(mut_aa) < 0 {
    esm_fail("Non-standard mutant amino acid '" + mut_aa + "'")
  }
  if mut_aa == wt_aa {
    esm_fail(
      "Mutant '" +
      mut_aa +
      "' equals the wild-type residue at position " +
      pos.to_string(),
    )
  }
  idx
}

// ---------------------------------------------------------------------------
// 注入式 token 打分器
// ---------------------------------------------------------------------------

///|
/// PLM token 打分器: 宿主提供的 ESM 类模型接口.
///
/// `logits(seq, pos)` 返回 `seq` 在 0-based 位置 `pos` 上 20 个标准
/// 氨基酸的 log-prob 数组 (顺序 = `esm_amino_acids()`); 真实部署时
/// 由 ESM-1v/ESM-2 推理 (masked 或完整序列前向) 提供.
pub(all) struct EsmTokenScorer {
  /// seq 在 pos (0-based) 的 20 AA log-prob (esm_amino_acids 顺序).
  /// 可 raise: 实现方可对 mask 占位符 ('-') / 非法序列字符显式报错,
  /// 杜绝宿主 scorer (如 BLOSUM 代理) 在 MaskedMarginal 下静默回退
  /// 错误行产出错误打分.
  logits : (String, Int32) -> Array[Double] raise EsmDesignError
}

///|
/// 取某位置的单个 AA log-prob (1-based pos, AA 单字母).
pub fn EsmTokenScorer::log_prob(
  self : EsmTokenScorer,
  seq : String,
  pos : Int32,
  aa : String,
) -> Double raise EsmDesignError {
  if pos < 1 || pos > seq.length() {
    esm_fail(
      "Position " +
      pos.to_string() +
      " out of range (1-" +
      seq.length().to_string() +
      ")",
    )
  }
  let idx = esm_aa_index(aa)
  if idx < 0 {
    esm_fail("Non-standard amino acid '" + aa + "'")
  }
  let row = (self.logits)(seq, pos - 1)
  if row.length() != 20 {
    esm_fail("Logits row must carry 20 amino-acid scores")
  }
  row[idx]
}

// ---------------------------------------------------------------------------
// Zero-shot 突变效应打分
// ---------------------------------------------------------------------------

///|
/// zero-shot 打分策略 (Meier et al. 2021).
pub(all) enum EsmScoringStrategy {
  /// 掩码边际: 目标位置置为 mask 后的前向 (论文推荐, 默认).
  MaskedMarginal
  /// 野生型边际: 完整野生型序列前向.
  WildTypeMarginal
}

///|
/// 策略可读名 ("masked-marginal" / "wild-type-marginal").
pub fn esm_strategy_name(strategy : EsmScoringStrategy) -> String {
  match strategy {
    MaskedMarginal => "masked-marginal"
    WildTypeMarginal => "wild-type-marginal"
  }
}

///|
/// 策略名解析 (大小写不敏感; 接受 "masked"/"masked-marginal" 与
/// "wildtype"/"wt"/"wild-type-marginal").
pub fn esm_strategy_from_str(
  s : String,
) -> EsmScoringStrategy raise EsmDesignError {
  match s.to_lower().trim() {
    "masked" | "masked-marginal" | "default" => MaskedMarginal
    "wildtype" | "wild-type-marginal" | "wt" => WildTypeMarginal
    _ => esm_fail("Unknown scoring strategy '" + s + "'")
  }
}

///|
/// 将序列在 0-based 位置置为空位/掩码字符 (宿主模型按其 mask token
/// 解释; 本实现用 '-' 占位, 宿主 scorer 负责映射到模型 mask token).
fn esm_mask_position(seq : String, idx : Int32) -> String {
  let sb = StringBuilder()
  for i = 0; i < seq.length(); i = i + 1 {
    if i == idx {
      sb.write_char('-')
    } else {
      sb.write_char(seq.unsafe_get(i).unsafe_to_char())
    }
  }
  sb.to_string()
}

///|
/// 一个突变变体的 zero-shot 打分记录.
pub(all) struct EsmVariantScore {
  /// 1-based 位点.
  pos : Int32
  /// 野生型残基.
  wt_aa : String
  /// 突变残基.
  mut_aa : String
  /// zero-shot 分 = log p(mut) - log p(wt) (nats; 越高越中性/有利).
  score : Double
}

///|
/// 单个突变的 zero-shot 打分.
pub fn esm_zero_shot_score(
  scorer : EsmTokenScorer,
  wt_seq : String,
  pos : Int32,
  mut_aa : String,
  strategy~ : EsmScoringStrategy = MaskedMarginal,
) -> Double raise EsmDesignError {
  esm_validate_sequence(wt_seq)
  let idx = esm_check_position(wt_seq, pos, mut_aa)
  let wt_aa = wt_seq.unsafe_get(idx).unsafe_to_char().to_string()
  let row = match strategy {
    MaskedMarginal => (scorer.logits)(esm_mask_position(wt_seq, idx), idx)
    WildTypeMarginal => (scorer.logits)(wt_seq, idx)
  }
  if row.length() != 20 {
    esm_fail("Logits row must carry 20 amino-acid scores")
  }
  let wt_idx = esm_aa_index(wt_aa)
  let mut_idx = esm_aa_index(mut_aa)
  row[mut_idx] - row[wt_idx]
}

///|
/// 批量 zero-shot 打分 (变体列表为 (1-based 位点, 突变 AA)).
pub fn esm_marginal_scores(
  scorer : EsmTokenScorer,
  wt_seq : String,
  variants : Array[(Int32, String)],
  strategy~ : EsmScoringStrategy = MaskedMarginal,
) -> Array[EsmVariantScore] raise EsmDesignError {
  esm_validate_sequence(wt_seq)
  let out : Array[EsmVariantScore] = []
  for v in variants {
    let (pos, mut_aa) = v
    let idx = esm_check_position(wt_seq, pos, mut_aa)
    let wt_aa = wt_seq.unsafe_get(idx).unsafe_to_char().to_string()
    let row = match strategy {
      MaskedMarginal => (scorer.logits)(esm_mask_position(wt_seq, idx), idx)
      WildTypeMarginal => (scorer.logits)(wt_seq, idx)
    }
    if row.length() != 20 {
      esm_fail("Logits row must carry 20 amino-acid scores")
    }
    out.push(EsmVariantScore::{
      pos,
      wt_aa,
      mut_aa,
      score: row[esm_aa_index(mut_aa)] - row[esm_aa_index(wt_aa)],
    })
  }
  out
}

// ---------------------------------------------------------------------------
// 饱和突变扫描 (DMS)
// ---------------------------------------------------------------------------

///|
/// 饱和突变扫描矩阵: positions 中每个位点 × 20 AA 的 zero-shot 分.
pub(all) struct EsmSaturationMatrix {
  /// 野生型序列.
  wt_seq : String
  /// 扫描位点 (1-based, 升序).
  positions : Array[Int32]
  /// AA 顺序 (esm_amino_acids()).
  aa_order : Array[String]
  /// scores[i][j] = 位点 positions[i] 突变为 aa_order[j] 的分数.
  scores : Array[Array[Double]]
  /// 扫描策略 (记录).
  strategy : EsmScoringStrategy
}

///|
/// 位点数.
pub fn EsmSaturationMatrix::n_positions(self : EsmSaturationMatrix) -> Int32 {
  self.positions.length()
}

///|
/// 查询单个突变分数 (1-based 位点, AA 单字母); 未扫描位点返回 None.
pub fn EsmSaturationMatrix::score_at(
  self : EsmSaturationMatrix,
  pos : Int32,
  aa : String,
) -> Double? {
  let ai = esm_aa_index(aa)
  if ai < 0 {
    return None
  }
  for i = 0; i < self.positions.length(); i = i + 1 {
    if self.positions[i] == pos {
      return Some(self.scores[i][ai])
    }
  }
  None
}

///|
/// 单位点行 (20 AA 分数, aa_order 顺序); 未扫描返回空.
pub fn EsmSaturationMatrix::row(
  self : EsmSaturationMatrix,
  pos : Int32,
) -> Array[Double] {
  for i = 0; i < self.positions.length(); i = i + 1 {
    if self.positions[i] == pos {
      return self.scores[i]
    }
  }
  []
}

///|
/// 逐位点汇总.
pub(all) struct EsmPositionSummary {
  /// 1-based 位点.
  pos : Int32
  /// 野生型残基.
  wt_aa : String
  /// 最有利突变与分数 (同分时取 aa_order 首个, 确定性).
  best_aa : String
  best_score : Double
  /// 最有害突变与分数.
  worst_aa : String
  worst_score : Double
  /// 20 AA 平均分.
  mean : Double
}

///|
/// 全部位点的汇总 (按位点升序).
pub fn EsmSaturationMatrix::summarize(
  self : EsmSaturationMatrix,
) -> Array[EsmPositionSummary] {
  let out : Array[EsmPositionSummary] = []
  for i = 0; i < self.positions.length(); i = i + 1 {
    let pos = self.positions[i]
    let idx = pos - 1
    let wt_aa = if idx >= 0 && idx < self.wt_seq.length() {
      self.wt_seq.unsafe_get(idx).unsafe_to_char().to_string()
    } else {
      "?"
    }
    let row = self.scores[i]
    let mut best_j = 0
    let mut worst_j = 0
    let mut sum = 0.0
    for j = 1; j < row.length(); j = j + 1 {
      if row[j] > row[best_j] {
        best_j = j
      }
      if row[j] < row[worst_j] {
        worst_j = j
      }
    }
    for s in row {
      sum = sum + s
    }
    out.push(EsmPositionSummary::{
      pos,
      wt_aa,
      best_aa: self.aa_order[best_j],
      best_score: row[best_j],
      worst_aa: self.aa_order[worst_j],
      worst_score: row[worst_j],
      mean: sum / row.length().to_double(),
    })
  }
  out
}

///|
/// 全矩阵变体的升序扁平列表 (位点升序, 同位点按 aa_order; 确定性).
pub fn esm_all_variants(self : EsmSaturationMatrix) -> Array[EsmVariantScore] {
  let out : Array[EsmVariantScore] = []
  for i = 0; i < self.positions.length(); i = i + 1 {
    let idx = self.positions[i] - 1
    let wt_aa = if idx >= 0 && idx < self.wt_seq.length() {
      self.wt_seq.unsafe_get(idx).unsafe_to_char().to_string()
    } else {
      "?"
    }
    for j = 0; j < self.aa_order.length(); j = j + 1 {
      let mut_aa = self.aa_order[j]
      if mut_aa == wt_aa {
        continue
      }
      out.push(EsmVariantScore::{
        pos: self.positions[i],
        wt_aa,
        mut_aa,
        score: self.scores[i][j],
      })
    }
  }
  out
}

///|
/// 分数最高的 k 个变体 (降序, 稳定: 同分按位点/AA 序).
pub fn EsmSaturationMatrix::top_variants(
  self : EsmSaturationMatrix,
  k : Int32,
) -> Array[EsmVariantScore] {
  let all = esm_all_variants(self)
  // 全序比较器 (score → pos → mut_aa): 非稳定排序在全序下结果确定
  all.sort_by(fn(a, b) {
    if a.score > b.score {
      -1
    } else if a.score < b.score {
      1
    } else if a.pos < b.pos {
      -1
    } else if a.pos > b.pos {
      1
    } else if a.mut_aa < b.mut_aa {
      -1
    } else if a.mut_aa > b.mut_aa {
      1
    } else {
      0
    }
  })
  let n = if k < all.length() { k } else { all.length() }
  let out : Array[EsmVariantScore] = []
  for i = 0; i < n; i = i + 1 {
    out.push(all[i])
  }
  out
}

///|
/// 分数最低的 k 个变体 (升序).
pub fn EsmSaturationMatrix::bottom_variants(
  self : EsmSaturationMatrix,
  k : Int32,
) -> Array[EsmVariantScore] {
  let all = esm_all_variants(self)
  all.sort_by(fn(a, b) {
    if a.score < b.score {
      -1
    } else if a.score > b.score {
      1
    } else if a.pos < b.pos {
      -1
    } else if a.pos > b.pos {
      1
    } else if a.mut_aa < b.mut_aa {
      -1
    } else if a.mut_aa > b.mut_aa {
      1
    } else {
      0
    }
  })
  let n = if k < all.length() { k } else { all.length() }
  let out : Array[EsmVariantScore] = []
  for i = 0; i < n; i = i + 1 {
    out.push(all[i])
  }
  out
}

///|
/// 潜在增益变体: score >= threshold (默认 0.5 nats).
pub fn esm_gain_variants(
  matrix : EsmSaturationMatrix,
  threshold~ : Double = 0.5,
) -> Array[EsmVariantScore] {
  let out : Array[EsmVariantScore] = []
  for v in esm_all_variants(matrix) {
    if v.score >= threshold {
      out.push(v)
    }
  }
  out
}

///|
/// 有害变体: score <= threshold (默认 -1.0 nats).
pub fn esm_deleterious_variants(
  matrix : EsmSaturationMatrix,
  threshold~ : Double = -1.0,
) -> Array[EsmVariantScore] {
  let out : Array[EsmVariantScore] = []
  for v in esm_all_variants(matrix) {
    if v.score <= threshold {
      out.push(v)
    }
  }
  out
}

///|
/// 饱和突变扫描.
///
/// `positions~` 缺省扫描全部位点. 每位点对 20 AA 各取一次
/// (Masked-Marginal 策略下为掩码前向), 与 Meier et al. 2021 的
/// masked-marginal DMS 协议同形.
pub fn esm_saturate(
  scorer : EsmTokenScorer,
  wt_seq : String,
  positions~ : Array[Int32]? = None,
  strategy~ : EsmScoringStrategy = MaskedMarginal,
) -> EsmSaturationMatrix raise EsmDesignError {
  esm_validate_sequence(wt_seq)
  let pos_list : Array[Int32] = match positions {
    Some(list) => {
      for p in list {
        if p < 1 || p > wt_seq.length() {
          esm_fail(
            "Position " +
            p.to_string() +
            " out of range (1-" +
            wt_seq.length().to_string() +
            ")",
          )
        }
      }
      list.sort_by(fn(a, b) { if a < b { -1 } else if a > b { 1 } else { 0 } })
      // 去重 (集合语义: 重复位点只扫描一次)
      let deduped : Array[Int32] = []
      for p in list {
        if !(deduped.contains(p)) {
          deduped.push(p)
        }
      }
      deduped
    }
    None => {
      let all : Array[Int32] = []
      for i = 0; i < wt_seq.length(); i = i + 1 {
        all.push(i + 1)
      }
      all
    }
  }
  let aas = esm_amino_acids()
  let scores : Array[Array[Double]] = []
  for pos in pos_list {
    let idx = pos - 1
    let row = match strategy {
      MaskedMarginal => (scorer.logits)(esm_mask_position(wt_seq, idx), idx)
      WildTypeMarginal => (scorer.logits)(wt_seq, idx)
    }
    if row.length() != 20 {
      esm_fail("Logits row must carry 20 amino-acid scores")
    }
    // zero-shot 化: 每行减去野生型残基的 log-prob (WT 行自身为 0)
    let wt_aa = wt_seq.unsafe_get(idx).unsafe_to_char().to_string()
    let wt_idx = esm_aa_index(wt_aa)
    let base = row[wt_idx]
    let zero_row : Array[Double] = Array(capacity=20)
    for j = 0; j < 20; j = j + 1 {
      zero_row.push(row[j] - base)
    }
    scores.push(zero_row)
  }
  { wt_seq, positions: pos_list, aa_order: aas, scores, strategy, }
}

// ---------------------------------------------------------------------------
// BLOSUM62 代理打分器 (离线教学)
// ---------------------------------------------------------------------------

///|
/// BLOSUM62 代理打分器: 位点 logits 行 = BLOSUM62[wt_aa][*] / 2.0.
///
/// BLOSUM 矩阵本身即 log2 优势比 (half-bit 标度), 故 /2 保留 log-odds
/// 语义: zero-shot 分 = (S(wt,mut) - S(wt,wt))/2. 形状与 EsmTokenScorer
/// 兼容, 用于无 PLM 环境的管道验证 —— 非真实 ESM 推理.
///
/// 注意: 代理需要从传入序列读出野生型残基, 因此仅在 WildTypeMarginal
/// 策略下语义正确; MaskedMarginal 下目标位被 '-' 占位, 代理无法给出
/// 野生型行 — 现在直接 raise (此前静默回退 A 行产出错误打分).
pub fn esm_blosum_proxy_scorer() -> EsmTokenScorer {
  let m = biopython_blosum62()
  EsmTokenScorer::{
    logits: fn(seq : String, pos : Int32) -> Array[Double] raise EsmDesignError {
      let row : Array[Double] = Array(capacity=20)
      if pos < 0 || pos >= seq.length() {
        raise EsmDesignError(
          "blosum proxy scorer: position out of range",
        )
      }
      let c = seq.unsafe_get(pos).unsafe_to_char().to_string()
      if c == "-" {
        raise EsmDesignError(
          "blosum proxy scorer: masked position ('-') — requires WildTypeMarginal strategy",
        )
      }
      let wt_idx = esm_aa_index(c)
      if wt_idx < 0 {
        raise EsmDesignError(
          "blosum proxy scorer: non-standard residue '" + c + "'",
        )
      }
      let mut j = 0
      while j < 20 {
        row.push(m.matrix[wt_idx][j].to_double() / 2.0)
        j = j + 1
      }
      row
    },
  }
}

// ---------------------------------------------------------------------------
// SVG 可视化
// ---------------------------------------------------------------------------

///|
/// 发散色标: 负 (有害) 红 -> 0 白 -> 正 (有利) 蓝.
fn esm_divergent_color(v : Double, scale : Double) -> String {
  let t = if scale > 0.0 { v / scale } else { 0.0 }
  let u = if t < 0.0 { -t } else { t }
  let u = if u > 1.0 { 1.0 } else { u }
  let (r, g, b) = if t < 0.0 {
    (
      @math.floor(255.0 - (255.0 - 178.0) * u + 0.5).to_int(),
      @math.floor(255.0 - (255.0 - 24.0) * u + 0.5).to_int(),
      @math.floor(255.0 - (255.0 - 43.0) * u + 0.5).to_int(),
    )
  } else {
    (
      @math.floor(255.0 - (255.0 - 31.0) * u + 0.5).to_int(),
      @math.floor(255.0 - (255.0 - 119.0) * u + 0.5).to_int(),
      @math.floor(255.0 - (255.0 - 180.0) * u + 0.5).to_int(),
    )
  }
  "rgb(" + r.to_string() + "," + g.to_string() + "," + b.to_string() + ")"
}

///|
/// 矩阵发散色标的对称尺度 (最大绝对分).
fn esm_matrix_scale(scores : Array[Array[Double]]) -> Double {
  let mut scale = 1.0e-9
  for row in scores {
    for s in row {
      let a = if s < 0.0 { -s } else { s }
      if a > scale {
        scale = a
      }
    }
  }
  scale
}

///|
/// 饱和矩阵热图 SVG: 20 AA 行 × 位点列, 发散色标
/// (红有害 -> 白中性 -> 蓝有利), 附 AA 行标与位点号.
pub fn esm_plot_saturation_heatmap(
  matrix : EsmSaturationMatrix,
  width~ : Int32 = 640,
  height~ : Int32 = 300,
) -> String {
  let sb = StringBuilder()
  sb.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\">\n",
  )
  let npos = matrix.positions.length()
  if npos == 0 {
    sb.write_string("</svg>\n")
    return sb.to_string()
  }
  let scale = esm_matrix_scale(matrix.scores)
  let left = 24.0
  let top = 16.0
  let cw = (width.to_double() - left - 10.0) / npos.to_double()
  let ch = (height.to_double() - top - 10.0) / 20.0
  for i = 0; i < npos; i = i + 1 {
    for j = 0; j < 20; j = j + 1 {
      let s = matrix.scores[i][j]
      sb.write_string(
        "<rect x=\"" +
        (left + i.to_double() * cw).to_string() +
        "\" y=\"" +
        (top + j.to_double() * ch).to_string() +
        "\" width=\"" +
        cw.to_string() +
        "\" height=\"" +
        ch.to_string() +
        "\" fill=\"" +
        esm_divergent_color(s, scale) +
        "\"/>\n",
      )
    }
  }
  // AA 行标
  for j = 0; j < 20; j = j + 1 {
    sb.write_string(
      "<text x=\"6\" y=\"" +
      (top + j.to_double() * ch + ch - 1.0).to_string() +
      "\" font-size=\"9\">" +
      matrix.aa_order[j] +
      "</text>\n",
    )
  }
  // 位点号 (每 5 个标一个)
  for i = 0; i < npos; i = i + 1 {
    if matrix.positions[i] % 5 == 1 {
      sb.write_string(
        "<text x=\"" +
        (left + i.to_double() * cw).to_string() +
        "\" y=\"12\" font-size=\"8\">" +
        matrix.positions[i].to_string() +
        "</text>\n",
      )
    }
  }
  sb.write_string("</svg>\n")
  sb.to_string()
}

///|
/// 单位点 profile 条形图 SVG: 20 AA 横条 (有害红向左 / 有利蓝向右),
/// 野生型残基行高亮标注.
pub fn esm_plot_position_profile(
  matrix : EsmSaturationMatrix,
  pos : Int32,
  width~ : Int32 = 420,
  height~ : Int32 = 240,
) -> String {
  let sb = StringBuilder()
  sb.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\">\n",
  )
  let row = matrix.row(pos)
  if row.length() != 20 {
    sb.write_string("</svg>\n")
    return sb.to_string()
  }
  let mut scale = 1.0e-9
  for s in row {
    let a = if s < 0.0 { -s } else { s }
    if a > scale {
      scale = a
    }
  }
  let bar_max = (width.to_double() - 190.0) / 2.0
  let x0 = width.to_double() - 180.0
  let idx = pos - 1
  let wt_aa = if idx >= 0 && idx < matrix.wt_seq.length() {
    matrix.wt_seq.unsafe_get(idx).unsafe_to_char().to_string()
  } else {
    "?"
  }
  for j = 0; j < 20; j = j + 1 {
    let s = row[j]
    let y = 14.0 + j.to_double() * 10.5
    let len = @math.floor(
      (if s < 0.0 { -s } else { s }) / scale * bar_max + 0.5,
    ).to_int()
    let color = esm_divergent_color(s, scale)
    if s < 0.0 {
      sb.write_string(
        "<rect x=\"" +
        (x0 - len.to_double()).to_string() +
        "\" y=\"" +
        y.to_string() +
        "\" width=\"" +
        len.to_string() +
        "\" height=\"8\" fill=\"" +
        color +
        "\"/>\n",
      )
    } else {
      sb.write_string(
        "<rect x=\"" +
        x0.to_string() +
        "\" y=\"" +
        y.to_string() +
        "\" width=\"" +
        len.to_string() +
        "\" height=\"8\" fill=\"" +
        color +
        "\"/>\n",
      )
    }
    let marker = if matrix.aa_order[j] == wt_aa { "*" } else { "" }
    sb.write_string(
      "<text x=\"6\" y=\"" +
      (y + 8.0).to_string() +
      "\" font-size=\"9\">" +
      matrix.aa_order[j] +
      marker +
      "</text>\n",
    )
    sb.write_string(
      "<text x=\"" +
      (x0 + bar_max + 6.0).to_string() +
      "\" y=\"" +
      (y + 8.0).to_string() +
      "\" font-size=\"8\">" +
      esm_fmt2(s) +
      "</text>\n",
    )
  }
  sb.write_string(
    "<text x=\"10\" y=\"" +
    (height.to_double() - 4.0).to_string() +
    "\" font-size=\"10\">position " +
    pos.to_string() +
    " (WT " +
    wt_aa +
    ") saturated profile</text>\n",
  )
  sb.write_string("</svg>\n")
  sb.to_string()
}

///|
fn esm_fmt2(x : Double) -> String {
  let offset = if x >= 0.0 { 0.5 } else { -0.5 }
  let scaled = @math.floor(x * 100.0 + offset).to_int().to_double() / 100.0
  scaled.to_string()
}

///|
/// 最小 ESM fixture 打分器 (3 位点手工 logits, 测试与演示).
///
/// 位点 1 (WT A): 偏好 V; 位点 2 (WT G): 均匀; 位点 3 (WT L): 偏好 F.
pub fn esm_sample_scorer() -> EsmTokenScorer {
  // A R N D C Q E G H I L K M F P S T W Y V
  let row1 : Array[Double] = [
    -2.0, -4.0, -3.5, -3.0, -3.0, -3.5, -3.0, -4.0, -3.5, -1.0, -1.2, -3.5, -1.5,
    -1.5, -3.0, -2.0, -2.0, -4.0, -3.0, 0.5,
  ]
  let row2 : Array[Double] = Array::make(20, -3.0)
  let row3 : Array[Double] = [
    -3.5, -4.0, -3.5, -4.0, -2.5, -3.5, -3.5, -4.0, -3.0, -1.0, -1.0, -3.5, -1.5,
    0.2, -3.5, -2.5, -2.5, -2.0, -1.5, -1.0,
  ]
  EsmTokenScorer::{
    logits: fn(_seq : String, pos : Int32) -> Array[Double] {
      match pos {
        0 => row1
        2 => row3
        _ => row2
      }
    },
  }
}
