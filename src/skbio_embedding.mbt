///|
/// scikit-bio skbio.embedding 官方 API 对照（第 45 项交付）——
/// scikit-bio 0.5.2+ 新增 Sequence/Protein.embed() 嵌入接口与 Vector 类形态，
/// 21-25 交付收官时尚未发布，此模块补齐该新版本 API 面。
///
/// 教学级诚实声明：官方嵌入由神经嵌入器（proteinbert/序列词向量）产生；
/// 本模块用三种确定性编码对照同一 API 面——
///   - k-mer 频率向量（DNA/蛋白，k 越大维度指数增长，教学级上限 k=5）
///   - 字符级 one-hot 扁平化（未知字符跳过 → 维度 = 有效字符数 × 字母表大小）
///   - 蛋白物理化学属性向量（每 AA 5 维属性 + 序列均值池化）
/// 类形态对齐官方 Vector（一维向量 + id）与 Embedding（携带来源序列）。

// ===========================================================================
// 字母表与属性常量（私有 helper）
// ===========================================================================

///|
/// DNA 字母表（固定顺序 "ACGT"，k-mer/one-hot 索引基准）。
fn skbio_dna_alphabet() -> String {
  "ACGT"
}

///|
/// 蛋白字母表（字母序 "ACDEFGHIKLMNPQRSTVWY"，20 标准氨基酸）。
fn skbio_protein_alphabet() -> String {
  "ACDEFGHIKLMNPQRSTVWY"
}

///|
/// 字符在字母表中的索引（缺失 → None）。
fn skbio_alphabet_index(alphabet : String, code : Int32) -> Int32? {
  for i = 0; i < alphabet.length(); i = i + 1 {
    if alphabet.unsafe_get(i).to_int() == code {
      return Some(i)
    }
  }
  None
}

///|
/// 蛋白物理化学属性表（每 AA 5 维，列序 hydropathy/charge/polarity/
/// volume/aromaticity；hydropathy=Kyte-Doolittle、charge=pH7 近似、
/// polarity/volume=Grantham、aromaticity=FWY 指示）。
/// 返回 [20][5] 行序对齐 skbio_protein_alphabet()。
fn skbio_aa_property_table() -> Array[Array[Double]] {
  //                        hydro   charge  polarity volume  aromatic
  let rows : Array[Array[Double]] = []
  rows.push([1.8, 0.0, 8.1, 27.0, 0.0]) // A
  rows.push([2.5, 0.0, 5.5, 58.0, 0.0]) // C
  rows.push([-3.5, -1.0, 13.0, 109.0, 0.0]) // D
  rows.push([-3.5, -1.0, 12.3, 113.0, 0.0]) // E
  rows.push([2.8, 0.0, 5.2, 132.0, 1.0]) // F
  rows.push([-0.4, 0.0, 9.0, 48.0, 0.0]) // G
  rows.push([-3.2, 0.1, 10.4, 79.0, 0.0]) // H
  rows.push([4.5, 0.0, 5.2, 124.0, 0.0]) // I
  rows.push([-3.9, 1.0, 11.3, 135.0, 0.0]) // K
  rows.push([3.8, 0.0, 4.9, 124.0, 0.0]) // L
  rows.push([1.9, 0.0, 5.7, 124.0, 0.0]) // M
  rows.push([-3.5, 0.0, 11.6, 96.0, 0.0]) // N
  rows.push([-1.6, 0.0, 8.0, 73.0, 0.0]) // P
  rows.push([-3.5, 0.0, 10.5, 101.0, 0.0]) // Q
  rows.push([-4.5, 1.0, 10.5, 124.0, 0.0]) // R
  rows.push([-0.8, 0.0, 9.2, 73.0, 0.0]) // S
  rows.push([-0.7, 0.0, 8.6, 89.0, 0.0]) // T
  rows.push([4.2, 0.0, 5.9, 105.0, 0.0]) // V
  rows.push([-0.9, 0.0, 5.4, 177.0, 1.0]) // W
  rows.push([-1.3, 0.0, 6.2, 141.0, 1.0]) // Y
  rows
}

// ===========================================================================
// SkbioVector——官方 Vector 类形态对照
// ===========================================================================

///|
pub(all) struct SkbioVector {
  /// 嵌入值数组（构造时校验全部有限）。
  values : Array[Double]
  /// 嵌入标识（官方 Vector 的 id 语义——序列名/键）。
  id : String
  /// 嵌入来源标签（"kmer"/"onehot"/"property"——教学级区分编码方式）。
  kind : String
}

///|
/// 校验构造 SkbioVector（对齐 skbio_distance_matrix_new 校验模式）：
/// values 含 NaN/Inf → None；kind 非空 → 必填；正常 → Some。
pub fn skbio_vector_new(
  values : Array[Double],
  id~ : String,
  kind~ : String,
) -> SkbioVector? {
  for v in values {
    if v.is_nan() || v.is_inf() {
      return None
    }
  }
  if id.length() == 0 || kind.length() == 0 {
    return None
  }
  Some(SkbioVector::{ values, id, kind, })
}

///|
/// 维度。
pub fn SkbioVector::dimension(self : SkbioVector) -> Int32 {
  self.values.length()
}

///|
/// 按索引取值（越界 → None）。
pub fn SkbioVector::get(self : SkbioVector, i : Int32) -> Double? {
  if i < 0 || i >= self.values.length() {
    return None
  }
  Some(self.values[i])
}

///|
/// 值副本（只读用途）。
pub fn SkbioVector::values_copy(self : SkbioVector) -> Array[Double] {
  let out : Array[Double] = []
  for v in self.values {
    out.push(v)
  }
  out
}

///|
/// 全零向量判定（官方 Particle 类型的零向量语义——教学级哨兵）。
pub fn SkbioVector::is_zero(self : SkbioVector) -> Bool {
  for v in self.values {
    if v != 0.0 {
      return false
    }
  }
  true
}

///|
/// 余弦相似度（嵌入向量最常用度量）：cos(θ) = ⟨a,b⟩/(|a|·|b|)。
/// 维度不等或任一向量为零 → None（零向量方向未定义）。
pub fn SkbioVector::cosine_similarity(
  self : SkbioVector,
  other : SkbioVector,
) -> Double? {
  if self.values.length() != other.values.length() {
    return None
  }
  let mut dot = 0.0
  let mut na = 0.0
  let mut nb = 0.0
  for i = 0; i < self.values.length(); i = i + 1 {
    dot = dot + self.values[i] * other.values[i]
    na = na + self.values[i] * self.values[i]
    nb = nb + other.values[i] * other.values[i]
  }
  let denom = na.sqrt() * nb.sqrt()
  if denom == 0.0 {
    return None
  }
  Some(dot / denom)
}

///|
/// 欧氏距离：sqrt(Σ(a_i−b_i)²)。维度不等 → None。
pub fn SkbioVector::euclidean_distance(
  self : SkbioVector,
  other : SkbioVector,
) -> Double? {
  if self.values.length() != other.values.length() {
    return None
  }
  let mut sum = 0.0
  for i = 0; i < self.values.length(); i = i + 1 {
    let d = self.values[i] - other.values[i]
    sum = sum + d * d
  }
  Some(sum.sqrt())
}

// ===========================================================================
// SkbioEmbedding——官方 Embedding 类形态对照
// ===========================================================================

///|
pub(all) struct SkbioEmbedding {
  /// 嵌入向量。
  vector : SkbioVector
  /// 嵌入来源序列（未知字符在编码时被跳过）。
  sequence : String
  /// 字母表标签（"dna"/"protein"）。
  alphabet : String
}

///|
/// 来源序列（pub(all) 字段 sequence 直接可读；副本只读用途）。
pub fn SkbioEmbedding::sequence_copy(self : SkbioEmbedding) -> String {
  self.sequence
}

///|
/// 嵌入 id（透传 SkbioVector.id）。
pub fn SkbioEmbedding::id(self : SkbioEmbedding) -> String {
  self.vector.id
}

///|
/// 维度（透传 SkbioVector.dimension）。
pub fn SkbioEmbedding::dimension(self : SkbioEmbedding) -> Int32 {
  self.vector.dimension()
}

// ===========================================================================
// 嵌入器一：k-mer 频率向量
// ===========================================================================

///|
/// k-mer 频率嵌入——教学级对照官方神经嵌入器：
/// 字母表大小 |Σ| 下 k-mer 总数 |Σ|^k 维，每个 k-mer 索引按字母序
/// 多位编码（b_0·|Σ|^(k-1) + … + b_(k-1)），滑窗计数后归一为频率
/// （有效 k-mer 数 / 总数，含未知字符的 k-mer 整个跳过——官方惯例）。
/// 容错：空序列/非法 alphabet/k < 1/k > 5（维度上限 4^5=1024、20^3
/// 教学级防护）/零有效 k-mer → None。
pub fn skbio_embed_kmer(
  seq : String,
  k~ : Int32,
  alphabet~ : String,
) -> SkbioEmbedding? {
  if seq.length() == 0 {
    return None
  }
  let is_dna = alphabet == "dna"
  let is_protein = alphabet == "protein"
  if !is_dna && !is_protein {
    return None
  }
  if k < 1 || k > 5 {
    return None
  }
  if is_protein && k > 3 {
    // 20^3 = 8000 维教学级上限（更高 k 维度爆炸）
    return None
  }
  let letters = if is_dna {
    skbio_dna_alphabet()
  } else {
    skbio_protein_alphabet()
  }
  let size = letters.length()
  let mut total = 1
  for _p = 0; _p < k; _p = _p + 1 {
    total = total * size
  }
  let dim = total
  let counts : Array[Double] = Array::make(dim, 0.0)
  let mut valid = 0
  let mut i = 0
  while i + k <= seq.length() {
    let mut code = 0
    let mut ok = true
    for j = 0; j < k; j = j + 1 {
      let ch = seq.unsafe_get(i + j).to_int()
      match skbio_alphabet_index(letters, ch) {
        Some(idx) => code = code * size + idx
        None => {
          ok = false
          break
        }
      }
    }
    if ok {
      counts[code] = counts[code] + 1.0
      valid = valid + 1
    }
    i = i + 1
  }
  if valid == 0 {
    return None
  }
  let values : Array[Double] = []
  for c in counts {
    values.push(c / valid.to_double())
  }
  Some(SkbioEmbedding::{
    vector: { values, id: seq, kind: "kmer", },
    sequence: seq,
    alphabet: if is_dna {
      "dna"
    } else {
      "protein"
    },
  })
}

// ===========================================================================
// 嵌入器二：one-hot 扁平化
// ===========================================================================

///|
/// one-hot 嵌入——每个有效字符展开为字母表大小的 0/1 段后拼接：
/// 维度 = 有效字符数 × |Σ|（未知字符跳过 → 维度依赖有效字符数，
/// 教学级声明）。容错：空序列/非法 alphabet/零有效字符 → None。
pub fn skbio_embed_onehot(seq : String, alphabet~ : String) -> SkbioEmbedding? {
  if seq.length() == 0 {
    return None
  }
  let is_dna = alphabet == "dna"
  let is_protein = alphabet == "protein"
  if !is_dna && !is_protein {
    return None
  }
  let letters = if is_dna {
    skbio_dna_alphabet()
  } else {
    skbio_protein_alphabet()
  }
  let size = letters.length()
  let values : Array[Double] = []
  let mut valid = 0
  for i = 0; i < seq.length(); i = i + 1 {
    let ch = seq.unsafe_get(i).to_int()
    match skbio_alphabet_index(letters, ch) {
      Some(idx) => {
        for s = 0; s < size; s = s + 1 {
          values.push(if s == idx { 1.0 } else { 0.0 })
        }
        valid = valid + 1
      }
      None => continue
    }
  }
  if valid == 0 {
    return None
  }
  Some(SkbioEmbedding::{
    vector: { values, id: seq, kind: "onehot", },
    sequence: seq,
    alphabet: if is_dna {
      "dna"
    } else {
      "protein"
    },
  })
}

// ===========================================================================
// 嵌入器三：蛋白物理化学属性向量
// ===========================================================================

///|
/// 蛋白物理化学属性嵌入——每有效氨基酸映射 5 维属性
/// （hydropathy/charge/polarity/volume/aromaticity）后按序列均值池化
/// （官方"每序列一个向量"语义对照）。容错：空序列/含非氨基酸 →
/// 无有效字符 → None；纯 DNA 序列也能过校验但无 AA 属性时返回 None。
pub fn skbio_embed_protein_property(seq : String) -> SkbioEmbedding? {
  if seq.length() == 0 {
    return None
  }
  let letters = skbio_protein_alphabet()
  let table = skbio_aa_property_table()
  let n_props = 5
  let sums : Array[Double] = Array::make(n_props, 0.0)
  let mut valid = 0
  for i = 0; i < seq.length(); i = i + 1 {
    let ch = seq.unsafe_get(i).to_int()
    match skbio_alphabet_index(letters, ch) {
      Some(row) => {
        for p = 0; p < n_props; p = p + 1 {
          sums[p] = sums[p] + table[row][p]
        }
        valid = valid + 1
      }
      None => continue
    }
  }
  if valid == 0 {
    return None
  }
  let values : Array[Double] = []
  for p = 0; p < n_props; p = p + 1 {
    values.push(sums[p] / valid.to_double())
  }
  Some(SkbioEmbedding::{
    vector: { values, id: seq, kind: "property", },
    sequence: seq,
    alphabet: "protein",
  })
}

// ===========================================================================
// 批量辅助
// ===========================================================================

///|
/// 批量提取嵌入 id（官方 ids 惯例——嵌入集合的键视图）。
pub fn skbio_embedding_ids(embeddings : Array[SkbioEmbedding]) -> Array[String] {
  let out : Array[String] = []
  for e in embeddings {
    out.push(e.id())
  }
  out
}
