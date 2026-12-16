///|
/// scikit-bio skbio.embedding 对照测试 — 手算锚点固化
/// （k-mer 多位编码 AT=0*4+3=3/TG=3*4+1=13/GC=1*4+2=6；onehot A→[1,0,0,0]/
/// C→[0,1,0,0]；property "AC" hydro mean=(1.8+2.5)/2=2.15、polarity mean=
/// (8.1+5.5)/2=6.8、volume mean=(27+58)/2=42.5；cosine 同向=1/正交=0、
/// euclidean([1,0],[0,1])=√2）

///|
test "test_skbio_vector_new_validation" {
  // NaN/Inf 值拒绝（对齐 skbio_distance_matrix_new 校验模式）
  assert_true(
    @src.skbio_vector_new([1.0, 0.0 / 0.0], id="x", kind="kmer") is None,
  )
  assert_true(
    @src.skbio_vector_new([1.0, 1.0 / 0.0], id="x", kind="kmer") is None,
  )
  // 空 id/kind 拒绝
  assert_true(@src.skbio_vector_new([1.0], id="", kind="kmer") is None)
  assert_true(@src.skbio_vector_new([1.0], id="x", kind="") is None)
  // 正常构造
  let v = @src.skbio_vector_new([1.0, 2.0, 3.0], id="seq1", kind="kmer").unwrap()
  assert_eq(v.dimension(), 3)
  assert_eq(v.get(0), Some(1.0))
  assert_eq(v.get(2), Some(3.0))
  assert_true(v.get(3) is None)
  assert_true(v.get(-1) is None)
  // 值副本与原向量独立（副本不影响原值）
  let copy = v.values_copy()
  copy[0] = 9.0
  assert_eq(v.get(0), Some(1.0))
}

///|
test "test_skbio_vector_distances" {
  let a = @src.skbio_vector_new([1.0, 0.0], id="a", kind="kmer").unwrap()
  let b = @src.skbio_vector_new([2.0, 0.0], id="b", kind="kmer").unwrap()
  let c = @src.skbio_vector_new([0.0, 1.0], id="c", kind="kmer").unwrap()
  // 余弦相似：同向=1、正交=0
  let cos_same = a.cosine_similarity(b).unwrap()
  let d_same = if cos_same > 1.0 { cos_same - 1.0 } else { 1.0 - cos_same }
  assert_true(d_same < 0.000001)
  let cos_ortho = a.cosine_similarity(c).unwrap()
  let d_ortho = if cos_ortho > 0.0 { cos_ortho } else { -cos_ortho }
  assert_true(d_ortho < 0.000001)
  // 欧氏距离：√([1,0] vs [2,0]) = 1、([1,0] vs [0,1]) = √2
  let e1 = a.euclidean_distance(b).unwrap()
  let d_e1 = if e1 > 1.0 { e1 - 1.0 } else { 1.0 - e1 }
  assert_true(d_e1 < 0.000001)
  let e2 = a.euclidean_distance(c).unwrap()
  let d_e2 = if e2 > 1.41421 { e2 - 1.41421 } else { 1.41421 - e2 }
  assert_true(d_e2 < 0.0001)
  // 零向量余弦 → None（方向未定义）
  let zero = @src.skbio_vector_new([0.0, 0.0], id="z", kind="kmer").unwrap()
  assert_true(a.cosine_similarity(zero) is None)
  // 维度不等 → None
  let d3 = @src.skbio_vector_new([1.0, 0.0, 0.0], id="d3", kind="kmer").unwrap()
  assert_true(a.cosine_similarity(d3) is None)
  assert_true(a.euclidean_distance(d3) is None)
}

///|
test "test_skbio_vector_is_zero" {
  let zero = @src.skbio_vector_new([0.0, 0.0, 0.0], id="z", kind="onehot").unwrap()
  assert_true(zero.is_zero())
  let nz = @src.skbio_vector_new([0.0, 1.0, 0.0], id="nz", kind="onehot").unwrap()
  assert_true(!nz.is_zero())
}

///|
test "test_skbio_embed_kmer_dna_k1" {
  // 手算锚点："AACG" k=1 → A=2/C=1/G=1/T=0 → 频率 [0.5, 0.25, 0.25, 0.0]
  let emb = @src.skbio_embed_kmer("AACG", k=1, alphabet="dna").unwrap()
  assert_eq(emb.dimension(), 4)
  assert_eq(emb.alphabet, "dna")
  assert_eq(emb.vector.kind, "kmer")
  let vals = emb.vector.values_copy()
  let d0 = if vals[0] > 0.5 { vals[0] - 0.5 } else { 0.5 - vals[0] }
  assert_true(d0 < 0.000001)
  let d1 = if vals[1] > 0.25 { vals[1] - 0.25 } else { 0.25 - vals[1] }
  assert_true(d1 < 0.000001)
  let d2 = if vals[2] > 0.25 { vals[2] - 0.25 } else { 0.25 - vals[2] }
  assert_true(d2 < 0.000001)
  assert_eq(vals[3], 0.0)
}

///|
test "test_skbio_embed_kmer_dna_k2" {
  // 手算锚点："ATGC" k=2 → 16 维；二元组 AT=3、GC=6、TG=13 各 1/3
  let emb = @src.skbio_embed_kmer("ATGC", k=2, alphabet="dna").unwrap()
  assert_eq(emb.dimension(), 16)
  let vals = emb.vector.values_copy()
  let one_third = 1.0 / 3.0
  let d3 = if vals[3] > one_third {
    vals[3] - one_third
  } else {
    one_third - vals[3]
  }
  assert_true(d3 < 0.000001)
  let d14 = if vals[14] > one_third {
    vals[14] - one_third
  } else {
    one_third - vals[14]
  }
  assert_true(d14 < 0.000001)
  // GC = G(2)*4 + C(1) = 9（初版误写 6——6 是 CG，多位编码手算修正）
  let d9 = if vals[9] > one_third {
    vals[9] - one_third
  } else {
    one_third - vals[9]
  }
  assert_true(d9 < 0.000001)
  // 无命中槽位为 0
  assert_eq(vals[0], 0.0)
  assert_eq(vals[6], 0.0)
  assert_eq(vals[15], 0.0)
}

///|
test "test_skbio_embed_kmer_protein" {
  // 蛋白 k=1 → 20 维；未知字符 X 跳过 → "ACX" → A/C 各 0.5
  let emb = @src.skbio_embed_kmer("ACX", k=1, alphabet="protein").unwrap()
  assert_eq(emb.dimension(), 20)
  let vals = emb.vector.values_copy()
  let d0 = if vals[0] > 0.5 { vals[0] - 0.5 } else { 0.5 - vals[0] }
  assert_true(d0 < 0.000001)
  let d1 = if vals[1] > 0.5 { vals[1] - 0.5 } else { 0.5 - vals[1] }
  assert_true(d1 < 0.000001)
  // DNA "AN" k=2：唯一二元组含 N → 零有效 → None
  assert_true(@src.skbio_embed_kmer("AN", k=2, alphabet="dna") is None)
}

///|
test "test_skbio_embed_onehot" {
  // 手算锚点："AC" DNA → A=[1,0,0,0] + C=[0,1,0,0] → 8 维
  let emb = @src.skbio_embed_onehot("AC", alphabet="dna").unwrap()
  assert_eq(emb.dimension(), 8)
  assert_eq(emb.vector.kind, "onehot")
  let vals = emb.vector.values_copy()
  assert_eq(vals[0], 1.0)
  assert_eq(vals[1], 0.0)
  assert_eq(vals[2], 0.0)
  assert_eq(vals[3], 0.0)
  assert_eq(vals[4], 0.0)
  assert_eq(vals[5], 1.0)
  assert_eq(vals[6], 0.0)
  assert_eq(vals[7], 0.0)
  // 未知字符跳过："AN" → 仅 A 有效 → 4 维
  let emb2 = @src.skbio_embed_onehot("AN", alphabet="dna").unwrap()
  assert_eq(emb2.dimension(), 4)
  assert_eq(emb2.vector.get(0), Some(1.0))
}

///|
test "test_skbio_embed_protein_property" {
  // 手算锚点："AC" → hydro (1.8+2.5)/2=2.15、charge 0、
  // polarity (8.1+5.5)/2=6.8、volume (27+58)/2=42.5、aromaticity 0
  let emb = @src.skbio_embed_protein_property("AC").unwrap()
  assert_eq(emb.dimension(), 5)
  assert_eq(emb.vector.kind, "property")
  assert_eq(emb.alphabet, "protein")
  let vals = emb.vector.values_copy()
  let d0 = if vals[0] > 2.15 { vals[0] - 2.15 } else { 2.15 - vals[0] }
  assert_true(d0 < 0.000001)
  assert_eq(vals[1], 0.0)
  let d2 = if vals[2] > 6.8 { vals[2] - 6.8 } else { 6.8 - vals[2] }
  assert_true(d2 < 0.000001)
  let d3 = if vals[3] > 42.5 { vals[3] - 42.5 } else { 42.5 - vals[3] }
  assert_true(d3 < 0.000001)
  assert_eq(vals[4], 0.0)
  // F/G 属性行独立校验（数据错位防线）：hydro F=2.8、G=-0.4
  let fg = @src.skbio_embed_protein_property("FG").unwrap()
  let fv = fg.vector.values_copy()
  let df = if fv[0] > 1.2 { fv[0] - 1.2 } else { 1.2 - fv[0] }
  assert_true(df < 0.000001)
}

///|
test "test_skbio_embed_validation" {
  // 空序列全拒绝
  assert_true(@src.skbio_embed_kmer("", k=1, alphabet="dna") is None)
  assert_true(@src.skbio_embed_onehot("", alphabet="dna") is None)
  assert_true(@src.skbio_embed_protein_property("") is None)
  // 非法 alphabet 拒绝
  assert_true(@src.skbio_embed_kmer("AC", k=1, alphabet="rna") is None)
  assert_true(@src.skbio_embed_onehot("AC", alphabet="mrna") is None)
  // k 边界：0 与超上限（DNA 5+）拒绝
  assert_true(@src.skbio_embed_kmer("AC", k=0, alphabet="dna") is None)
  assert_true(@src.skbio_embed_kmer("ACGT", k=6, alphabet="dna") is None)
  // 蛋白 k=4 超教学级上限（8000 维防护）拒绝
  assert_true(@src.skbio_embed_kmer("ACDE", k=4, alphabet="protein") is None)
  // 蛋白 property 对无有效 AA 序列（纯数字——注意 A/C/G/T 都是标准氨基酸
  // Ala/Cys/Gly/Thr，任何 DNA 序列都是有效蛋白子集，探针实证后改用数字串）
  assert_true(@src.skbio_embed_protein_property("123456") is None)
}

///|
test "test_skbio_embedding_ids" {
  let e1 = @src.skbio_embed_kmer("AACG", k=1, alphabet="dna").unwrap()
  let e2 = @src.skbio_embed_onehot("ATGC", alphabet="dna").unwrap()
  let ids = @src.skbio_embedding_ids([e1, e2])
  assert_eq(ids.length(), 2)
  assert_eq(ids[0], "AACG")
  assert_eq(ids[1], "ATGC")
  // id/sequence 透传
  assert_eq(e1.id(), "AACG")
  assert_eq(e1.sequence_copy(), "AACG")
}
