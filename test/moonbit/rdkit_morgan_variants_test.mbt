///|
/// Tests for Morgan fingerprint variants (第 27 项，use_chirality~ /
/// use_features~ 参数化——FCFP/Chiral Morgan 对照).

// --- 变体差异 -------------------------------------------------------------------

///|
test "morgan_chiral_variant" {
  // 2-丁醇 CCC(C)O：C1 deg=3 拓扑立体候选 → chirality 版不变量追加 |chiral
  let mol = @src.parse_smiles("CCC(C)O")
  let plain = @src.morgan_fingerprint(mol, 1)
  let chiral = @src.morgan_fingerprint(mol, 1, use_chirality=true)
  // 变体改变指纹
  assert_true(plain != chiral)
  // 确定性：同分子同参数两次调用一致
  let chiral2 = @src.morgan_fingerprint(mol, 1, use_chirality=true)
  assert_true(chiral == chiral2)
  // 长度结构一致：(radius+1)×atoms = 2×5 = 10
  assert_eq(chiral.length(), plain.length())
}

///|
test "morgan_feature_variant" {
  // 乙醇 CCO：O 原子 HBD+HBA、C 原子 Hydrophobic → feature 版初始不变量
  // 标签替换元素符号 → 指纹改变
  let mol = @src.parse_smiles("CCO")
  let plain = @src.morgan_fingerprint(mol, 1)
  let feat = @src.morgan_fingerprint(mol, 1, use_features=true)
  assert_true(plain != feat)
  // 确定性
  let feat2 = @src.morgan_fingerprint(mol, 1, use_features=true)
  assert_true(feat == feat2)
  // 特征区分度：乙醇（O: HBD+HBA）与乙烷 CC（全 Hydrophobic）features 版
  // 指纹不同（O 原子标签不同）
  let ethane_feat = @src.morgan_fingerprint(
    @src.parse_smiles("CC"),
    1,
    use_features=true,
  )
  assert_true(feat != ethane_feat)
}

// --- 参数组合与零破坏 --------------------------------------------------------------

///|
test "morgan_variants_combined" {
  // 2-丁醇含立体候选（deg=3 的 C）——四变体两两可区分
  let mol = @src.parse_smiles("CCC(C)O")
  let plain = @src.morgan_fingerprint(mol, 1)
  let chiral = @src.morgan_fingerprint(mol, 1, use_chirality=true)
  let feat = @src.morgan_fingerprint(mol, 1, use_features=true)
  let both = @src.morgan_fingerprint(
    mol,
    1,
    use_chirality=true,
    use_features=true,
  )
  assert_true(both != plain)
  assert_true(both != chiral)
  assert_true(both != feat)
}

///|
test "morgan_default_zero_break" {
  // 默认参数（无变体）与显式 false 逐位一致——既有行为零破坏
  let mol = @src.parse_smiles("c1ccccc1")
  let a = @src.morgan_fingerprint(mol, 2)
  let b = @src.morgan_fingerprint(
    mol,
    2,
    use_chirality=false,
    use_features=false,
  )
  assert_true(a == b)
  // 结构性长度：(radius+1)×atoms = 3×6 = 18
  assert_eq(a.length(), 18)
  // 对称分子：苯 6 原子等环境 → 初始 hash 全相同
  let first = a[0]
  for i = 0; i < 6; i = i + 1 {
    assert_eq(a[i], first)
  }
}
