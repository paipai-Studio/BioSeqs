///|
/// RDKit rdMolStandardize 对照测试 — 手算锚点固化
/// （甘氨酸 [NH3+]CC(=O)[O-] 配对中和 → N/O 均 0；乙酸根 CC(=O)[O-] 酸化
/// → O 0；季铵 [N+](C)(C)(C)C 4 邻居保留；硝基 CN(=O)=O → [N+](=O)[O-]
/// N=+1/O=−1/键级 {2,1}；tiebreak CN(26.04) vs FCl(54.45) → 选 FCl。
/// parse_smiles 为简化解析器：点号分段与方括号电荷不支持（探针实证
/// "CCO.Cl" → 4 原子单分子、[O-] charge 0）——电荷场景测试统一用
/// rdkit_mol_from_atoms 显式构造器）

///|
test "test_rdkit_mol_fragments" {
  // 构造 CCO··Cl（Cl 独立分量）：2 片段 [3, 1]，CCO 片段 2 键
  let mol = @src.rdkit_mol_from_atoms(
    symbols=["C", "C", "O", "Cl"],
    charges=[0, 0, 0, 0],
    aromatics=[false, false, false, false],
    bonds=[(0, 1, 1), (1, 2, 1)],
  )
  let frags = @src.rdkit_mol_fragments(mol)
  assert_eq(frags.length(), 2)
  let ns : Array[Int32] = []
  for f in frags {
    ns.push(f.num_atoms())
  }
  let sorted = if ns[0] <= ns[1] { ns } else { [ns[1], ns[0]] }
  assert_eq(sorted[0], 1)
  assert_eq(sorted[1], 3)
  // 单分量分子 → 1 片段、键保持
  let single = @src.rdkit_mol_fragments(
    @src.rdkit_mol_from_atoms(
      symbols=["C", "C", "O"],
      charges=[0, 0, 0],
      aromatics=[false, false, false],
      bonds=[(0, 1, 1), (1, 2, 1)],
    ),
  )
  assert_eq(single.length(), 1)
  assert_eq(single[0].num_atoms(), 3)
  assert_eq(single[0].num_bonds(), 2)
}

///|
test "test_rdkit_largest_fragment" {
  // tiebreak 质量：CN(26.04) vs FCl(54.45) 同 2 原子 → 选 FCl
  let b = @src.rdkit_largest_fragment(
    @src.rdkit_mol_from_atoms(
      symbols=["C", "N", "F", "Cl"],
      charges=[0, 0, 0, 0],
      aromatics=[false, false, false, false],
      bonds=[(0, 1, 1), (2, 3, 1)],
    ),
  ).unwrap()
  assert_eq(b.num_atoms(), 2)
  let syms = b.atom_symbols()
  assert_eq(syms[0], "F")
  assert_eq(syms[1], "Cl")
  // 原子数优先：CCO 片段(3 原子) vs Cl(1 原子) → 选 CCO
  let a = @src.rdkit_largest_fragment(
    @src.rdkit_mol_from_atoms(
      symbols=["C", "C", "O", "Cl"],
      charges=[0, 0, 0, 0],
      aromatics=[false, false, false, false],
      bonds=[(0, 1, 1), (1, 2, 1)],
    ),
  ).unwrap()
  assert_eq(a.num_atoms(), 3)
}

///|
test "test_rdkit_mol_net_charge" {
  // 乙酸根构造（[O-] → O charge −1）→ −1
  assert_eq(
    @src.rdkit_mol_net_charge(
      @src.rdkit_mol_from_atoms(
        symbols=["C", "C", "O", "O"],
        charges=[0, 0, 0, -1],
        aromatics=[false, false, false, false],
        bonds=[(0, 1, 1), (1, 2, 2), (1, 3, 1)],
      ),
    ),
    -1,
  )
  // 铵盐 [NH4+].[Cl-] 构造（N +1、Cl −1）→ 0
  assert_eq(
    @src.rdkit_mol_net_charge(
      @src.rdkit_mol_from_atoms(
        symbols=["N", "Cl"],
        charges=[1, -1],
        aromatics=[false, false],
        bonds=[],
      ),
    ),
    0,
  )
  // 中性分子 → 0
  assert_eq(
    @src.rdkit_mol_net_charge(
      @src.rdkit_mol_from_atoms(
        symbols=["C", "C", "O"],
        charges=[0, 0, 0],
        aromatics=[false, false, false],
        bonds=[(0, 1, 1), (1, 2, 1)],
      ),
    ),
    0,
  )
}

///|
test "test_rdkit_mol_reionize" {
  // 甘氨酸两性离子构造 [N+1]CC(=O)[O-1]：正电 N 与负电 O 配对中和
  // → N 0、无负电 O、净 0
  let gly = @src.rdkit_mol_from_atoms(
    symbols=["N", "C", "C", "O", "O"],
    charges=[1, 0, 0, 0, -1],
    aromatics=[false, false, false, false, false],
    bonds=[(0, 1, 1), (1, 2, 1), (2, 3, 2), (2, 4, 1)],
  )
  let out = @src.rdkit_mol_reionize(gly)
  let mut n_charge = 99
  let mut o_neg = 0
  for a in out.atoms {
    if a.symbol == "N" {
      n_charge = a.charge
    }
    if a.charge < 0 {
      o_neg = o_neg + 1
    }
  }
  assert_eq(n_charge, 0)
  assert_eq(o_neg, 0)
  assert_eq(@src.rdkit_mol_net_charge(out), 0)
  // 硝基形态保护：[N+](=O)[O-] 构造不被 reionize 中和
  let nitro = @src.rdkit_mol_from_atoms(
    symbols=["C", "N", "O", "O"],
    charges=[0, 1, 0, -1],
    aromatics=[false, false, false, false],
    bonds=[(0, 1, 1), (1, 2, 2), (1, 3, 1)],
  )
  let kept = @src.rdkit_mol_reionize(nitro)
  let mut kept_n = 99
  let mut kept_o_neg = 0
  for a in kept.atoms {
    if a.symbol == "N" {
      kept_n = a.charge
    }
    if a.charge < 0 {
      kept_o_neg = kept_o_neg + 1
    }
  }
  assert_eq(kept_n, 1)
  assert_eq(kept_o_neg, 1)
}

///|
test "test_rdkit_mol_uncharger" {
  // 乙酸根构造酸化：O⁻ → 0、净 0
  let ac = @src.rdkit_mol_uncharger(
    @src.rdkit_mol_from_atoms(
      symbols=["C", "C", "O", "O"],
      charges=[0, 0, 0, -1],
      aromatics=[false, false, false, false],
      bonds=[(0, 1, 1), (1, 2, 2), (1, 3, 1)],
    ),
  )
  assert_eq(@src.rdkit_mol_net_charge(ac), 0)
  for a in ac.atoms {
    if a.symbol == "O" {
      assert_eq(a.charge, 0)
    }
  }
  // 季铵保留：[N+](C)(C)(C)C 4 邻居 → N charge +1 保留
  let quat = @src.rdkit_mol_uncharger(
    @src.rdkit_mol_from_atoms(
      symbols=["N", "C", "C", "C", "C"],
      charges=[1, 0, 0, 0, 0],
      aromatics=[false, false, false, false, false],
      bonds=[(0, 1, 1), (0, 2, 1), (0, 3, 1), (0, 4, 1)],
    ),
  )
  let mut q_n = 99
  for a in quat.atoms {
    if a.symbol == "N" {
      q_n = a.charge
    }
  }
  assert_eq(q_n, 1)
  // 质子化胺去质子：[NH3+]CC 1 邻居 → N 0
  let amine = @src.rdkit_mol_uncharger(
    @src.rdkit_mol_from_atoms(
      symbols=["N", "C", "C"],
      charges=[1, 0, 0],
      aromatics=[false, false, false],
      bonds=[(0, 1, 1)],
    ),
  )
  for a in amine.atoms {
    if a.symbol == "N" {
      assert_eq(a.charge, 0)
    }
  }
  // 硝基形态保护：[N+](=O)[O-] 双电荷保留（持久电荷不中和）
  let nitro = @src.rdkit_mol_uncharger(
    @src.rdkit_mol_from_atoms(
      symbols=["C", "N", "O", "O"],
      charges=[0, 1, 0, -1],
      aromatics=[false, false, false, false],
      bonds=[(0, 1, 1), (1, 2, 2), (1, 3, 1)],
    ),
  )
  let mut nit_n = 99
  let mut nit_o_neg = 0
  for a in nitro.atoms {
    if a.symbol == "N" {
      nit_n = a.charge
    }
    if a.charge < 0 {
      nit_o_neg = nit_o_neg + 1
    }
  }
  assert_eq(nit_n, 1)
  assert_eq(nit_o_neg, 1)
}

///|
test "test_rdkit_normalize_nitro" {
  // 手算锚点：CN(=O)=O 中性硝基（N 双键两 O，parse_smiles 裸键级支持）→
  // [N+](=O)[O-]：N=+1、恰一 O=−1、N-O 键级一 2 一 1、净 0
  let out = @src.rdkit_normalize_nitro(@src.parse_smiles("CN(=O)=O"))
  let mut n_charge = 99
  let mut n_neg_o = 0
  for a in out.atoms {
    if a.symbol == "N" {
      n_charge = a.charge
    }
    if a.charge < 0 {
      n_neg_o = n_neg_o + 1
    }
  }
  assert_eq(n_charge, 1)
  assert_eq(n_neg_o, 1)
  assert_eq(@src.rdkit_mol_net_charge(out), 0)
  // N-O 键级集合 {2, 1}
  let orders : Array[Int32] = []
  for b in out.bonds {
    let from_sym = out.atoms[b.from].symbol
    let to_sym = out.atoms[b.to].symbol
    if (from_sym == "N" && to_sym == "O") || (from_sym == "O" && to_sym == "N") {
      orders.push(b.order)
    }
  }
  assert_eq(orders.length(), 2)
  let has2 = orders[0] == 2 || orders[1] == 2
  let has1 = orders[0] == 1 || orders[1] == 1
  assert_true(has2)
  assert_true(has1)
  // 非硝基分子原样（无中性 N 双键两 O 模式）
  let plain = @src.rdkit_normalize_nitro(@src.parse_smiles("CCO"))
  assert_eq(@src.rdkit_mol_net_charge(plain), 0)
}

///|
test "test_rdkit_mol_standardize_cleanup" {
  // 全链：中性硝基构造（N 双键两 O）→ fragment parent（单分量）→
  // normalize → [N+](=O)[O-] → reionize/uncharger 持久电荷保护 → 净 0
  let nitro = @src.rdkit_mol_standardize_cleanup(
    @src.rdkit_mol_from_atoms(
      symbols=["C", "N", "O", "O"],
      charges=[0, 0, 0, 0],
      aromatics=[false, false, false, false],
      bonds=[(0, 1, 1), (1, 2, 2), (1, 3, 2)],
    ),
  )
  let mut n_charge = 99
  let mut o_neg = 0
  for a in nitro.atoms {
    if a.symbol == "N" {
      n_charge = a.charge
    }
    if a.charge < 0 {
      o_neg = o_neg + 1
    }
  }
  assert_eq(n_charge, 1)
  assert_eq(o_neg, 1)
  assert_eq(@src.rdkit_mol_net_charge(nitro), 0)
  // 乙酸根 + 独立 Cl 干扰片段 → 选乙酸根（4 原子）+ 酸化 → 净 0
  let ac = @src.rdkit_mol_standardize_cleanup(
    @src.rdkit_mol_from_atoms(
      symbols=["C", "C", "O", "O", "Cl"],
      charges=[0, 0, 0, -1, 0],
      aromatics=[false, false, false, false, false],
      bonds=[(0, 1, 1), (1, 2, 2), (1, 3, 1)],
    ),
  )
  assert_eq(@src.rdkit_mol_net_charge(ac), 0)
  // 甘氨酸两性离子 → 中性
  let gly = @src.rdkit_mol_standardize_cleanup(
    @src.rdkit_mol_from_atoms(
      symbols=["N", "C", "C", "O", "O"],
      charges=[1, 0, 0, 0, -1],
      aromatics=[false, false, false, false, false],
      bonds=[(0, 1, 1), (1, 2, 1), (2, 3, 2), (2, 4, 1)],
    ),
  )
  assert_eq(@src.rdkit_mol_net_charge(gly), 0)
}

///|
test "test_rdkit_deprotect_smiles" {
  // Boc 脱除：NC(=O)OC(C)(C)C → N
  assert_eq(@src.rdkit_deprotect_smiles("NC(=O)OC(C)(C)C"), "N")
  // Trt 脱除：NC(c1ccccc1)(c1ccccc1)c1ccccc1 → N
  assert_eq(@src.rdkit_deprotect_smiles("NC(c1ccccc1)(c1ccccc1)c1ccccc1"), "N")
  // 多命中全删：双 Boc → "N."
  assert_eq(@src.rdkit_deprotect_smiles("NC(=O)OC(C)(C)C.C(=O)OC(C)(C)C"), "N.")
  // 无规则命中 → 原样返回（幂等）
  assert_eq(@src.rdkit_deprotect_smiles("CCO"), "CCO")
}
