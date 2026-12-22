///|
/// Tests for rdkit_vsa: VSA descriptor family (第 26 项，PEOE_VSA/SMR_VSA/
/// SlogP_VSA 对照) — bins helper 手算锚点 / 维数 / 总和守恒 / 指纹拼接。

// --- bins/accumulate helper 手算锚点 --------------------------------------------

///|
test "rdkit_vsa_assign_bins_anchor" {
  // edges [-0.3, 0.0, 0.3]: v<-0.3→0; -0.3≤v<0→1; 0≤v<0.3→2; v≥0.3→3
  let bins = @src.rdkit_vsa_assign_bins([-0.4, 0.0, 0.4, -0.3], [-0.3, 0.0, 0.3])
  assert_eq(bins[0], 0)
  assert_eq(bins[1], 2)
  assert_eq(bins[2], 3)
  assert_eq(bins[3], 1)
}

///|
test "rdkit_vsa_accumulate_anchor" {
  // 一 bin 一值
  let out = @src.rdkit_vsa_accumulate([1.0, 2.0, 3.0], [0, 1, 2], 3)
  assert_true(@moonbit.assert_num_close(out[0], 1.0, 1.0e-12))
  assert_true(@moonbit.assert_num_close(out[1], 2.0, 1.0e-12))
  assert_true(@moonbit.assert_num_close(out[2], 3.0, 1.0e-12))
  // 同 bin 合并
  let merged = @src.rdkit_vsa_accumulate([1.0, 2.0], [1, 1], 3)
  assert_true(@moonbit.assert_num_close(merged[0], 0.0, 1.0e-12))
  assert_true(@moonbit.assert_num_close(merged[1], 3.0, 1.0e-12))
  // 越界 bin 被丢弃（教学级 guard）
  let guarded = @src.rdkit_vsa_accumulate([5.0], [7], 3)
  assert_true(
    @moonbit.assert_num_close(
      guarded[0] + guarded[1] + guarded[2],
      0.0,
      1.0e-12,
    ),
  )
}

// --- 维数与守恒 ------------------------------------------------------------------

///|
test "rdkit_vsa_dims" {
  // 乙醇 CCO: PEOE 10 / SMR 10 / SlogP 12 / 指纹 32
  let mol = @src.parse_smiles("CCO")
  assert_eq(@src.rdkit_peoe_vsa(mol).length(), 10)
  assert_eq(@src.rdkit_smr_vsa(mol).length(), 10)
  assert_eq(@src.rdkit_slogp_vsa(mol).length(), 12)
  assert_eq(@src.rdkit_vsa_fingerprint(mol).length(), 32)
}

///|
test "rdkit_vsa_sum_conservation" {
  // VSA bins 总和守恒 = Σ clamped 每原子 ASA（bins 全覆盖 (-∞,+∞)，
  // 原子级 clamp ≥0——物理表面积非负，见 rdkit_vsa_atom_asa doc）
  let mol = @src.parse_smiles("CCO")
  let asa_raw = @src.mol_atom_labute_asa(mol)
  let asa : Array[Double] = []
  for v in asa_raw {
    asa.push(if v < 0.0 { 0.0 } else { v })
  }
  let mut asa_sum = 0.0
  for v in asa {
    asa_sum = asa_sum + v
  }
  for fp in [@src.rdkit_peoe_vsa(mol), @src.rdkit_slogp_vsa(mol)] {
    let mut s = 0.0
    for v in fp {
      s = s + v
    }
    assert_true(@moonbit.assert_num_close(s, asa_sum, 1.0e-9))
  }
  // SMR bins 用 mr 分箱——总和仍为 Σ clamped asa
  let smr = @src.rdkit_smr_vsa(mol)
  let mut s2 = 0.0
  for v in smr {
    s2 = s2 + v
  }
  assert_true(@moonbit.assert_num_close(s2, asa_sum, 1.0e-9))
}

///|
test "rdkit_vsa_atom_totals" {
  // 每原子贡献与总值守恒（注意教学级 labute 近似对乙醇产生负原子贡献，
  // 分子级 clamp 后总值为 0——Σ atom == clamp(Σ atom) == 0）
  let mol = @src.parse_smiles("CCO")
  let atoms = @src.mol_atom_labute_asa(mol)
  let mut s = 0.0
  for v in atoms {
    s = s + v
  }
  let clamped = if s < 0.0 { 0.0 } else { s }
  assert_true(
    @moonbit.assert_num_close(clamped, @src.mol_labute_asa(mol), 1.0e-9),
  )
  // CCO 无双/三键 → Σ atom logP == mol_logp（键修正 0）
  let logps = @src.mol_atom_logp_contribs(mol)
  let mut sl = 0.0
  for v in logps {
    sl = sl + v
  }
  assert_true(@moonbit.assert_num_close(sl, @src.mol_logp(mol), 1.0e-12))
  // CCO 无双/三键 → Σ atom mr == rdkit_molar_refractivity
  let mrs = @src.mol_atom_mr_contribs(mol)
  let mut sm = 0.0
  for v in mrs {
    sm = sm + v
  }
  assert_true(
    @moonbit.assert_num_close(sm, @src.rdkit_molar_refractivity(mol), 1.0e-12),
  )
}

///|
test "rdkit_vsa_fingerprint_layout" {
  // 指纹拼接一致性: fp[0..10]=peoe, fp[10..20]=smr, fp[20..32]=slogp
  let mol = @src.parse_smiles("c1ccccc1")
  let fp = @src.rdkit_vsa_fingerprint(mol)
  let peoe = @src.rdkit_peoe_vsa(mol)
  let smr = @src.rdkit_smr_vsa(mol)
  let slogp = @src.rdkit_slogp_vsa(mol)
  for i = 0; i < 10; i = i + 1 {
    assert_true(@moonbit.assert_num_close(fp[i], peoe[i], 1.0e-12))
  }
  for i = 0; i < 10; i = i + 1 {
    assert_true(@moonbit.assert_num_close(fp[10 + i], smr[i], 1.0e-12))
  }
  for i = 0; i < 12; i = i + 1 {
    assert_true(@moonbit.assert_num_close(fp[20 + i], slogp[i], 1.0e-12))
  }
}

///|
test "rdkit_vsa_empty_mol" {
  // 空分子（解析失败回退）→ 全零数组不崩溃
  let mol = @src.parse_smiles("")
  let fp = @src.rdkit_vsa_fingerprint(mol)
  assert_eq(fp.length(), 32)
  for v in fp {
    assert_true(@moonbit.assert_num_close(v, 0.0, 1.0e-12))
  }
}
