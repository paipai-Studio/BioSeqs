///|
/// OpenMM openmm.unit 对照测试 — 常数/量纲手算锚点固化
/// （1 nm = 10 Å、1 kcal/mol = 4.184 kJ/mol、1 atm = 1.01325 bar、
/// 1 bar = 1e5 Pa、k_B·4184 = R、(1 nm)³ = 1000 Å³、1 nm + 5 Å = 1.5 nm）

///|
test "test_omm_unit_compatible" {
  let nm = @src.omm_unit_nanometer()
  let ang = @src.omm_unit_angstrom()
  let kj = @src.omm_unit_kilojoule_per_mole()
  // 同量纲兼容（scale 可不同）
  assert_true(nm.compatible(nm))
  assert_true(nm.compatible(ang))
  // 跨量纲不兼容
  assert_true(!nm.compatible(kj))
  // 无量纲
  assert_true(@src.omm_unit_dimensionless().dimensionless())
  assert_true(!nm.dimensionless())
  // same：同量纲同 scale
  assert_true(nm.same(@src.omm_unit_nanometer()))
  assert_true(!nm.same(ang))
}

///|
test "test_omm_unit_convert_length_energy" {
  // 长度：1 nm = 10 Å、10 Å = 1 nm
  let q = @src.omm_quantity_new(1.0, @src.omm_unit_nanometer()).unwrap()
  let to_ang = q.value_in(@src.omm_unit_angstrom()).unwrap()
  let d1 = if to_ang > 10.0 { to_ang - 10.0 } else { 10.0 - to_ang }
  assert_true(d1 < 0.000001)
  let back = q
    .convert_to(@src.omm_unit_angstrom())
    .unwrap()
    .convert_to(@src.omm_unit_nanometer())
    .unwrap()
  let d2 = if back.value > 1.0 { back.value - 1.0 } else { 1.0 - back.value }
  assert_true(d2 < 0.000001)
  // 能量：1 kcal/mol = 4.184 kJ/mol
  let e = @src.omm_quantity_new(1.0, @src.omm_unit_kilocalorie_per_mole()).unwrap()
  let kj = e.value_in(@src.omm_unit_kilojoule_per_mole()).unwrap()
  let d3 = if kj > 4.184 { kj - 4.184 } else { 4.184 - kj }
  assert_true(d3 < 0.000001)
  // 量纲不匹配转换 → None
  assert_true(q.value_in(@src.omm_unit_kilojoule_per_mole()) is None)
}

///|
test "test_omm_unit_convert_pressure" {
  // 1 atm = 1.01325 bar
  let atm = @src.omm_quantity_new(1.0, @src.omm_unit_atmosphere()).unwrap()
  let bar = atm.value_in(@src.omm_unit_bar()).unwrap()
  let d1 = if bar > 1.01325 { bar - 1.01325 } else { 1.01325 - bar }
  assert_true(d1 < 0.000001)
  // 1 bar = 1e5 Pa
  let one_bar = @src.omm_quantity_new(1.0, @src.omm_unit_bar()).unwrap()
  let pa = one_bar.value_in(@src.omm_unit_pascal()).unwrap()
  let d2 = if pa > 100000.0 { pa - 100000.0 } else { 100000.0 - pa }
  assert_true(d2 < 0.000001)
  // atm → Pa = 101325
  let pa2 = atm.value_in(@src.omm_unit_pascal()).unwrap()
  let d3 = if pa2 > 101325.0 { pa2 - 101325.0 } else { 101325.0 - pa2 }
  assert_true(d3 < 0.000001)
}

///|
test "test_omm_quantity_mul" {
  // 2 nm × 3 nm = 6 nm²（L² 量纲）
  let a = @src.omm_quantity_new(2.0, @src.omm_unit_nanometer()).unwrap()
  let b = @src.omm_quantity_new(3.0, @src.omm_unit_nanometer()).unwrap()
  let area = a.mul(b).unwrap()
  let d = if area.value > 6.0 { area.value - 6.0 } else { 6.0 - area.value }
  assert_true(d < 0.000001)
  assert_eq(area.unit.dims[0], 2)
  // 能量 × 长度组合量纲（力 [−1,1,−2,0,0] 等价验证：kE/length）
  let e = @src.omm_quantity_new(1.0, @src.omm_unit_kilojoule_per_mole()).unwrap()
  let over_len = e.div(
    @src.omm_quantity_new(2.0, @src.omm_unit_nanometer()).unwrap(),
  )
  let f = over_len.unwrap()
  // 1 kJ/mol ÷ 2 nm = 0.5 kJ/(mol·nm)——能量梯度量纲 [1,1,−2,0,−1]
  // （手算修正：力 F=E/d 为 L¹M¹T⁻²——初版误写 dims[0]=−1）
  assert_eq(f.unit.dims[0], 1)
  assert_eq(f.unit.dims[1], 1)
  assert_eq(f.unit.dims[2], -2)
  let dv = if f.value > 0.5 { f.value - 0.5 } else { 0.5 - f.value }
  assert_true(dv < 0.000001)
}

///|
test "test_omm_quantity_div_zero" {
  let a = @src.omm_quantity_new(5.0, @src.omm_unit_kilojoule_per_mole()).unwrap()
  let zero = @src.omm_quantity_new(0.0, @src.omm_unit_kelvin()).unwrap()
  // 除零 → None
  assert_true(a.div(zero) is None)
}

///|
test "test_omm_quantity_pow" {
  // (2 nm)³ = 8 nm³（L³）
  let a = @src.omm_quantity_new(2.0, @src.omm_unit_nanometer()).unwrap()
  let cubed = a.pow(p=3).unwrap()
  let d = if cubed.value > 8.0 { cubed.value - 8.0 } else { 8.0 - cubed.value }
  assert_true(d < 0.000001)
  assert_eq(cubed.unit.dims[0], 3)
  // 体积单位换算：1 nm³ = 1000 Å³（Å scale 0.1³ = 0.001）
  let vol = @src.omm_quantity_new(
    1.0,
    @src.omm_unit_nanometer().pow(p=3).unwrap(),
  ).unwrap()
  let ang3 = vol.value_in(@src.omm_unit_angstrom().pow(p=3).unwrap()).unwrap()
  let d2 = if ang3 > 1000.0 { ang3 - 1000.0 } else { 1000.0 - ang3 }
  assert_true(d2 < 0.000001)
  // 0 的负幂 → None
  let zero = @src.omm_quantity_new(0.0, @src.omm_unit_nanometer()).unwrap()
  assert_true(zero.pow(p=-1) is None)
  // 负幂：2 nm⁻¹ 单位换算 scale 取倒数
  let inv = @src.omm_quantity_new(
    1.0,
    @src.omm_unit_nanometer().pow(p=-1).unwrap(),
  ).unwrap()
  let inv_ang = inv
    .value_in(@src.omm_unit_angstrom().pow(p=-1).unwrap())
    .unwrap()
  let d3 = if inv_ang > 0.1 { inv_ang - 0.1 } else { 0.1 - inv_ang }
  assert_true(d3 < 0.000001)
}

///|
test "test_omm_quantity_add_sub" {
  // 1 nm + 5 Å = 1.5 nm（b 转换到 a 单位后相加）
  let a = @src.omm_quantity_new(1.0, @src.omm_unit_nanometer()).unwrap()
  let b = @src.omm_quantity_new(5.0, @src.omm_unit_angstrom()).unwrap()
  let sum = a.add(b).unwrap()
  let d1 = if sum.value > 1.5 { sum.value - 1.5 } else { 1.5 - sum.value }
  assert_true(d1 < 0.000001)
  // 3 nm − 20 Å = 1 nm
  let c = @src.omm_quantity_new(3.0, @src.omm_unit_nanometer()).unwrap()
  let d20 = @src.omm_quantity_new(20.0, @src.omm_unit_angstrom()).unwrap()
  let diff = c.sub(d20).unwrap()
  let d2 = if diff.value > 1.0 { diff.value - 1.0 } else { 1.0 - diff.value }
  assert_true(d2 < 0.000001)
  // 跨量纲加减 → None
  let e = @src.omm_quantity_new(1.0, @src.omm_unit_kilojoule_per_mole()).unwrap()
  assert_true(a.add(e) is None)
}

///|
test "test_omm_quantity_new_validation" {
  // NaN/Inf 值拒绝
  assert_true(
    @src.omm_quantity_new(0.0 / 0.0, @src.omm_unit_nanometer()) is None,
  )
  assert_true(
    @src.omm_quantity_new(1.0 / 0.0, @src.omm_unit_nanometer()) is None,
  )
  // 正常构造 + 有限校验传递
  let q = @src.omm_quantity_new(3.14, @src.omm_unit_kelvin()).unwrap()
  assert_eq(q.value, 3.14)
}

///|
test "test_omm_constants" {
  // k_B = 0.0019872041 kcal/(mol·K) → 转 kJ/(mol·K) = ×4.184 ≈ 0.008314462
  // （量纲 [2,1,−2,−1,−1]——初版误用 kJ/mol 预设单位 compatible false）
  let kb = @src.omm_unit_boltzmann_constant()
  let kb_kj = kb.value_in(@src.omm_unit_kilojoule_per_mole_kelvin()).unwrap()
  let d1 = if kb_kj > 0.008314462 {
    kb_kj - 0.008314462
  } else {
    0.008314462 - kb_kj
  }
  assert_true(d1 < 0.00000001)
  // R = 0.008314462618 kJ/(mol·K)（直接值）
  let r = @src.omm_unit_gas_constant()
  let dr = if r.value > 0.008314462618 {
    r.value - 0.008314462618
  } else {
    0.008314462618 - r.value
  }
  assert_true(dr < 0.0000000001)
  // R / k_B ≈ 1.000000（同域常数自洽——k_B 转换后与 R 同单位相除；
  // 初版 170 行漏改为 kJ/mol 无 /K 量纲 compatible false unwrap abort）
  let kb_kj_q = kb
    .convert_to(@src.omm_unit_kilojoule_per_mole_kelvin())
    .unwrap()
  let ratio = r.div(kb_kj_q).unwrap()
  assert_true(ratio.unit.dimensionless())
  let d2 = if ratio.value > 1.0 { ratio.value - 1.0 } else { 1.0 - ratio.value }
  assert_true(d2 < 0.000001)
  // N_A = 6.02214076e23 /mol（amount 维；大 Double 字面量精确比较存在
  // ULP 风险——探针实证后改相对容差断言）
  let na = @src.omm_unit_avogadro()
  assert_eq(na.unit.dims[4], -1)
  let na_ref = 602214076000000000000000.0
  let na_ratio = na.value / na_ref
  let na_err = if na_ratio > 1.0 { na_ratio - 1.0 } else { 1.0 - na_ratio }
  assert_true(na_err < 0.000000001)
}

///|
test "test_omm_unit_time_scale" {
  // 时间域：1000 fs = 1 ns（fs scale 0.001 vs ns 域经 ps 1.0——fs→ps→ns 链）
  let q = @src.omm_quantity_new(1000.0, @src.omm_unit_femtosecond()).unwrap()
  let ns = q.value_in(@src.omm_unit_picosecond()).unwrap()
  let d = if ns > 1.0 { ns - 1.0 } else { 1.0 - ns }
  assert_true(d < 0.000001)
  // 温度域：300 K 原样（域内唯一单位）
  let t = @src.omm_quantity_new(300.0, @src.omm_unit_kelvin()).unwrap()
  let t2 = t.value_in(@src.omm_unit_kelvin()).unwrap()
  assert_eq(t2, 300.0)
}
