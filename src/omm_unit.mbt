///|
/// OpenMM openmm.unit 单位系统对照（第 48 项交付）——
/// openmm.unit 是官方强制类型层：所有 OpenMM API 的输入输出都是
/// Quantity（数值+单位），库内 OMM 10+ 模块此前全部裸 Double。
///
/// 教学级实现：
///   - OmmUnit = 5 维量纲向量 [L, M, T, Θ, N]（length/mass/time/
///     temperature/amount 指数）+ 相对域基准的尺度因子
///   - OmmQuantity = 数值 + OmmUnit；乘除/幂/加减/转换全部量纲感知
///   - 预设单位对齐 openmm.unit 命名（nanometer/angstrom/picosecond/
///     femtosecond/kelvin/dalton/kilojoule_per_mole/kilocalorie_per_mole/
///     bar/pascal/atmosphere）+ CODATA 常数（k_B/R/N_A）
///
/// 教学级诚实声明：
///   - 幂仅支持整数指数（官方支持分数幂）；温度域仅含开尔文（官方
///     celsius/fahrenheit 为偏移单位，不在比例转换教学级面）
///   - 转换常数教学级精度（CODATA 2018 有限位截断）

// ===========================================================================
// OmmUnit——量纲向量 + 尺度因子
// ===========================================================================

///|
/// 量纲维度索引：0=length(L)、1=mass(M)、2=time(T)、3=temperature(Θ)、
/// 4=amount(N)。
const OMM_UNIT_NDIMS : Int32 = 5

///|
pub(all) struct OmmUnit {
  /// 量纲指数向量（5 维，L/M/T/Θ/N）。
  dims : Array[Int32]
  /// 相对域基准单位的尺度因子（无量纲时为纯数 1）。
  scale : Double
}

///|
/// 单位相等判定（量纲逐元素相等且尺度因子一致）。
pub fn OmmUnit::same(self : OmmUnit, other : OmmUnit) -> Bool {
  if self.dims.length() != OMM_UNIT_NDIMS ||
    other.dims.length() != OMM_UNIT_NDIMS {
    return false
  }
  for i = 0; i < OMM_UNIT_NDIMS; i = i + 1 {
    if self.dims[i] != other.dims[i] {
      return false
    }
  }
  self.scale == other.scale
}

///|
/// 量纲兼容判定（维度指数相等——可转换/可加减的前提）。
pub fn OmmUnit::compatible(self : OmmUnit, other : OmmUnit) -> Bool {
  if self.dims.length() != OMM_UNIT_NDIMS ||
    other.dims.length() != OMM_UNIT_NDIMS {
    return false
  }
  for i = 0; i < OMM_UNIT_NDIMS; i = i + 1 {
    if self.dims[i] != other.dims[i] {
      return false
    }
  }
  true
}

///|
/// 无量纲判定（量纲指数全 0）。
pub fn OmmUnit::dimensionless(self : OmmUnit) -> Bool {
  for i = 0; i < self.dims.length(); i = i + 1 {
    if self.dims[i] != 0 {
      return false
    }
  }
  true
}

///|
/// 无量纲单位（scale 1）。
pub fn omm_unit_dimensionless() -> OmmUnit {
  OmmUnit::{ dims: Array::make(OMM_UNIT_NDIMS, 0), scale: 1.0, }
}

///|
/// 单位乘：量纲逐维相加、尺度因子相乘。
pub fn OmmUnit::mul(self : OmmUnit, other : OmmUnit) -> OmmUnit? {
  if self.dims.length() != OMM_UNIT_NDIMS ||
    other.dims.length() != OMM_UNIT_NDIMS {
    return None
  }
  let dims : Array[Int32] = []
  for i = 0; i < OMM_UNIT_NDIMS; i = i + 1 {
    dims.push(self.dims[i] + other.dims[i])
  }
  let scale = self.scale * other.scale
  if scale.is_nan() || scale.is_inf() {
    return None
  }
  Some(OmmUnit::{ dims, scale, })
}

///|
/// 单位除：量纲逐维相减、尺度因子相除。
pub fn OmmUnit::div(self : OmmUnit, other : OmmUnit) -> OmmUnit? {
  if self.dims.length() != OMM_UNIT_NDIMS ||
    other.dims.length() != OMM_UNIT_NDIMS {
    return None
  }
  let dims : Array[Int32] = []
  for i = 0; i < OMM_UNIT_NDIMS; i = i + 1 {
    dims.push(self.dims[i] - other.dims[i])
  }
  if other.scale == 0.0 {
    return None
  }
  let scale = self.scale / other.scale
  if scale.is_nan() || scale.is_inf() {
    return None
  }
  Some(OmmUnit::{ dims, scale, })
}

///|
/// 单位整数幂：量纲逐维乘 p、尺度因子取 p 次幂（负幂取倒数）。
pub fn OmmUnit::pow(self : OmmUnit, p~ : Int32) -> OmmUnit? {
  let dims : Array[Int32] = []
  for i = 0; i < self.dims.length(); i = i + 1 {
    dims.push(self.dims[i] * p)
  }
  let mut scale = 1.0
  let base = self.scale
  let n = if p < 0 { -p } else { p }
  for _k = 0; _k < n; _k = _k + 1 {
    scale = scale * base
  }
  if p < 0 {
    if scale == 0.0 {
      return None
    }
    scale = 1.0 / scale
  }
  if scale.is_nan() || scale.is_inf() {
    return None
  }
  Some(OmmUnit::{ dims, scale, })
}

// ===========================================================================
// 预设单位构造器（对齐 openmm.unit 命名）
// ===========================================================================

///|
/// 长度域基准：纳米。
pub fn omm_unit_nanometer() -> OmmUnit {
  OmmUnit::{ dims: [1, 0, 0, 0, 0], scale: 1.0, }
}

///|
/// 埃（1 Å = 0.1 nm）。
pub fn omm_unit_angstrom() -> OmmUnit {
  OmmUnit::{ dims: [1, 0, 0, 0, 0], scale: 0.1, }
}

///|
/// 皮米（1 pm = 0.001 nm）。
pub fn omm_unit_picometer() -> OmmUnit {
  OmmUnit::{ dims: [1, 0, 0, 0, 0], scale: 0.001, }
}

///|
/// 皮秒（时间域基准）。
pub fn omm_unit_picosecond() -> OmmUnit {
  OmmUnit::{ dims: [0, 0, 1, 0, 0], scale: 1.0, }
}

///|
/// 飞秒（1 fs = 0.001 ps）。
pub fn omm_unit_femtosecond() -> OmmUnit {
  OmmUnit::{ dims: [0, 0, 1, 0, 0], scale: 0.001, }
}

///|
/// 开尔文（温度域基准；celsius/fahrenheit 偏移单位不在教学级面）。
pub fn omm_unit_kelvin() -> OmmUnit {
  OmmUnit::{ dims: [0, 0, 0, 1, 0], scale: 1.0, }
}

///|
/// 道尔顿/amu（质量域基准）。
pub fn omm_unit_dalton() -> OmmUnit {
  OmmUnit::{ dims: [0, 1, 0, 0, 0], scale: 1.0, }
}

///|
/// 千焦/摩尔（能量域基准）。
pub fn omm_unit_kilojoule_per_mole() -> OmmUnit {
  OmmUnit::{ dims: [2, 1, -2, 0, -1], scale: 1.0, }
}

///|
/// 千卡/摩尔（1 kcal/mol = 4.184 kJ/mol）。
pub fn omm_unit_kilocalorie_per_mole() -> OmmUnit {
  OmmUnit::{ dims: [2, 1, -2, 0, -1], scale: 4.184, }
}

///|
/// 千焦/（摩尔·开尔文）——熵/热容/k_B·R 量纲 [2, 1, −2, −1, −1]。
pub fn omm_unit_kilojoule_per_mole_kelvin() -> OmmUnit {
  OmmUnit::{ dims: [2, 1, -2, -1, -1], scale: 1.0, }
}

///|
/// 千卡/（摩尔·开尔文）（1 kcal/(mol·K) = 4.184 kJ/(mol·K)）。
pub fn omm_unit_kilocalorie_per_mole_kelvin() -> OmmUnit {
  OmmUnit::{ dims: [2, 1, -2, -1, -1], scale: 4.184, }
}

///|
/// 巴（压力域基准 [−1, 1, −2, 0, 0]）。
pub fn omm_unit_bar() -> OmmUnit {
  OmmUnit::{ dims: [-1, 1, -2, 0, 0], scale: 1.0, }
}

///|
/// 帕斯卡（1 Pa = 1e-5 bar）。
pub fn omm_unit_pascal() -> OmmUnit {
  OmmUnit::{ dims: [-1, 1, -2, 0, 0], scale: 0.00001, }
}

///|
/// 标准大气压（1 atm = 1.01325 bar）。
pub fn omm_unit_atmosphere() -> OmmUnit {
  OmmUnit::{ dims: [-1, 1, -2, 0, 0], scale: 1.01325, }
}

///|
/// 每摩尔（amount 维 [0, 0, 0, 0, −1]）。
pub fn omm_unit_per_mole() -> OmmUnit {
  OmmUnit::{ dims: [0, 0, 0, 0, -1], scale: 1.0, }
}

// ===========================================================================
// OmmQuantity——数值 + 单位
// ===========================================================================

///|
pub(all) struct OmmQuantity {
  /// 数值（构造时校验有限）。
  value : Double
  /// 单位。
  unit : OmmUnit
}

///|
/// 校验构造 OmmQuantity（value NaN/Inf → None）。
pub fn omm_quantity_new(value : Double, unit : OmmUnit) -> OmmQuantity? {
  if value.is_nan() || value.is_inf() {
    return None
  }
  Some(OmmQuantity::{ value, unit, })
}

///|
/// 量乘：值相乘、单位相乘（任一结果非有限 → None）。
pub fn OmmQuantity::mul(
  self : OmmQuantity,
  other : OmmQuantity,
) -> OmmQuantity? {
  let unit = match self.unit.mul(other.unit) {
    Some(u) => u
    None => return None
  }
  let v = self.value * other.value
  omm_quantity_new(v, unit)
}

///|
/// 量除：值相除、单位相除（除数 0 → None）。
pub fn OmmQuantity::div(
  self : OmmQuantity,
  other : OmmQuantity,
) -> OmmQuantity? {
  if other.value == 0.0 {
    return None
  }
  let unit = match self.unit.div(other.unit) {
    Some(u) => u
    None => return None
  }
  let v = self.value / other.value
  omm_quantity_new(v, unit)
}

///|
/// 量整数幂：值取 p 次幂（0 负幂 → None）、单位取 p 次幂。
pub fn OmmQuantity::pow(self : OmmQuantity, p~ : Int32) -> OmmQuantity? {
  let unit = match self.unit.pow(p~) {
    Some(u) => u
    None => return None
  }
  let n = if p < 0 { -p } else { p }
  let mut v = 1.0
  for _k = 0; _k < n; _k = _k + 1 {
    v = v * self.value
  }
  if p < 0 {
    if v == 0.0 {
      return None
    }
    v = 1.0 / v
  }
  omm_quantity_new(v, unit)
}

///|
/// 量加：量纲必须兼容（b 转换到 a 的单位后相加）——1 nm + 5 Å = 1.5 nm。
pub fn OmmQuantity::add(
  self : OmmQuantity,
  other : OmmQuantity,
) -> OmmQuantity? {
  if !self.unit.compatible(other.unit) {
    return None
  }
  let b_val = other.value * other.unit.scale / self.unit.scale
  omm_quantity_new(self.value + b_val, self.unit)
}

///|
/// 量减：量纲必须兼容（同 add 语义）。
pub fn OmmQuantity::sub(
  self : OmmQuantity,
  other : OmmQuantity,
) -> OmmQuantity? {
  if !self.unit.compatible(other.unit) {
    return None
  }
  let b_val = other.value * other.unit.scale / self.unit.scale
  omm_quantity_new(self.value - b_val, self.unit)
}

///|
/// 单位转换——官方 convert_to/value_in_unit 对照：
/// 量纲兼容才可转换，结果 = value × src.scale / dst.scale。
/// 返回转换后的 Quantity；量纲不匹配 → None。
pub fn OmmQuantity::convert_to(
  self : OmmQuantity,
  dest : OmmUnit,
) -> OmmQuantity? {
  if !self.unit.compatible(dest) {
    return None
  }
  let v = self.value * self.unit.scale / dest.scale
  omm_quantity_new(v, dest)
}

///|
/// 单位转换取数值（value_in_unit 对照）。
pub fn OmmQuantity::value_in(self : OmmQuantity, dest : OmmUnit) -> Double? {
  match self.convert_to(dest) {
    Some(q) => Some(q.value)
    None => None
  }
}

// ===========================================================================
// CODATA 常数（教学级精度）
// ===========================================================================

///|
/// 玻尔兹曼常数 k_B = 0.0019872041 kcal/(mol·K)（教学级精度；SI 值
/// 1.380649e-23 J/K 精确，此处用 OpenMM 生态惯用 kcal/mol/K 表述）。
pub fn omm_unit_boltzmann_constant() -> OmmQuantity {
  OmmQuantity::{
    value: 0.0019872041,
    unit: OmmUnit::{ dims: [2, 1, -2, -1, -1], scale: 4.184, },
  }
}

///|
/// 摩尔气体常数 R = 0.008314462618 kJ/(mol·K)（CODATA 2018）。
pub fn omm_unit_gas_constant() -> OmmQuantity {
  OmmQuantity::{
    value: 0.008314462618,
    unit: OmmUnit::{ dims: [2, 1, -2, -1, -1], scale: 1.0, },
  }
}

///|
/// 阿伏伽德罗常数 N_A = 6.02214076e23 /mol（CODATA 2018 精确值）。
pub fn omm_unit_avogadro() -> OmmQuantity {
  OmmQuantity::{
    value: 602214076000000000000000.0,
    unit: OmmUnit::{ dims: [0, 0, 0, 0, -1], scale: 1.0, },
  }
}
