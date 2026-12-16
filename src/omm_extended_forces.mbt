///|
/// OpenMM 扩展 Force 族对照（第 52 项交付）——官方 5 类 Force：
///   - RGForce：能量 = 回转半径 Rg（约束 Rg 的力）
///   - CustomCentroidBondForce：粒子组质心之间的自定义表达式力
///   - CustomCompoundBondForce：复合粒子（N 粒子一组）内多变量表达式力
///   - CustomManyParticleForce：N 粒子多体（无序多元组）表达式力
///   - CustomHbondForce：donor-H-acceptor 氢键三方表达式力
///
/// 教学级复用 omm_custom_integrator 的私有表达式引擎 omm_eval_expr
/// （变量槽 x/v/f/m/dt + globals；同包私有可见）。官方这 5 类力与
/// omm_custom_force.mbt 已有 4 类（CustomBond/Angle/Torsion/Nonbonded）
/// 同属自定义力家族，本模块补齐多粒子/质心/氢键/几何约束面。
///
/// 教学级诚实声明：
///   - 表达式求值变量槽固定为 x/v/f/m/dt（官方各类力变量名不同，如
///     compound 的 r1/r2/theta；本模块按距离/几何量映射到槽位并在
///     doc 说明各类的语义映射）
///   - 不计算解析梯度（能量求值对照官方 Force 能量面），梯度由有限差分
///     或调用方处理

// ===========================================================================
// RGForce——回转半径能量
// ===========================================================================

///|
/// RGForce 能量——官方 RGForce 对照：能量 = 粒子组的回转半径
///   Rg = sqrt( Σ m_i |r_i − r_cm|² / Σ m_i )，  r_cm = Σ m_i r_i / Σ m_i
/// coords 每行 3 维 [x, y, z]；masses 长度 = 粒子数且非负。
/// 校验失败（空/维度不一致/负质量/质量和 0）→ None。
pub fn omm_rg_force_energy(
  coords~ : Array[Array[Double]],
  masses~ : Array[Double],
) -> Double? {
  let n = coords.length()
  if n == 0 || masses.length() != n {
    return None
  }
  for row in coords {
    if row.length() != 3 {
      return None
    }
  }
  let mut total_mass = 0.0
  for m in masses {
    if m < 0.0 {
      return None
    }
    total_mass = total_mass + m
  }
  if total_mass <= 0.0 {
    return None
  }
  // 质心
  let mut cx = 0.0
  let mut cy = 0.0
  let mut cz = 0.0
  for i = 0; i < n; i = i + 1 {
    cx = cx + masses[i] * coords[i][0]
    cy = cy + masses[i] * coords[i][1]
    cz = cz + masses[i] * coords[i][2]
  }
  cx = cx / total_mass
  cy = cy / total_mass
  cz = cz / total_mass
  // 加权均方距离
  let mut sum = 0.0
  for i = 0; i < n; i = i + 1 {
    let dx = coords[i][0] - cx
    let dy = coords[i][1] - cy
    let dz = coords[i][2] - cz
    sum = sum + masses[i] * (dx * dx + dy * dy + dz * dz)
  }
  Some((sum / total_mass).sqrt())
}

// ===========================================================================
// 几何辅助
// ===========================================================================

///|
/// 两原子间欧氏距离。
fn omm_ext_distance(a : Array[Double], b : Array[Double]) -> Double {
  let dx = a[0] - b[0]
  let dy = a[1] - b[1]
  let dz = a[2] - b[2]
  (dx * dx + dy * dy + dz * dz).sqrt()
}

///|
/// 三点角 b→a 边与 b→c 边的夹角（弧度）：a-b-c 中 b 为顶点。
fn omm_ext_angle(
  a : Array[Double],
  b : Array[Double],
  c : Array[Double],
) -> Double {
  let v1x = a[0] - b[0]
  let v1y = a[1] - b[1]
  let v1z = a[2] - b[2]
  let v2x = c[0] - b[0]
  let v2y = c[1] - b[1]
  let v2z = c[2] - b[2]
  let dot = v1x * v2x + v1y * v2y + v1z * v2z
  let n1 = (v1x * v1x + v1y * v1y + v1z * v1z).sqrt()
  let n2 = (v2x * v2x + v2y * v2y + v2z * v2z).sqrt()
  if n1 == 0.0 || n2 == 0.0 {
    return 0.0
  }
  let cosv = dot / (n1 * n2)
  let clamped = if cosv > 1.0 { 1.0 } else if cosv < -1.0 { -1.0 } else { cosv }
  @math.acos(clamped)
}

// ===========================================================================
// CustomCentroidBondForce——质心间表达式力
// ===========================================================================

///|
/// 粒子组（质心计算单元）：原子索引 + 归一化权重（和 ≈ 1）。
pub(all) struct OmmCentroidGroup {
  atom_indices : Array[Int32]
  weights : Array[Double]
}

///|
pub(all) struct OmmCentroidBondForce {
  expression : String
  globals : Array[(String, Double)]
  /// 参与质心间力作用的组对 (group_i, group_j)。
  bonds : Array[(Int32, Int32)]
}

///|
/// 构造质心间力（表达式变量 x = 两质心间距离；globals 可含力常数等）。
pub fn omm_centroid_bond_force_new(
  expression~ : String,
  globals~ : Array[(String, Double)] = [],
) -> OmmCentroidBondForce {
  { expression, globals, bonds: [], }
}

///|
/// 添加一个质心间键（组索引对）。
pub fn OmmCentroidBondForce::add_bond(
  self : OmmCentroidBondForce,
  gi~ : Int32,
  gj~ : Int32,
) -> Unit {
  self.bonds.push((gi, gj))
}

///|
/// 某组质心坐标 = Σ w_k·coords[idx_k]（权重应归一到和为 1）。
fn omm_centroid_of(
  group : OmmCentroidGroup,
  coords : Array[Array[Double]],
) -> Array[Double]? {
  let mut cx = 0.0
  let mut cy = 0.0
  let mut cz = 0.0
  for k = 0; k < group.atom_indices.length(); k = k + 1 {
    let idx = group.atom_indices[k]
    if idx < 0 || idx >= coords.length() {
      return None
    }
    let w = if k < group.weights.length() { group.weights[k] } else { 0.0 }
    cx = cx + w * coords[idx][0]
    cy = cy + w * coords[idx][1]
    cz = cz + w * coords[idx][2]
  }
  Some([cx, cy, cz])
}

///|
/// 质心间力能量 = Σ_{bonds} expression(x = 两质心距离)（globals 合并）。
pub fn omm_centroid_bond_energy(
  force : OmmCentroidBondForce,
  coords~ : Array[Array[Double]],
  groups~ : Array[OmmCentroidGroup],
) -> Double? {
  let mut total = 0.0
  for b in force.bonds {
    let gi = b.0
    let gj = b.1
    if gi < 0 || gi >= groups.length() || gj < 0 || gj >= groups.length() {
      return None
    }
    let ci = match omm_centroid_of(groups[gi], coords) {
      Some(c) => c
      None => return None
    }
    let cj = match omm_centroid_of(groups[gj], coords) {
      Some(c) => c
      None => return None
    }
    let r = omm_ext_distance(ci, cj)
    total = total +
      omm_eval_expr(force.expression, r, 0.0, 0.0, 1.0, 0.0, force.globals)
  }
  Some(total)
}

// ===========================================================================
// CustomCompoundBondForce——复合粒子内多变量表达式力
// ===========================================================================

///|
/// 复合粒子力：每个 term 是一组粒子索引（复合粒子），表达式变量映射：
///   x = 组内 particle[0]-particle[1] 距离
///   v = particle[1]-particle[2] 距离（组 ≥ 3 时；否则 0）
///   f = particle[0]-particle[2] 距离（组 ≥ 3 时；否则 0）
pub(all) struct OmmCompoundBondForce {
  expression : String
  globals : Array[(String, Double)]
  terms : Array[Array[Int32]]
}

///|
pub fn omm_compound_bond_force_new(
  expression~ : String,
  globals~ : Array[(String, Double)] = [],
) -> OmmCompoundBondForce {
  { expression, globals, terms: [], }
}

///|
/// 添加一个复合粒子 term（粒子索引组）。
pub fn OmmCompoundBondForce::add_term(
  self : OmmCompoundBondForce,
  particles~ : Array[Int32],
) -> Unit {
  self.terms.push(particles)
}

///|
/// 复合粒子力能量 = Σ_{terms} expression(x, v, f 如上映射)（globals 合并）。
pub fn omm_compound_bond_energy(
  force : OmmCompoundBondForce,
  coords~ : Array[Array[Double]],
) -> Double? {
  let mut total = 0.0
  for term in force.terms {
    if term.length() < 2 {
      return None
    }
    let i0 = term[0]
    let i1 = term[1]
    if i0 < 0 || i0 >= coords.length() || i1 < 0 || i1 >= coords.length() {
      return None
    }
    let x = omm_ext_distance(coords[i0], coords[i1])
    let mut v = 0.0
    let mut f = 0.0
    if term.length() >= 3 {
      let i2 = term[2]
      if i2 < 0 || i2 >= coords.length() {
        return None
      }
      v = omm_ext_distance(coords[i1], coords[i2])
      f = omm_ext_distance(coords[i0], coords[i2])
    }
    total = total +
      omm_eval_expr(force.expression, x, v, f, 1.0, 0.0, force.globals)
  }
  Some(total)
}

// ===========================================================================
// CustomManyParticleForce——N 粒子多体表达式力
// ===========================================================================

///|
/// 多体力：遍历全部无序三元组 (i<j<k)，每三元组表达式变量映射：
///   x = 距离(i,j)、v = 距离(j,k)、f = 距离(i,k)。
pub(all) struct OmmManyParticleForce {
  expression : String
  globals : Array[(String, Double)]
  num_particles : Int32
}

///|
pub fn omm_many_particle_force_new(
  expression~ : String,
  num_particles~ : Int32,
  globals~ : Array[(String, Double)] = [],
) -> OmmManyParticleForce {
  { expression, globals, num_particles, }
}

///|
/// 多体力能量 = Σ_{i<j<k} expression(x=dist(i,j), v=dist(j,k), f=dist(i,k))。
/// num_particles 应 ≤ coords 长度；返回 None 于越界。
pub fn omm_many_particle_energy(
  force : OmmManyParticleForce,
  coords~ : Array[Array[Double]],
) -> Double? {
  let n = force.num_particles
  if n < 0 || n > coords.length() {
    return None
  }
  let mut total = 0.0
  for i = 0; i < n; i = i + 1 {
    for j = i + 1; j < n; j = j + 1 {
      for k = j + 1; k < n; k = k + 1 {
        let x = omm_ext_distance(coords[i], coords[j])
        let v = omm_ext_distance(coords[j], coords[k])
        let f = omm_ext_distance(coords[i], coords[k])
        total = total +
          omm_eval_expr(force.expression, x, v, f, 1.0, 0.0, force.globals)
      }
    }
  }
  Some(total)
}

// ===========================================================================
// CustomHbondForce——氢键三方表达式力
// ===========================================================================

///|
/// 氢键力：每个 term (donor, hydrogen, acceptor)，表达式变量映射：
///   x = hydrogen-acceptor 距离、v = donor-hydrogen 距离、
///   f = donor-hydrogen-acceptor 夹角（弧度）。
pub(all) struct OmmHbondForce {
  expression : String
  globals : Array[(String, Double)]
  /// 每项 (donor, hydrogen, acceptor) 原子索引。
  terms : Array[(Int32, Int32, Int32)]
}

///|
pub fn omm_hbond_force_new(
  expression~ : String,
  globals~ : Array[(String, Double)] = [],
) -> OmmHbondForce {
  { expression, globals, terms: [], }
}

///|
/// 添加一个氢键 term（donor, hydrogen, acceptor 原子索引）。
pub fn OmmHbondForce::add_term(
  self : OmmHbondForce,
  donor~ : Int32,
  hydrogen~ : Int32,
  acceptor~ : Int32,
) -> Unit {
  self.terms.push((donor, hydrogen, acceptor))
}

///|
/// 氢键力能量 = Σ_{terms} expression(x, v, f 如上映射)（globals 合并）。
pub fn omm_hbond_energy(
  force : OmmHbondForce,
  coords~ : Array[Array[Double]],
) -> Double? {
  let mut total = 0.0
  let n = coords.length()
  for term in force.terms {
    let d = term.0
    let h = term.1
    let a = term.2
    if d < 0 || d >= n || h < 0 || h >= n || a < 0 || a >= n {
      return None
    }
    let x = omm_ext_distance(coords[h], coords[a])
    let v = omm_ext_distance(coords[d], coords[h])
    let f = omm_ext_angle(coords[d], coords[h], coords[a])
    total = total +
      omm_eval_expr(force.expression, x, v, f, 1.0, 0.0, force.globals)
  }
  Some(total)
}
