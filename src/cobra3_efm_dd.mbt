// EFM（Elementary Flux Modes）的 Double Description 极射线枚举教学版。
//
// 参照：Fukuda & Prodon 1996（double description method）；
// Terzer & Stelling 2008（efmtool 将 DD 应用于代谢通量锥的极射线枚举）。
// 与 `cobra3_elementary_flux_modes`（零空间基子集启发式，cobra3_eco.mbt）
// 并存：本函数按 DD 算法精确枚举通量锥的全部极射线，不是启发式。
//
// 通量锥定义（对齐 efmtool 的方向锥语义）：S·v = 0，反应方向由 lb/ub 的
// 符号分类——lb ≥ 0 只允许正向（1 列，v = x）、ub ≤ 0 只允许负向
//（1 列，v = −x）、lb < 0 < ub 可逆（2 列，v = x⁺ − x⁻）。
// 教学边界：严格数值界（lb > 0 / ub < 0 的强制通量）在锥语义下只保留方向
// 信息（|v| 可任意缩放）；fixed 反应（lb == ub）排除在锥之外。

///|
priv struct Cobra3DdColumn {
  reaction : Int32
  sign : Int32
}

///|
/// 单行等式约束下的组合射线：r' = (A·p)·q − (A·q)·p（A·p > 0 > A·q 时
/// 分量全非负且 A·r' = 0），支撑为两射线支撑的并集（按数值重算）。
fn cobra3_dd_ray_combine(
  va : Array[Double],
  vb : Array[Double],
  aip : Double,
  aiq : Double,
  ncols : Int32,
  epsilon : Double,
) -> (Array[Double], Int64) {
  let r : Array[Double] = Array::make(ncols, 0.0)
  let mut bits = 0L
  for k in 0..<ncols {
    let x = aip * vb[k] - aiq * va[k]
    r[k] = x
    if x > epsilon {
      bits = bits | (1L << k)
    }
  }
  (r, bits)
}

///|
/// DD 组合邻接检验（combinatorial adjacency test）：p、q 相邻 ⟺ 不存在
/// 其它射线 r 使 supp(r) ⊆ supp(p) ∪ supp(q)。支撑用 Int64 位图
///（列数 ≤ 64 由 max_columns 守卫），去重保证每射线支撑互异。
fn cobra3_dd_adjacent(supps : Array[Int64], p : Int32, q : Int32) -> Bool {
  let union = supps[p] | supps[q]
  for r in 0..<supps.length() {
    if r != p && r != q && (supps[r] & union) == supps[r] {
      // supp(r) ⊆ supp(p) ∪ supp(q)：非相邻
      return false
    }
  }
  true
}

///|
/// Double Description 极射线枚举教学版。
///
/// 算法：锥 {x ≥ 0 : A·x = 0}（A 为拆分后的代谢平衡矩阵）的 DD 枚举从
/// R₊^n 的极射线 {e_c} 出发，逐行加等式约束切割——每行把射线按 A·r 的
/// 符号分成 zero/pos/neg，zero 组直接保留，pos×neg 的每一对经组合邻接
/// 检验相邻时生成组合射线 r' = (A·p)·q − (A·q)·p；处理完全部行后 R 即
/// 通量锥的全部极射线，映射回反应通量空间并按支撑去重。
///
/// 教学边界：列数（拆分后）> `max_columns` 时返回空（支撑位图用单个
/// Int64）；射线数超过 `max_rays` 时中止并返回空（半途结果不完整，
/// 不做部分返回）；`epsilon` 同时用于方向分类与数值零判定。
pub fn cobra3_elementary_flux_modes_dd(
  model : Cobra3Model,
  max_rays~ : Int32 = 20000,
  max_columns~ : Int32 = 64,
  epsilon~ : Double = 1.0e-9,
) -> Array[Array[Double]] {
  let out : Array[Array[Double]] = Array(capacity=0)
  let n = model.reactions.length()
  if n == 0 {
    return out
  }
  let s = cobra3_model_stoichiometric_matrix(model)
  let m = s.length()
  let lb = cobra3_model_lower_bounds(model)
  let ub = cobra3_model_upper_bounds(model)
  // 方向分类 → 拆分列（x ≥ 0，v_j = sign·x）
  let cols : Array[Cobra3DdColumn] = Array(capacity=2 * n)
  for j in 0..<n {
    if (ub[j] - lb[j]).abs() <= epsilon {
      continue // fixed 反应：锥外（教学边界）
    }
    if lb[j] >= -epsilon {
      cols.push({ reaction: j, sign: 1, })
    } else if ub[j] <= epsilon {
      cols.push({ reaction: j, sign: -1, })
    } else {
      cols.push({ reaction: j, sign: 1, })
      cols.push({ reaction: j, sign: -1, })
    }
  }
  let ncols = cols.length()
  if ncols == 0 || ncols > max_columns {
    return out
  }
  // 拆分系数矩阵（行 × 列）：ext[i][c] = sign·S[i][reaction]
  let ext : Array[Array[Double]] = Array(capacity=m)
  for i in 0..<m {
    let row : Array[Double] = Array::make(ncols, 0.0)
    for c in 0..<ncols {
      let col = cols[c]
      row[c] = col.sign.to_double() * s[i][col.reaction]
    }
    ext.push(row)
  }
  // 初始射线集：R₊^ncols 的极射线 {e_c}
  let mut rays : Array[Array[Double]] = Array(capacity=16)
  let mut supps : Array[Int64] = Array(capacity=16)
  for c in 0..<ncols {
    let r : Array[Double] = Array::make(ncols, 0.0)
    r[c] = 1.0
    rays.push(r)
    supps.push(1L << c)
  }
  // 逐行 DD 切割
  for i in 0..<m {
    let ai = ext[i]
    let zero_idx : Array[Int32] = Array(capacity=rays.length())
    let pos_idx : Array[Int32] = Array(capacity=rays.length())
    let neg_idx : Array[Int32] = Array(capacity=rays.length())
    for r in 0..<rays.length() {
      let v = rays[r]
      let mut dot = 0.0
      for c in 0..<ncols {
        dot = dot + ai[c] * v[c]
      }
      if dot > epsilon {
        pos_idx.push(r)
      } else if dot < -epsilon {
        neg_idx.push(r)
      } else {
        zero_idx.push(r)
      }
    }
    let new_rays : Array[Array[Double]] = Array(capacity=rays.length())
    let new_supps : Array[Int64] = Array(capacity=rays.length())
    // zero 组直接保留
    for r in zero_idx {
      new_rays.push(rays[r])
      new_supps.push(supps[r])
    }
    // pos × neg 相邻对组合
    for p in pos_idx {
      let vp = rays[p]
      let mut aip = 0.0
      for c in 0..<ncols {
        aip = aip + ai[c] * vp[c]
      }
      for q in neg_idx {
        let vq = rays[q]
        let mut aiq = 0.0
        for c in 0..<ncols {
          aiq = aiq + ai[c] * vq[c]
        }
        if !cobra3_dd_adjacent(supps, p, q) {
          continue
        }
        // r' = aip·q − aiq·p（aip > 0 > aiq：分量全非负）
        let (nr, nbits) = cobra3_dd_ray_combine(
          vp, vq, aip, aiq, ncols, epsilon,
        )
        new_rays.push(nr)
        new_supps.push(nbits)
      }
    }
    if new_rays.length() > max_rays {
      // 教学边界：射线爆炸（真实 DD 需支撑分桶/字典等加速结构），
      // 中止枚举返回空，避免静默给出不完整结果。
      return out
    }
    // 行末支撑去重：同支撑射线互为正倍数（同一锥面上共线），CBT 的
    // 正确性前提是射线支撑互异；不同 (p,q) 对的组合射线可能并出同一支撑。
    let dedup : Map[Int64, Bool] = Map([], capacity=new_rays.length())
    let rays2 : Array[Array[Double]] = Array(capacity=new_rays.length())
    let supps2 : Array[Int64] = Array(capacity=new_rays.length())
    for r in 0..<new_rays.length() {
      let bits = new_supps[r]
      if !dedup.contains(bits) {
        dedup[bits] = true
        rays2.push(new_rays[r])
        supps2.push(bits)
      }
    }
    rays = rays2
    supps = supps2
  }
  // 极射线映射回反应通量空间：v_j = Σ sign·x_col，归一化 + 支撑去重
  let seen : Map[String, Bool] = Map([], capacity=16)
  for r in 0..<rays.length() {
    let x = rays[r]
    let v : Array[Double] = Array::make(n, 0.0)
    let supp : Array[Bool] = Array::make(n, false)
    let mut active = false
    for c in 0..<ncols {
      let col = cols[c]
      let xv = x[c]
      if xv > epsilon {
        v[col.reaction] = v[col.reaction] + col.sign.to_double() * xv
      }
    }
    for j in 0..<n {
      if v[j].abs() > epsilon {
        supp[j] = true
        active = true
      }
    }
    if !active {
      continue
    }
    // 归一化（无穷范数）+ 符号规范（首非零分量为正）
    let mut mx = 0.0
    for j in 0..<n {
      if v[j].abs() > mx {
        mx = v[j].abs()
      }
    }
    if mx <= epsilon {
      continue
    }
    let mut flip = false
    for j in 0..<n {
      if v[j].abs() > epsilon {
        flip = v[j] < 0.0
        break
      }
    }
    let vv : Array[Double] = Array::make(n, 0.0)
    for j in 0..<n {
      let scaled = v[j] / mx
      vv[j] = if flip { -scaled } else { scaled }
    }
    let key = cobra3_efm_support_key(supp)
    if !seen.contains(key) {
      seen[key] = true
      out.push(vv)
    }
  }
  out
}

///|
/// DD 版 EFM 的支撑列表便捷接口（与 cobra3_efm_support_key 的 0/1 串一致），
/// 便于与启发式版本对拍支撑集。
pub fn cobra3_efm_dd_supports(
  model : Cobra3Model,
  max_rays~ : Int32 = 20000,
  max_columns~ : Int32 = 64,
  epsilon~ : Double = 1.0e-9,
) -> Array[Array[Bool]] {
  let out : Array[Array[Bool]] = Array(capacity=0)
  for
    v in cobra3_elementary_flux_modes_dd(
      model,
      max_rays~,
      max_columns~,
      epsilon~,
    ) {
    let supp : Array[Bool] = Array::make(model.reactions.length(), false)
    for j in 0..<model.reactions.length() {
      supp[j] = v[j].abs() > epsilon
    }
    out.push(supp)
  }
  out
}
