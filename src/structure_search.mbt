/// structure_search.mbt — 结构聚类与检索: TM-align 批量叠合 + 折叠类型聚类 + 近邻搜索.
///
/// 对标 Biotite "Structure similarity search" 教程能力, 补齐结构栈缺失的三块:
///
/// 1. TM-align 批量叠合: 迭代残基对应搜索 (Zhang & Skolnick 2005 语义) —
///    三族种子 (对角偏好 DP / gapless threading / 10 残基片段锚的偏移假设
///    聚合) 各自独立迭代 → Kabsch 叠合 → 距离打分 s(i,j)=1/(1+(d/d_cut)²)
///    的 Needleman-Wunsch 重对齐 (阈值 4.5·d0 起每轮收缩) → 多假设取双方向
///    TM 总和最高者, 输出 TM-score / RMSD / 残基映射 / 刚体变换与逐对距离;
///    片段锚偏移假设保证部分同源 (共享片段+附加域) 不被离群残基的 Kabsch
///    劫持拖入局部最优;
/// 2. 按折叠类型聚类: TM-score 相似度矩阵 (双向均值对称化) → 距离 1−TM 的
///    average-linkage 阈值合并聚类 → 簇 medoid 表征 (簇内平均 TM 最高者);
/// 3. 近邻搜索: query 结构在结构库中的 top-k TM 近邻检索.
///
/// AtomArray 层提供 CA 提取 / tm_align_to / 矩阵 / 聚类 / 检索的等价 API;
/// SVG 三件套: 折叠聚类热图 (簇块描边) / 检索条形图 / 对齐距离 profile.
///
/// 诚实声明 (与官方 TM-align 的差距):
/// - 种子缺官方的二级结构种子与序列同源种子, 片段锚为 10 残基几何最优
///   (非二级结构感知), 环置换/大重排场景命中率低于官方;
/// - 迭代距离阈值采用 4.5·d0 起、每轮 ×0.85 收缩、下限 1.5·d0 的简化调度
///   (官方为多级精确常数), gap 罚分用常数 0.6 线性近似;
/// - TM-score 双方向分别以各自长度与 d0 归一, 与官方输出口径可能有小差异;
/// - 高对称折叠 (如长螺旋) 的等价偏移解由多假设迭代按 TM 裁决, 输出的
///   残基映射可能取任意等价解 (TM 一致);
/// - 多种子多假设迭代成本 O(种子数·迭代·n²), 长结构 (>300 残基) 建议降
///   max_iter; 聚类 average-linkage 阈值合并每轮对每个簇对做 O(n²) 成员
///   对扫描, 最坏 O(n⁵), 建议 n ≤ 50;
/// - 筛查/教学级定位, 不作官方 TM-align 生产精度替代 (与 tm_score/cealign 同).

// ---------------------------------------------------------------------------
// 采样结构 fixture (测试与 demo 共用)
// ---------------------------------------------------------------------------

///|
/// 理想 α 螺旋 CA 轨迹 (A 折叠 fixture): 半径 2.3 Å, 每残基上升 1.5 Å,
/// 每残基旋转 100°. n ≥ 3.
pub fn tms_sample_helix(n : Int32) -> Array[QsPoint] {
  let pts : Array[QsPoint] = Array(capacity=n)
  let r = 2.3
  let twist = 100.0 * 0.017453292519943295
  let mut i = 0
  while i < n {
    let theta = i.to_double() * twist
    pts.push(
      QsPoint::new(
        r * @math.cos(theta),
        r * @math.sin(theta),
        1.5 * i.to_double(),
      ),
    )
    i = i + 1
  }
  pts
}

///|
/// β 发夹样 zigzag CA 轨迹 (B 折叠 fixture): 两条反平行扩展链,
/// 残基间距 3.3 Å, y 方向锯齿 1.2 Å, z 方向 5 Å 链间距.
pub fn tms_sample_beta(n : Int32) -> Array[QsPoint] {
  let pts : Array[QsPoint] = Array(capacity=n)
  let half = n / 2
  let mut i = 0
  while i < n {
    let y = if i % 2 == 0 { 0.0 } else { 1.2 }
    if i < half {
      pts.push(QsPoint::new(3.3 * i.to_double(), y, 0.0))
    } else {
      let k = i - half
      pts.push(
        QsPoint::new(3.3 * (half - 1).to_double() - 3.3 * k.to_double(), y, 5.0),
      )
    }
    i = i + 1
  }
  pts
}

///|
/// 确定性扰动: 低频伪随机坐标噪声 (相位步进 0.35 rad, 相邻残基强相关,
/// 模拟整体构象波动而非逐残基抖动) + 刚体变换 (绕 z 轴 37° + 绕 x 轴 21°,
/// 平移 (40, −25, 90)). 用于模拟同一折叠的不同构象/朝向; 默认 noise 下
/// 同折叠变体对 TM-score 应保持 ≥ 0.9.
pub fn tms_perturbed(
  pts : Array[QsPoint],
  noise~ : Double = 0.4,
  seed~ : Int32 = 1,
) -> Array[QsPoint] {
  let noisy : Array[QsPoint] = Array(capacity=pts.length())
  let mut i = 0
  while i < pts.length() {
    let t = i.to_double() * 0.35 + seed.to_double() * 0.25
    let p = pts[i]
    noisy.push(
      QsPoint::new(
        p.x + noise * @math.sin(t),
        p.y + noise * @math.sin(t * 1.3 + 1.1),
        p.z + noise * @math.sin(t * 0.8 + 2.3),
      ),
    )
    i = i + 1
  }
  // 刚体变换: R = Rx(21°) · Rz(37°)
  let a = 37.0 * 0.017453292519943295
  let b = 21.0 * 0.017453292519943295
  let ca = @math.cos(a)
  let sa = @math.sin(a)
  let cb = @math.cos(b)
  let sb = @math.sin(b)
  let rot : Array[Array[Double]] = [
    [ca, -sa, 0.0],
    [cb * sa, cb * ca, -sb],
    [sb * sa, sb * ca, cb],
  ]
  qs_apply_transform(noisy, rot, [40.0, -25.0, 90.0])
}

// ---------------------------------------------------------------------------
// 内部 helper (tms_ 前缀)
// ---------------------------------------------------------------------------

///|
/// 按索引数组从坐标集挑选子集.
fn tms_pick(pts : Array[QsPoint], idx : Array[Int32]) -> Array[QsPoint] {
  let out : Array[QsPoint] = Array(capacity=idx.length())
  for k in idx {
    out.push(pts[k])
  }
  out
}

///|
/// 反转 Int32 数组.
fn tms_reverse(arr : Array[Int32]) -> Array[Int32] {
  let out : Array[Int32] = Array(capacity=arr.length())
  let mut i = arr.length() - 1
  while i >= 0 {
    out.push(arr[i])
    i = i - 1
  }
  out
}

///|
/// 两组等长对应点的逐对距离.
fn tms_pair_dists(a : Array[QsPoint], b : Array[QsPoint]) -> Array[Double] {
  let out : Array[Double] = Array(capacity=a.length())
  let n = if a.length() < b.length() { a.length() } else { b.length() }
  let mut i = 0
  while i < n {
    let dx = a[i].x - b[i].x
    let dy = a[i].y - b[i].y
    let dz = a[i].z - b[i].z
    out.push((dx * dx + dy * dy + dz * dz).sqrt())
    i = i + 1
  }
  out
}

///|
/// Needleman-Wunsch 全局对齐骨架 (线性 gap 罚分).
/// score(i, j) 为 ref 第 i 个 / mobile 第 j 个残基的匹配分.
/// 返回 (ref_map, mob_map), 升序.
fn tms_nw(
  n_ref : Int32,
  n_mob : Int32,
  score : (Int32, Int32) -> Double,
  gap : Double,
) -> (Array[Int32], Array[Int32]) {
  let nr = n_ref
  let nm = n_mob
  let dp : Array[Array[Double]] = Array(capacity=(nr + 1).to_int())
  let bt : Array[Array[Int32]] = Array(capacity=(nr + 1).to_int())
  let mut i = 0
  while i <= nr {
    let row : Array[Double] = Array::make((nm + 1).to_int(), 0.0)
    let brow : Array[Int32] = Array::make((nm + 1).to_int(), 0)
    row[0] = -gap * i.to_double()
    brow[0] = 2
    dp.push(row)
    bt.push(brow)
    i = i + 1
  }
  let mut j = 0
  while j <= nm {
    dp[0][j] = -gap * j.to_double()
    bt[0][j] = 3
    j = j + 1
  }
  bt[0][0] = 0
  i = 1
  while i <= nr {
    j = 1
    while j <= nm {
      let s = score(i - 1, j - 1)
      let diag = dp[i - 1][j - 1] + s
      let up = dp[i - 1][j] - gap
      let left = dp[i][j - 1] - gap
      if diag >= up && diag >= left {
        dp[i][j] = diag
        bt[i][j] = 1
      } else if up >= left {
        dp[i][j] = up
        bt[i][j] = 2
      } else {
        dp[i][j] = left
        bt[i][j] = 3
      }
      j = j + 1
    }
    i = i + 1
  }
  let ref_map : Array[Int32] = []
  let mob_map : Array[Int32] = []
  i = nr
  j = nm
  while i > 0 || j > 0 {
    if i == 0 {
      j = j - 1
      continue
    }
    if j == 0 {
      i = i - 1
      continue
    }
    match bt[i][j] {
      1 => {
        ref_map.push(i - 1)
        mob_map.push(j - 1)
        i = i - 1
        j = j - 1
      }
      2 => i = i - 1
      _ => j = j - 1
    }
  }
  (tms_reverse(ref_map), tms_reverse(mob_map))
}

///|
/// 对角偏好 DP 种子 (序列无关, 惩罚 |i−j| 拓扑偏移).
fn tms_diag_dp(n_ref : Int32, n_mob : Int32) -> (Array[Int32], Array[Int32]) {
  let nr_d = n_ref.to_double()
  tms_nw(
    n_ref,
    n_mob,
    fn(i, j) {
      let d = if i > j { i - j } else { j - i }
      1.0 - d.to_double() * 0.5 / nr_d
    },
    0.6,
  )
}

///|
/// 距离打分 DP: 对已叠合的全对坐标计算 s(i,j) = 1/(1+(d/d_cut)²).
fn tms_iter_dp(
  ref_pts : Array[QsPoint],
  mob_t : Array[QsPoint],
  d_cut : Double,
) -> (Array[Int32], Array[Int32]) {
  tms_nw(
    ref_pts.length(),
    mob_t.length(),
    fn(i, j) {
      let dx = ref_pts[i].x - mob_t[j].x
      let dy = ref_pts[i].y - mob_t[j].y
      let dz = ref_pts[i].z - mob_t[j].z
      let d = (dx * dx + dy * dy + dz * dz).sqrt()
      let q = d / d_cut
      1.0 / (1.0 + q * q)
    },
    0.6,
  )
}

///|
/// 评估一个候选对应 (Kabsch 叠合 + 以 l_norm 归一的 TM-score).
fn tms_eval_pair(
  ref_pts : Array[QsPoint],
  mob_pts : Array[QsPoint],
  ref_idx : Array[Int32],
  mob_idx : Array[Int32],
  l_norm : Int32,
) -> Double {
  if ref_idx.length() == 0 || l_norm == 0 {
    return 0.0
  }
  let a = tms_pick(ref_pts, ref_idx)
  let b = tms_pick(mob_pts, mob_idx)
  let r = qs_superimpose(a, b)
  let bt = qs_apply_transform(b, r.rotation, r.translation)
  tm_score_aligned(a, bt, l_norm)
}

///|
/// gapless threading 最优种子: 双方向全偏移扫描, 取单次 Kabsch 下 TM 最优者.
fn tms_gapless_best(
  ref_pts : Array[QsPoint],
  mob_pts : Array[QsPoint],
) -> (Array[Int32], Array[Int32]) {
  let n_ref = ref_pts.length()
  let n_mob = mob_pts.length()
  let l_max = if n_ref > n_mob { n_ref } else { n_mob }
  let l = if n_ref < n_mob { n_ref } else { n_mob }
  let seed0 = tms_diag_dp(n_ref, n_mob)
  let mut best_ref = seed0.0
  let mut best_mob = seed0.1
  let mut best_score = tms_eval_pair(
    ref_pts, mob_pts, best_ref, best_mob, l_max,
  )
  let mut off = 0
  // 方向 1: ref[off+t] ↔ mob[t]
  while off <= n_ref - l {
    let ridx : Array[Int32] = Array(capacity=l)
    let midx : Array[Int32] = Array(capacity=l)
    let mut t = 0
    while t < l {
      ridx.push(off + t)
      midx.push(t)
      t = t + 1
    }
    let s = tms_eval_pair(ref_pts, mob_pts, ridx, midx, l_max)
    if s > best_score {
      best_score = s
      best_ref = ridx
      best_mob = midx
    }
    off = off + 1
  }
  // 方向 2: ref[t] ↔ mob[off+t]
  off = 0
  while off <= n_mob - l {
    let ridx : Array[Int32] = Array(capacity=l)
    let midx : Array[Int32] = Array(capacity=l)
    let mut t = 0
    while t < l {
      ridx.push(t)
      midx.push(off + t)
      t = t + 1
    }
    let s = tms_eval_pair(ref_pts, mob_pts, ridx, midx, l_max)
    if s > best_score {
      best_score = s
      best_ref = ridx
      best_mob = midx
    }
    off = off + 1
  }
  (best_ref, best_mob)
}

///|
/// 生成 [start, start+len) 的索引数组.
fn tms_range_idx(start : Int32, len : Int32) -> Array[Int32] {
  let out : Array[Int32] = Array(capacity=len)
  let mut i = 0
  while i < len {
    out.push(start + i)
    i = i + 1
  }
  out
}

///|
/// 片段锚种子 (偏移假设聚合): 枚举两结构长度 ≤10 的连续片段对, 按
/// (i−j) 偏移聚合取每偏移最优 RMSD 代表 — 全局刚体对齐下正确对应的
/// 连续片段共享同一偏移假设; 螺旋/重复结构的自相似错位锚因此被隔离成
/// 独立假设, 由后续多假设迭代取 TM 最优裁决. 返回 top-k 偏移的锚对应.
fn tms_offset_fragment_seeds(
  ref_pts : Array[QsPoint],
  mob_pts : Array[QsPoint],
  k~ : Int32 = 12,
) -> Array[(Array[Int32], Array[Int32])] {
  let n_ref = ref_pts.length()
  let n_mob = mob_pts.length()
  let lim = if n_ref < n_mob { n_ref } else { n_mob }
  let fl = if lim > 10 { 10 } else { lim }
  if fl < 3 {
    return [tms_diag_dp(n_ref, n_mob)]
  }
  // 偏移 → (最优 rmsd, i, j)
  let groups : Map[Int32, (Double, Int32, Int32)] = Map([])
  let mut i = 0
  while i + fl <= n_ref {
    let a = tms_pick(ref_pts, tms_range_idx(i, fl))
    let mut j = 0
    while j + fl <= n_mob {
      let b = tms_pick(mob_pts, tms_range_idx(j, fl))
      let r = qs_superimpose(a, b)
      let off = i - j
      let better = match groups.get(off) {
        Some((rmsd, _, _)) => r.rmsd < rmsd - 1.0e-9
        None => true
      }
      if better {
        groups.set(off, (r.rmsd, i, j))
      }
      j = j + 1
    }
    i = i + 1
  }
  let entries : Array[(Double, Int32, Int32)] = []
  for kv in groups {
    match kv.1 {
      (rmsd, ii, jj) => entries.push((rmsd, ii, jj))
    }
  }
  entries.sort_by(fn(a, b) {
    if a.0 < b.0 {
      -1
    } else if a.0 > b.0 {
      1
    } else {
      0
    }
  })
  let out : Array[(Array[Int32], Array[Int32])] = []
  let n_seeds = if k < entries.length() { k } else { entries.length() }
  let mut t = 0
  while t < n_seeds {
    let (rmsd, ii, jj) = entries[t]
    let _ = rmsd
    out.push((tms_range_idx(ii, fl), tms_range_idx(jj, fl)))
    t = t + 1
  }
  out
}

///|
/// 从给定种子对应出发的完整迭代重对齐 (阈值 4.5·d0 起每轮 ×0.85 收缩,
/// 下限 1.5·d0). 返回 (ref_idx, mob_idx, iterations).
fn tms_run_iter(
  ref_pts : Array[QsPoint],
  mob_pts : Array[QsPoint],
  seed_ref : Array[Int32],
  seed_mob : Array[Int32],
  max_iter : Int32,
  d0max : Double,
) -> (Array[Int32], Array[Int32], Int32) {
  let mut cur_ref = seed_ref
  let mut cur_mob = seed_mob
  let mut iter = 0
  while iter < max_iter {
    let a = tms_pick(ref_pts, cur_ref)
    let b = tms_pick(mob_pts, cur_mob)
    let r = qs_superimpose(a, b)
    let mob_t = qs_apply_transform(mob_pts, r.rotation, r.translation)
    let mut d_cut = 4.5 * d0max * @math.pow(0.85, iter.to_double())
    let floor = 1.5 * d0max
    if d_cut < floor {
      d_cut = floor
    }
    let (next_ref, next_mob) = tms_iter_dp(ref_pts, mob_t, d_cut)
    if tms_pairs_eq(cur_ref, cur_mob, next_ref, next_mob) {
      break
    }
    cur_ref = next_ref
    cur_mob = next_mob
    iter = iter + 1
  }
  (cur_ref, cur_mob, iter)
}

///|
/// 两组对应索引是否完全一致.
fn tms_pairs_eq(
  a_ref : Array[Int32],
  a_mob : Array[Int32],
  b_ref : Array[Int32],
  b_mob : Array[Int32],
) -> Bool {
  if a_ref.length() != b_ref.length() || a_mob.length() != b_mob.length() {
    return false
  }
  let n = a_ref.length()
  let mut i = 0
  while i < n {
    if a_ref[i] != b_ref[i] || a_mob[i] != b_mob[i] {
      return false
    }
    i = i + 1
  }
  true
}

///|
/// Double 一位小数格式 (与 dkp_fmt1 同语义, SVG 标注用).
fn tms_fmt1(x : Double) -> String {
  dkp_fmt1(x)
}

///|
/// Double 两位小数格式.
fn tms_fmt2(x : Double) -> String {
  let scaled = @math.floor(x * 100.0 + 0.5).to_int().to_double() / 100.0
  let mut s = scaled.to_string()
  if s.contains(".") {
    let mut dot = -1
    let mut j = 0
    while j < s.length() {
      if s.unsafe_get(j).unsafe_to_char() == '.' {
        dot = j
      }
      j = j + 1
    }
    let digits = s.length() - dot - 1
    if digits < 2 {
      let mut pad = 2 - digits
      while pad > 0 {
        s = s + "0"
        pad = pad - 1
      }
    }
  } else {
    s = s + ".00"
  }
  s
}

///|
/// TM 值 → 蓝白红发散色 (0.0 蓝 #2166AC, 0.5 白 #F7F7F7, 1.0 红 #B2182B).
fn tms_heat_color(t : Double) -> String {
  let tc = if t < 0.0 { 0.0 } else if t > 1.0 { 1.0 } else { t }
  let u = if tc < 0.5 { tc * 2.0 } else { (tc - 0.5) * 2.0 }
  let r = if tc < 0.5 { 33.0 + 214.0 * u } else { 247.0 - 69.0 * u }
  let g = if tc < 0.5 { 102.0 + 145.0 * u } else { 247.0 - 223.0 * u }
  let b = if tc < 0.5 { 172.0 + 75.0 * u } else { 247.0 - 204.0 * u }
  let ri = @math.floor(r + 0.5).to_int()
  let gi = @math.floor(g + 0.5).to_int()
  let bi = @math.floor(b + 0.5).to_int()
  let hex = fn(v : Int32) -> String {
    let h = "0123456789ABCDEF"
    let hi = v / 16
    let lo = v % 16
    h.unsafe_get(hi).unsafe_to_char().to_string() +
    h.unsafe_get(lo).unsafe_to_char().to_string()
  }
  "#" + hex(ri) + hex(gi) + hex(bi)
}

///|
/// 簇描边调色板 (与 docking_plot_pockets 一致).
fn tms_cluster_colors() -> Array[String] {
  ["#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#A65628"]
}

// ---------------------------------------------------------------------------
// TM-align 核心
// ---------------------------------------------------------------------------

///|
/// TM-align 对齐结果.
pub(all) struct TmAlignResult {
  /// 以参考结构残基数归一的 TM-score.
  tm_ref : Double
  /// 以移动结构残基数归一的 TM-score.
  tm_mob : Double
  /// 对齐残基的 Kabsch RMSD (Å).
  rmsd : Double
  /// 对齐残基对数.
  n_aligned : Int32
  /// 参考结构残基索引 (CA 数组序, 升序).
  ref_map : Array[Int32]
  /// 移动结构残基索引 (CA 数组序, 升序).
  mob_map : Array[Int32]
  /// 刚体旋转矩阵 R (mobile → ref 坐标系).
  rotation : Array[Array[Double]]
  /// 平移向量 t.
  translation : Array[Double]
  /// 对齐残基的逐对距离 (Å, 与 ref_map 平行).
  aligned_dists : Array[Double]
  /// 参考结构残基总数 (TM 归一基数).
  ref_len : Int32
  /// 移动结构残基总数 (TM 归一基数).
  mob_len : Int32
  /// 迭代重对齐轮数 (不含种子与最终叠合).
  iterations : Int32
}

///|
/// 双方向 TM-score 的均值 (对称相似度, ∈ [0,1]).
pub fn TmAlignResult::symmetric_tm(self : TmAlignResult) -> Double {
  (self.tm_ref + self.tm_mob) / 2.0
}

///|
/// TM-align 结构对齐 (Zhang & Skolnick 2005 迭代对应搜索的教学级实现).
///
/// `ref_pts` 为参考结构 CA 坐标, `mob_pts` 为移动结构 CA 坐标; 返回的变换
/// 将 mob 叠合到 ref 坐标系. 流程: 三族种子 (对角偏好 DP / gapless threading
/// / 最优 10 残基片段锚) 各自独立迭代重对齐 (距离打分 NW, 阈值 4.5·d0 起每轮
/// 收缩) → 取双方向 TM 总和最高者输出. 片段锚种子保证部分同源场景 (共享
/// 片段 + 附加域) 不被离群残基的 Kabsch 劫持拖入局部最优.
pub fn tm_align(
  ref_pts : Array[QsPoint],
  mob_pts : Array[QsPoint],
  max_iter~ : Int32 = 20,
) -> TmAlignResult {
  let n_ref = ref_pts.length()
  let n_mob = mob_pts.length()
  if n_ref < 3 || n_mob < 3 {
    return TmAlignResult::{
      tm_ref: 0.0,
      tm_mob: 0.0,
      rmsd: 0.0,
      n_aligned: 0,
      ref_map: [],
      mob_map: [],
      rotation: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
      translation: [0.0, 0.0, 0.0],
      aligned_dists: [],
      ref_len: n_ref,
      mob_len: n_mob,
      iterations: 0,
    }
  }
  let l_max = if n_ref > n_mob { n_ref } else { n_mob }
  let d0max = tm_score_d0(l_max)
  let diag_seed = tms_diag_dp(n_ref, n_mob)
  let seeds : Array[(Array[Int32], Array[Int32])] = [diag_seed]
  for fs in tms_offset_fragment_seeds(ref_pts, mob_pts) {
    seeds.push(fs)
  }
  seeds.push(tms_gapless_best(ref_pts, mob_pts))
  let mut best_ref = diag_seed.0
  let mut best_mob = diag_seed.1
  let mut best_iters = 0
  let mut best_score = -1.0
  for s in seeds {
    let (rref, rmob, it) = tms_run_iter(
      ref_pts,
      mob_pts,
      s.0,
      s.1,
      max_iter,
      d0max,
    )
    // 以双方向 TM 总和评价收敛结果
    let a = tms_pick(ref_pts, rref)
    let b = tms_pick(mob_pts, rmob)
    let r = qs_superimpose(a, b)
    let bt = qs_apply_transform(b, r.rotation, r.translation)
    let s2 = tm_score_aligned(a, bt, n_ref) + tm_score_aligned(a, bt, n_mob)
    if s2 > best_score {
      best_score = s2
      best_ref = rref
      best_mob = rmob
      best_iters = it
    }
  }
  // 最终叠合与打分
  let a = tms_pick(ref_pts, best_ref)
  let b = tms_pick(mob_pts, best_mob)
  let r = qs_superimpose(a, b)
  let mob_t = qs_apply_transform(mob_pts, r.rotation, r.translation)
  let picked_t = tms_pick(mob_t, best_mob)
  let dists = tms_pair_dists(a, picked_t)
  TmAlignResult::{
    tm_ref: tm_score_aligned(a, picked_t, n_ref),
    tm_mob: tm_score_aligned(a, picked_t, n_mob),
    rmsd: r.rmsd,
    n_aligned: best_ref.length(),
    ref_map: best_ref,
    mob_map: best_mob,
    rotation: r.rotation,
    translation: r.translation,
    aligned_dists: dists,
    ref_len: n_ref,
    mob_len: n_mob,
    iterations: best_iters,
  }
}

///|
/// 批量 TM-align: refs × mobs 全对齐, results[i][j] = tm_align(refs[i], mobs[j]).
pub fn tm_align_batch(
  refs : Array[Array[QsPoint]],
  mobs : Array[Array[QsPoint]],
) -> Array[Array[TmAlignResult]] {
  let out : Array[Array[TmAlignResult]] = Array(capacity=refs.length())
  for r in refs {
    let row : Array[TmAlignResult] = Array(capacity=mobs.length())
    for m in mobs {
      row.push(tm_align(r, m))
    }
    out.push(row)
  }
  out
}

///|
/// 结构集合的对称 TM-score 相似度矩阵 (对角 1.0, 非对角为双方向 TM 均值).
pub fn tm_similarity_matrix(
  structs : Array[Array[QsPoint]],
) -> Array[Array[Double]] {
  let n = structs.length()
  let m : Array[Array[Double]] = Array(capacity=n)
  let mut i = 0
  while i < n {
    m.push(Array::make(n.to_int(), 0.0))
    i = i + 1
  }
  i = 0
  while i < n {
    m[i][i] = 1.0
    let mut j = i + 1
    while j < n {
      let r = tm_align(structs[i], structs[j])
      let sym = (r.tm_ref + r.tm_mob) / 2.0
      m[i][j] = sym
      m[j][i] = sym
      j = j + 1
    }
    i = i + 1
  }
  m
}

// ---------------------------------------------------------------------------
// 折叠类型聚类
// ---------------------------------------------------------------------------

///|
/// 一个折叠簇: 成员结构索引 + medoid 表征 + 簇内平均 TM.
pub(all) struct TmsFoldCluster {
  /// 成员结构索引 (升序).
  members : Array[Int32]
  /// 簇表征 (medoid): 簇内与其他成员平均 TM 最高的成员索引.
  representative : Int32
  /// 簇内全部成员对的平均 TM-score (单成员簇为 1.0).
  mean_tm : Double
}

///|
/// 折叠聚类结果.
pub(all) struct TmsFoldClustering {
  /// 簇列表 (按最小成员索引排序).
  clusters : Array[TmsFoldCluster]
  /// 每个结构的簇号 (0-based, 按簇首现顺序).
  labels : Array[Int32]
  /// 对称 TM 相似度矩阵.
  tm_matrix : Array[Array[Double]]
}

///|
/// 簇内 medoid 与全对平均 TM.
fn tms_medoid(
  tm : Array[Array[Double]],
  members : Array[Int32],
) -> (Int32, Double) {
  let k = members.length()
  if k == 1 {
    return (members[0], 1.0)
  }
  let mut rep = members[0]
  let mut rep_avg = -1.0
  let mut sum_all = 0.0
  let mut n_pairs = 0
  let mut a = 0
  while a < k {
    let mut sum_a = 0.0
    let mut b = 0
    while b < k {
      if b != a {
        let v = tm[members[a]][members[b]]
        sum_a = sum_a + v
        if b > a {
          sum_all = sum_all + v
          n_pairs = n_pairs + 1
        }
      }
      b = b + 1
    }
    let avg = sum_a / (k - 1).to_double()
    if avg > rep_avg {
      rep_avg = avg
      rep = members[a]
    }
    a = a + 1
  }
  let mean = if n_pairs == 0 { 1.0 } else { sum_all / n_pairs.to_double() }
  (rep, mean)
}

///|
/// average-linkage 阈值合并聚类 (与 cluster.mbt 同语义, 距离 ≤ threshold 合并).
/// 返回每结构的簇标签 (簇代表 = 最小成员索引).
fn tms_avg_linkage_labels(
  dist : Array[Array[Double]],
  threshold : Double,
) -> Array[Int32] {
  let n = dist.length()
  let labels : Array[Int32] = Array::make(n.to_int(), 0)
  let mut i = 0
  while i < n {
    labels[i] = i
    i = i + 1
  }
  let mut merged = true
  while merged {
    merged = false
    // 当前活跃簇 (唯一标签, 升序)
    let seen : Map[Int32, Bool] = Map([])
    let active : Array[Int32] = []
    i = 0
    while i < n {
      let l = labels[i]
      if !(seen.get(l) is Some(_)) {
        seen.set(l, true)
        active.push(l)
      }
      i = i + 1
    }
    active.sort_by(fn(a, b) { if a < b { -1 } else if a > b { 1 } else { 0 } })
    let mut best_avg = 1.0e30
    let mut best_a = -1
    let mut best_b = -1
    let mut p = 0
    while p < active.length() {
      let mut q = p + 1
      while q < active.length() {
        let mut sum = 0.0
        let mut cnt = 0
        i = 0
        while i < n {
          if labels[i] == active[p] {
            let mut j = 0
            while j < n {
              if labels[j] == active[q] {
                sum = sum + dist[i][j]
                cnt = cnt + 1
              }
              j = j + 1
            }
          }
          i = i + 1
        }
        if cnt > 0 {
          let avg = sum / cnt.to_double()
          if avg < best_avg {
            best_avg = avg
            best_a = active[p]
            best_b = active[q]
          }
        }
        q = q + 1
      }
      p = p + 1
    }
    if best_a >= 0 && best_avg <= threshold {
      i = 0
      while i < n {
        if labels[i] == best_b {
          labels[i] = best_a
        }
        i = i + 1
      }
      merged = true
    }
  }
  labels
}

///|
/// 按折叠类型聚类结构集合: TM 矩阵 → 距离 1−TM → average-linkage 阈值合并.
///
/// `cutoff` 为 TM 相似阈值 (默认 0.5): 双向平均 TM ≥ cutoff 的结构趋于同簇,
/// 越高越严格 (簇越多). 返回簇列表 (medoid 表征)、逐结构簇号与 TM 矩阵.
pub fn tm_fold_clusters(
  structs : Array[Array[QsPoint]],
  cutoff~ : Double = 0.5,
) -> TmsFoldClustering {
  let n = structs.length()
  let tm = tm_similarity_matrix(structs)
  if n == 0 {
    return TmsFoldClustering::{ clusters: [], labels: [], tm_matrix: tm, }
  }
  let dist : Array[Array[Double]] = Array(capacity=n)
  let mut i = 0
  while i < n {
    let row : Array[Double] = Array::make(n.to_int(), 0.0)
    let mut j = 0
    while j < n {
      row[j] = 1.0 - tm[i][j]
      j = j + 1
    }
    dist.push(row)
    i = i + 1
  }
  let raw_labels = tms_avg_linkage_labels(dist, 1.0 - cutoff)
  // 簇收集: label → members (i 升序遍历天然有序)
  let groups : Map[Int32, Array[Int32]] = Map([])
  i = 0
  while i < n {
    match groups.get(raw_labels[i]) {
      Some(members) => members.push(i)
      None => groups.set(raw_labels[i], [i])
    }
    i = i + 1
  }
  // 簇按最小成员索引排序 (label 即最小成员索引, 天然升序枚举)
  let keys : Array[Int32] = []
  for kv in groups {
    keys.push(kv.0)
  }
  keys.sort_by(fn(a, b) { if a < b { -1 } else if a > b { 1 } else { 0 } })
  let clusters : Array[TmsFoldCluster] = Array(capacity=keys.length())
  let labels : Array[Int32] = Array::make(n.to_int(), 0)
  let mut ci = 0
  for key in keys {
    let members = match groups.get(key) {
      Some(m) => m
      None => []
    }
    let (rep, mean) = tms_medoid(tm, members)
    clusters.push(TmsFoldCluster::{
      members,
      representative: rep,
      mean_tm: mean,
    })
    for m in members {
      labels[m] = ci
    }
    ci = ci + 1
  }
  TmsFoldClustering::{ clusters, labels, tm_matrix: tm, }
}

// ---------------------------------------------------------------------------
// 近邻搜索
// ---------------------------------------------------------------------------

///|
/// 一个结构库近邻: 库索引 + 双方向 TM + 对称 TM + RMSD + 对齐残基数.
pub(all) struct TmsNeighbor {
  /// 库中结构索引.
  index : Int32
  /// 以 query 残基数归一的 TM-score.
  tm : Double
  /// 双方向 TM 均值.
  tm_sym : Double
  /// 对齐残基 RMSD (Å).
  rmsd : Double
  /// 对齐残基对数.
  n_aligned : Int32
}

///|
/// 近邻搜索: query 结构在结构库中的 top-k TM 近邻 (以 query 归一的 TM 降序,
/// 并列时按库索引升序).
pub fn tm_neighbor_search(
  query : Array[QsPoint],
  library : Array[Array[QsPoint]],
  k~ : Int32 = 5,
) -> Array[TmsNeighbor] {
  let cands : Array[TmsNeighbor] = Array(capacity=library.length())
  let mut j = 0
  while j < library.length() {
    let r = tm_align(query, library[j])
    cands.push(TmsNeighbor::{
      index: j,
      tm: r.tm_ref,
      tm_sym: (r.tm_ref + r.tm_mob) / 2.0,
      rmsd: r.rmsd,
      n_aligned: r.n_aligned,
    })
    j = j + 1
  }
  cands.sort_by(fn(a, b) {
    if a.tm > b.tm {
      -1
    } else if a.tm < b.tm {
      1
    } else if a.index < b.index {
      -1
    } else if a.index > b.index {
      1
    } else {
      0
    }
  })
  let out : Array[TmsNeighbor] = []
  let lim = if k < cands.length() { k } else { cands.length() }
  let mut t = 0
  while t < lim {
    out.push(cands[t])
    t = t + 1
  }
  out
}

// ---------------------------------------------------------------------------
// AtomArray 层 API
// ---------------------------------------------------------------------------

///|
/// 提取逐残基 CA 坐标 (每残基首个 "CA" 原子, 无 CA 残基跳过).
/// 返回索引即"含 CA 残基"的顺序号.
pub fn AtomArray::ca_qpoints(self : AtomArray) -> Array[QsPoint] {
  let starts = self.get_residue_starts()
  let n_res = starts.length()
  let out : Array[QsPoint] = Array(capacity=n_res)
  let mut i = 0
  while i < n_res {
    let s = starts[i]
    let e = if i + 1 < n_res { starts[i + 1] } else { self.len() }
    let mut found = false
    let mut j = s
    while j < e && !found {
      if self.names[j] == "CA" {
        let c = self.coords[j]
        out.push(QsPoint::new(c.x, c.y, c.z))
        found = true
      }
      j = j + 1
    }
    i = i + 1
  }
  out
}

///|
/// CA 级 TM-align: self 作为 mobile 叠合到参考 `other` (与 superimpose_to
/// 的 self→target 语义一致). 映射索引为两结构的 CA 序号.
pub fn AtomArray::tm_align_to(
  self : AtomArray,
  other : AtomArray,
) -> TmAlignResult {
  tm_align(other.ca_qpoints(), self.ca_qpoints())
}

///|
/// AtomArray 集合的对称 TM 相似度矩阵 (CA 级).
pub fn AtomArray::tm_similarity_matrix(
  list : Array[AtomArray],
) -> Array[Array[Double]] {
  let coords : Array[Array[QsPoint]] = Array(capacity=list.length())
  for a in list {
    coords.push(a.ca_qpoints())
  }
  tm_similarity_matrix(coords)
}

///|
/// AtomArray 集合的折叠聚类 (CA 级).
pub fn AtomArray::tm_fold_clusters(
  list : Array[AtomArray],
  cutoff~ : Double = 0.5,
) -> TmsFoldClustering {
  let coords : Array[Array[QsPoint]] = Array(capacity=list.length())
  for a in list {
    coords.push(a.ca_qpoints())
  }
  tm_fold_clusters(coords, cutoff~)
}

///|
/// 近邻检索: self (query) 在 AtomArray 结构库中的 top-k TM 近邻 (CA 级).
pub fn AtomArray::tm_search(
  self : AtomArray,
  library : Array[AtomArray],
  k~ : Int32 = 5,
) -> Array[TmsNeighbor] {
  tm_neighbor_search(
    self.ca_qpoints(),
    library.map(fn(a) { a.ca_qpoints() }),
    k~,
  )
}

// ---------------------------------------------------------------------------
// SVG 可视化
// ---------------------------------------------------------------------------

///|
/// 折叠聚类热图 SVG: n×n TM 矩阵蓝白红发散着色 + 簇块描边 + 色条.
/// `names` 提供行列标注 (可选, 超长截断).
pub fn tm_plot_fold_clusters(
  clustering : TmsFoldClustering,
  names~ : Array[String] = [],
  width~ : Int32 = 480,
  height~ : Int32 = 470,
) -> String {
  let sb = StringBuilder()
  sb.write_string(dkp_svg_open(width, height))
  let tm = clustering.tm_matrix
  let n = tm.length()
  if n == 0 {
    sb.write_string("</svg>\n")
    return sb.to_string()
  }
  let cell_w = (width.to_double() - 90.0) / n.to_double()
  let cell_h = (height.to_double() - 120.0) / n.to_double()
  let cell = if cell_w < cell_h {
    if cell_w < 4.0 {
      4.0
    } else {
      cell_w
    }
  } else if cell_h < 4.0 {
    4.0
  } else {
    cell_h
  }
  let ox = 46.0
  let oy = 26.0
  // 矩阵格子
  let mut i = 0
  while i < n {
    let mut j = 0
    while j < n {
      sb.write_string(
        "<rect x=\"" +
        tms_fmt1(ox + j.to_double() * cell) +
        "\" y=\"" +
        tms_fmt1(oy + i.to_double() * cell) +
        "\" width=\"" +
        tms_fmt2(cell) +
        "\" height=\"" +
        tms_fmt2(cell) +
        "\" fill=\"" +
        tms_heat_color(tm[i][j]) +
        "\"/>\n",
      )
      j = j + 1
    }
    i = i + 1
  }
  // 簇块描边 (沿对角线的方框)
  let colors = tms_cluster_colors()
  let mut ci = 0
  for c in clustering.clusters {
    let color = colors[ci % colors.length()]
    let lo = c.members[0]
    let hi = c.members[c.members.length() - 1]
    sb.write_string(
      "<rect x=\"" +
      tms_fmt1(ox + lo.to_double() * cell) +
      "\" y=\"" +
      tms_fmt1(oy + lo.to_double() * cell) +
      "\" width=\"" +
      tms_fmt1((hi - lo + 1).to_double() * cell) +
      "\" height=\"" +
      tms_fmt1((hi - lo + 1).to_double() * cell) +
      "\" fill=\"none\" stroke=\"" +
      color +
      "\" stroke-width=\"1.8\"/>\n",
    )
    ci = ci + 1
  }
  // 行/列标注
  if names.length() >= n && n <= 32 {
    i = 0
    while i < n {
      let mut label = names[i]
      if label.length() > 6 {
        let mut cut = ""
        let mut c = 0
        while c < 6 {
          cut = cut + label.unsafe_get(c).unsafe_to_char().to_string()
          c = c + 1
        }
        label = cut
      }
      sb.write_string(
        "<text x=\"" +
        tms_fmt1(ox + i.to_double() * cell + cell / 2.0) +
        "\" y=\"" +
        tms_fmt1(oy - 3.0) +
        "\" font-size=\"7\" text-anchor=\"end\" transform=\"rotate(-90 " +
        tms_fmt1(ox + i.to_double() * cell + cell / 2.0) +
        " " +
        tms_fmt1(oy - 3.0) +
        ")\">" +
        label +
        "</text>\n",
      )
      sb.write_string(
        "<text x=\"" +
        tms_fmt1(ox - 3.0) +
        "\" y=\"" +
        tms_fmt1(oy + i.to_double() * cell + cell / 2.0 + 2.5) +
        "\" font-size=\"7\" text-anchor=\"end\">" +
        label +
        "</text>\n",
      )
      i = i + 1
    }
  }
  // 色条
  let bar_x = ox
  let bar_y = height.to_double() - 34.0
  let bar_w = 160.0
  let mut t = 0
  while t < 40 {
    let frac = t.to_double() / 40.0
    sb.write_string(
      "<rect x=\"" +
      tms_fmt1(bar_x + frac * bar_w) +
      "\" y=\"" +
      tms_fmt1(bar_y) +
      "\" width=\"" +
      tms_fmt2(bar_w / 40.0 + 0.5) +
      "\" height=\"10\" fill=\"" +
      tms_heat_color(frac) +
      "\"/>\n",
    )
    t = t + 1
  }
  sb.write_string(
    "<text x=\"" +
    tms_fmt1(bar_x) +
    "\" y=\"" +
    tms_fmt1(bar_y + 22.0) +
    "\" font-size=\"9\">0.0</text>\n" +
    "<text x=\"" +
    tms_fmt1(bar_x + bar_w / 2.0 - 8.0) +
    "\" y=\"" +
    tms_fmt1(bar_y + 22.0) +
    "\" font-size=\"9\">0.5</text>\n" +
    "<text x=\"" +
    tms_fmt1(bar_x + bar_w - 14.0) +
    "\" y=\"" +
    tms_fmt1(bar_y + 22.0) +
    "\" font-size=\"9\">1.0</text>\n" +
    "<text x=\"" +
    tms_fmt1(bar_x + bar_w + 10.0) +
    "\" y=\"" +
    tms_fmt1(bar_y + 9.0) +
    "\" font-size=\"9\">TM-score</text>\n" +
    "<text x=\"8\" y=\"16\" font-size=\"11\">fold clustering (" +
    clustering.clusters.length().to_string() +
    " clusters, n=" +
    n.to_string() +
    ")</text>\n",
  )
  sb.write_string("</svg>\n")
  sb.to_string()
}

///|
/// 检索条形图 SVG: query 的 top-k 近邻 TM 水平条形图 (0.5 阈值虚线).
pub fn tm_plot_search(
  neighbors : Array[TmsNeighbor],
  query_name~ : String = "query",
  width~ : Int32 = 460,
  height~ : Int32 = 320,
) -> String {
  let sb = StringBuilder()
  sb.write_string(dkp_svg_open(width, height))
  let n = neighbors.length()
  sb.write_string(
    "<text x=\"8\" y=\"16\" font-size=\"11\">neighbors of " +
    query_name +
    " (top-" +
    n.to_string() +
    " TM)</text>\n",
  )
  if n == 0 {
    sb.write_string("</svg>\n")
    return sb.to_string()
  }
  let colors = tms_cluster_colors()
  let x0 = 96.0
  let bar_max = width.to_double() - 210.0
  let mut rank = 0
  for nb in neighbors {
    let y = 34.0 + rank.to_double() * 26.0
    let color = colors[rank % colors.length()]
    sb.write_string(
      "<text x=\"8\" y=\"" +
      tms_fmt1(y + 12.0) +
      "\" font-size=\"10\">#" +
      (rank + 1).to_string() +
      " idx=" +
      nb.index.to_string() +
      "</text>\n" +
      "<rect x=\"" +
      tms_fmt1(x0) +
      "\" y=\"" +
      tms_fmt1(y) +
      "\" width=\"" +
      tms_fmt1(nb.tm * bar_max) +
      "\" height=\"16\" fill=\"" +
      color +
      "\" fill-opacity=\"0.85\"/>\n" +
      "<text x=\"" +
      tms_fmt1(x0 + nb.tm * bar_max + 5.0) +
      "\" y=\"" +
      tms_fmt1(y + 12.0) +
      "\" font-size=\"9\">TM=" +
      tms_fmt2(nb.tm) +
      " rmsd=" +
      tms_fmt1(nb.rmsd) +
      " n=" +
      nb.n_aligned.to_string() +
      "</text>\n",
    )
    rank = rank + 1
  }
  // 0.5 阈值虚线
  let cx = x0 + 0.5 * bar_max
  sb.write_string(
    "<line x1=\"" +
    tms_fmt1(cx) +
    "\" y1=\"30\" x2=\"" +
    tms_fmt1(cx) +
    "\" y2=\"" +
    tms_fmt1(34.0 + n.to_double() * 26.0) +
    "\" stroke=\"#888888\" stroke-dasharray=\"4 3\"/>\n" +
    "<text x=\"" +
    tms_fmt1(cx - 14.0) +
    "\" y=\"" +
    tms_fmt1(34.0 + n.to_double() * 26.0 + 12.0) +
    "\" font-size=\"9\" fill=\"#888888\">0.5</text>\n",
  )
  sb.write_string("</svg>\n")
  sb.to_string()
}

///|
/// 对齐距离 profile SVG: 对齐残基的 ref–mobile 距离折线 + d0 参考虚线.
pub fn tm_plot_alignment(
  result : TmAlignResult,
  ref_name~ : String = "ref",
  mob_name~ : String = "mobile",
  width~ : Int32 = 480,
  height~ : Int32 = 300,
) -> String {
  let sb = StringBuilder()
  sb.write_string(dkp_svg_open(width, height))
  sb.write_string(
    "<text x=\"8\" y=\"16\" font-size=\"11\">" +
    ref_name +
    " vs " +
    mob_name +
    " — aligned distances (n=" +
    result.n_aligned.to_string() +
    ", TM=" +
    tms_fmt2(result.symmetric_tm()) +
    ", RMSD=" +
    tms_fmt2(result.rmsd) +
    ")</text>\n",
  )
  let n = result.aligned_dists.length()
  if n == 0 {
    sb.write_string("</svg>\n")
    return sb.to_string()
  }
  let d0 = tm_score_d0(
    if result.ref_len > result.mob_len {
      result.ref_len
    } else {
      result.mob_len
    },
  )
  let mut dmax = 0.0
  for d in result.aligned_dists {
    if d > dmax {
      dmax = d
    }
  }
  if dmax < d0 {
    dmax = d0
  }
  let y_max = dmax * 1.25
  let ox = 46.0
  let oy = 26.0
  let plot_w = width.to_double() - ox - 16.0
  let plot_h = height.to_double() - oy - 40.0
  let denom = if n - 1 > 0 { (n - 1).to_double() } else { 1.0 }
  let px = fn(k : Int32) -> Double { ox + k.to_double() * plot_w / denom }
  let py = fn(d : Double) -> Double { oy + (1.0 - d / y_max) * plot_h }
  // d0 参考虚线
  sb.write_string(
    "<line x1=\"" +
    tms_fmt1(ox) +
    "\" y1=\"" +
    tms_fmt1(py(d0)) +
    "\" x2=\"" +
    tms_fmt1(ox + plot_w) +
    "\" y2=\"" +
    tms_fmt1(py(d0)) +
    "\" stroke=\"#B2182B\" stroke-dasharray=\"5 3\"/>\n" +
    "<text x=\"" +
    tms_fmt1(ox + plot_w - 40.0) +
    "\" y=\"" +
    tms_fmt1(py(d0) - 3.0) +
    "\" font-size=\"9\" fill=\"#B2182B\">d0=" +
    tms_fmt2(d0) +
    "</text>\n",
  )
  // 距离折线
  let mut points = ""
  let mut k = 0
  while k < n {
    if k > 0 {
      points = points + " "
    }
    points = points +
      tms_fmt1(px(k)) +
      "," +
      tms_fmt1(py(result.aligned_dists[k]))
    k = k + 1
  }
  sb.write_string(
    "<polyline points=\"" +
    points +
    "\" fill=\"none\" stroke=\"#2166AC\" stroke-width=\"1.4\"/>\n",
  )
  // x 轴刻度
  let mut t = 0
  while t <= 4 {
    let frac = t.to_double() / 4.0
    let tick = @math.floor(frac * (n - 1).to_double() + 0.5).to_int()
    sb.write_string(
      "<text x=\"" +
      tms_fmt1(ox + frac * plot_w) +
      "\" y=\"" +
      tms_fmt1(height.to_double() - 24.0) +
      "\" font-size=\"9\" text-anchor=\"middle\">" +
      tick.to_string() +
      "</text>\n",
    )
    t = t + 1
  }
  sb.write_string(
    "<text x=\"" +
    tms_fmt1(ox + plot_w / 2.0) +
    "\" y=\"" +
    tms_fmt1(height.to_double() - 8.0) +
    "\" font-size=\"9\" text-anchor=\"middle\">aligned residue</text>\n",
  )
  sb.write_string("</svg>\n")
  sb.to_string()
}
