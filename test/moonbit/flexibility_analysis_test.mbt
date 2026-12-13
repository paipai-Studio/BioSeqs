///|
/// Tests for flexibility_analysis: aligned RMSF, residue aggregation,
/// flexible-segment detection, RMSF↔B-factor correlation, trajectory PCA
/// (variance/cosine content/mobility), and the free energy landscape.

// --- fixtures ---------------------------------------------------------------

///|
/// 直螺旋 (Vector3), 复用 structure_search 的理想 α 螺旋 fixture.
fn flx_test_helix(n : Int32) -> Array[@src.Vector3] {
  let qs = @src.tms_sample_helix(n)
  let out : Array[@src.Vector3] = Array(capacity=qs.length())
  for p in qs {
    out.push(@src.Vector3::new(p.x, p.y, p.z))
  }
  out
}

///|
/// 铰链弯曲螺旋: 残基 n/2 之后的段绕铰链点旋转 (绕 x 轴).
fn flx_test_bent_helix(n : Int32) -> Array[@src.Vector3] {
  let pts = flx_test_helix(n)
  let half = (n / 2).to_int()
  let bend = 25.0 * 0.017453292519943295
  let h = pts[half]
  let out : Array[@src.Vector3] = Array(capacity=pts.length())
  let mut i = 0
  while i < pts.length() {
    if i < half {
      out.push(pts[i])
    } else {
      let dy = pts[i].y - h.y
      let dz = pts[i].z - h.z
      out.push(
        @src.Vector3::new(
          pts[i].x,
          h.y + dy * @math.cos(bend) - dz * @math.sin(bend),
          h.z + dy * @math.sin(bend) + dz * @math.cos(bend),
        ),
      )
    }
    i = i + 1
  }
  out
}

///|
/// 确定性低频噪声 (相邻残基相关, 模拟构象波动).
fn flx_test_noise(
  pts : Array[@src.Vector3],
  amp : Double,
  seed : Int32,
) -> Array[@src.Vector3] {
  let out : Array[@src.Vector3] = Array(capacity=pts.length())
  let mut i = 0
  while i < pts.length() {
    let t = i.to_double() * 0.35 + seed.to_double() * 0.25
    out.push(
      @src.Vector3::new(
        pts[i].x + amp * @math.sin(t),
        pts[i].y + amp * @math.sin(t * 1.3 + 1.1),
        pts[i].z + amp * @math.sin(t * 0.8 + 2.3),
      ),
    )
    i = i + 1
  }
  out
}

///|
/// 两态合成轨迹: 前 half 帧 state A (直螺旋), 后 half 帧 state B (弯曲),
/// 中间线性过渡; 带噪声与随机朝向.
fn flx_test_two_state_traj(n_frames : Int32) -> Array[Array[@src.Vector3]] {
  // 每帧独立噪声 (seed=f): 模拟真实轨迹的逐帧差异, 保证协方差满秩
  let half = (n_frames / 2).to_int()
  let frames : Array[Array[@src.Vector3]] = []
  let mut f = 0
  while f < n_frames {
    let base = if f < half {
      flx_test_helix(20)
    } else {
      flx_test_bent_helix(20)
    }
    frames.push(flx_test_noise(base, 0.15, f))
    f = f + 1
  }
  frames
}

///|
/// 构造一个只含 CA 的 AtomArray 帧.
fn flx_test_ca_frame(pts : Array[@src.Vector3]) -> @src.AtomArray {
  let atoms : Array[@src.Atom] = Array(capacity=pts.length())
  let mut i = 0
  while i < pts.length() {
    atoms.push(
      @src.Atom::new(
        name="CA",
        coord=pts[i],
        resname="ALA",
        resseq=i + 1,
        element="C",
      ),
    )
    i = i + 1
  }
  @src.AtomArray::from_atoms(atoms)
}

// --- RMSF -------------------------------------------------------------------

///|
test "flx_rmsf_aligned_identity" {
  let coords = flx_test_helix(20)
  let frames : Array[Array[@src.Vector3]] = []
  let mut f = 0
  while f < 8 {
    frames.push(coords)
    f = f + 1
  }
  let r = @src.flx_rmsf_aligned(frames)
  assert_eq(r.n_frames, 8)
  assert_eq(r.n_atoms, 20)
  assert_eq(r.rmsf_per_atom.length(), 20)
  for v in r.rmsf_per_atom {
    assert_true(v < 1.0e-9)
  }
  for d in r.frame_rmsds {
    assert_true(d < 1.0e-9)
  }
}

///|
test "flx_rmsf_aligned_hinge_motion" {
  // 残基 8-11 摆动 ±3 Å, 其余残基静止
  let base = flx_test_helix(20)
  let frames : Array[Array[@src.Vector3]] = []
  let mut f = 0
  while f < 16 {
    let frame : Array[@src.Vector3] = Array(capacity=20)
    let wobble = 3.0 * @math.sin(2.0 * @math.PI * f.to_double() / 16.0)
    let mut i = 0
    while i < 20 {
      if i == 9 || i == 10 {
        frame.push(@src.Vector3::new(base[i].x + wobble, base[i].y, base[i].z))
      } else {
        frame.push(base[i])
      }
      i = i + 1
    }
    frames.push(frame)
    f = f + 1
  }
  let r = @src.flx_rmsf_aligned(frames)
  // 摆动区 RMSF 显著大于静止区
  let rmsf_wobble = (r.rmsf_per_atom[9] + r.rmsf_per_atom[10]) / 2.0
  let rmsf_static = (r.rmsf_per_atom[0] + r.rmsf_per_atom[18]) / 2.0
  assert_true(rmsf_wobble > 1.5)
  assert_true(rmsf_static < 1.0)
  assert_true(rmsf_wobble > 2.5 * rmsf_static)
}

///|
test "flx_rmsf_per_residue_aggregation" {
  // 3 残基: 残基 1 (原子 0), 残基 2 (原子 1-2), 残基 3 (原子 3)
  let rmsf = [1.0, 2.0, 4.0, 6.0]
  let groups : Array[Array[Int32]] = [[0], [1, 2], [3]]
  let per_res = @src.flx_rmsf_per_residue(rmsf, groups)
  assert_eq(per_res.length(), 3)
  assert_true(@moonbit.assert_close_e6(per_res[0], 1.0))
  assert_true(@moonbit.assert_close_e6(per_res[1], 3.0))
  assert_true(@moonbit.assert_close_e6(per_res[2], 6.0))
}

///|
test "flx_flexible_segments_detection" {
  // 残基 5-7 超阈值 (连续段), 残基 12 单独一段
  let res_ids : Array[Int32] = []
  let rmsf : Array[Double] = []
  let mut i = 0
  while i < 20 {
    res_ids.push(i + 1)
    rmsf.push(0.5)
    i = i + 1
  }
  rmsf[5] = 2.5
  rmsf[6] = 3.0
  rmsf[7] = 2.2
  rmsf[12] = 2.8
  let segs = @src.flx_flexible_segments(res_ids, rmsf)
  // 默认阈值 mean+std: 0.5 基线 + 4 个高点
  assert_true(segs.length() >= 1)
  // 至少有一个段覆盖 5-7
  let mut found_hinge = false
  for s in segs {
    if s.start_res == 6 && s.end_res == 8 {
      found_hinge = true
      assert_true(s.length == 3)
      assert_true(@moonbit.assert_close_e6(s.peak_rmsf, 3.0))
    }
  }
  assert_true(found_hinge)
  // 空输入
  assert_true(@src.flx_flexible_segments([], []).length() == 0)
}

///|
test "flx_bfactor_correlation_positive" {
  // B-factor 与 RMSF 线性相关 → 两种秩相关都接近 1
  let rmsf : Array[Double] = [0.5, 0.8, 1.1, 1.4, 1.7, 2.0, 2.3, 2.6]
  let bfac : Array[Double] = [10.0, 15.0, 21.0, 27.0, 34.0, 40.0, 46.0, 52.0]
  let (r, rho) = @src.flx_bfactor_correlation(rmsf, bfac)
  assert_true(r > 0.98)
  assert_true(rho > 0.98)
  // 反相关
  let (r2, _) = @src.flx_bfactor_correlation(rmsf, [
    8.0, 6.0, 5.0, 4.0, 3.0, 2.5, 2.0, 1.0,
  ])
  assert_true(r2 < -0.95)
  // 常数输入 → 0
  let (r3, rho3) = @src.flx_bfactor_correlation(rmsf, [
    1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
  ])
  assert_true(@moonbit.assert_close_e6(r3, 0.0))
  assert_true(@moonbit.assert_close_e6(rho3, 0.0))
}

// --- PCA --------------------------------------------------------------------

///|
test "flx_pca_two_state_separation" {
  let frames = flx_test_two_state_traj(20)
  let pca = @src.flx_pca(frames, n_modes=2)
  assert_eq(pca.n_frames, 20)
  assert_eq(pca.n_atoms, 20)
  assert_true(pca.rotated)
  assert_true(pca.eigenvalues.length() >= 1)
  // PC1 方差占比大于 PC2 (满秩轨迹)
  assert_true(
    pca.variance_explained[0] >
    (if pca.variance_explained.length() > 1 {
      pca.variance_explained[1]
    } else {
      0.0
    }),
  )
  // 两态在 PC1 上分离
  let half = 10
  let mut sum_a = 0.0
  let mut sum_b = 0.0
  let mut f = 0
  for row in pca.projections {
    if row.length() >= 2 {
      if f < half {
        sum_a = sum_a + row[0]
      } else {
        sum_b = sum_b + row[0]
      }
    }
    f = f + 1
  }
  let diff_pc1 = if sum_a > sum_b { sum_a - sum_b } else { sum_b - sum_a }
  // PC2 均值差 (应小)
  let mut sum_a2 = 0.0
  let mut sum_b2 = 0.0
  f = 0
  for row in pca.projections {
    if row.length() >= 2 {
      if f < half {
        sum_a2 = sum_a2 + row[1]
      } else {
        sum_b2 = sum_b2 + row[1]
      }
    }
    f = f + 1
  }
  let diff_pc2 = if sum_a2 > sum_b2 { sum_a2 - sum_b2 } else { sum_b2 - sum_a2 }
  assert_true(diff_pc1 > diff_pc2)
  // mode mobility
  let mob = pca.mode_mobility(mode=1)
  assert_eq(mob.length(), 20)
  let mut mob_sum = 0.0
  for m in mob {
    mob_sum = mob_sum + m
  }
  assert_true(mob_sum > 0.99 && mob_sum < 1.01)
}

///|
test "flx_pca_edge_cases" {
  // 单帧 → 空
  let frames = flx_test_two_state_traj(1)
  let pca = @src.flx_pca(frames)
  assert_eq(pca.n_atoms, 0)
  assert_eq(pca.projections.length(), 0)
}

///|
test "flx_cosine_content_values" {
  // 纯 cos(2πt/T) 投影 → C1 = 1
  let t_len = 40
  let cos_proj : Array[Double] = []
  let mut t = 0
  while t < t_len {
    cos_proj.push(@math.cos(2.0 * @math.PI * t.to_double() / t_len.to_double()))
    t = t + 1
  }
  let c1 = @src.flx_cosine_content(cos_proj)
  assert_true(c1 > 0.999)
  // C2 对 cos(4πt/T) 投影
  let c2_of_same = @src.flx_cosine_content(cos_proj, mode=2)
  assert_true(c2_of_same < 0.05)
  // 线性漂移投影 (确定性扩散信号) → C1 中低
  let lin_proj : Array[Double] = []
  t = 0
  while t < t_len {
    lin_proj.push(t.to_double())
    t = t + 1
  }
  let c1_lin = @src.flx_cosine_content(lin_proj)
  assert_true(c1_lin < 0.6)
}

// --- FEL --------------------------------------------------------------------

///|
test "flx_fel_two_basins" {
  // CV1 双峰 ±5, CV2 弱噪声 → 两盆地
  let cv1 : Array[Double] = []
  let cv2 : Array[Double] = []
  let mut i = 0
  while i < 40 {
    if i < 20 {
      cv1.push(-5.0 + 0.2 * @src.tms_sample_helix(1)[0].x)
    } else {
      cv1.push(5.0 - 0.2 * @src.tms_sample_helix(1)[0].x)
    }
    cv2.push(0.5 * @math.sin(i.to_double() * 1.7))
    i = i + 1
  }
  let fel = @src.flx_fel(cv1, cv2, bins=30, energy_unit="kBT")
  assert_eq(fel.n_frames, 40)
  assert_eq(fel.n_bins, 30)
  // 基态能量为 0
  assert_true(@moonbit.assert_close_e6(fel.min_energy, 0.0))
  // 双盆地
  let minima = @src.flx_fel_minima(fel, barrier=2.0)
  assert_true(minima.length() >= 2)
  // 全局极小能量为 0
  assert_true(@moonbit.assert_close_e6(minima[0].energy, 0.0))
  // 两盆地中心分别落在 CV1 两峰附近
  let low1 = if minima[0].cv1 < 0.0 { minima[0].cv1 } else { minima[1].cv1 }
  let high1 = if minima[0].cv1 < 0.0 { minima[1].cv1 } else { minima[0].cv1 }
  assert_true(low1 < -2.0)
  assert_true(high1 > 2.0)
  assert_true(minima[0].basin_size > 0)
}

///|
test "flx_fel_single_basin" {
  // 中心密集分布 → 单盆地景观
  let cv1 : Array[Double] = []
  let cv2 : Array[Double] = []
  let mut i = 0
  while i < 200 {
    cv1.push(@math.sin(i.to_double() * 0.31) * 0.5)
    cv2.push(@math.sin(i.to_double() * 0.73) * 0.5)
    i = i + 1
  }
  let fel = @src.flx_fel(cv1, cv2, bins=20, energy_unit="kBT")
  let minima = @src.flx_fel_minima(fel, barrier=2.0)
  assert_true(minima.length() >= 1)
  assert_true(minima[0].energy == 0.0)
  assert_true(minima[0].basin_size > 5)
}

///|
test "flx_fel_energy_units" {
  let cv1 : Array[Double] = [0.0, 1.0, 2.0, 3.0, 4.0]
  let cv2 : Array[Double] = [0.0, 0.5, 1.0, 1.5, 2.0]
  let fel_kbt = @src.flx_fel(
    cv1,
    cv2,
    bins=10,
    energy_unit="kBT",
    temperature=300.0,
  )
  let fel_kcal = @src.flx_fel(
    cv1,
    cv2,
    bins=10,
    energy_unit="kcal/mol",
    temperature=300.0,
  )
  let fel_kj = @src.flx_fel(
    cv1,
    cv2,
    bins=10,
    energy_unit="kJ/mol",
    temperature=300.0,
  )
  // kBT=1, kcal ≈ 0.5932, kJ ≈ 2.494
  assert_true(@moonbit.assert_close_e6(fel_kbt.kbt, 1.0))
  assert_true(fel_kcal.kbt > 0.59 && fel_kcal.kbt < 0.60)
  assert_true(fel_kj.kbt > 2.49 && fel_kj.kbt < 2.50)
}

///|
test "flx_radius_of_gyration" {
  let two : Array[@src.Vector3] = [
    @src.Vector3::new(0.0, 0.0, 0.0),
    @src.Vector3::new(4.0, 0.0, 0.0),
  ]
  assert_true(@moonbit.assert_close_e6(@src.flx_radius_of_gyration(two), 2.0))
  assert_true(@moonbit.assert_close_e6(@src.flx_radius_of_gyration([]), 0.0))
}

// --- SVG --------------------------------------------------------------------

///|
test "flx_plot_rmsf_svg" {
  let res_ids : Array[Int32] = []
  let rmsf : Array[Double] = []
  let mut i = 0
  while i < 20 {
    res_ids.push(i + 1)
    rmsf.push(0.5 + 0.1 * @math.sin(i.to_double()))
    i = i + 1
  }
  let segs = @src.flx_flexible_segments(res_ids, rmsf)
  let svg = @src.flx_plot_rmsf(res_ids, rmsf, segments=segs)
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("polyline"))
  assert_true(svg.contains("per-residue RMSF"))
}

///|
test "flx_plot_pca_scatter_svg" {
  let frames = flx_test_two_state_traj(12)
  let pca = @src.flx_pca(frames, n_modes=2)
  let svg = @src.flx_plot_pca_scatter(pca)
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("circle"))
  assert_true(svg.contains("PCA projection"))
}

///|
test "flx_plot_fel_svg" {
  let cv1 : Array[Double] = []
  let cv2 : Array[Double] = []
  let mut i = 0
  while i < 40 {
    cv1.push(if i < 20 { -3.0 } else { 3.0 })
    cv2.push(0.3 * @math.sin(i.to_double() * 1.3))
    i = i + 1
  }
  let fel = @src.flx_fel(cv1, cv2, bins=24, energy_unit="kBT")
  let minima = @src.flx_fel_minima(fel, barrier=2.0)
  let svg = @src.flx_plot_fel(fel, minima~, cv1_name="PC1", cv2_name="PC2")
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("rect"))
  assert_true(svg.contains("line"))
  assert_true(svg.contains("FEL"))
  assert_true(svg.contains("kcal") == false)
}

// --- AtomArray layer --------------------------------------------------------

///|
test "atomarray_flex_ca_frames" {
  let frames : Array[@src.AtomArray] = []
  let mut f = 0
  while f < 4 {
    let pts = flx_test_noise(flx_test_helix(15), 0.1, f)
    frames.push(flx_test_ca_frame(pts))
    f = f + 1
  }
  let ca = @src.AtomArray::flex_ca_frames(frames)
  assert_eq(ca.length(), 4)
  assert_eq(ca[0].length(), 15)
}

///|
test "atomarray_flex_rmsf_traj" {
  let frames : Array[@src.AtomArray] = []
  let mut f = 0
  while f < 10 {
    let pts = flx_test_noise(flx_test_helix(15), 0.2, f)
    frames.push(flx_test_ca_frame(pts))
    f = f + 1
  }
  let (r, res_ids) = @src.AtomArray::flex_rmsf_traj(frames)
  assert_eq(r.n_frames, 10)
  assert_eq(res_ids.length(), 15)
  assert_eq(res_ids[0], 1)
  assert_eq(res_ids[14], 15)
  for v in r.rmsf_per_atom {
    assert_true(v >= 0.0)
  }
}

///|
test "atomarray_flex_pca_and_fel_traj" {
  let frames : Array[@src.AtomArray] = []
  let mut f = 0
  while f < 16 {
    let base = if f < 8 { flx_test_helix(18) } else { flx_test_bent_helix(18) }
    frames.push(flx_test_ca_frame(flx_test_noise(base, 0.1, f)))
    f = f + 1
  }
  let pca = @src.AtomArray::flex_pca_traj(frames, n_modes=2)
  assert_eq(pca.n_frames, 16)
  assert_true(pca.variance_explained.length() >= 1)
  assert_true(
    pca.variance_explained[0] >
    (if pca.variance_explained.length() > 1 {
      pca.variance_explained[1]
    } else {
      0.0
    }),
  )
  let fel = @src.AtomArray::flex_fel_traj(frames, bins=20, energy_unit="kBT")
  assert_eq(fel.n_frames, 16)
  assert_eq(fel.energy.length(), 20)
  let minima = @src.flx_fel_minima(fel, barrier=2.0)
  assert_true(minima.length() >= 1)
}

// --- P0 regression: FlxFel shape invariant + frame-length normalization ------

///|
test "flx_fel_bins_lt2_empty_shape_no_crash" {
  // bins<2 → empty 分支 (n_bins=0) — flx_fel_minima 不得以 n_bins 驱动空
  // grid 的索引 (此前 bins=1 直接越界 panic)
  let fel = @src.flx_fel([1.0, 2.0], [1.0, 2.0], bins=1)
  assert_eq(fel.n_bins, 0)
  assert_eq(fel.energy.length(), 0)
  assert_true(@src.flx_fel_minima(fel, barrier=2.0).length() == 0)
  let fel0 = @src.flx_fel([1.0, 2.0], [1.0, 2.0], bins=0)
  assert_true(@src.flx_fel_minima(fel0, barrier=2.0).length() == 0)
}

///|
test "flx_fel_minima_shape_guard_mismatch" {
  // 直接构造形状不一致的 FlxFel (n_bins=2, grid 空) — 守卫拦截
  let bad = @src.FlxFel::{
    n_bins: 2,
    range1: (0.0, 1.0),
    range2: (0.0, 1.0),
    energy: [],
    sampled: [],
    kbt: 1.0,
    energy_unit: "kBT",
    min_energy: 0.0,
    n_frames: 0,
  }
  assert_true(@src.flx_fel_minima(bad, barrier=2.0).length() == 0)
}

///|
test "flx_rmsf_aligned_frames_length_normalized" {
  // 帧长不一致: 截断到最短帧 (此前 fr[i] 越界 panic)
  let full = @src.tms_sample_helix(10)
  let pts : Array[@src.Vector3] = []
  for p in full {
    pts.push(@src.Vector3::new(p.x, p.y, p.z))
  }
  let short : Array[@src.Vector3] = []
  let mut si = 0
  while si < 6 {
    short.push(pts[si])
    si = si + 1
  }
  let frames : Array[Array[@src.Vector3]] = [pts, short, pts]
  let r = @src.flx_rmsf_aligned(frames)
  assert_eq(r.n_atoms, 6)
  assert_eq(r.rmsf_per_atom.length(), 6)
}

///|
test "flx_pca_frames_length_normalized" {
  let full = @src.tms_sample_helix(10)
  let pts : Array[@src.Vector3] = []
  for p in full {
    pts.push(@src.Vector3::new(p.x, p.y, p.z))
  }
  // 真实形变 (后半段 z 梯度弯折) — 平移差异会被质心化抹掉导致 PCA 空
  let deformed : Array[@src.Vector3] = []
  let mut di = 0
  for p in pts {
    let dz = if di >= 2 { 2.0 * (di - 1).to_double() } else { 0.0 }
    deformed.push(@src.Vector3::new(p.x, p.y, p.z + dz))
    di = di + 1
  }
  let short : Array[@src.Vector3] = []
  let mut si = 0
  while si < 5 {
    short.push(pts[si])
    si = si + 1
  }
  let frames : Array[Array[@src.Vector3]] = [pts, deformed, short]
  let pca = @src.flx_pca(frames, n_modes=2)
  assert_eq(pca.n_atoms, 5)
  assert_eq(pca.n_frames, 3)
}

// --- P1 regression: marching squares case 5/7/10 + smooth kernel -------------

///|
/// 构造 2x2 采样网格 (指定四角能量) 用于合成 case 测试.
fn flx_ms_grid(b : Double, r : Double, t : Double, q : Double) -> @src.FlxFel {
  @src.FlxFel::{
    n_bins: 2,
    range1: (0.0, 1.0),
    range2: (0.0, 1.0),
    energy: [[b, r], [t, q]],
    sampled: [[true, true], [true, true]],
    kbt: 1.0,
    energy_unit: "kBT",
    min_energy: 0.0,
    n_frames: 1,
  }
}

///|
test "flx_ms_case5_vertical_cut_no_nan" {
  // case 5 (B+T 同左列高): 等值线竖切 bottom→top 单段; 此前误当鞍点
  // 画 left 边 (双高无交点 → NaN)
  let fel = flx_ms_grid(10.0, 0.0, 10.0, 0.0)
  let svg = @src.flx_plot_fel(fel, minima=[], cv1_name="PC1", cv2_name="PC2")
  assert_true(!svg.contains("NaN"))
  assert_true(!svg.contains("Infinity"))
  assert_true(svg.contains("<line"))
}

///|
test "flx_ms_case10_vertical_cut_no_nan" {
  // case 10 (R+Q 同右列高): 同为竖切单段
  let fel = flx_ms_grid(0.0, 10.0, 0.0, 10.0)
  let svg = @src.flx_plot_fel(fel, minima=[], cv1_name="PC1", cv2_name="PC2")
  assert_true(!svg.contains("NaN"))
  assert_true(!svg.contains("Infinity"))
}

///|
test "flx_ms_case7_surround_low_q" {
  // case 7 (Q 唯一低): 等值线围绕 Q — right+top 边; 此前误画 left 边
  // (双高无交点 → NaN)
  let fel = flx_ms_grid(10.0, 10.0, 10.0, 0.0)
  let svg = @src.flx_plot_fel(fel, minima=[], cv1_name="PC1", cv2_name="PC2")
  assert_true(!svg.contains("NaN"))
  assert_true(!svg.contains("Infinity"))
}

///|
test "flx_ms_all_16_cases_no_nan" {
  // 全 16 case 扫描 (四角 0/10 的所有组合) — 均不得产出 NaN/Infinity
  let values = [0.0, 10.0]
  let mut vi = 0
  while vi < 16 {
    let b = values[vi / 8 % 2]
    let r = values[vi / 4 % 2]
    let t = values[vi / 2 % 2]
    let q = values[vi % 2]
    let fel = flx_ms_grid(b, r, t, q)
    let svg = @src.flx_plot_fel(fel, minima=[], cv1_name="PC1", cv2_name="PC2")
    assert_true(!svg.contains("NaN"))
    assert_true(!svg.contains("Infinity"))
    vi = vi + 1
  }
}

///|
test "flx_fel_smooth_kernel_conserving" {
  // 均匀计数场 + 平滑 → 能量仍平坦 (此前漏 2 对角 + 除数 8 产生 1.25c
  // 虚假梯度)
  let cv1 : Array[Double] = []
  let cv2 : Array[Double] = []
  let mut i = 0
  while i < 64 {
    cv1.push((i % 8).to_double() * 0.125)
    cv2.push((i / 8).to_double() * 0.125)
    i = i + 1
  }
  let fel = @src.flx_fel(cv1, cv2, bins=8, energy_unit="kBT", smooth=true)
  // 守恒性: 均匀场平滑后内部格仍均匀 (acc = 12/12), 基态 (F=0) 必在
  // 最大计数格; 全部采样格能量非负 (此前虚假梯度可产生负能量)
  let mut min_e = 1.0e30
  let mut max_e = -1.0e30
  let mut i2 = 0
  while i2 < fel.energy.length() {
    let mut j = 0
    while j < fel.energy.length() {
      if fel.sampled[i2][j] {
        if fel.energy[i2][j] < min_e {
          min_e = fel.energy[i2][j]
        }
        if fel.energy[i2][j] > max_e {
          max_e = fel.energy[i2][j]
        }
      }
      j = j + 1
    }
    i2 = i2 + 1
  }
  assert_true(@moonbit.assert_close_e6(min_e, 0.0))
  // 内部格 (2..=5 行列) 均匀 → 全部 0
  i2 = 2
  while i2 <= 5 {
    let mut j = 2
    while j <= 5 {
      assert_true(@moonbit.assert_close_e6(fel.energy[i2][j], 0.0))
      j = j + 1
    }
    i2 = i2 + 1
  }
  // 修复前虚假梯度会使 max_e 显著大于 0; 正确核下边界衰减有限 (ln 比值)
  assert_true(max_e < 2.0)
}

// --- Minor regressions: empty traj guard / plateau merge / index highlight --

///|
test "flx_flex_rmsf_traj_empty_no_panic" {
  // 空轨迹数组此前 frames[0] 越界 panic
  let (r, res_ids) = @src.AtomArray::flex_rmsf_traj([])
  assert_eq(r.n_frames, 0)
  assert_eq(res_ids.length(), 0)
}

///|
test "flx_fel_minima_plateau_merged" {
  // 3x3 全同能量: 等值平台只取字典序首格为极小 (此前 9 格全报极小)
  let fel = flx_ms_grid(5.0, 5.0, 5.0, 5.0)
  let minima = @src.flx_fel_minima(fel, barrier=2.0)
  assert_eq(minima.length(), 1)
}

///|
test "flx_plot_rmsf_highlight_uses_index" {
  // 多链 res_ids 重复 ([1,2,1,2]) 时段定位用数组下标而非 res_id 回查
  let res_ids : Array[Int32] = [1, 2, 1, 2]
  let rmsf : Array[Double] = [0.5, 0.5, 0.5, 2.5]
  let segs = @src.flx_flexible_segments(res_ids, rmsf)
  assert_true(segs.length() >= 1)
  // 索引携带: 高值区 idx=3 (mean+std=1.866 < 2.5)
  assert_eq(segs[0].start_idx, 3)
  assert_eq(segs[0].end_idx, 3)
  let svg = @src.flx_plot_rmsf(res_ids, rmsf, segments=segs)
  assert_true(svg.contains("<svg"))
}

///|
test "flx_plot_rmsf_mean_window" {
  // rmsf 比 res_ids 长时统计窗口限 [0, n) (此前 dsum 用全长分母 n)
  let res_ids : Array[Int32] = [1, 2, 3]
  let rmsf : Array[Double] = [1.0, 1.0, 1.0, 100.0]
  let svg = @src.flx_plot_rmsf(res_ids, rmsf)
  // mean=1.0 (此前 103/3≈34.3)
  assert_true(svg.contains("mean=1.0"))
}
