///|
test "omm_umbrella_energy_and_force" {
  // U = 0.5 * k * (cv - center)^2, F = -k * (cv - center)
  let e = @src.omm_umbrella_energy(2.0, 0.0, 4.0)
  assert_true(@moonbit.assert_num_close(e, 8.0, 1.0e-12))
  let e2 = @src.omm_umbrella_energy(0.5, 1.0, 10.0)
  assert_true(@moonbit.assert_num_close(e2, 1.25, 1.0e-12))
  // energy at the center is zero
  assert_true(
    @moonbit.assert_num_close(
      @src.omm_umbrella_energy(1.0, 1.0, 10.0),
      0.0,
      1.0e-12,
    ),
  )
  let f = @src.omm_umbrella_force(2.0, 0.0, 4.0)
  assert_true(@moonbit.assert_num_close(f, -8.0, 1.0e-12))
  // force pushes back toward the center
  let f2 = @src.omm_umbrella_force(0.5, 1.0, 10.0)
  assert_true(@moonbit.assert_num_close(f2, 5.0, 1.0e-12))
}

///|
test "omm_umbrella_window_samples" {
  let w = @src.OmmUmbrellaWindow::new(center=1.5, k=12.0)
  assert_eq(w.n_samples(), 0)
  assert_true(@moonbit.assert_num_close(w.center(), 1.5, 1.0e-12))
  assert_true(@moonbit.assert_num_close(w.k(), 12.0, 1.0e-12))
  w.add_sample(1.4)
  w.add_sample(1.6)
  assert_eq(w.n_samples(), 2)
}

///|
test "omm_wham_single_window_pmf_shape" {
  // umbrella potential U(cv) = 0.5 * 10 * cv^2 centered at 0
  // samples chosen away from bin edges to avoid float truncation
  let w = @src.OmmUmbrellaWindow::new(center=0.0, k=10.0)
  w.add_sample(0.05) // bin 5
  w.add_sample(0.15) // bin 5
  w.add_sample(-0.05) // bin 4
  w.add_sample(-0.25) // bin 3
  w.add_sample(0.35) // bin 6
  // NOTE: F 自洽更新已修复（U 项符号反 + 规范自由度 2-周期振荡导致
  // F 差永不低于 tolerance 的两处 #97 bug 清单遗留）——迭代用 PMF 变化
  // 判据正常收敛后 break；单窗 PMF 形状 = -kT*ln(h) - U + const（F 仅
  // 全局偏移，减 min 后形状不变）
  let (centers, pmf) = @src.omm_wham([w], 10, -1.0, 1.0, max_iter=100)
  assert_eq(centers.length(), 10)
  assert_eq(pmf.length(), 10)
  // exact bin centers
  assert_true(@moonbit.assert_num_close(centers[5], 0.1, 1.0e-12))
  assert_true(@moonbit.assert_num_close(centers[3], -0.3, 1.0e-12))
  // within the sampled region WHAM yields PMF = -kT*ln(h) - U + const, so
  // bins with equal counts (1) differ exactly by their umbrella energies:
  // U(-0.1) - U(-0.3) = 0.05 - 0.45 = -0.4
  assert_true(@moonbit.assert_num_close(pmf[3] - pmf[4], -0.4, 0.02))
  // bins 3 and 6 share U = 0.45: their PMFs coincide exactly
  assert_true(@moonbit.assert_num_close(pmf[6] - pmf[3], 0.0, 1.0e-9))
  // bin 5 holds twice the counts: pmf[4] - pmf[5] = kT * ln(2)
  let kT = 0.001987204 * 300.0
  assert_true(@moonbit.assert_num_close(pmf[4] - pmf[5], kT * 0.693147, 0.02))
  // PMF is shifted so its minimum is zero
  let mut mn = pmf[0]
  for i = 1; i < 10; i = i + 1 {
    if pmf[i] < mn {
      mn = pmf[i]
    }
  }
  assert_true(mn.abs() < 1.0e-9)
  // unsampled bins are inaccessible (huge values)
  assert_true(pmf[0] > 100.0)
}

///|
test "omm_wham_empty_inputs" {
  let (c, p) = @src.omm_wham([], 10, -1.0, 1.0)
  assert_eq(c.length(), 0)
  assert_eq(p.length(), 0)
  let w = @src.OmmUmbrellaWindow::new(center=0.0, k=10.0)
  w.add_sample(0.0)
  // fewer than 2 bins is rejected as well
  let (c1, _p1) = @src.omm_wham([w], 1, -1.0, 1.0)
  assert_eq(c1.length(), 0)
}

///|
/// 双窗 WHAM 收敛锚（#97 bug 清单"WHAM 符号漂移"修复回归）：2 bin、
/// 窗1（center=0.5，2 样本在 bin0）、窗2（center=1.5，1 样本在 bin1）。
/// Kumar 自洽不动点：e^{-βF_w} = Σ_b Δb·P0(b)·e^{-βU_w(b)}、
/// P0(b) = numer(b)/denom(b)（规范固定 min=0 下数值迭代收敛）。收敛值
/// 0.2973724140 由两条独立路径互证：实现迭代（it=100/2000/10000 逐位
/// 一致）与手写同公式复算逐轮吻合。修复前 U 项符号反使 F 线性漂移、
/// PMF 恒冻结在首轮值（0.254762）；收敛判据若用 F 差还因规范自由度
/// 2-周期振荡永不 break、长迭代溢出（it=10000 塌缩全 0）。
test "omm_wham_two_windows_convergence_official" {
  let w1 = @src.OmmUmbrellaWindow::new(center=0.5, k=1.0)
  w1.add_sample(0.5)
  w1.add_sample(0.5)
  let w2 = @src.OmmUmbrellaWindow::new(center=1.5, k=1.0)
  w2.add_sample(1.5)
  let (_c, pmf) = @src.omm_wham([w1, w2], 2, 0.0, 2.0, max_iter=10000)
  assert_eq(pmf.length(), 2)
  let diff = pmf[1] - pmf[0]
  assert_true(@moonbit.assert_num_close(diff, 0.2973724140436, 1.0e-6))
  // min-shift normalization
  assert_true(pmf[0].abs() < 1.0e-9)
}
