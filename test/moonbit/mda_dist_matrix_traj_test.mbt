///|
/// Tests for mda_dist_matrix_traj.mbt (inter-residue distance time series).
///
/// 历史注记：frame/average/fluctuation/DCCM 四处矩阵曾用
/// Array::make(n, Array::make(n, 0.0)) 共享行（#97 bug 清单遗留项），
/// 当时测试只敢测 n<=1、纯数值函数用手造输入规避。现已全部修复为逐行
/// 独立分配——本文件在既有锚之外新增多残基手算锚（3-4-5 三角、
/// avg=15、fluct=5、DCCM 波动=1/恒定=0）与行独立性断言。

///|
test "mda_distance_matrix_frame_single_residue" {
  let m = @src.mda_distance_matrix_frame([[2.0, 3.0, 4.0]])
  assert_eq(m.length(), 1)
  assert_true(@moonbit.assert_num_close(m[0][0], 0.0, 1.0e-12))
}

///|
test "mda_distance_matrix_frame_empty" {
  let m = @src.mda_distance_matrix_frame([])
  assert_eq(m.length(), 0)
}

///|
test "mda_distance_matrix_trajectory_single_residue" {
  let traj = [[[0.0, 0.0, 0.0]], [[5.0, 1.0, 2.0]]]
  let dt = @src.mda_distance_matrix_trajectory(traj)
  assert_eq(dt.length(), 2)
  assert_eq(dt[0].length(), 1)
  assert_true(@moonbit.assert_num_close(dt[0][0][0], 0.0, 1.0e-12))
  assert_true(@moonbit.assert_num_close(dt[1][0][0], 0.0, 1.0e-12))
}

///|
test "mda_average_distance_matrix_single_entry" {
  // 1x1 matrices are unaffected by the row-aliasing issue.
  let dist_traj = [[[5.0]], [[7.0]]]
  let avg = @src.mda_average_distance_matrix(dist_traj)
  assert_eq(avg.length(), 1)
  assert_true(@moonbit.assert_num_close(avg[0][0], 6.0, 1.0e-12))
}

///|
test "mda_average_distance_matrix_empty" {
  assert_eq(@src.mda_average_distance_matrix([]).length(), 0)
}

///|
test "mda_distance_fluctuation_matrix_single_entry" {
  // One frame: the entry equals its own mean -> zero fluctuation.
  let dist_traj = [[[3.0]]]
  let fluct = @src.mda_distance_fluctuation_matrix(dist_traj)
  assert_true(@moonbit.assert_num_close(fluct[0][0], 0.0, 1.0e-12))
}

///|
test "mda_distance_fluctuation_matrix_empty" {
  assert_eq(@src.mda_distance_fluctuation_matrix([]).length(), 0)
}

///|
test "mda_distance_covariance_anti_correlated" {
  // Pair (0,1) goes 1,2,3 while pair (2,3) goes 3,2,1 -> covariance = -1.
  let filler = 9.0
  let dist_traj = [
    [
      [0.0, 1.0, filler, filler],
      [1.0, 0.0, filler, filler],
      [filler, filler, 0.0, 3.0],
      [filler, filler, 3.0, 0.0],
    ],
    [
      [0.0, 2.0, filler, filler],
      [2.0, 0.0, filler, filler],
      [filler, filler, 0.0, 2.0],
      [filler, filler, 2.0, 0.0],
    ],
    [
      [0.0, 3.0, filler, filler],
      [3.0, 0.0, filler, filler],
      [filler, filler, 0.0, 1.0],
      [filler, filler, 1.0, 0.0],
    ],
  ]
  let cov = @src.mda_distance_covariance(dist_traj, 0, 1, 2, 3)
  assert_true(@moonbit.assert_num_close(cov, -1.0, 1.0e-9))
  // Correlated with itself = variance = 1.
  let self_cov = @src.mda_distance_covariance(dist_traj, 0, 1, 0, 1)
  assert_true(@moonbit.assert_num_close(self_cov, 1.0, 1.0e-9))
  // Fewer than 2 frames -> 0.
  assert_true(
    @moonbit.assert_num_close(
      @src.mda_distance_covariance([dist_traj[0]], 0, 1, 2, 3),
      0.0,
      1.0e-12,
    ),
  )
}

///|
test "mda_allosteric_pairs_sorted_by_fluctuation" {
  let fluct = [[0.0, 2.5, 0.5], [2.5, 0.0, 1.5], [0.5, 1.5, 0.0]]
  let pairs = @src.mda_allosteric_pairs(fluct, min_fluct=1.0)
  assert_eq(pairs.length(), 2)
  // Sorted descending by fluctuation.
  assert_true(@moonbit.assert_num_close(pairs[0].2, 2.5, 1.0e-9))
  assert_eq(pairs[0].0, 0)
  assert_eq(pairs[0].1, 1)
  assert_true(@moonbit.assert_num_close(pairs[1].2, 1.5, 1.0e-9))
  assert_eq(pairs[1].0, 1)
  assert_eq(pairs[1].1, 2)
}

///|
test "mda_dynamic_cross_correlation_single_entry" {
  // A 1x1 "trajectory": the diagonal is defined as 1.
  let dist_traj = [[[2.0]], [[5.0]]]
  let dccm = @src.mda_dynamic_cross_correlation(dist_traj)
  assert_eq(dccm.length(), 1)
  assert_true(@moonbit.assert_num_close(dccm[0][0], 1.0, 1.0e-12))
}

///|
test "mda_dynamic_cross_correlation_empty" {
  assert_eq(@src.mda_dynamic_cross_correlation([]).length(), 0)
}

///|
/// 多残基修复锚：3-4-5 直角三角形距离矩阵逐元素手算 + 行独立性
/// （修复前共享行下写入互相覆盖，矩阵退化为"最后写入值"、对角丢失）。
test "mda_distance_matrix_frame_345_triangle_rows_independent" {
  let m = @src.mda_distance_matrix_frame([
    [0.0, 0.0, 0.0],
    [3.0, 0.0, 0.0],
    [3.0, 4.0, 0.0],
  ])
  assert_eq(m.length(), 3)
  let exp = [[0.0, 3.0, 5.0], [3.0, 0.0, 4.0], [5.0, 4.0, 0.0]]
  for i = 0; i < 3; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      assert_true(@moonbit.assert_num_close(m[i][j], exp[i][j], 1.0e-12))
    }
  }
  // 行独立性：改行 0 不影响行 1（旧共享行 bug 下 m[1][1] 会变成 99）
  m[0][1] = 99.0
  assert_true(m[1][1] == 0.0)
  assert_true(m[1][0] == 3.0)
}

///|
/// 多残基修复锚：2 帧 × 2 残基，d(0,1) = 10 → 20。手算：avg = 15
/// （修复前共享行下退化为"列总和"全 15 矩阵、对角丢失）；fluct =
/// std(10,20) = 5；DCCM 教学简化语义：波动时序 → 非对角 cov/denom =
/// Σdi²/Σdi² = 1.0，恒定时序 → denom=0 保持 0；对角恒 1。
test "mda_average_fluctuation_dccm_2x2_rows_independent" {
  let dist_traj = [[[0.0, 10.0], [10.0, 0.0]], [[0.0, 20.0], [20.0, 0.0]]]
  let avg = @src.mda_average_distance_matrix(dist_traj)
  assert_true(@moonbit.assert_num_close(avg[0][0], 0.0, 1.0e-12))
  assert_true(@moonbit.assert_num_close(avg[0][1], 15.0, 1.0e-12))
  assert_true(@moonbit.assert_num_close(avg[1][0], 15.0, 1.0e-12))
  assert_true(@moonbit.assert_num_close(avg[1][1], 0.0, 1.0e-12))
  // 行独立性（旧共享行 bug 下 avg[1][0] 会被 99 覆盖）
  avg[0][1] = 99.0
  assert_true(avg[1][0] == 15.0)
  let fluct = @src.mda_distance_fluctuation_matrix(dist_traj)
  assert_true(@moonbit.assert_num_close(fluct[0][1], 5.0, 1.0e-12))
  assert_true(@moonbit.assert_num_close(fluct[1][0], 5.0, 1.0e-12))
  assert_true(@moonbit.assert_num_close(fluct[0][0], 0.0, 1.0e-12))
  let dccm = @src.mda_dynamic_cross_correlation(dist_traj)
  assert_true(@moonbit.assert_num_close(dccm[0][0], 1.0, 1.0e-12))
  assert_true(@moonbit.assert_num_close(dccm[1][1], 1.0, 1.0e-12))
  assert_true(@moonbit.assert_num_close(dccm[0][1], 1.0, 1.0e-12))
  // 恒定距离：di=0 → denom=0 → 非对角保持初始 0
  let dist_const = [[[0.0, 10.0], [10.0, 0.0]], [[0.0, 10.0], [10.0, 0.0]]]
  let dccm_const = @src.mda_dynamic_cross_correlation(dist_const)
  assert_true(@moonbit.assert_num_close(dccm_const[0][0], 1.0, 1.0e-12))
  assert_true(dccm_const[0][1] == 0.0)
}
