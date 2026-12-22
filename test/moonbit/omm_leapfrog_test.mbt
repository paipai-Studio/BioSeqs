///|
test "omm leapfrog step free particle uniform motion" {
  let positions = [[0.0, 0.0, 0.0]]
  let velocities_half = [[2.0, 0.0, 0.0]]
  let forces = [[0.0, 0.0, 0.0]]
  let masses = [1.0]
  let (x_new, v_new) = @src.omm_leapfrog_step(
    positions, velocities_half, forces, masses, 0.1,
  )
  assert_true(@moonbit.assert_num_close(x_new[0][0], 0.2, 1.0e-12))
  assert_true(@moonbit.assert_num_close(v_new[0][0], 2.0, 1.0e-12))
}

///|
test "omm leapfrog step constant force updates half step velocity" {
  let positions = [[0.0, 0.0, 0.0]]
  let velocities_half = [[0.0, 0.0, 0.0]]
  let forces = [[1.0, 0.0, 0.0]]
  let masses = [1.0]
  let (x_new, v_new) = @src.omm_leapfrog_step(
    positions, velocities_half, forces, masses, 0.1,
  )
  // v(dt/2) = 0 + 0.1*1/1 = 0.1 ; x(dt) = 0 + 0.1*0.1 = 0.01
  assert_true(@moonbit.assert_num_close(v_new[0][0], 0.1, 1.0e-12))
  assert_true(@moonbit.assert_num_close(x_new[0][0], 0.01, 1.0e-12))
}

///|
test "omm leapfrog to full velocity half kick" {
  let velocities_half = [[2.0, 0.0, 0.0]]
  let forces = [[1.0, 0.0, 0.0]]
  let masses = [1.0]
  let v_full = @src.omm_leapfrog_to_full_velocity(
    velocities_half, forces, masses, 0.1,
  )
  assert_true(@moonbit.assert_num_close(v_full[0][0], 2.05, 1.0e-12))
}

///|
test "omm leapfrog simulate free particle linear trajectory" {
  let force_fn = fn(_p : Array[Array[Double]]) -> Array[Array[Double]] {
    [[0.0, 0.0, 0.0]]
  }
  let (pos_hist, vel_hist) = @src.omm_leapfrog_simulate(
    [[0.0, 0.0, 0.0]],
    [[2.0, 0.0, 0.0]],
    [1.0],
    0.1,
    3,
    force_fn,
  )
  assert_eq(pos_hist.length(), 4)
  assert_eq(vel_hist.length(), 4)
  assert_true(@moonbit.assert_num_close(pos_hist[1][0][0], 0.2, 1.0e-12))
  assert_true(@moonbit.assert_num_close(pos_hist[2][0][0], 0.4, 1.0e-12))
  assert_true(@moonbit.assert_num_close(pos_hist[3][0][0], 0.6, 1.0e-12))
  for i = 0; i < 4; i = i + 1 {
    assert_true(@moonbit.assert_num_close(vel_hist[i][0][0], 2.0, 1.0e-12))
  }
}

///|
test "omm leapfrog simulate harmonic oscillator approximates energy" {
  // k=1, m=1, x0=1, v0=0, dt=0.001, 200 steps -> t=0.2
  // analytic: x = cos(0.2), E = 0.5 ; leapfrog conserves E within dt^2
  let force_fn = fn(p : Array[Array[Double]]) -> Array[Array[Double]] {
    [[-p[0][0], 0.0, 0.0]]
  }
  let (pos_hist, vel_hist) = @src.omm_leapfrog_simulate(
    [[1.0, 0.0, 0.0]],
    [[0.0, 0.0, 0.0]],
    [1.0],
    0.001,
    200,
    force_fn,
  )
  assert_eq(pos_hist.length(), 201)
  let x_final = pos_hist[200][0][0]
  assert_true(@moonbit.assert_num_close(x_final, @math.cos(0.2), 5.0e-3))
  // reconstruct full-step velocity and check total energy
  let f_final = force_fn(pos_hist[200])
  let v_full = @src.omm_leapfrog_to_full_velocity(
    vel_hist[200],
    f_final,
    [1.0],
    0.001,
  )
  let energy = 0.5 * x_final * x_final + 0.5 * v_full[0][0] * v_full[0][0]
  assert_true(@moonbit.assert_num_close(energy, 0.5, 1.0e-2))
}

///|
/// Issue #111 回归锚：输出行必须按粒子独立分配（旧版
/// Array::make(n, [0,0,0]) 全部粒子共享同一行数组，多粒子积分坐标
/// 塌缩为最后一个写入值）。手算锚 dt=0.1：
///   粒子 0: v(dt/2)=(1+0.1*2/2)=1.1 → x(dt)=0.1*1.1=0.11
///   粒子 1: v(dt/2)=(0,-2+0.1*4/1)=(0,-1.6) → x(dt)=(1, 2-0.16, 3)
test "omm leapfrog step multi particle rows independent" {
  let positions = [[0.0, 0.0, 0.0], [1.0, 2.0, 3.0]]
  let velocities_half = [[1.0, 0.0, 0.0], [0.0, -2.0, 0.0]]
  let forces = [[2.0, 0.0, 0.0], [0.0, 4.0, 0.0]]
  let masses = [2.0, 1.0]
  let (x_new, v_new) = @src.omm_leapfrog_step(
    positions, velocities_half, forces, masses, 0.1,
  )
  // 两粒子各自按自己的状态积分（不塌缩）
  assert_true(@moonbit.assert_num_close(x_new[0][0], 0.11, 1.0e-12))
  assert_true(@moonbit.assert_num_close(v_new[0][0], 1.1, 1.0e-12))
  assert_true(@moonbit.assert_num_close(x_new[1][1], 1.84, 1.0e-12))
  assert_true(@moonbit.assert_num_close(v_new[1][1], -1.6, 1.0e-12))
  // 行独立性：改粒子 0 不影响粒子 1
  x_new[0][0] = 99.0
  assert_true(x_new[1][0] == 1.0)
}

///|
/// Issue #111 回归锚：simulate 多粒子轨迹分离（旧版初始半步速度行
/// 共享 → 全部粒子以同一速度运动）。两粒子零力自由运动：粒子 0 沿
/// x（v=1）、粒子 1 沿 y（v=2），2 步 dt=0.1 → x=0.2、y=0.4。
test "omm leapfrog simulate multi particle trajectories diverge" {
  let force_fn = fn(p : Array[Array[Double]]) -> Array[Array[Double]] {
    let f : Array[Array[Double]] = []
    for _i = 0; _i < p.length(); _i = _i + 1 {
      f.push([0.0, 0.0, 0.0])
    }
    f
  }
  let (pos_hist, vel_hist) = @src.omm_leapfrog_simulate(
    [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
    [[1.0, 0.0, 0.0], [0.0, 2.0, 0.0]],
    [1.0, 1.0],
    0.1,
    2,
    force_fn,
  )
  assert_eq(pos_hist.length(), 3)
  // 粒子 0 走 x、粒子 1 走 y（旧共享行 bug 下两粒子坐标全同）
  assert_true(@moonbit.assert_num_close(pos_hist[2][0][0], 0.2, 1.0e-12))
  assert_true(@moonbit.assert_num_close(pos_hist[2][1][1], 0.4, 1.0e-12))
  assert_true(pos_hist[2][1][0] == 0.0)
  assert_true(pos_hist[2][0][1] == 0.0)
  // 半步速度历史行独立
  assert_true(@moonbit.assert_num_close(vel_hist[2][0][0], 1.0, 1.0e-12))
  assert_true(@moonbit.assert_num_close(vel_hist[2][1][1], 2.0, 1.0e-12))
}

///|
/// Issue #111 回归锚：to_full_velocity 多粒子行独立。手算：
///   粒子 0: 1 + 0.5*0.1*0/1 = 1；粒子 1: 3 + 0.5*0.1*2/1 = 3.1
test "omm leapfrog to full velocity multi particle rows independent" {
  let velocities_half = [[1.0, 0.0, 0.0], [3.0, 0.0, 0.0]]
  let forces = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]]
  let v_full = @src.omm_leapfrog_to_full_velocity(
    velocities_half,
    forces,
    [1.0, 1.0],
    0.1,
  )
  assert_true(@moonbit.assert_num_close(v_full[0][0], 1.0, 1.0e-12))
  assert_true(@moonbit.assert_num_close(v_full[1][0], 3.1, 1.0e-12))
  // 行独立性
  v_full[0][0] = 99.0
  assert_true(v_full[1][0] == 3.1)
}
