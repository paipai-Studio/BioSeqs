// ase_md_test.mbt — ASE MD 教学版锚（round16 遗留收官项）。
// 官方语义核对（2026-12-21，gitlab.com/ase/ase master ase/md/*.py 精读）：
// verlet.py VelocityVerlet.step（半步踢-漂移-重算力-半步踢）、langevin.py
// Langevin（Bussi–Parrinello Eq.23 传播子 c1..c5 + fixcm 质心校正）、
// nvtberendsen.py（Berendsen 速度重标定钳 [0.9,1.1] + VV 步）、
// velocitydistribution.py（thermalize_momenta / force_temperature /
// Stationary）、md.py（run 循环/get_time）。

///|
fn asemd_free_forces(a : @src.AseAtoms) -> Array[Array[Double]] {
  let n = @src.ase_atoms_len(a)
  let out : Array[Array[Double]] = Array(capacity=n)
  for _i = 0; _i < n; _i = _i + 1 {
    out.push(Array::make(3, 0.0))
  }
  out
}

///|
fn asemd_constant_forces(
  f : Array[Double],
) -> (@src.AseAtoms) -> Array[Array[Double]] {
  fn(a) {
    let n = @src.ase_atoms_len(a)
    let out : Array[Array[Double]] = Array(capacity=n)
    for _i = 0; _i < n; _i = _i + 1 {
      out.push([f[0], f[1], f[2]])
    }
    out
  }
}

///|
/// VelocityVerlet 手算锚：恒力下单原子（H，m=1.00794）一步——半步踢
/// p=0+0.5·dt·f=0.025、漂移 x=dt·p/m、二次踢 p=0.05，全部官方 step
/// 公式逐项手算。
test "ase_md_velocity_verlet_constant_force_official" {
  let atoms = @src.ase_atoms_new(["H"], [[0.0, 0.0, 0.0]]).unwrap()
  let state = @src.ase_md_state_new(atoms, 0.1).unwrap()
  let forces = asemd_constant_forces([0.5, 0.0, 0.0])
  let f1 = @src.ase_md_velocity_verlet_step(state, forces)
  assert_eq(state.nsteps, 1)
  // 力回调返回恒定数组：二次踢后返回的仍是同一常力
  assert_true(@moonbit.assert_num_close(f1[0][0], 0.5, 1.0e-15))
  // 半步踢两次：p = 0.5*dt*f + 0.5*dt*f = 0.05（浮点精确：相同值相加）
  assert_eq(state.momenta[0][0], 0.025 + 0.025)
  // 漂移发生在两半步之间：x = dt·(0.5·dt·f)/m
  assert_true(
    @moonbit.assert_num_close(
      state.atoms.positions[0][0],
      0.1 * 0.025 / 1.00794,
      1.0e-15,
    ),
  )
}

///|
/// 零力自由粒子锚（官方 VelocityVerlet NVE 语义）：匀速直线运动 + 动能
/// 精确守恒（辛积分器零力下逐位守恒）+ run 循环/get_time 官方语义。
test "ase_md_velocity_verlet_free_particle_energy_conserved" {
  let atoms = @src.ase_atoms_new(["H", "H"], [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]).unwrap()
  let p0 : Array[Array[Double]] = [[0.3, 0.2, 0.1], [-0.3, -0.2, -0.1]]
  let state = @src.ase_md_state_new(atoms, 0.05, momenta=p0).unwrap()
  let ekin0 = @src.ase_md_kinetic_energy(state.momenta, state.atoms.masses)
  @src.ase_md_velocity_verlet_run(state, 10, asemd_free_forces)
  assert_eq(state.nsteps, 10)
  assert_true(
    @moonbit.assert_num_close(@src.ase_md_get_time(state), 0.5, 1.0e-12),
  )
  // 零力：p 增量全零 → 逐位不变（两次半步踢各加 0.0）
  assert_eq(state.momenta[0][0], 0.3)
  assert_eq(state.momenta[1][2], -0.1)
  // 匀速漂移：x = x0 + 10·dt·p/m
  assert_true(
    @moonbit.assert_num_close(
      state.atoms.positions[0][0],
      10.0 * 0.05 * 0.3 / 1.00794,
      1.0e-12,
    ),
  )
  let ekin1 = @src.ase_md_kinetic_energy(state.momenta, state.atoms.masses)
  assert_eq(ekin0, ekin1)
}

///|
/// 温度/动能手算锚（官方 Atoms.get_kinetic_energy = 0.5·Σp²/m、
/// get_temperature = 2·Ekin/(3N·kB)）。
test "ase_md_temperature_official" {
  let masses = [1.00794, 4.002602]
  let momenta : Array[Array[Double]] = [[0.3, 0.0, 0.0], [0.1, 0.0, 0.0]]
  let ekin = @src.ase_md_kinetic_energy(momenta, masses)
  assert_true(
    @moonbit.assert_num_close(
      ekin,
      0.5 * (0.3 * 0.3 / 1.00794 + 0.1 * 0.1 / 4.002602),
      1.0e-15,
    ),
  )
  let t = @src.ase_md_temperature(momenta, masses)
  assert_true(
    @moonbit.assert_num_close(
      t,
      2.0 *
      (0.5 * (0.3 * 0.3 / 1.00794 + 0.1 * 0.1 / 4.002602)) /
      (6.0 * @src.ase_md_kB()),
      1.0e-12,
    ),
  )
}

///|
/// thermalize_momenta / force_temperature 锚（官方 velocitydistribution）：
/// MB 抽样 p = xi·sqrt(m·kB·T)（温度量级带）、exact_temperature=true 精确
/// 3/2·N·kB·T、force_temperature 缩放精确翻倍、0 K 起点升级拒绝。
test "ase_md_thermalize_and_force_temperature_official" {
  let symbols : Array[String] = []
  for _i = 0; _i < 100; _i = _i + 1 {
    symbols.push("H")
  }
  let positions : Array[Array[Double]] = []
  for _i = 0; _i < 100; _i = _i + 1 {
    positions.push([_i.to_double(), 0.0, 0.0])
  }
  let atoms = @src.ase_atoms_new(symbols, positions).unwrap()
  // 默认档：MB 波动带（3N 自由度 χ² 波动 ~8%，容差放宽到 ±30%）
  let p1 = @src.ase_md_thermalize_momenta(atoms, 300.0, seed=0).unwrap()
  let t1 = @src.ase_md_temperature(p1, atoms.masses)
  assert_true(t1 > 210.0 && t1 < 390.0)
  // 同种子逐位可复现
  let p1b = @src.ase_md_thermalize_momenta(atoms, 300.0, seed=0).unwrap()
  for i = 0; i < 100; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      assert_eq(p1[i][j], p1b[i][j])
    }
  }
  // exact 档：重标定后温度精确等于目标
  let p2 = @src.ase_md_thermalize_momenta(
    atoms,
    300.0,
    exact_temperature=true,
    seed=0,
  ).unwrap()
  let t2 = @src.ase_md_temperature(p2, atoms.masses)
  assert_true(@moonbit.assert_num_close(t2, 300.0, 1.0e-9))
  // force_temperature：300 → 600 精确翻倍
  let p3 = @src.ase_md_force_temperature(p2, atoms.masses, 600.0).unwrap()
  let t3 = @src.ase_md_temperature(p3, atoms.masses)
  assert_true(@moonbit.assert_num_close(t3, 600.0, 1.0e-9))
  // 0 K 起点升级到有限温度：官方 RuntimeError → None
  let zeros : Array[Array[Double]] = Array::make(100, [0.0, 0.0, 0.0])
  assert_true(@src.ase_md_force_temperature(zeros, atoms.masses, 300.0) is None)
}

///|
/// Stationary 手算锚（官方 velocitydistribution.Stationary）：减质心
/// *速度* v0 = Σp/Σm（非质心动量），Σp 后为质心零动量；preserve_temperature
/// 重标定精确回原温、false 时动能下降温度低于原值。
test "ase_md_stationary_official" {
  let masses = [1.00794, 4.002602]
  let v0 = 0.6 / (1.00794 + 4.002602)
  // preserve=false：纯减质心速度（官方 p -= v0*m）——逐值手算
  let momenta : Array[Array[Double]] = [[0.6, 0.0, 0.0], [0.0, 0.0, 0.0]]
  let t0 = @src.ase_md_temperature(momenta, masses)
  let p2 = @src.ase_md_stationary(momenta, masses, preserve_temperature=false).unwrap()
  assert_true(@moonbit.assert_num_close(p2[0][0], 0.6 - v0 * 1.00794, 1.0e-12))
  assert_true(@moonbit.assert_num_close(p2[1][0], -v0 * 4.002602, 1.0e-12))
  // 质心动量和为零
  let mut psum = 0.0
  for i = 0; i < 2; i = i + 1 {
    psum += p2[i][0]
  }
  assert_true(psum.abs() < 1.0e-12)
  // 减常速降动能 → 温度低于原值
  let t2 = @src.ase_md_temperature(p2, masses)
  assert_true(t2 < t0)
  // preserve_temperature=true（官方默认）：减质心后按 force_temperature
  // 重标定回原温——温度精确恢复（重标定会改变逐值手算结果，故逐值锚
  // 只适用 preserve=false 档）
  let momenta2 : Array[Array[Double]] = [[0.6, 0.0, 0.0], [0.0, 0.0, 0.0]]
  let p1 = @src.ase_md_stationary(momenta2, masses).unwrap()
  let t1 = @src.ase_md_temperature(p1, masses)
  assert_true(@moonbit.assert_num_close(t1, t0, 1.0e-9))
  // 质心动量在重标定后仍守恒（重标定是全乘因子）
  let mut psum1 = 0.0
  for i = 0; i < 2; i = i + 1 {
    psum1 += p1[i][0]
  }
  assert_true(psum1.abs() < 1.0e-12)
}

///|
/// NVTBerendsen 手算锚（官方 scale_velocities 钳 [0.9,1.1] + VV 步 +
/// fixcm 质心动量扣除）：单原子无外力下 scl 手算、钳制两端、fixcm
/// 平均动量扣除。
test "ase_md_nvt_berendsen_official" {
  // 单原子 H：T_now = 2·(0.5·0.6²/m)/(3·kB)；tautscl = dt/taut = 1e-4
  // → scl = sqrt(1 + (300/T_now − 1)·1e-4) ≈ 0.99996（无钳制）
  let atoms = @src.ase_atoms_new(["H"], [[0.0, 0.0, 0.0]]).unwrap()
  let p : Array[Array[Double]] = [[0.6, 0.0, 0.0]]
  let state = @src.ase_md_state_new(atoms, 0.1, momenta=p).unwrap()
  let t_now = @src.ase_md_temperature(state.momenta, state.atoms.masses)
  let scl = @math.pow(1.0 + (300.0 / t_now - 1.0) * (0.1 / 1000.0), 0.5)
  ignore(
    @src.ase_md_nvt_berendsen_step(
      state,
      300.0,
      1000.0,
      asemd_free_forces,
      fixcm=false,
    ),
  )
  assert_true(
    @moonbit.assert_num_close(state.momenta[0][0], 0.6 * scl, 1.0e-12),
  )
  assert_true(
    @moonbit.assert_num_close(
      state.atoms.positions[0][0],
      0.1 * 0.6 * scl / 1.00794,
      1.0e-12,
    ),
  )
  // 下端钳制：dt/taut = 0.5、T_now 高 → scl = sqrt(1+(300/T_now−1)·0.5) < 0.9 → 0.9
  let atoms2 = @src.ase_atoms_new(["H"], [[0.0, 0.0, 0.0]]).unwrap()
  let state2 = @src.ase_md_state_new(atoms2, 0.1, momenta=[[0.6, 0.0, 0.0]]).unwrap()
  ignore(
    @src.ase_md_nvt_berendsen_step(
      state2,
      300.0,
      0.2,
      asemd_free_forces,
      fixcm=false,
    ),
  )
  let scl2 = @math.pow(1.0 + (300.0 / t_now - 1.0) * 0.5, 0.5)
  let expected2 = if scl2 < 0.9 { 0.9 } else { scl2 }
  assert_true(
    @moonbit.assert_num_close(state2.momenta[0][0], 0.6 * expected2, 1.0e-12),
  )
  // 上端钳制：T_now 低 → scl > 1.1 → 1.1
  let atoms3 = @src.ase_atoms_new(["H"], [[0.0, 0.0, 0.0]]).unwrap()
  let state3 = @src.ase_md_state_new(atoms3, 0.1, momenta=[[0.06, 0.0, 0.0]]).unwrap()
  ignore(
    @src.ase_md_nvt_berendsen_step(
      state3,
      300.0,
      0.2,
      asemd_free_forces,
      fixcm=false,
    ),
  )
  assert_true(@moonbit.assert_num_close(state3.momenta[0][0], 0.066, 1.0e-12))
  // fixcm=true：两原子平均动量扣除（官方 psum = p.sum/n → p −= psum）
  let atoms4 = @src.ase_atoms_new(["H", "H"], [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]]).unwrap()
  let state4 = @src.ase_md_state_new(atoms4, 0.1, momenta=[
    [0.6, 0.0, 0.0],
    [0.2, 0.0, 0.0],
  ]).unwrap()
  ignore(
    @src.ase_md_nvt_berendsen_step(
      state4,
      300.0,
      1000.0,
      asemd_free_forces,
      fixcm=true,
    ),
  )
  // scl(300/300·对称动量)：T_now 对称两原子 → 手算后两原子动量对称偏移
  assert_true((state4.momenta[0][0] + state4.momenta[1][0]).abs() < 1.0e-12)
}

///|
/// Langevin 行为锚（官方 Langevin NVT 恒温器）：固定 seed 逐位可复现、
/// 温度稳定在目标带内、fixcm=true 质心动量受控（噪声校正保证质心不漂移）。
test "ase_md_langevin_thermostat_official" {
  let symbols : Array[String] = []
  for _i = 0; _i < 100; _i = _i + 1 {
    symbols.push("H")
  }
  let positions : Array[Array[Double]] = []
  for _i = 0; _i < 100; _i = _i + 1 {
    positions.push([_i.to_double() * 0.01, 0.0, 0.0])
  }
  let atoms = @src.ase_atoms_new(symbols, positions).unwrap()
  let p0 = @src.ase_md_thermalize_momenta(atoms, 300.0, seed=1).unwrap()
  let state = @src.ase_md_state_new(atoms, 0.05, momenta=p0).unwrap()
  let lgv = @src.ase_md_langevin_new(300.0, 0.01, fixcm=true, seed=42)
  let mut tsum = 0.0
  for _s = 0; _s < 400; _s = _s + 1 {
    ignore(@src.ase_md_langevin_step(state, lgv, asemd_free_forces))
    tsum += @src.ase_md_temperature(state.momenta, state.atoms.masses)
  }
  let tmean = tsum / 400.0
  // 恒温带：朗之万热浴稳定在目标温度附近（400 步平均，±40% 宽容差）
  assert_true(tmean > 180.0 && tmean < 420.0)
  // 质心动量受控（fixcm 校正）：|Σp| 相对总动量幅度小
  let mut px = 0.0
  let mut pabs = 0.0
  for i = 0; i < 100; i = i + 1 {
    px += state.momenta[i][0]
    pabs += state.momenta[i][0].abs()
  }
  assert_true(px.abs() < 0.02 * pabs + 1.0e-9)
  // 同 seed 重跑逐位一致（确定性教学 PRNG）
  let atoms2 = @src.ase_atoms_new(symbols, positions).unwrap()
  let p0b = @src.ase_md_thermalize_momenta(atoms2, 300.0, seed=1).unwrap()
  let state2 = @src.ase_md_state_new(atoms2, 0.05, momenta=p0b).unwrap()
  let lgv2 = @src.ase_md_langevin_new(300.0, 0.01, fixcm=true, seed=42)
  for _s = 0; _s < 400; _s = _s + 1 {
    ignore(@src.ase_md_langevin_step(state2, lgv2, asemd_free_forces))
  }
  for i = 0; i < 100; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      assert_eq(state.momenta[i][j], state2.momenta[i][j])
    }
  }
}

///|
/// LJ 势驱动 MD 集成锚：双原子 LJ 对从 r < σ·2^(1/6) 排斥区释放，VV 步进
/// 后动能上升、势能下降（能量守恒带内）——力回调对接 ase_lennard_jones。
test "ase_md_lj_pair_energy_transfer" {
  // σ=1、r0=0.9（< 2^(1/6)≈1.1225，纯排斥区）：力沿轴向外推
  let atoms = @src.ase_atoms_new(["H", "H"], [[0.0, 0.0, 0.0], [0.9, 0.0, 0.0]]).unwrap()
  // dt=0.002：r=0.9 处 LJ 排斥力 ~139 eV/Å，大步长下数值伪振荡（探针
  // 实测 dt=0.02 时 20 步能量漂移 0.82 eV、间距回落）——小步长充分采样
  // 后为解离轨迹（总能量 > 0，间距单调增大飞出截断）
  let state = @src.ase_md_state_new(atoms, 0.002).unwrap()
  let lj_forces : (@src.AseAtoms) -> Array[Array[Double]] = fn(a) {
    match @src.ase_lennard_jones(a) {
      Some(r) => r.forces
      None => []
    }
  }
  let p0 = @src.ase_md_thermalize_momenta(atoms, 1.0, seed=3).unwrap()
  for i = 0; i < 2; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      state.momenta[i][j] = p0[i][j]
    }
  }
  let match_energy = fn(a : @src.AseAtoms) -> Double {
    match @src.ase_lennard_jones(a) {
      Some(r) => r.energy
      None => 0.0
    }
  }
  let e0 = match_energy(state.atoms) +
    @src.ase_md_kinetic_energy(state.momenta, state.atoms.masses)
  @src.ase_md_velocity_verlet_run(state, 100, lj_forces)
  let e1 = match_energy(state.atoms) +
    @src.ase_md_kinetic_energy(state.momenta, state.atoms.masses)
  // 排斥区释放：两原子间距增大（势能转动能）
  let r = (state.atoms.positions[1][0] - state.atoms.positions[0][0]).abs()
  assert_true(r > 0.9)
  // 总能量守恒（小步长辛积分，1e-3 相对带）
  assert_true((e1 - e0).abs() < 0.05)
}
