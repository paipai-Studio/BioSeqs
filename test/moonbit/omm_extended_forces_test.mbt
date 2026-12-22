///|
/// OpenMM 扩展 Force 族对照测试 — 手算锚点固化
/// （RG [0,0,0]/[2,0,0] m=1/1 → Rg=1.0；加权 m=3/1 → Rg=√0.75≈0.866
/// centroid 质心距 r=2、expr 0.5*k*(x-r0)^2 k=10 r0=1 → 5.0
/// compound 直线 0/1/3 → x=1,v=2,f=3 求和 6.0；hbond x=v=1 → 2.0、角 π/2）

///|
test "test_omm_rg_force" {
  // 两点等质量 [0,0,0]/[2,0,0] → 质心 (1,0,0) → Rg=1.0
  let coords : Array[Array[Double]] = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]]
  let rg = @src.omm_rg_force_energy(coords~, masses=[1.0, 1.0]).unwrap()
  let d = if rg > 1.0 { rg - 1.0 } else { 1.0 - rg }
  assert_true(d < 0.000001)
  // 平移不变：[1,0,0]/[3,0,0] → 仍 1.0
  let rg2 = @src.omm_rg_force_energy(
    coords=[[1.0, 0.0, 0.0], [3.0, 0.0, 0.0]],
    masses=[1.0, 1.0],
  ).unwrap()
  let d2 = if rg2 > 1.0 { rg2 - 1.0 } else { 1.0 - rg2 }
  assert_true(d2 < 0.000001)
  // 加权 [0]/[2] m=3/1 → 质心 0.5 → Rg=√0.75≈0.866025
  let rg3 = @src.omm_rg_force_energy(
    coords=[[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]],
    masses=[3.0, 1.0],
  ).unwrap()
  let d3 = if rg3 > 0.8660254 { rg3 - 0.8660254 } else { 0.8660254 - rg3 }
  assert_true(d3 < 0.000001)
  // 校验：维度不一致/负质量/空 → None
  assert_true(
    @src.omm_rg_force_energy(coords=[[0.0, 0.0, 0.0]], masses=[]) is None,
  )
  assert_true(
    @src.omm_rg_force_energy(coords=[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], masses=[
      1.0, -1.0,
    ])
    is None,
  )
  assert_true(@src.omm_rg_force_energy(coords=[], masses=[]) is None)
}

///|
test "test_omm_centroid_bond" {
  // 两组各 1 原子 [0,0,0]/[2,0,0] → 质心距 2；
  // expr 0.5*k*(x-r0)^2，k=10、r0=1 → 0.5·10·(2−1)²=5.0
  let force = @src.omm_centroid_bond_force_new(expression="0.5*k*(x-r0)^2", globals=[
    ("k", 10.0),
    ("r0", 1.0),
  ])
  force.add_bond(gi=0, gj=1)
  let groups : Array[@src.OmmCentroidGroup] = [
    { atom_indices: [0], weights: [1.0], },
    { atom_indices: [1], weights: [1.0], },
  ]
  let coords : Array[Array[Double]] = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]]
  let e = @src.omm_centroid_bond_energy(force, coords~, groups~).unwrap()
  let d = if e > 5.0 { e - 5.0 } else { 5.0 - e }
  assert_true(d < 0.000001)
  // 多原子组加权质心：组0 = 原子0(权重0.25)+原子1(权重0.75)
  // coords [0,0,0]/[4,0,0] → 质心 x=3；组1 = 原子2 [6,0,0]；距离 3
  // expr "x" → 3.0
  let force2 = @src.omm_centroid_bond_force_new(expression="x")
  force2.add_bond(gi=0, gj=1)
  let groups2 : Array[@src.OmmCentroidGroup] = [
    { atom_indices: [0, 1], weights: [0.25, 0.75], },
    { atom_indices: [2], weights: [1.0], },
  ]
  let coords2 : Array[Array[Double]] = [
    [0.0, 0.0, 0.0],
    [4.0, 0.0, 0.0],
    [6.0, 0.0, 0.0],
  ]
  let e2 = @src.omm_centroid_bond_energy(force2, coords=coords2, groups=groups2).unwrap()
  let d2 = if e2 > 3.0 { e2 - 3.0 } else { 3.0 - e2 }
  assert_true(d2 < 0.000001)
}

///|
test "test_omm_compound_bond" {
  // 3 粒子直线 0/1/3：x=1、v=2、f=3 → "x+v+f"=6.0
  let force = @src.omm_compound_bond_force_new(expression="x+v+f")
  force.add_term(particles=[0, 1, 2])
  let coords : Array[Array[Double]] = [
    [0.0, 0.0, 0.0],
    [1.0, 0.0, 0.0],
    [3.0, 0.0, 0.0],
  ]
  let e = @src.omm_compound_bond_energy(force, coords~).unwrap()
  let d = if e > 6.0 { e - 6.0 } else { 6.0 - e }
  assert_true(d < 0.000001)
  // 2 粒子组（v/f=0）expr "x" → 1.0
  let force2 = @src.omm_compound_bond_force_new(expression="x")
  force2.add_term(particles=[0, 1])
  let e2 = @src.omm_compound_bond_energy(force2, coords~).unwrap()
  let d2 = if e2 > 1.0 { e2 - 1.0 } else { 1.0 - e2 }
  assert_true(d2 < 0.000001)
}

///|
test "test_omm_many_particle" {
  // 3 点同 compound 遍历唯一三元组 → "x+v+f"=6.0
  let force = @src.omm_many_particle_force_new(
    expression="x+v+f",
    num_particles=3,
  )
  let coords : Array[Array[Double]] = [
    [0.0, 0.0, 0.0],
    [1.0, 0.0, 0.0],
    [3.0, 0.0, 0.0],
  ]
  let e = @src.omm_many_particle_energy(force, coords~).unwrap()
  let d = if e > 6.0 { e - 6.0 } else { 6.0 - e }
  assert_true(d < 0.000001)
  // 4 点 → C(4,3)=4 个三元组，expr "x" 累加（各三元组首两粒子距离）
  // 点 0/1/3/6 等距 1：三元组 (0,1,2)x=1、(0,1,3)x=1、(0,2,3)x=3、(1,2,3)x=2 → 7.0
  let force2 = @src.omm_many_particle_force_new(expression="x", num_particles=4)
  let coords2 : Array[Array[Double]] = [
    [0.0, 0.0, 0.0],
    [1.0, 0.0, 0.0],
    [3.0, 0.0, 0.0],
    [6.0, 0.0, 0.0],
  ]
  let e2 = @src.omm_many_particle_energy(force2, coords=coords2).unwrap()
  let d2 = if e2 > 7.0 { e2 - 7.0 } else { 7.0 - e2 }
  assert_true(d2 < 0.000001)
}

///|
test "test_omm_hbond" {
  // d(0,0,0) h(1,0,0) a(1,1,0)：x=dist(h,a)=1、v=dist(d,h)=1 → "x+v"=2.0
  let force = @src.omm_hbond_force_new(expression="x+v")
  force.add_term(donor=0, hydrogen=1, acceptor=2)
  let coords : Array[Array[Double]] = [
    [0.0, 0.0, 0.0],
    [1.0, 0.0, 0.0],
    [1.0, 1.0, 0.0],
  ]
  let e = @src.omm_hbond_energy(force, coords~).unwrap()
  let d = if e > 2.0 { e - 2.0 } else { 2.0 - e }
  assert_true(d < 0.000001)
  // 角 f = 90° = π/2 ≈ 1.5707963：expr "f"
  let force2 = @src.omm_hbond_force_new(expression="f")
  force2.add_term(donor=0, hydrogen=1, acceptor=2)
  let e2 = @src.omm_hbond_energy(force2, coords~).unwrap()
  let d2 = if e2 > 1.5707963 { e2 - 1.5707963 } else { 1.5707963 - e2 }
  assert_true(d2 < 0.00001)
}

///|
test "test_omm_extended_forces_validation" {
  // centroid 越界组索引 → None
  let f1 = @src.omm_centroid_bond_force_new(expression="x")
  f1.add_bond(gi=0, gj=9)
  let groups : Array[@src.OmmCentroidGroup] = [
    { atom_indices: [0], weights: [1.0], },
  ]
  assert_true(
    @src.omm_centroid_bond_energy(f1, coords=[[0.0, 0.0, 0.0]], groups~) is None,
  )
  // compound 粒子索引越界 → None
  let f2 = @src.omm_compound_bond_force_new(expression="x")
  f2.add_term(particles=[0, 9])
  assert_true(
    @src.omm_compound_bond_energy(f2, coords=[[0.0, 0.0, 0.0]]) is None,
  )
  // many particle num_particles 超 coords → None
  let f3 = @src.omm_many_particle_force_new(expression="x", num_particles=5)
  assert_true(
    @src.omm_many_particle_energy(f3, coords=[[0.0, 0.0, 0.0]]) is None,
  )
}
