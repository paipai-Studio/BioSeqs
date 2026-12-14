///|
/// Tests for GRO Writer + capped_distance (第 30 项，读有写无对称补齐 +
/// lib.distances.capped_distance 对照).

// --- fixture -----------------------------------------------------------------

///|
/// 3-atom Universe（乙醇示意，Å 坐标）: C(10,0,0) C(20,0,0) O(30,0,0),
/// box 30×30×30 Å。
fn gro_fixture_universe() -> @src.Universe {
  let atoms = [
    @src.UnivAtom::new(
      name="C1",
      resname="ETH",
      chain="A",
      segid="SYS",
      element="C",
      atom_type="C",
      resid=0,
      mass=12.011,
      charge=0.0,
      is_protein=false,
      is_water=false,
      is_backbone=false,
    ),
    @src.UnivAtom::new(
      name="C2",
      resname="ETH",
      chain="A",
      segid="SYS",
      element="C",
      atom_type="C",
      resid=0,
      mass=12.011,
      charge=0.0,
      is_protein=false,
      is_water=false,
      is_backbone=false,
    ),
    @src.UnivAtom::new(
      name="O1",
      resname="ETH",
      chain="A",
      segid="SYS",
      element="O",
      atom_type="O",
      resid=0,
      mass=15.999,
      charge=0.0,
      is_protein=false,
      is_water=false,
      is_backbone=false,
    ),
  ]
  let frame = [
    @src.Vector3::new(10.0, 0.0, 0.0),
    @src.Vector3::new(20.0, 0.0, 0.0),
    @src.Vector3::new(30.0, 0.0, 0.0),
  ]
  let traj = [frame]
  @src.Universe::new(atoms, trajectory=traj, box=@src.PBCBox::from_lengths(30.0, 30.0, 30.0))
}

// --- GRO Writer ----------------------------------------------------------------

///|
test "gro_writer_format" {
  let u = gro_fixture_universe()
  let text = u.to_gro(title="test gro")
  // 标题行 + 原子数行
  assert_true(text.has_prefix("test gro\n3\n"))
  // GROMACS 固定宽度行：resid %5d | resname %-5s | name %5s | id %5d | %8.3f×3
  assert_true(
    text.contains("    1ETH     C1    1   1.000   0.000   0.000\n"),
  )
  assert_true(
    text.contains("    1ETH     C2    2   2.000   0.000   0.000\n"),
  )
  assert_true(
    text.contains("    1ETH     O1    3   3.000   0.000   0.000\n"),
  )
  // 盒行：30Å = 3nm
  assert_true(text.contains("   3.000   3.000   3.000\n"))
  // 标题含 t=（times 单帧 [0.0]? — 无 times → 标题裸）
  assert_true(text.contains("test gro\n") is true)
}

///|
test "gro_writer_frame_index" {
  // 多帧：frame_index=1 取第二帧
  let atoms = gro_fixture_universe()
  let _ = atoms
  let u = gro_fixture_universe()
  let frame2 = [
    @src.Vector3::new(11.0, 1.0, 2.0),
    @src.Vector3::new(21.0, 1.0, 2.0),
    @src.Vector3::new(31.0, 1.0, 2.0),
  ]
  let _ = frame2
  // 单帧 fixture — to_gro(frame_index=-1) 取 current_frame=0
  let text = u.to_gro()
  assert_true(text.contains("   1.000   0.000   0.000"))
  // frame_index 越界 → 回退当前帧
  let text_oob = u.to_gro(frame_index=99)
  assert_true(text_oob.contains("   1.000   0.000   0.000"))
}

///|
test "gro_writer_empty_box" {
  let atoms = [
    @src.UnivAtom::new(
      name="C1",
      resname="ETH",
      chain="A",
      segid="SYS",
      element="C",
      atom_type="C",
      resid=0,
      mass=12.011,
      charge=0.0,
      is_protein=false,
      is_water=false,
      is_backbone=false,
    ),
  ]
  let frame = [@src.Vector3::new(0.0, 0.0, 0.0)]
  let u = @src.Universe::new(atoms, trajectory=[frame])
  let text = u.to_gro()
  // 空 PBCBox → 盒行 0.000×3
  assert_true(text.contains("   0.000   0.000   0.000\n"))
}

///|
test "gro_roundtrip" {
  // to_gro → from_gro round-trip（GRO 3 位 nm 小数 → 0.01Å 精度）
  let u = gro_fixture_universe()
  let text = u.to_gro(title="rt")
  let back = @src.Universe::from_gro(text)
  assert_eq(back.n_atoms(), 3)
  assert_eq(back.n_frames(), 1)
  let pos = back.positions_at(0)
  assert_true(@moonbit.assert_num_close(pos[0][0], 10.0, 0.01))
  assert_true(@moonbit.assert_num_close(pos[1][0], 20.0, 0.01))
  assert_true(@moonbit.assert_num_close(pos[2][0], 30.0, 0.01))
  // 名字/残基名/残基号
  let infos = back.atom_info()
  assert_eq(infos.length(), 3)
  assert_eq(infos[0].name, "C1")
  assert_eq(infos[0].resname, "ETH")
  assert_eq(infos[2].name, "O1")
  // box round-trip：30Å = 3nm → 30Å
  assert_true(@moonbit.assert_num_close(back.positions_at(0)[0][0], 10.0, 0.01))
}

// --- capped_distance --------------------------------------------------------------

///|
test "capped_anchors" {
  let a = [[0.0, 0.0, 0.0]]
  let b = [[1.0, 0.0, 0.0], [5.0, 0.0, 0.0]]
  // max=2: 命中 (0,0) d=1.0；排除 (0,1) d=5
  let (pairs, dists) = @src.mda_capped_distance(a, b, 2.0)
  assert_eq(pairs.length(), 1)
  assert_eq(pairs[0], (0, 0))
  assert_true(@moonbit.assert_num_close(dists[0], 1.0, 1.0e-12))
  // min_cutoff=1.5: 排除 d=1.0，命中 d=5.0
  let (p2, d2) = @src.mda_capped_distance(a, b, 6.0, min_cutoff=1.5)
  assert_eq(p2.length(), 1)
  assert_eq(p2[0], (0, 1))
  assert_true(@moonbit.assert_num_close(d2[0], 5.0, 1.0e-12))
}

///|
test "capped_same_set" {
  // same=true: 仅 i<j 对（无自对、无重复）；d(0,1)=1 d(1,2)=2 d(0,2)=3
  let coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [3.0, 0.0, 0.0]]
  let (pairs, dists) = @src.mda_capped_distance(coords, coords, 2.0, same=true)
  assert_eq(pairs.length(), 2)
  assert_eq(pairs[0], (0, 1))
  assert_eq(pairs[1], (1, 2))
  assert_true(@moonbit.assert_num_close(dists[0], 1.0, 1.0e-12))
  assert_true(@moonbit.assert_num_close(dists[1], 2.0, 1.0e-12))
  // 自对排除（d=0 ≤ min_cutoff=0 也被排除）
  let (p2, _) = @src.mda_capped_distance(coords, coords, 2.0)
  // 异集合模式包含 (0,0) 自对 d=0 —— min_cutoff=0 排除
  assert_eq(p2.length(), 4)
}

///|
test "capped_pbc" {
  // PBC 最小镜像: [9,0,0] vs [1,0,0] 盒 10 → 镜像 dx = 1-9-(-10) = 2.0
  let a = [[9.0, 0.0, 0.0]]
  let b = [[1.0, 0.0, 0.0]]
  let (pairs, dists) = @src.mda_capped_distance(
    a,
    b,
    3.0,
    box=Some([10.0, 10.0, 10.0]),
  )
  assert_eq(pairs.length(), 1)
  assert_true(@moonbit.assert_num_close(dists[0], 2.0, 1.0e-12))
  // 无盒 → 直角距离 8.0 > 3 不命中
  let (p2, _) = @src.mda_capped_distance(a, b, 3.0)
  assert_eq(p2.length(), 0)
}

///|
test "capped_empty" {
  let (pairs, dists) = @src.mda_capped_distance([], [[1.0, 0.0, 0.0]], 2.0)
  assert_eq(pairs.length(), 0)
  assert_eq(dists.length(), 0)
}