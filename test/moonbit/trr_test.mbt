///|
/// Tests for GROMACS TRR trajectory (第 31 项，XDR 大端教学级)——
/// 头部字节断言 / round-trip / magic 哨兵 / 多帧循环 / box 兼容。

// --- BE 字节手算锚点 -----------------------------------------------------------

///|
test "trr_write_header_bytes" {
  let traj = @src.Trajectory::new([])
  let text = @src.write_trr(traj)
  // magic 1993 = 0x07C9 → BE 字节 [0x00, 0x00, 0x07, 0xC9]
  assert_eq(text.unsafe_get(0).to_int() & 0xFF, 0)
  assert_eq(text.unsafe_get(1).to_int() & 0xFF, 0)
  assert_eq(text.unsafe_get(2).to_int() & 0xFF, 7)
  assert_eq(text.unsafe_get(3).to_int() & 0xFF, 201)
  // version "GMX_trn_file" 5 字节
  assert_true(text.contains("GMX_trn_file"))
}

// --- round-trip ----------------------------------------------------------------

///|
test "trr_roundtrip" {
  // 2 帧×3 原子，含负坐标与大坐标
  let frames = [
    [
      [0.0, 0.0, 0.0],
      [1.5, -2.0, 3.25],
      [100.0, -0.75, 42.0],
    ],
    [
      [10.0, 20.0, 30.0],
      [-5.0, 0.5, 1.25],
      [0.125, 8.0, -16.0],
    ],
  ]
  let traj = @src.Trajectory::new(frames)
  let bytes = @src.write_trr(traj)
  let back = @src.parse_trr(bytes)
  assert_eq(back.num_frames(), 2)
  assert_eq(back.num_atoms(), 3)
  // 坐标 f32 精度 1e-6（单位 nm 原样，无 Å 转换——doc 声明）
  let f0 = back.get_frame(0)
  assert_true(@moonbit.assert_num_close(f0[1][1], -2.0, 1.0e-6))
  assert_true(@moonbit.assert_num_close(f0[2][0], 100.0, 1.0e-5))
  let f1 = back.get_frame(1)
  assert_true(@moonbit.assert_num_close(f1[0][1], 20.0, 1.0e-5))
  assert_true(@moonbit.assert_num_close(f1[2][2], -16.0, 1.0e-5))
}

///|
test "trr_units_nm_untouched" {
  // 坐标 1.0 nm 原样 round-trip（无 Å 转换——TRR 与 DCD 单位惯例不同）
  let traj = @src.Trajectory::new([[[1.0, 2.0, 3.0]]])
  let back = @src.parse_trr(@src.write_trr(traj))
  assert_true(
    @moonbit.assert_num_close(back.get_frame(0)[0][1], 2.0, 1.0e-6),
  )
}

///|
test "trr_multi_frame_loop" {
  // 3 帧 round-trip（EOF 帧循环终止）
  let frames = [
    [[0.0, 0.0, 0.0]],
    [[1.0, 1.0, 1.0]],
    [[2.0, 2.0, 2.0]],
  ]
  let back = @src.parse_trr(@src.write_trr(@src.Trajectory::new(frames)))
  assert_eq(back.num_frames(), 3)
  assert_true(@moonbit.assert_num_close(back.get_frame(2)[0][0], 2.0, 1.0e-6))
}

///|
test "trr_parse_bad_magic" {
  // magic ≠ 1993 → 空 Trajectory 哨兵
  let back = @src.parse_trr("XXXX this is not a trr file")
  assert_eq(back.num_frames(), 0)
  assert_eq(back.num_atoms(), 0)
}

///|
test "trr_empty_trajectory" {
  // 空 Trajectory → 只有文件头 → parse 0 帧
  let back = @src.parse_trr(@src.write_trr(@src.Trajectory::new([])))
  assert_eq(back.num_frames(), 0)
}

// --- box 段兼容（parser 按 size 跳过）-------------------------------------------

///|
/// Inline big-endian int32 writer (test-local — 跨包私有 fn 不可见，
/// inline 惯例同 rdkit_vsa_atom_asa clamp 先例).
fn trr_t_w32(sb : StringBuilder, v : Int32) -> Unit {
  sb.write_char(((v >> 24) & 0xFF).to_uint16().unsafe_to_char())
  sb.write_char(((v >> 16) & 0xFF).to_uint16().unsafe_to_char())
  sb.write_char(((v >> 8) & 0xFF).to_uint16().unsafe_to_char())
  sb.write_char((v & 0xFF).to_uint16().unsafe_to_char())
}

///|
test "trr_parse_with_box_skip" {
  // 手工构造含 box 段（box_size=36）的最小 TRR：parser 按 size 跳过 box，
  // 提取坐标（1 帧 1 原子 x=[2.5, 0, 0]——f32 位模式硬编码：
  // 2.5 = 0x40200000（BE 4 字节 40 20 00 00），0.0 = 0x00000000）
  let sb = StringBuilder()
  // 文件头
  trr_t_w32(sb, 1993)
  trr_t_w32(sb, 12) // version XDR string 长度前缀
  sb.write_string("GMX_trn_file")
  trr_t_w32(sb, 0)
  trr_t_w32(sb, 0)
  trr_t_w32(sb, 1)
  trr_t_w32(sb, 0) // t = 0.0（f32 位模式）
  trr_t_w32(sb, 0) // lambda = 0.0
  // 帧：8 flag + natoms/step/t/lambda
  trr_t_w32(sb, 36) // box_size（有 box）
  trr_t_w32(sb, 0) // vir
  trr_t_w32(sb, 0) // pres
  trr_t_w32(sb, 0) // top
  trr_t_w32(sb, 0) // sym
  trr_t_w32(sb, 12) // x_size（1 原子×3×4）
  trr_t_w32(sb, 0) // v_size
  trr_t_w32(sb, 0) // f_size
  trr_t_w32(sb, 1) // natoms
  trr_t_w32(sb, 0) // step
  trr_t_w32(sb, 0) // t = 0.0
  trr_t_w32(sb, 0) // lambda = 0.0
  // box 9×f32（占位 0.0 = 位模式 0）
  for _k = 0; _k < 9; _k = _k + 1 {
    trr_t_w32(sb, 0)
  }
  // x 3×f32：2.5 / 0.0 / 0.0
  trr_t_w32(sb, 1075838976)
  trr_t_w32(sb, 0)
  trr_t_w32(sb, 0)
  let back = @src.parse_trr(sb.to_string())
  assert_eq(back.num_frames(), 1)
  assert_eq(back.num_atoms(), 1)
  assert_true(
    @moonbit.assert_num_close(back.get_frame(0)[0][0], 2.5, 1.0e-6),
  )
  assert_true(
    @moonbit.assert_num_close(back.get_frame(0)[0][1], 0.0, 1.0e-6),
  )
}
