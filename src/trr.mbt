/// trr.mbt — GROMACS TRR trajectory（第 31 项，MDAnalysis TRR 对照，
/// XDR 大端序教学级）。
///
/// 数据栈：复用 dcd.mbt 的 Trajectory 结构与 `dcd_f32_bits`（Double→f32
/// IEEE 754 编码，NaN/0/溢出处理完整）。
///
/// TRR 布局（按 GROMACS trrio.cpp 文档惯例，环境离线无源码，教学级）：
///   文件头（仅首帧前）：magic 1993（int32 BE）、"GMX_trn_file"（5 字节）、
///   header_size（int32）、frame_size（int32）、nsteps（int32）、t（f32）、
///   lambda（f32）。
///   每帧（循环至 EOF）：box_size/vir_size/pres_size/top_size/sym_size/
///   x_size/v_size/f_size（8 个 int32 flag——字节数或 0）+ natoms（int32）+
///   step（int32）+ t（f32）+ lambda（f32）+ box（9×f32，若 box_size）+
///   vir/pres（各 9×f32）+ x（natoms×3×f32，若 x_size）+ v/f（同 x）。
///
/// 诚实声明：
///   - writer 输出坐标-only（box/v/force flag=0——Trajectory 结构无 box
///     字段）；parser 兼容含 box/vir/pres 的真实文件（按 size 跳过）
///   - 坐标单位 nm 原样保留（GROMACS 惯例；与 DCD 的 Å 不同——两个格式
///     单位不一致为各自惯例，doc 声明）
///   - XTC 保留缺口声明（xdr 3D 压缩算法教学级成本不匹配）
///   - round-to-nearest-even 教学级：f32 编码复用 dcd_f32_bits（舍入模式
///     以该实现为准）

// ---------------------------------------------------------------------------
// Big-endian helpers（镜像 dcd.mbt LE helpers 的 BE 版）
// ---------------------------------------------------------------------------

///|
fn trr_write_i32_be(sb : StringBuilder, v : Int32) -> Unit {
  sb.write_char(((v >> 24) & 0xFF).to_uint16().unsafe_to_char())
  sb.write_char(((v >> 16) & 0xFF).to_uint16().unsafe_to_char())
  sb.write_char(((v >> 8) & 0xFF).to_uint16().unsafe_to_char())
  sb.write_char((v & 0xFF).to_uint16().unsafe_to_char())
}

///|
fn trr_write_f32_be(sb : StringBuilder, v : Double) -> Unit {
  trr_write_i32_be(sb, dcd_f32_bits(v))
}

///|
fn trr_read_i32_be(data : String, pos : Int32) -> (Int32, Int32) {
  let b0 = data.unsafe_get(pos).to_int() & 0xFF
  let b1 = data.unsafe_get(pos + 1).to_int() & 0xFF
  let b2 = data.unsafe_get(pos + 2).to_int() & 0xFF
  let b3 = data.unsafe_get(pos + 3).to_int() & 0xFF
  ((b0 << 24) | (b1 << 16) | (b2 << 8) | b3, pos + 4)
}

///|
fn trr_read_f32_be(data : String, pos : Int32) -> (Double, Int32) {
  let b0 = data.unsafe_get(pos).to_int() & 0xFF
  let b1 = data.unsafe_get(pos + 1).to_int() & 0xFF
  let b2 = data.unsafe_get(pos + 2).to_int() & 0xFF
  let b3 = data.unsafe_get(pos + 3).to_int() & 0xFF
  let sign = if b0 >= 128 { -1.0 } else { 1.0 }
  let exponent = (b0 & 0x7F) * 2 + (b1 >> 7)
  let fraction = ((b1 & 0x7F) * 65536 + b2 * 256 + b3).to_double() / 8388608.0
  let value = if exponent == 0 && fraction == 0.0 {
    0.0
  } else if exponent == 0 {
    // subnormal
    fraction * 1.1754943508222875e-38
  } else if exponent == 255 {
    // Inf/NaN → NaN 教学级
    0.0 / 0.0
  } else {
    sign * (1.0 + fraction) * @math.pow(2.0, (exponent - 127).to_double())
  }
  (value, pos + 4)
}

// ---------------------------------------------------------------------------
// Write / parse
// ---------------------------------------------------------------------------

///|
/// Serialize a trajectory to GROMACS TRR bytes（XDR 大端，坐标-only）：
/// 文件头 magic/version/尺寸 + 每帧 8 个 size flag（box/vir/pres/top/sym
/// = 0，x = natoms×12，v/f = 0）+ natoms/step/t/lambda + 坐标 f32 BE。
/// 坐标单位 nm 原样（GROMACS 惯例，与 DCD 的 Å 不同——doc 声明）。
pub fn write_trr(traj : Trajectory) -> String {
  let sb = StringBuilder()
  let n_frames = traj.frames.length()
  let n_atoms = traj.num_atoms()
  // 文件头
  trr_write_i32_be(sb, 1993)
  // version：XDR string（int32 长度前缀 + 内容）——"GMX_trn_file"
  let version = "GMX_trn_file"
  trr_write_i32_be(sb, version.length())
  for i = 0; i < version.length(); i = i + 1 {
    sb.write_char(version.unsafe_get(i).unsafe_to_char())
  }
  trr_write_i32_be(sb, 0) // header_size（教学级 0）
  trr_write_i32_be(sb, 0) // frame_size（教学级 0）
  trr_write_i32_be(sb, n_frames) // nsteps = 帧数
  trr_write_f32_be(sb, 0.0) // t
  trr_write_f32_be(sb, 0.0) // lambda
  // 每帧
  for f = 0; f < n_frames; f = f + 1 {
    let frame = traj.frames[f]
    trr_write_i32_be(sb, 0) // box_size（Trajectory 无 box——教学级 0）
    trr_write_i32_be(sb, 0) // vir_size
    trr_write_i32_be(sb, 0) // pres_size
    trr_write_i32_be(sb, 0) // top_size
    trr_write_i32_be(sb, 0) // sym_size
    trr_write_i32_be(sb, n_atoms * 12) // x_size
    trr_write_i32_be(sb, 0) // v_size
    trr_write_i32_be(sb, 0) // f_size
    trr_write_i32_be(sb, n_atoms)
    trr_write_i32_be(sb, f) // step = 帧索引
    trr_write_f32_be(sb, f.to_double()) // t
    trr_write_f32_be(sb, 0.0) // lambda
    for atom in frame {
      for coord in atom {
        trr_write_f32_be(sb, coord)
      }
    }
  }
  sb.to_string()
}

///|
/// Parse GROMACS TRR bytes into a Trajectory（坐标-only 提取——box/vir/
/// pres 数据按 size 跳过；x/v/f flag 决定帧数据布局）。magic ≠ 1993 →
/// 空 Trajectory（教学级哨兵）。EOF 帧终止。坐标单位 nm 原样。
pub fn parse_trr(content : String) -> Trajectory {
  let empty = Trajectory::new([])
  let mut pos = 0
  // magic
  let (magic, p1) = trr_read_i32_be(content, pos)
  pos = p1
  if magic != 1993 {
    return empty
  }
  // version：XDR string（int32 长度前缀 + 内容）——长度读出后跳过
  let (vlen, pv) = trr_read_i32_be(content, pos)
  pos = pv
  if vlen < 0 || pos + vlen > content.length() {
    return empty
  }
  pos = pos + vlen
  // header_size + frame_size（教学级忽略）
  let (_, p2) = trr_read_i32_be(content, pos)
  pos = p2
  let (_, p3) = trr_read_i32_be(content, pos)
  pos = p3
  // nsteps/t/lambda（文件头）
  let (_, p4) = trr_read_i32_be(content, pos)
  pos = p4
  let (_, p5) = trr_read_f32_be(content, pos)
  pos = p5
  let (_, p6) = trr_read_f32_be(content, pos)
  pos = p6
  // 帧循环
  let frames : Array[Array[Array[Double]]] = Array(capacity=0)
  let mut frame_guard = 0
  while pos + 32 <= content.length() {
    frame_guard = frame_guard + 1
    if frame_guard > 100000 {
      break
    }
    // 8 个 size flag
    let (box_size, q1) = trr_read_i32_be(content, pos)
    pos = q1
    let (vir_size, q2) = trr_read_i32_be(content, pos)
    pos = q2
    let (pres_size, q3) = trr_read_i32_be(content, pos)
    pos = q3
    let (top_size, q4) = trr_read_i32_be(content, pos)
    pos = q4
    let (sym_size, q5) = trr_read_i32_be(content, pos)
    pos = q5
    let (x_size, q6) = trr_read_i32_be(content, pos)
    pos = q6
    let (v_size, q7) = trr_read_i32_be(content, pos)
    pos = q7
    let (f_size, q8) = trr_read_i32_be(content, pos)
    pos = q8
    // natoms/step/t/lambda
    let (natoms, q9) = trr_read_i32_be(content, pos)
    pos = q9
    let (_, q10) = trr_read_i32_be(content, pos)
    pos = q10
    let (_, q11) = trr_read_f32_be(content, pos)
    pos = q11
    let (_, q12) = trr_read_f32_be(content, pos)
    pos = q12
    if natoms <= 0 || natoms > 10000000 {
      break
    }
    // box（9×f32，若 box_size）
    if box_size > 0 {
      pos = pos + 36
    }
    // vir/pres（各 9×f32）
    if vir_size > 0 {
      pos = pos + vir_size
    }
    if pres_size > 0 {
      pos = pos + pres_size
    }
    // top/sym（教学级 size 字节跳过）
    if top_size > 0 {
      pos = pos + top_size
    }
    if sym_size > 0 {
      pos = pos + sym_size
    }
    // x（natoms×3 f32，若 x_size）
    let frame : Array[Array[Double]] = Array(capacity=natoms)
    if x_size > 0 {
      for _a = 0; _a < natoms; _a = _a + 1 {
        let row : Array[Double] = Array(capacity=3)
        for _c = 0; _c < 3; _c = _c + 1 {
          let (v, px) = trr_read_f32_be(content, pos)
          pos = px
          row.push(v)
        }
        frame.push(row)
      }
    }
    // v/f（按 size 跳过）
    if v_size > 0 {
      pos = pos + v_size
    }
    if f_size > 0 {
      pos = pos + f_size
    }
    if x_size > 0 {
      frames.push(frame)
    }
    // EOF 检查：pos 不再推进（flag 全 0 且无 x）→ 死循环保护
    if x_size == 0 && box_size == 0 {
      break
    }
  }
  Trajectory::new(frames)
}
