// scanpy_datasets_test.mbt — scanpy.datasets 教学版锚（遗留清单收官项）。
// 官方语义核对（2026-12-21，scverse/scanpy@main）：src/scanpy/datasets/
// _datasets.py（blobs/krumsiek11/toggleswitch 后处理）、anndata
// src/anndata/_io/read.py `_read_text`（注释行列名/表头判定/首列 obs 名/
// cols[1:] 宽度裁剪/引号剥离）、sklearn _samples_generator.py `make_blobs`
// （均匀 center_box 中心、逐簇 normal 块、余数加前簇、shuffle=True）。

///|
/// read_text 手算锚（krumsiek11 同构）：列名取最后一条注释行且宽于数据时
/// 裁掉首列（`it` 索引列语义）、首列作 obs 名、X 值逐位。
test "scanpy_datasets_read_text_comment_columns" {
  let adata = @src.scanpy_read_text(
    "# idx g1 g2 g3\nr1 1 2 3\nr2 4 5 6\n",
    first_column_names=true,
  )
  assert_eq(adata.n_obs(), 2)
  assert_eq(adata.n_vars(), 3)
  assert_eq((adata.get_var_names()[0], adata.get_var_names()[2]), ("g1", "g3"))
  assert_eq((adata.get_obs_names()[0], adata.get_obs_names()[1]), ("r1", "r2"))
  let x = adata.x_matrix()
  assert_true(@moonbit.assert_num_close(x[0][0], 1.0, 1.0e-12))
  assert_true(@moonbit.assert_num_close(x[1][2], 6.0, 1.0e-12))
}

///|
/// read_text 默认名锚：无注释无表头且首列为数值时 obs/var 名默认
/// `0..n-1`（anndata 默认 index）。
test "scanpy_datasets_read_text_default_names" {
  let adata = @src.scanpy_read_text("1 2\n3 4\n")
  assert_eq(adata.n_obs(), 2)
  assert_eq(adata.n_vars(), 2)
  assert_eq((adata.get_obs_names()[0], adata.get_obs_names()[1]), ("0", "1"))
  assert_eq((adata.get_var_names()[0], adata.get_var_names()[1]), ("0", "1"))
  let x = adata.x_matrix()
  assert_true(@moonbit.assert_num_close(x[1][0], 3.0, 1.0e-12))
}

///|
/// read_text 首列名自动检测锚：first_column_names 未显式给出但首字段非
/// 浮点时自动按 obs 名处理（官方 `not is_float(line_list[0]) or
/// first_column_names` 升级路径）+ 注释行引号剥离。
test "scanpy_datasets_read_text_first_column_detect" {
  let adata = @src.scanpy_read_text("c1 c2\nr1 1\nr2 2\n")
  assert_eq(adata.n_obs(), 2)
  assert_eq(adata.n_vars(), 1)
  // 官方 cols.size(2) > data.shape[1](1) → cols[1:] 裁掉表头首列（idx 语义）
  assert_eq(
    (adata.get_var_names().length(), adata.get_var_names()[0]),
    (1, "c2"),
  )
  assert_eq((adata.get_obs_names()[0], adata.get_obs_names()[1]), ("r1", "r2"))
}

///|
/// krumsiek11 官方数据锚：640 obs × 11 vars（4 realization × 160 步），
/// 列名来自注释行裁剪（`it` 去除后 11 基因）、obs 名为时间步（跨分支重复，
/// 官方 UserWarning 行为）、X 首尾行逐位、uns iroot/highlights、cell_type
/// 官方切片边界。
test "scanpy_datasets_krumsiek11_official" {
  let adata = @src.scanpy_krumsiek11()
  assert_eq(adata.n_obs(), 640)
  assert_eq(adata.n_vars(), 11)
  let genes = adata.get_var_names()
  assert_eq(
    (genes[0], genes[1], genes[2], genes[3], genes[4]),
    ("Gata2", "Gata1", "Fog1", "EKLF", "Fli1"),
  )
  assert_eq((genes[5], genes[6], genes[7]), ("SCL", "Cebpa", "Pu.1"))
  assert_eq((genes[8], genes[9], genes[10]), ("cJun", "EgrNab", "Gfi1"))
  let obs = adata.get_obs_names()
  // 时间步 obs 名跨 4 个 realization 重复（官方 docstring 行为）
  assert_eq((obs[0], obs[159], obs[160], obs[639]), ("0", "159", "0", "159"))
  let x = adata.x_matrix()
  let first = x[0]
  let first_expected = [
    0.8032, -0.0005, -0.0001, 0.0003, 0.0013, 0.0011, 0.7997, 0.8017, 0.0006, 0.0009,
    0.0002,
  ]
  for j = 0; j < 11; j = j + 1 {
    assert_true(@moonbit.assert_num_close(first[j], first_expected[j], 1.0e-12))
  }
  let last = x[639]
  let last_expected = [
    0.0049, 0.0002, -0.0013, 0.0054, -0.0036, 0.0009, 1.0011, 0.9967, 0.0066, -0.0033,
    0.9177,
  ]
  for j = 0; j < 11; j = j + 1 {
    assert_true(@moonbit.assert_num_close(last[j], last_expected[j], 1.0e-12))
  }
  match adata.get_uns("iroot") {
    Some(JsonNum(v)) => assert_true(@moonbit.assert_num_close(v, 0.0, 1.0e-12))
    _ => assert_true(false)
  }
  match adata.get_uns("highlights") {
    Some(JsonObj(map)) => {
      match map.get("159") {
        Some(JsonStr(s)) => assert_eq(s, "Mo")
        _ => assert_true(false)
      }
      match map.get("619") {
        Some(JsonStr(s)) => assert_eq(s, "Neu")
        _ => assert_true(false)
      }
    }
    _ => assert_true(false)
  }
  match adata.obs_column("cell_type") {
    Some(ct) => {
      // 官方切片：[80:160]=Mo、[240:320]=Ery、[400:480]=Mk、[560:640]=Neu
      assert_eq(
        (ct[0], ct[79], ct[80], ct[159]),
        ("progenitor", "progenitor", "Mo", "Mo"),
      )
      assert_eq(
        (ct[160], ct[239], ct[240], ct[319]),
        ("progenitor", "progenitor", "Ery", "Ery"),
      )
      assert_eq((ct[400], ct[479], ct[480]), ("Mk", "Mk", "progenitor"))
      assert_eq((ct[560], ct[639]), ("Neu", "Neu"))
    }
    None => assert_true(false)
  }
}

///|
/// toggleswitch 官方数据锚：200 obs × 2 vars、X 首尾行逐位、uns iroot=0、
/// obs 名为时间步（0..99 × 2 realization，官方 deprecated 函数语义保持）。
test "scanpy_datasets_toggleswitch_official" {
  let adata = @src.scanpy_toggleswitch()
  assert_eq(adata.n_obs(), 200)
  assert_eq(adata.n_vars(), 2)
  assert_eq(adata.get_var_names()[0], "0")
  let x = adata.x_matrix()
  assert_true(@moonbit.assert_num_close(x[0][0], 0.8052, 1.0e-12))
  assert_true(@moonbit.assert_num_close(x[0][1], 0.7880, 1.0e-12))
  assert_true(@moonbit.assert_num_close(x[199][0], 0.0075, 1.0e-12))
  assert_true(@moonbit.assert_num_close(x[199][1], 0.9499, 1.0e-12))
  let obs = adata.get_obs_names()
  assert_eq((obs[0], obs[99], obs[199]), ("0", "99", "99"))
  match adata.get_uns("iroot") {
    Some(JsonNum(v)) => assert_true(@moonbit.assert_num_close(v, 0.0, 1.0e-12))
    _ => assert_true(false)
  }
}

///|
/// blobs 默认锚（官方 blobs() = make_blobs(640, 11, 5, std=1) 包装）：
/// 640 × 11、obs["blobs"] 簇 id 字符串、shuffle 后簇计数守恒 5 × 128、
/// 组内标准差 ≈ cluster_std=1、组质心在 center_box ± 采样波动内。
test "scanpy_datasets_blobs_default_official" {
  let adata = @src.scanpy_blobs()
  assert_eq(adata.n_obs(), 640)
  assert_eq(adata.n_vars(), 11)
  match adata.obs_column("blobs") {
    Some(labels) => {
      // 官方 obs=dict(blobs=y.astype(str))：簇 id 字符串
      let counts : Map[String, Int32] = Map([])
      for k = 0; k < 640; k = k + 1 {
        counts[labels[k]] = counts.get(labels[k]).unwrap_or(0) + 1
      }
      assert_eq(counts.length(), 5)
      for c = 0; c < 5; c = c + 1 {
        assert_eq(counts.get(c.to_string()).unwrap_or(-1), 128)
      }
      // shuffle 后首段标签混合（官方 shuffle=True；未洗牌则前 8 个全为簇 0）
      let mut same = true
      for k = 1; k < 8; k = k + 1 {
        if labels[k] != labels[0] {
          same = false
        }
      }
      assert_true(!same)
      // 官方语义：每簇每坐标 N(center_j, cluster_std)——组内标准差须按
      // 单坐标计算（跨坐标 pooled 会把 center_box [-10,10] 的中心坐标
      // 方差 σ≈5.77 混入，pooled std ≈ sqrt(1+33) ≈ 5.86，探针实测 4.94）
      let x = adata.x_matrix()
      for c = 0; c < 5; c = c + 1 {
        for j = 0; j < 11; j = j + 1 {
          let mut sum = 0.0
          let mut cnt = 0
          for k = 0; k < 640; k = k + 1 {
            if labels[k] == c.to_string() {
              sum += x[k][j]
              cnt += 1
            }
          }
          let mean = sum / cnt.to_double()
          let mut ss = 0.0
          for k = 0; k < 640; k = k + 1 {
            if labels[k] == c.to_string() {
              let d = x[k][j] - mean
              ss += d * d
            }
          }
          let std = (ss / cnt.to_double()).sqrt()
          // 128 样本单坐标 std 估计，3σ 容差（σ_std ≈ 1/sqrt(2·127) ≈ 0.063）
          assert_true(@moonbit.assert_num_close(std, 1.0, 0.3))
        }
        // 组质心坐标在 center_box ± 采样波动内（[-11, 11]）
        for j = 0; j < 11; j = j + 1 {
          let mut sum = 0.0
          let mut cnt = 0
          for k = 0; k < 640; k = k + 1 {
            if labels[k] == c.to_string() {
              sum += x[k][j]
              cnt += 1
            }
          }
          let mean = sum / cnt.to_double()
          assert_true(mean.abs() < 11.0)
        }
      }
    }
    None => assert_true(false)
  }
}

///|
/// blobs 确定性与参数锚：同 seed 逐位一致（教学 PRNG 固定序列）、异 seed
/// 不同、余数样本加到前簇（[3,2,2] for 7 obs / 3 centers）、cluster_std
/// 缩小组内标准差随之缩小。
test "scanpy_datasets_blobs_deterministic_and_params" {
  let a1 = @src.scanpy_blobs(n_variables=2, n_centers=2, n_observations=6)
  let a2 = @src.scanpy_blobs(n_variables=2, n_centers=2, n_observations=6)
  let x1 = a1.x_matrix()
  let x2 = a2.x_matrix()
  for i = 0; i < 6; i = i + 1 {
    for j = 0; j < 2; j = j + 1 {
      assert_eq(x1[i][j], x2[i][j])
    }
  }
  let a3 = @src.scanpy_blobs(
    n_variables=2,
    n_centers=2,
    n_observations=6,
    seed=7,
  )
  assert_eq(
    a3.x_matrix()[0][0] != x1[0][0] || a3.x_matrix()[0][1] != x1[0][1],
    true,
  )
  // 官方余数分配：n % c 加到前 c 个簇（7 % 3 = 1 → [3,2,2]）
  let a4 = @src.scanpy_blobs(n_variables=1, n_centers=3, n_observations=7)
  match a4.obs_column("blobs") {
    Some(labels) => {
      let counts : Map[String, Int32] = Map([])
      for k = 0; k < 7; k = k + 1 {
        counts[labels[k]] = counts.get(labels[k]).unwrap_or(0) + 1
      }
      assert_eq(counts.length(), 3)
      assert_eq(counts.get("0").unwrap_or(-1), 3)
      assert_eq(counts.get("1").unwrap_or(-1), 2)
      assert_eq(counts.get("2").unwrap_or(-1), 2)
    }
    None => assert_true(false)
  }
  // cluster_std=0.5：逐坐标组内标准差 ≈ 0.5（官方每簇每坐标 N(center, std)）
  let a5 = @src.scanpy_blobs(
    n_variables=2,
    n_centers=2,
    n_observations=64,
    cluster_std=0.5,
  )
  match a5.obs_column("blobs") {
    Some(labels) => {
      let x = a5.x_matrix()
      for c = 0; c < 2; c = c + 1 {
        for j = 0; j < 2; j = j + 1 {
          let mut sum = 0.0
          let mut cnt = 0
          for k = 0; k < 64; k = k + 1 {
            if labels[k] == c.to_string() {
              sum += x[k][j]
              cnt += 1
            }
          }
          let mean = sum / cnt.to_double()
          let mut ss = 0.0
          for k = 0; k < 64; k = k + 1 {
            if labels[k] == c.to_string() {
              let d = x[k][j] - mean
              ss += d * d
            }
          }
          let std = (ss / cnt.to_double()).sqrt()
          // 32 样本单坐标 std 估计，3σ 容差（σ_std ≈ 0.5/sqrt(2·31) ≈ 0.064）
          assert_true(@moonbit.assert_num_close(std, 0.5, 0.2))
        }
      }
    }
    None => assert_true(false)
  }
}
