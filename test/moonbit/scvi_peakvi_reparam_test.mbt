// scvi_peakvi_reparam_test.mbt — PEAKVI 重参数化采样（遗留清单修复）锚：
// 官方 scvi.nn.Encoder（PeakVI 传 var_eps=0）：q_v = exp(var_raw)、
// dist = Normal(mu, sqrt(q_v))、z = dist.rsample() = mu + std·eps（std =
// exp(var_raw/2)）；旧教学版 z = mu（mean 前向无采样）。锚定 tape 级梯度
// 手算、leaky_relu 算子（官方 PeakVI encoder 激活）、训练级逐位可复现性，
// 以及区分 mean 前向与重参数化的行为证据（BCE 经采样路径收缩 std）。

///|
/// 重参数化链路 tape 级手算锚：z = mu + std·eps、std = exp(0.5·var_raw)。
/// mu=[0.5]、var_raw=[0.0]（std = exp(0) = 1）、eps=[0.3] → z = 0.8、
/// loss = 0.5·z² = 0.32；dL/dz = z = 0.8；dL/dmu = 0.8；dL/dstd = z·eps =
/// 0.24；dL/dvar_raw = dL/dstd · dstd/dvar_raw = 0.24 · 0.5·exp(0.5·var_raw)
/// = 0.12——这条经 var_raw 的重建梯度只在重参数化下存在（mean 前向的 BCE
/// 对 var_raw 无梯度，只有 KL 项流动）。
test "peakvi_reparam_tape_gradient_official" {
  let t = @src.ScviAgTape::new()
  let mu = t.leaf([0.5])
  let var_raw = t.leaf([0.0])
  let std = t.exp(t.scale(var_raw, 0.5))
  let eps = t.leaf([0.3])
  let z = t.add(mu, t.mul(std, eps))
  let loss = t.scale(t.square(z), 0.5)
  assert_eq(t.value(z)[0], 0.8)
  // 浮点序：0.5·0.8·0.8 = 0.32000000000000006（0.8 与 0.64 二进制非精确）
  assert_eq(t.value(loss)[0], 0.5 * 0.8 * 0.8)
  t.backward(loss)
  assert_eq(t.gradient(mu)[0], 0.8)
  assert_eq(t.gradient(std)[0], 0.8 * 0.3)
  assert_eq(t.gradient(var_raw)[0], 0.8 * 0.3 * 0.5)
}

///|
/// LeakyReLU 算子（官方 PeakVI encoder 激活，nn.LeakyReLU() 默认负斜率
/// 0.01）值与梯度锚：x < 0 输出 x·0.01 且梯度走 0.01 斜率。
test "peakvi_leaky_relu_tape_value_grad_official" {
  let t = @src.ScviAgTape::new()
  let x = t.leaf([-2.0, 3.0])
  let y = t.leaky_relu(x, 0.01)
  assert_eq(t.value(y)[0], -0.02)
  assert_eq(t.value(y)[1], 3.0)
  let loss = t.sum(y)
  t.backward(loss)
  assert_eq(t.gradient(x)[0], 0.01)
  assert_eq(t.gradient(x)[1], 1.0)
}

///|
fn peakreparam_two_clusters() -> Array[Array[Double]] {
  let n_peaks = 8
  let x : Array[Array[Double]] = Array(capacity=8)
  for i in 0..<8 {
    let row = Array::make(n_peaks, 0.0)
    if i < 4 {
      for p in 0..<4 {
        row[p] = 1.0
      }
    } else {
      for p in 4..<8 {
        row[p] = 1.0
      }
    }
    x.push(row)
  }
  x
}

///|
/// 训练可复现性锚：Box-Muller eps 由固定 scvi_rand 种子序列确定性生成，
/// 同初始参数 + 同数据的两次训练逐位一致——重参数化采样不破坏可复现性。
test "peakvi_reparam_training_bitwise_reproducible" {
  let x = peakreparam_two_clusters()
  let config = @src.PeakVIConfig::new(8, 2, 0.1, 60)
  let m1 = @src.peakvi_train(@src.peakvi_init(8, config), x, 60)
  let m2 = @src.peakvi_train(@src.peakvi_init(8, config), x, 60)
  for r in 0..<m1.decoder_w.length() {
    for c in 0..<m1.decoder_w[r].length() {
      assert_eq(m1.decoder_w[r][c], m2.decoder_w[r][c])
    }
  }
}

///|
/// 重参数化的行为证据：BCE 经采样路径（z = mu + std·eps）对 var_raw 产生
/// 梯度，推动 std = exp(var_raw/2) 收缩——mean 前向下 BCE 与 var_raw 无关，
/// KL 单独把 var_raw 拉向 0（std → 1，不会低于 1）。训后全数据集 std 均值
/// 显著低于初始水平 1。
test "peakvi_reparam_std_shrinks_below_one" {
  let x = peakreparam_two_clusters()
  let n_latent = 2
  let config = @src.PeakVIConfig::new(8, n_latent, 0.1, 120)
  let trained = @src.peakvi_train(@src.peakvi_init(8, config), x, 120)
  assert_true(trained.trained)
  let mut sum_std = 0.0
  for i in 0..<x.length() {
    let (_mu, lv) = @src.peakvi_encode(trained, x[i])
    for j in 0..<lv.length() {
      sum_std += @math.exp(0.5 * lv[j])
    }
  }
  let mean_std = sum_std / (x.length() * n_latent).to_double()
  // 实测 0.9803689185518666（初始 ≈1.0）；mean 前向对照下 KL 把 var_raw
  // 拉向 0、std 停在 1.0——阈值 0.99 只允许重参数化的收缩效应越过。
  assert_true(mean_std < 0.99)
}
