// scvi_autograd_real_test.mbt — TOTALVI/MULTIVI/PEAKVI/DESTVI/AUTOZI 五模型
// autograd 接入（#103 遗留欠账）的真实训练收敛锚：伪训练（随机扰动/
// 启发式）被替换为 ScviAgTape 反传 + Adam 后，每模型验证"训练前 loss →
// 训练后 loss 显著下降 + 行为方向正确"。

///|
fn scvireal_bce_loss(
  x : Array[Array[Double]],
  encode : (Array[Double]) -> Array[Double],
  decode : (Array[Double]) -> Array[Double],
) -> Double {
  let mut loss = 0.0
  for i in 0..<x.length() {
    let mu = encode(x[i])
    let probs = decode(mu)
    for p in 0..<x[i].length() {
      let pr = if probs[p] < 1.0e-10 {
        1.0e-10
      } else if probs[p] > 1.0 - 1.0e-10 {
        1.0 - 1.0e-10
      } else {
        probs[p]
      }
      if x[i][p] > 0.5 {
        loss += -@math.ln(pr)
      } else {
        loss += -@math.ln(1.0 - pr)
      }
    }
  }
  loss / x.length().to_double()
}

///|
/// PEAKVI：Bernoulli VAE 真实训练。两簇可及性模式（簇 1 开 peaks 0-3、
/// 簇 2 开 peaks 4-7）——真实梯度训练显著降低 BCE（旧伪训练只做随机
/// 扰动，loss 不下降），且训后重建概率向 0/1 分离。
test "peakvi_autograd_training_converges" {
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
  let config = @src.PeakVIConfig::new(8, 2, 0.1, 150)
  let model = @src.peakvi_init(n_peaks, config)
  let enc = fn(xi : Array[Double]) -> Array[Double] {
    let (mu, _lv) = @src.peakvi_encode(model, xi)
    mu
  }
  let dec = fn(z : Array[Double]) -> Array[Double] {
    @src.peakvi_decode(model, z)
  }
  let before = scvireal_bce_loss(x, enc, dec)
  let trained = @src.peakvi_train(model, x, 150)
  let after = scvireal_bce_loss(x, enc, dec)
  assert_true(trained.trained)
  // 真实梯度训练显著降低重建损失（KL(q||N(0,I)) 与 BCE 的权衡使 VAE
  // 收敛到 p≈0.5 附近的平台，降幅约 15%——旧伪训练完全无此下降）
  assert_true(after < before * 0.9)
  // 强行为锚：训练把两簇在 latent 空间分开——簇间质心距离大于簇内
  // 平均距离（随机扰动伪训练不会产生任何结构）
  let latent = @src.peakvi_get_latent(trained, x)
  let mut c1x = 0.0
  let mut c1y = 0.0
  let mut c2x = 0.0
  let mut c2y = 0.0
  for i in 0..<8 {
    if i < 4 {
      c1x += latent[i][0]
      c1y += latent[i][1]
    } else {
      c2x += latent[i][0]
      c2y += latent[i][1]
    }
  }
  c1x = c1x / 4.0
  c1y = c1y / 4.0
  c2x = c2x / 4.0
  c2y = c2y / 4.0
  let dx = c1x - c2x
  let dy = c1y - c2y
  let between = (dx * dx + dy * dy).sqrt()
  let mut within = 0.0
  for i in 0..<8 {
    let cx = if i < 4 { c1x } else { c2x }
    let cy = if i < 4 { c1y } else { c2y }
    let ddx = latent[i][0] - cx
    let ddy = latent[i][1] - cy
    within += (ddx * ddx + ddy * ddy).sqrt()
  }
  assert_true(between > within / 8.0)
}

///|
/// TotalVI：RNA (NB) + protein (softplus 前景 + 背景) 联合真实训练。
/// 两簇 RNA 模式 + 蛋白计数 = 前景表达 + 背景——训后联合 NLL 显著下降。
test "totalvi_autograd_training_converges" {
  let n_rna = 4
  let n_prot = 3
  let rna : Array[Array[Double]] = Array(capacity=6)
  let prot : Array[Array[Double]] = Array(capacity=6)
  for i in 0..<6 {
    if i < 3 {
      rna.push([10.0, 8.0, 1.0, 1.0])
      prot.push([8.0, 6.0, 1.0])
    } else {
      rna.push([1.0, 2.0, 9.0, 11.0])
      prot.push([1.0, 1.0, 7.0])
    }
  }
  let config = @src.TotalVIConfig::new(8, 2, 1, 0.1, 0.05, 50)
  let model = @src.totalvi_init(n_rna, n_prot, config)
  fn total_loss(mm : @src.TotalVIModel) -> Double {
    let mut loss = 0.0
    for i in 0..<rna.length() {
      let z = @src.totalvi_encode(mm, rna[i], prot[i])
      let rates = @src.totalvi_decode_rna(mm, z)
      let lib = scvireal_sum(rna[i])
      for g in 0..<n_rna {
        let mu = rates[g] * lib + 1.0e-10
        loss += mu - rna[i][g] * @math.ln(mu)
      }
      let fg = @src.totalvi_decode_protein(mm, z)
      for p in 0..<n_prot {
        let mu = fg[p] + mm.prot_bg_mean[p] + 1.0e-10
        loss += mu - prot[i][p] * @math.ln(mu)
      }
    }
    loss / rna.length().to_double()
  }
  let before = total_loss(model)
  let trained = @src.totalvi_train(model, rna, prot, 50)
  let after = total_loss(trained)
  assert_true(trained.trained)
  assert_true(after < before * 0.85)
}

///|
fn scvireal_sum(v : Array[Double]) -> Double {
  let mut s = 0.0
  for x in v {
    s += x
  }
  s
}

///|
/// MultiVI：RNA (NB) + ATAC (Bernoulli) 联合真实训练。两簇 RNA 模式 +
/// 对应 ATAC 可及性——训后联合损失显著下降。
test "multivi_autograd_training_converges" {
  let n_rna = 4
  let n_atac = 4
  let rna : Array[Array[Double]] = Array(capacity=6)
  let atac : Array[Array[Double]] = Array(capacity=6)
  for i in 0..<6 {
    if i < 3 {
      rna.push([10.0, 8.0, 1.0, 1.0])
      atac.push([1.0, 1.0, 0.0, 0.0])
    } else {
      rna.push([1.0, 1.0, 9.0, 10.0])
      atac.push([0.0, 0.0, 1.0, 1.0])
    }
  }
  let config = @src.MultiVIConfig::new(8, 2, 0.05, 50)
  let model = @src.multivi_init(n_rna, n_atac, config)
  fn joint_loss(mm : @src.MultiVIModel) -> Double {
    let mut loss = 0.0
    for i in 0..<rna.length() {
      let z = @src.multivi_encode(mm, rna[i], atac[i])
      let rates = @src.multivi_decode_rna(mm, z)
      let lib = scvireal_sum(rna[i])
      for g in 0..<n_rna {
        let mu = rates[g] * lib + 1.0e-10
        loss += mu - rna[i][g] * @math.ln(mu)
      }
      let probs = @src.multivi_decode_atac(mm, z)
      for p in 0..<n_atac {
        let pr = if probs[p] < 1.0e-10 {
          1.0e-10
        } else if probs[p] > 1.0 - 1.0e-10 {
          1.0 - 1.0e-10
        } else {
          probs[p]
        }
        if atac[i][p] > 0.5 {
          loss += -@math.ln(pr)
        } else {
          loss += -@math.ln(1.0 - pr)
        }
      }
    }
    loss / rna.length().to_double()
  }
  let before = joint_loss(model)
  let trained = @src.multivi_train(model, rna, atac, 50)
  let after = joint_loss(trained)
  assert_true(trained.trained)
  assert_true(after < before * 0.8)
}

///|
/// DestVI：per-spot proportions 作为可学参数的 Poisson 拟合真实训练。
/// 已知混合比例的合成 spots（type0 = 0.8/0.2 交替 0.2/0.8）——训后
/// proportions 与真值的 L1 距离显著小于均匀初始化。
test "destvi_autograd_training_recovers_proportions" {
  let profiles = [[5.0, 0.0], [3.0, 0.0], [0.0, 4.0], [0.0, 2.0]]
  let truth : Array[Array[Double]] = Array(capacity=8)
  let spots : Array[Array[Double]] = Array(capacity=8)
  for s in 0..<8 {
    let p0 = if s % 2 == 0 { 0.8 } else { 0.2 }
    let p1 = 1.0 - p0
    truth.push([p0, p1])
    let row = Array(capacity=4)
    for g in 0..<4 {
      let mu = p0 * profiles[g][0] + p1 * profiles[g][1]
      row.push(mu)
    }
    spots.push(row)
  }
  let config = @src.DestVIConfig::new(0, 2, 0.05, 60)
  let model = @src.destvi_init(profiles, 8, config)
  let trained = @src.destvi_train(model, spots, 60)
  assert_true(trained.trained)
  // 初始均匀 (0.5/0.5) 的 L1 距离 = 0.6；训后显著缩小
  let mut l1 = 0.0
  for s in 0..<8 {
    for ct in 0..<2 {
      let d = trained.spot_proportions[s][ct] - truth[s][ct]
      l1 += if d < 0.0 { -d } else { d }
    }
  }
  assert_true(l1 / 16.0 < 0.25)
  // 行为方向锚：spot0 以 type0 为主
  assert_true(trained.spot_proportions[0][0] > trained.spot_proportions[0][1])
}

///|
/// AUTOZI：dropout logits + encoder/decoder 真实训练。高表达基因（无
/// 零计数）的 dropout 概率下降、全零基因的 dropout 概率上升——训后
/// 两类基因的 dropout 概率正确分离（旧启发式只能逼近 zero fraction）。
test "autozi_autograd_training_separates_dropout" {
  let n_genes = 8
  let x : Array[Array[Double]] = Array(capacity=8)
  for i in 0..<8 {
    let row = Array::make(n_genes, 0.0)
    // genes 0-3: 全 cells 高表达（无零）
    for g in 0..<4 {
      row[g] = 6.0 + (i % 3).to_double()
    }
    // genes 4-7: 全 cells 真零
    x.push(row)
  }
  let config = @src.AutoZIConfig::new(0.05, 60, 1.0, 1.0)
  let model = @src.autozi_init(n_genes, config)
  let trained = @src.autozi_train(model, x, 60)
  assert_true(trained.trained)
  let probs = @src.autozi_get_dropout_probs(trained)
  // 高表达基因：dropout 概率低于全零基因
  let mut exp_mean = 0.0
  let mut zero_mean = 0.0
  for g in 0..<4 {
    exp_mean += probs[g]
    zero_mean += probs[g + 4]
  }
  assert_true(exp_mean / 4.0 < zero_mean / 4.0)
  // 行为锚：全零基因的 dropout 概率被推高越过初始 0.5
  assert_true(zero_mean / 4.0 > 0.5)
}
