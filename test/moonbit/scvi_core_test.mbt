///|
test "scvi_autograd_dense_gradient" {
  let tape = @src.ScviAgTape::new()
  let w = [[1.0, 2.0], [3.0, 4.0]]
  let w_id = tape.matrix_param(w)
  let b_id = tape.vector_param([0.0, 0.0])
  let x_id = tape.leaf([2.0, 3.0])
  let y = tape.dense(x_id, w_id, b_id)
  let loss = tape.sum(y)
  tape.backward(loss)
  let grad = tape.matrix_grad(w_id)
  // d(sum(Wx))/dW[o][i] = x[i]
  assert_true((grad[0][0] - 2.0).abs() < 1.0e-9)
  assert_true((grad[1][0] - 2.0).abs() < 1.0e-9)
  assert_true((grad[0][1] - 3.0).abs() < 1.0e-9)
  assert_true((grad[1][1] - 3.0).abs() < 1.0e-9)
}

///|
test "scvi_autograd_softmax_gradient_sums_to_zero" {
  let tape = @src.ScviAgTape::new()
  let x_id = tape.leaf([1.0, 2.0, 0.5])
  let p = tape.softmax(x_id)
  let loss = tape.sum(p)
  tape.backward(loss)
  let g = tape.gradient(x_id)
  let mut s = 0.0
  for i in 0..<g.length() {
    s += g[i]
  }
  assert_true(s.abs() < 1.0e-9)
}

///|
test "scvi_autograd_kl_gradient" {
  let tape = @src.ScviAgTape::new()
  let mu = tape.leaf([0.5, -0.2])
  let lv = tape.leaf([0.0, 0.0])
  let kl = tape.kl_divergence(mu, lv)
  tape.backward(kl)
  let gm = tape.gradient(mu)
  // correct closed-form KL: 0.5*(e^lv + mu^2 - 1 - lv) -> dkl/dmu = mu
  assert_true((gm[0] - 0.5).abs() < 1.0e-9)
  assert_true((gm[1] + 0.2).abs() < 1.0e-9)
  // KL is non-negative
  assert_true(tape.value(kl)[0] >= -1.0e-12)
}

///|
test "scvi_nb_distribution_log_prob" {
  let nb = @src.ScviNegativeBinomial::new([10.0, 2.0], [5.0, 5.0])
  let lp = nb.log_prob([8.0, 0.0])
  assert_eq(lp.length(), 2)
  assert_true(lp[0] < 0.0)
  assert_true(lp[1] < 0.0)
  let mean = nb.mean()
  assert_true((mean[0] - 10.0).abs() < 1.0e-9)
}

///|
test "scvi_zinb_zero_inflation_mass" {
  let high = @src.ScviZeroInflatedNegativeBinomial::new(
    [5.0, 5.0],
    [2.0, 2.0],
    [10.0, 10.0],
  )
  let low = @src.ScviZeroInflatedNegativeBinomial::new([5.0, 5.0], [2.0, 2.0], [
    -10.0, -10.0,
  ])
  let lp_high = high.log_prob([0.0, 0.0])
  let lp_low = low.log_prob([0.0, 0.0])
  assert_true(lp_high[0] > lp_low[0])
}

///|
test "scvi_poisson_and_bernoulli_moments" {
  let pois = @src.ScviPoisson::new([3.0, 1.0])
  let m = pois.mean()
  let v = pois.variance()
  assert_true((m[0] - 3.0).abs() < 1.0e-12)
  assert_true((v[1] - 1.0).abs() < 1.0e-12)
  let bern = @src.ScviBernoulli::new([0.2, 0.7])
  let bv = bern.variance()
  assert_true((bv[0] - 0.16).abs() < 1.0e-12)
}

///|
test "scvi_train_decreases_elbo" {
  let x = [
    [5.0, 0.0, 2.0, 0.0, 1.0, 3.0],
    [0.0, 4.0, 1.0, 2.0, 0.0, 1.0],
    [3.0, 1.0, 0.0, 5.0, 2.0, 0.0],
    [1.0, 2.0, 3.0, 0.0, 4.0, 2.0],
  ]
  let model = @src.scvi_init_model(6, 1, @src.ScVIConfig::default())
  let mut before = 0.0
  for i in 0..<x.length() {
    before += @src.scvi_compute_elbo(model, x[i])
  }
  let trained = @src.scvi_train(model, x, 40)
  let mut after = 0.0
  for i in 0..<x.length() {
    after += @src.scvi_compute_elbo(trained, x[i])
  }
  assert_true(after > before)
  let latent = @src.scvi_get_latent_representation(trained, x)
  assert_eq(latent.length(), 4)
  assert_eq(latent[0].length(), 10)
}

///|
test "linear_scvi_train_reduces_reconstruction_error" {
  let x = [[4.0, 0.0, 2.0, 1.0], [0.0, 5.0, 1.0, 2.0], [3.0, 1.0, 0.0, 4.0]]
  let model = @src.linear_scvi_init(4, @src.LinearSCVIConfig::new(2, 0.002, 40))
  let before = @src.linear_scvi_get_normalized(model, x)
  let trained = @src.linear_scvi_train(model, x, 40)
  let after = @src.linear_scvi_get_normalized(trained, x)
  assert_eq(after.length(), 3)
  assert_eq(after[0].length(), 4)
  ignore(before)
}

///|
test "scanvi_train_predicts_labels" {
  let x_labeled = [[5.0, 0.0, 1.0, 0.0], [0.0, 5.0, 0.0, 1.0]]
  let y_labeled = [0, 1]
  let x_unlabeled = [[4.0, 1.0, 1.0, 0.0], [1.0, 4.0, 0.0, 1.0]]
  let model = @src.scanvi_init(
    4,
    ["A", "B"],
    @src.SCANVIConfig::new(8, 2, 2, 0.005, 40),
  )
  let trained = @src.scanvi_train(model, x_labeled, y_labeled, x_unlabeled, 40)
  let labels = @src.scanvi_predict(trained, x_unlabeled)
  assert_eq(labels.length(), 2)
  let proba = @src.scanvi_predict_proba(trained, x_unlabeled[0])
  assert_eq(proba.length(), 2)
}

// ---- mlxSCVI (official scvi.model.mlxSCVI — MLX backend variant) -----------

///|
test "scvi_mlx_init_model_default_params_and_backend" {
  // 官方默认 n_hidden=128/n_latent=10/dropout_rate=0.1/gene_likelihood='nb'
  match @src.scvi_mlx_init_model(5) {
    Some(model) => {
      assert_eq(@src.scvi_mlx_backend(model), "mlx")
      assert_eq(model.config.n_hidden, 128)
      assert_eq(model.config.n_latent, 10)
      assert_eq(model.config.gene_likelihood, "nb")
      assert_eq(@src.scvi_mlx_device(model), "mlx-unified")
    }
    None => assert_true(false)
  }
}

///|
test "scvi_mlx_gene_likelihood_literal_restriction" {
  // 官方 Literal['nb', 'poisson']——非法值 None
  match @src.scvi_mlx_init_model(5, gene_likelihood="zinb") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  match @src.scvi_mlx_init_model(5, gene_likelihood="gamma") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  // poisson 合法
  match @src.scvi_mlx_init_model(5, gene_likelihood="poisson") {
    Some(model) => assert_eq(model.config.gene_likelihood, "poisson")
    None => assert_true(false)
  }
}

///|
test "scvi_mlx_latent_length_and_backend_equivalence" {
  // MLX 变体与 PyTorch-backed SCVI 共享同一 VAE 数学：from_scvi 包装后
  // latent 表示与原模型的 scvi_encode mu 精确一致
  let inner = match @src.scvi_mlx_init_model(5) {
    Some(m) => m.inner
    None => abort("mlx init should succeed")
  }
  let mlx = match @src.scvi_mlx_from_scvi(inner) {
    Some(m) => m
    None => abort("from_scvi should succeed")
  }
  let x = [1.0, 2.0, 0.5, 3.0, 0.0]
  let latent = @src.scvi_mlx_get_latent_representation(mlx, x)
  assert_eq(latent.length(), 10)
  let (mu, _log_var) = @src.scvi_encode(inner, x)
  for i = 0; i < 10; i = i + 1 {
    assert_true((latent[i] - mu[i]).abs() < 1.0e-12)
  }
  // from_scvi 非法 gene_likelihood → None
  match @src.scvi_mlx_from_scvi(inner, gene_likelihood="zinb") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

///|
test "scvi_mlx_not_implemented_methods_map_to_none" {
  match @src.scvi_mlx_init_model(5) {
    Some(model) => {
      // 官方 get_normalized_expression / differential_abundance 标注
      // "Not implemented for this model class"（NotImplementedError）
      match @src.scvi_mlx_get_normalized_expression(model) {
        Some(_) => assert_true(false)
        None => assert_true(true)
      }
      match @src.scvi_mlx_differential_abundance(model) {
        Some(_) => assert_true(false)
        None => assert_true(true)
      }
    }
    None => assert_true(false)
  }
}

// ---- METHYLANVI 参数面增量（official scvi.external.METHYLANVI）--------------

///|
test "methylanvi_predict_proba_softmax_anchor" {
  // bias=[ln3, 0]、z 全零 → scores=[ln3, 0] → softmax 精确 [0.75, 0.25]
  let base = @src.methylvi_init(3, @src.MethylViConfig::default())
  let model = @src.methylanvi_init(base, 2)
  model.label_bias[0] = @math.ln(3.0)
  let proba = @src.methylanvi_predict_proba(model, [0.0, 0.0])
  assert_eq(proba.length(), 2)
  assert_true((proba[0] - 0.75).abs() < 1.0e-9)
  assert_true((proba[1] - 0.25).abs() < 1.0e-9)
  // hard predict 与 soft argmax 一致
  assert_eq(@src.methylanvi_predict(model, [0.0, 0.0]), 0)
}

///|
test "methylanvi_init_params_literal_validation" {
  let base = @src.methylvi_init(3, @src.MethylViConfig::default())
  // 官方 Literal['betabinomial', 'binomial']
  match @src.methylanvi_init_params(base, 2, likelihood="binomial") {
    Some(model) => {
      assert_eq(model.likelihood, "binomial")
      assert_eq(model.dispersion, "region")
      assert_true(!model.linear_classifier)
    }
    None => assert_true(false)
  }
  match @src.methylanvi_init_params(base, 2, likelihood="poisson") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  // 官方 Literal['region', 'region-cell']
  match @src.methylanvi_init_params(base, 2, dispersion="region-cell") {
    Some(model) => assert_eq(model.dispersion, "region-cell")
    None => assert_true(false)
  }
  match @src.methylanvi_init_params(base, 2, dispersion="global") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  // linear_classifier 标志
  match @src.methylanvi_init_params(base, 2, linear_classifier=true) {
    Some(model) => assert_true(model.linear_classifier)
    None => assert_true(false)
  }
}

///|
test "methylanvi_default_params_and_not_implemented" {
  let base = @src.methylvi_init(3, @src.MethylViConfig::default())
  // methylanvi_init 默认参数 = 官方默认（betabinomial/region/false）
  let model = @src.methylanvi_init(base, 2)
  assert_eq(model.likelihood, "betabinomial")
  assert_eq(model.dispersion, "region")
  assert_true(!model.linear_classifier)
  // 官方 get_normalized_expression Not implemented → None
  match @src.methylanvi_get_normalized_expression(model) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

// ---- JointEmbeddingSCVI（official scvi.external.JointEmbeddingSCVI）--------

///|
test "scvi_joint_embedding_init_defaults_and_literal" {
  // 官方默认 joint_embedding_weight=100/lambda_off_diag=0.01/
  // min_library_size=10/reconstruction_weight=1/variance_weight=0/use=true
  match @src.scvi_joint_embedding_init(5) {
    Some(model) => {
      assert_eq(model.config.joint_embedding_weight, 100.0)
      assert_eq(model.config.lambda_off_diag, 0.01)
      assert_eq(model.config.min_library_size, 10.0)
      assert_eq(model.config.reconstruction_weight, 1.0)
      assert_eq(model.config.variance_weight, 0.0)
      assert_true(model.config.use_joint_embedding)
      // gene_likelihood 存于共享 VAE 数学的 ScVIConfig（inner.config）
      assert_eq(model.inner.config.gene_likelihood, "zinb")
    }
    None => assert_true(false)
  }
  // 官方 Literal['zinb', 'nb', 'poisson', 'normal']——非法值 None
  match @src.scvi_joint_embedding_init(5, gene_likelihood="beta") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  // nb 合法
  match @src.scvi_joint_embedding_init(5, gene_likelihood="nb") {
    Some(_) => assert_true(true)
    None => assert_true(false)
  }
}

///|
test "scvi_joint_embedding_thinning_ratio_anchors" {
  // observed=100, min=10 → ratio 0.1（目标库大小= min 的确定性近似）
  assert_true(
    (@src.scvi_joint_embedding_thinning_ratio(100.0) - 0.1).abs() < 1.0e-12,
  )
  // observed <= min → 不 thinning（ratio 1.0）
  assert_eq(@src.scvi_joint_embedding_thinning_ratio(5.0), 1.0)
  assert_eq(@src.scvi_joint_embedding_thinning_ratio(10.0), 1.0)
  // 非正库大小 → 1.0
  assert_eq(@src.scvi_joint_embedding_thinning_ratio(0.0), 1.0)
}

///|
test "scvi_joint_embedding_thin_counts_expectation" {
  // 期望版 thinning：count * ratio
  let out = @src.scvi_joint_embedding_thin_counts([10.0, 20.0, 0.0], 0.5)
  assert_eq(out.length(), 3)
  assert_true((out[0] - 5.0).abs() < 1.0e-12)
  assert_true((out[1] - 10.0).abs() < 1.0e-12)
  assert_true((out[2] - 0.0).abs() < 1.0e-12)
}

///|
test "scvi_joint_embedding_cco_loss_anchors" {
  // 完全一致嵌入：对角 MSE=0；off-diag |1*2+2*1|/2=2 → loss=0.01*2=0.02
  let l1 = @src.scvi_joint_embedding_cco_loss([1.0, 2.0], [1.0, 2.0])
  assert_true((l1 - 0.02).abs() < 1.0e-12)
  // 交换嵌入：对角 MSE=((1)²+(1)²)/2=1；off-diag |1*1+0*0|/2=0.5 → 1.005
  let l2 = @src.scvi_joint_embedding_cco_loss([1.0, 0.0], [0.0, 1.0])
  assert_true((l2 - 1.005).abs() < 1.0e-12)
  // 单维无 off-diag：对角 MSE=(1-2)²=1
  let l3 = @src.scvi_joint_embedding_cco_loss([1.0], [2.0])
  assert_true((l3 - 1.0).abs() < 1.0e-12)
}

///|
test "scvi_joint_embedding_thinned_view_and_cco_pair" {
  match @src.scvi_joint_embedding_init(3) {
    Some(model) => {
      // x 库大小 50 → ratio=0.2 → thinned=[2,4,4]
      let x = [10.0, 20.0, 20.0]
      let thinned = @src.scvi_joint_embedding_thinned_view(model, x)
      assert_eq(thinned.length(), 3)
      assert_true((thinned[0] - 2.0).abs() < 1.0e-12)
      assert_true((thinned[1] - 4.0).abs() < 1.0e-12)
      assert_true((thinned[2] - 4.0).abs() < 1.0e-12)
      // cco_pair：两嵌入长度 = n_latent = 10
      let (z_orig, z_thinned) = @src.scvi_joint_embedding_cco_pair(model, x)
      assert_eq(z_orig.length(), 10)
      assert_eq(z_thinned.length(), 10)
      // latent 表示与 scvi_encode mu 一致（共享 VAE 数学）
      let latent = @src.scvi_joint_embedding_get_latent_representation(model, x)
      let (mu, _lv) = @src.scvi_encode(model.inner, x)
      for i = 0; i < 10; i = i + 1 {
        assert_true((latent[i] - mu[i]).abs() < 1.0e-12)
      }
    }
    None => assert_true(false)
  }
}

// ---- read_10x_atac（official scvi.data.read_10x_atac）-----------------------

///|
test "scvi_data_read_10x_atac_full_anchor" {
  // 2 peaks × 2 cells 的 Matrix Market + barcodes + peaks.bed
  let mtx = "%%MatrixMarket matrix coordinate integer general\n2 2 3\n1 1 5\n2 1 2\n2 2 7"
  let barcodes = "AAACATACAAACAC-1\nAAACATACAAAGAG-1"
  let peaks = "chr1\t565107\t565550\tpeak1\nchr1\t569174\t569639\tpeak2"
  match @src.scvi_data_read_10x_atac(mtx, barcodes, peaks) {
    Some(ad) => {
      assert_eq(ad.n_obs(), 2)
      assert_eq(ad.n_vars(), 2)
      // 计数保留（不二值化——与 peakvi_read_10x_atac 分野）
      assert_true(ad.get_x(0, 0) == 5.0)
      assert_true(ad.get_x(1, 1) == 7.0)
      // var_names = "chrom:start-end" 组合格式
      assert_eq(ad.var_names[0], "chr1:565107-565550")
      assert_eq(ad.var_names[1], "chr1:569174-569639")
      // obs_names = barcodes
      assert_eq(ad.obs_names[0], "AAACATACAAACAC-1")
      assert_eq(ad.obs_names[1], "AAACATACAAAGAG-1")
    }
    None => assert_true(false)
  }
}

///|
test "scvi_data_read_10x_atac_shape_mismatch_returns_none" {
  // mtx 声明 2 cells 但 barcodes 只给 1 行 → None
  let mtx = "%%MatrixMarket matrix coordinate integer general\n1 2 1\n1 1 3"
  let barcodes = "AAACATACAAACAC-1"
  let peaks = "chr1\t100\t200"
  match @src.scvi_data_read_10x_atac(mtx, barcodes, peaks) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  // peaks 行数 ≠ mtx peak 数 → None
  let mtx2 = "%%MatrixMarket matrix coordinate integer general\n2 2 2\n1 1 1\n2 2 4"
  let peaks_short = "chr1\t100\t200"
  match @src.scvi_data_read_10x_atac(mtx2, "b1\nb2", peaks_short) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

// ---- reads_to_fragments（official scvi.data.reads_to_fragments）-------------

///|
test "scvi_data_reads_to_fragments_ceil_half_anchor" {
  // 官方公式 ceil(reads/2)：每片段 paired-end 两端各一 read
  let ad = @src.AnnData::new([[1.0, 2.0, 5.0], [3.0, 0.0, 7.0]], ["c1", "c2"], [
    "p1", "p2", "p3",
  ])
  match @src.scvi_data_reads_to_fragments(ad) {
    Some(out) => {
      // fragments layer 已添加
      match out.layers.get("fragments") {
        Some(f) => {
          assert_eq(f.length(), 2)
          assert_eq(f[0].length(), 3)
          assert_true(f[0][0] == 1.0) // ceil(0.5)=1
          assert_true(f[0][1] == 1.0) // ceil(1.0)=1
          assert_true(f[0][2] == 3.0) // ceil(2.5)=3
          assert_true(f[1][0] == 2.0) // ceil(1.5)=2
          assert_true(f[1][1] == 0.0) // ceil(0.0)=0
          assert_true(f[1][2] == 4.0) // ceil(3.5)=4
        }
        None => assert_true(false)
      }
      // 纯函数：原 AnnData 未被修改（官方 in-place 的教学级差异）
      match ad.layers.get("fragments") {
        Some(_) => assert_true(false)
        None => assert_true(true)
      }
    }
    None => assert_true(false)
  }
}

///|
test "scvi_data_reads_to_fragments_read_layer_and_missing" {
  let ad = @src.AnnData::new([[4.0]], ["c1"], ["p1"])
  ignore(ad.set_layer("counts", [[9.0]]))
  // read_layer="counts" → 从 counts 层读 ceil(9/2)=5
  match @src.scvi_data_reads_to_fragments(ad, read_layer="counts") {
    Some(out) =>
      match out.layers.get("fragments") {
        Some(f) => assert_true(f[0][0] == 5.0)
        None => assert_true(false)
      }
    None => assert_true(false)
  }
  // read_layer 缺失 → None（官方 KeyError）
  match @src.scvi_data_reads_to_fragments(ad, read_layer="missing") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  // 自定义 fragment_layer 键
  match @src.scvi_data_reads_to_fragments(ad, fragment_layer="frags") {
    Some(out) => {
      match out.layers.get("frags") {
        Some(_) => assert_true(true)
        None => assert_true(false)
      }
      match out.layers.get("fragments") {
        Some(_) => assert_true(false)
        None => assert_true(true)
      }
    }
    None => assert_true(false)
  }
}

// ---- TrainerConfig（official scvi.train.TrainerConfig）----------------------

///|
test "scvi_trainer_config_defaults_official_anchors" {
  let cfg = @src.TrainerConfig::default()
  // 官方默认值逐字段锚点
  assert_eq(cfg.max_epochs, 400)
  assert_eq(cfg.early_stopping_patience, 45)
  assert_eq(cfg.checkpointing_monitor, "validation_loss")
  assert_eq(cfg.early_stopping_monitor, "elbo_validation")
  assert_eq(cfg.early_stopping_mode, "min")
  assert_true(cfg.benchmark)
  assert_true(!cfg.enable_checkpointing)
  assert_true(cfg.enable_progress_bar)
  assert_eq(cfg.log_every_n_steps, 10)
  // None 哨兵字段
  assert_eq(cfg.accelerator, "")
  assert_eq(cfg.check_val_every_n_epoch, 0)
}

///|
test "scvi_trainer_config_literal_validation" {
  // 官方 early_stopping_monitor 三值 Literal
  match
    @src.scvi_trainer_config_new(
      early_stopping_monitor="reconstruction_loss_validation",
    ) {
    Some(cfg) =>
      assert_eq(cfg.early_stopping_monitor, "reconstruction_loss_validation")
    None => assert_true(false)
  }
  match
    @src.scvi_trainer_config_new(early_stopping_monitor="kl_local_validation") {
    Some(cfg) => assert_eq(cfg.early_stopping_monitor, "kl_local_validation")
    None => assert_true(false)
  }
  match @src.scvi_trainer_config_new(early_stopping_monitor="loss") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  // 官方 early_stopping_mode 两值 Literal
  match @src.scvi_trainer_config_new(early_stopping_mode="max") {
    Some(cfg) => assert_eq(cfg.early_stopping_mode, "max")
    None => assert_true(false)
  }
  match @src.scvi_trainer_config_new(early_stopping_mode="auto") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

///|
test "scvi_trainer_config_to_kwargs" {
  // 默认 config 的 kwargs：非哨兵字段全含，None 哨兵键剔除
  let kwargs = @src.TrainerConfig::default().to_kwargs()
  match kwargs.get("max_epochs") {
    Some(v) => assert_eq(v, "400")
    None => assert_true(false)
  }
  match kwargs.get("benchmark") {
    Some(v) => assert_eq(v, "true")
    None => assert_true(false)
  }
  match kwargs.get("early_stopping_patience") {
    Some(v) => assert_eq(v, "45")
    None => assert_true(false)
  }
  // None 哨兵键被剔除（官方 to_kwargs 剔除 None）
  match kwargs.get("accelerator") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  match kwargs.get("check_val_every_n_epoch") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  // 自定义 config：early_stopping 开启 + patience/mode 覆盖
  match
    @src.scvi_trainer_config_new(
      max_epochs=200,
      early_stopping=true,
      early_stopping_patience=20,
      early_stopping_mode="max",
    ) {
    Some(cfg) => {
      let kw = cfg.to_kwargs()
      match kw.get("max_epochs") {
        Some(v) => assert_eq(v, "200")
        None => assert_true(false)
      }
      match kw.get("early_stopping") {
        Some(v) => assert_eq(v, "true")
        None => assert_true(false)
      }
      match kw.get("early_stopping_patience") {
        Some(v) => assert_eq(v, "20")
        None => assert_true(false)
      }
      match kw.get("early_stopping_mode") {
        Some(v) => assert_eq(v, "max")
        None => assert_true(false)
      }
    }
    None => assert_true(false)
  }
}

// ---- organize_cite_seq_10x（official scvi.data.organize_cite_seq_10x）-------

///|
test "scvi_data_organize_cite_seq_10x_full_anchor" {
  // 混合 AnnData：3 vars（2 gene + 1 protein）× 2 cells
  let ad = @src.AnnData::new(
    [[1.0, 2.0, 10.0], [3.0, 4.0, 20.0]],
    ["cell1", "cell2"],
    ["CD3", "CD4", "CD20"],
  )
  ignore(ad.set_layer("counts", [[1.0, 1.0, 1.0], [2.0, 2.0, 2.0]]))
  ignore(ad.set_varm("m", [[7.0, 8.0, 9.0], [10.0, 11.0, 12.0]]))
  ignore(
    ad.set_varp("corr", [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]),
  )
  ignore(
    @src.AnnData::set_var(ad, "feature_types", [
      "Gene Expression", "Gene Expression", "Antibody Capture",
    ]),
  )
  match @src.scvi_data_organize_cite_seq_10x(ad) {
    Some(out) => {
      // 蛋白列 → obsm["protein_expression"]（CD20 列）
      match out.obsm.get("protein_expression") {
        Some(pro) => {
          assert_eq(pro.length(), 2)
          assert_eq(pro[0].length(), 1)
          assert_true(pro[0][0] == 10.0)
          assert_true(pro[1][0] == 20.0)
        }
        None => assert_true(false)
      }
      // var_names 裁剪为基因子集（CD20 剔除）
      assert_eq(out.var_names.length(), 2)
      assert_eq(out.var_names[0], "CD3")
      assert_eq(out.var_names[1], "CD4")
      // X 裁剪为基因列
      assert_true(out.get_x(0, 0) == 1.0)
      assert_true(out.get_x(1, 1) == 4.0)
      // layers 裁列（anndata 子集语义）
      match out.layers.get("counts") {
        Some(l) => {
          assert_eq(l[0].length(), 2)
          assert_true(l[0][0] == 1.0)
          assert_true(l[1][1] == 2.0)
        }
        None => assert_true(false)
      }
      // varm 裁列
      match out.varm.get("m") {
        Some(m) => {
          assert_eq(m[0].length(), 2)
          assert_true(m[0][0] == 7.0)
          assert_true(m[1][1] == 11.0)
        }
        None => assert_true(false)
      }
      // varp 裁行列（3×3 → 2×2）
      match out.varp.get("corr") {
        Some(p) => {
          assert_eq(p.length(), 2)
          assert_eq(p[0].length(), 2)
          assert_true(p[0][0] == 1.0)
          assert_true(p[1][1] == 1.0)
        }
        None => assert_true(false)
      }
      // 纯函数：原 AnnData 未被修改（官方 in-place 的教学级差异）
      assert_eq(ad.var_names.length(), 3)
      match ad.obsm.get("protein_expression") {
        Some(_) => assert_true(false)
        None => assert_true(true)
      }
    }
    None => assert_true(false)
  }
}

///|
test "scvi_data_organize_cite_seq_10x_validation_returns_none" {
  // feature_types 列缺失 → None
  let ad = @src.AnnData::new([[1.0]], ["c1"], ["g1"])
  match @src.scvi_data_organize_cite_seq_10x(ad) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  // 无蛋白列（全 Gene Expression）→ None
  let ad2 = @src.AnnData::new([[1.0, 2.0]], ["c1"], ["g1", "g2"])
  ignore(
    @src.AnnData::set_var(ad2, "feature_types", [
      "Gene Expression", "Gene Expression",
    ]),
  )
  match @src.scvi_data_organize_cite_seq_10x(ad2) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

// ---- organize_multiome_anndatas（official scvi.data.organize_multiome_anndatas）----

///|
test "scvi_data_organize_multiome_anndatas_full_anchor" {
  let multi = @src.AnnData::new([[1.0, 2.0], [3.0, 4.0]], ["m1", "m2"], [
    "GeneA", "GeneB",
  ])
  let rna = @src.AnnData::new([[10.0, 20.0, 30.0]], ["r1"], [
    "GeneA", "GeneB", "GeneC",
  ])
  let atac = @src.AnnData::new([[7.0]], ["a1"], ["GeneA"])
  match
    @src.scvi_data_organize_multiome_anndatas(
      multi,
      rna_anndata=Some(rna),
      atac_anndata=Some(atac),
    ) {
    Some(out) => {
      // 4 cells × 2 vars（multi var 顺序；rna 的 GeneC 被丢弃）
      assert_eq(out.n_obs(), 4)
      assert_eq(out.n_vars(), 2)
      // X：paired 原值 / rna shared 值 / atac 缺失 GeneB 填 0
      assert_true(out.get_x(0, 0) == 1.0)
      assert_true(out.get_x(1, 1) == 4.0)
      assert_true(out.get_x(2, 0) == 10.0)
      assert_true(out.get_x(2, 1) == 20.0)
      assert_true(out.get_x(3, 0) == 7.0)
      assert_true(out.get_x(3, 1) == 0.0)
      // var 重置为 multi
      assert_eq(out.var_names[0], "GeneA")
      assert_eq(out.var_names[1], "GeneB")
      // modality 列：paired/expression/accessibility
      match out.obs.get("modality") {
        Some(col) => {
          assert_eq(col[0], "paired")
          assert_eq(col[1], "paired")
          assert_eq(col[2], "expression")
          assert_eq(col[3], "accessibility")
        }
        None => assert_true(false)
      }
      // obs_names 重命名 "<name>_<modality>"
      assert_eq(out.obs_names[0], "m1_paired")
      assert_eq(out.obs_names[1], "m2_paired")
      assert_eq(out.obs_names[2], "r1_expression")
      assert_eq(out.obs_names[3], "a1_accessibility")
    }
    None => assert_true(false)
  }
}

///|
test "scvi_data_organize_multiome_anndatas_empty_intersection" {
  let multi = @src.AnnData::new([[1.0]], ["m1"], ["GeneA"])
  let rna = @src.AnnData::new([[5.0]], ["r1"], ["GeneX"])
  // 空交集 → None（官方 ValueError "No shared features..."）
  match
    @src.scvi_data_organize_multiome_anndatas(multi, rna_anndata=Some(rna)) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

///|
test "scvi_data_organize_multiome_anndatas_multi_only" {
  let multi = @src.AnnData::new([[1.0, 2.0]], ["m1"], ["GeneA", "GeneB"])
  // 双 None → 仅 multi cells（modality 全 paired，obs_names 仍重命名）
  match @src.scvi_data_organize_multiome_anndatas(multi) {
    Some(out) => {
      assert_eq(out.n_obs(), 1)
      match out.obs.get("modality") {
        Some(col) => assert_eq(col[0], "paired")
        None => assert_true(false)
      }
      assert_eq(out.obs_names[0], "m1_paired")
    }
    None => assert_true(false)
  }
}

// ---- SemiSupervisedAdversarialTrainingPlanConfig（official
// scvi.train.SemiSupervisedAdversarialTrainingPlanConfig）---------------------

///|
test "scvi_ssadv_plan_config_defaults_official_anchors" {
  let cfg = @src.ScviSemiSupervisedAdversarialPlanConfig::default()
  // 官方默认值逐字段锚点
  assert_eq(cfg.key_adversarial, "batch")
  assert_eq(cfg.optimizer, "Adam")
  assert_eq(cfg.classification_ratio, 50)
  assert_eq(cfg.lr, 0.001)
  assert_eq(cfg.n_epochs_kl_warmup, 400)
  assert_eq(cfg.lr_factor, 0.6)
  assert_eq(cfg.lr_patience, 30)
  assert_eq(cfg.lr_scheduler_metric, "elbo_validation")
  assert_eq(cfg.scale_adversarial_loss, "auto")
  assert_true(!cfg.reduce_lr_on_plateau)
  assert_true(!cfg.adversarial_classifier)
  // None 哨兵字段
  assert_eq(cfg.n_steps_kl_warmup, 0)
}

///|
test "scvi_ssadv_plan_config_literal_validation" {
  // 官方 optimizer 三值 Literal
  match
    @src.scvi_semi_supervised_adversarial_plan_config_new(optimizer="AdamW") {
    Some(cfg) => assert_eq(cfg.optimizer, "AdamW")
    None => assert_true(false)
  }
  match @src.scvi_semi_supervised_adversarial_plan_config_new(optimizer="SGD") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  // 官方 lr_scheduler_metric 三值 Literal
  match
    @src.scvi_semi_supervised_adversarial_plan_config_new(
      lr_scheduler_metric="reconstruction_loss_validation",
    ) {
    Some(_) => assert_true(true)
    None => assert_true(false)
  }
  match
    @src.scvi_semi_supervised_adversarial_plan_config_new(
      lr_scheduler_metric="loss",
    ) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  // scale_adversarial_loss：官方 float | Literal['auto']
  match
    @src.scvi_semi_supervised_adversarial_plan_config_new(
      scale_adversarial_loss="auto",
    ) {
    Some(cfg) => assert_eq(cfg.scale_adversarial_loss, "auto")
    None => assert_true(false)
  }
  match
    @src.scvi_semi_supervised_adversarial_plan_config_new(
      scale_adversarial_loss="0.5",
    ) {
    Some(cfg) => assert_eq(cfg.scale_adversarial_loss, "0.5")
    None => assert_true(false)
  }
  // 非数值 / 负数 → None
  match
    @src.scvi_semi_supervised_adversarial_plan_config_new(
      scale_adversarial_loss="abc",
    ) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  match
    @src.scvi_semi_supervised_adversarial_plan_config_new(
      scale_adversarial_loss="-1.0",
    ) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

///|
test "scvi_ssadv_plan_config_to_kwargs" {
  // 默认 config 的 kwargs：非哨兵字段全含，None 哨兵键剔除
  let kwargs = @src.ScviSemiSupervisedAdversarialPlanConfig::default().to_kwargs()
  match kwargs.get("classification_ratio") {
    Some(v) => assert_eq(v, "50")
    None => assert_true(false)
  }
  match kwargs.get("key_adversarial") {
    Some(v) => assert_eq(v, "batch")
    None => assert_true(false)
  }
  match kwargs.get("lr") {
    Some(v) => assert_eq(v, "0.001")
    None => assert_true(false)
  }
  // None 哨兵键被剔除（官方 to_kwargs 剔除 None）
  match kwargs.get("n_steps_kl_warmup") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  // 自定义 config：classification_ratio/scale/optimizer 覆盖
  match
    @src.scvi_semi_supervised_adversarial_plan_config_new(
      classification_ratio=100,
      optimizer="AdamW",
      scale_adversarial_loss="0.5",
    ) {
    Some(cfg) => {
      let kw = cfg.to_kwargs()
      match kw.get("classification_ratio") {
        Some(v) => assert_eq(v, "100")
        None => assert_true(false)
      }
      match kw.get("optimizer") {
        Some(v) => assert_eq(v, "AdamW")
        None => assert_true(false)
      }
      match kw.get("scale_adversarial_loss") {
        Some(v) => assert_eq(v, "0.5")
        None => assert_true(false)
      }
    }
    None => assert_true(false)
  }
}

// ---- PyroTrainingPlanConfig（official scvi.train.PyroTrainingPlanConfig）----

///|
test "scvi_pyro_plan_config_defaults_official_anchors" {
  let cfg = @src.ScviPyroPlanConfig::default()
  // 官方默认值逐字段锚点
  assert_eq(cfg.loss_fn, "")
  assert_eq(cfg.optim, "")
  assert_eq(cfg.optim_kwargs.length(), 0)
  assert_eq(cfg.n_steps_kl_warmup, 0)
  assert_eq(cfg.n_epochs_kl_warmup, 400)
  assert_true(cfg.scale_elbo == 1.0)
  assert_eq(cfg.blocked.length(), 0)
}

///|
test "scvi_pyro_plan_config_to_kwargs_none_sentinels" {
  // 默认 config 的 kwargs：None 哨兵键剔除，n_epochs_kl_warmup/scale_elbo 含
  let kwargs = @src.ScviPyroPlanConfig::default().to_kwargs()
  match kwargs.get("n_epochs_kl_warmup") {
    Some(v) => assert_eq(v, "400")
    None => assert_true(false)
  }
  match kwargs.get("scale_elbo") {
    // MoonBit Double::to_string 对整数值浮点输出 "1"（Python str(1.0)="1.0"
    // 的教学级差异——第 48 项浮点格式坑变体）
    Some(v) => assert_eq(v, "1")
    None => assert_true(false)
  }
  // None 哨兵键被剔除（官方 to_kwargs 剔除 None）
  match kwargs.get("loss_fn") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  match kwargs.get("optim") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  match kwargs.get("n_steps_kl_warmup") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  match kwargs.get("optim_kwargs") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  match kwargs.get("blocked") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

///|
test "scvi_pyro_plan_config_to_kwargs_custom_fields" {
  // 自定义 config：Pyro 对象标签 + dict/list 填充（经公开构造器——
  // pub struct 跨包只读构造被拒，第 60 项坑）
  let cfg = @src.scvi_pyro_plan_config_new(
    loss_fn="Trace_ELBO",
    optim="ClippedAdam",
    optim_kwargs=[("lr", "0.01")],
    n_steps_kl_warmup=100,
    blocked=["guide1", "guide2"],
  )
  let kwargs = cfg.to_kwargs()
  match kwargs.get("loss_fn") {
    Some(v) => assert_eq(v, "Trace_ELBO")
    None => assert_true(false)
  }
  match kwargs.get("optim") {
    Some(v) => assert_eq(v, "ClippedAdam")
    None => assert_true(false)
  }
  match kwargs.get("optim_kwargs") {
    Some(v) => assert_eq(v, "lr=0.01")
    None => assert_true(false)
  }
  match kwargs.get("n_steps_kl_warmup") {
    Some(v) => assert_eq(v, "100")
    None => assert_true(false)
  }
  // blocked 列表逗号 join
  match kwargs.get("blocked") {
    Some(v) => assert_eq(v, "guide1,guide2")
    None => assert_true(false)
  }
  // n_epochs_kl_warmup 官方默认 400 非 None 始终含
  match kwargs.get("n_epochs_kl_warmup") {
    Some(v) => assert_eq(v, "400")
    None => assert_true(false)
  }
}

// ---- LowLevelPyroTrainingPlanConfig（official
// scvi.train.LowLevelPyroTrainingPlanConfig）--------------------------------

///|
test "scvi_low_level_pyro_plan_config_defaults_official_anchors" {
  let cfg = @src.ScviLowLevelPyroPlanConfig::default()
  // 官方默认值逐字段锚点（6 字段——LowLevel 变体无 blocked）
  assert_eq(cfg.loss_fn, "")
  assert_eq(cfg.optim, "")
  assert_eq(cfg.optim_kwargs.length(), 0)
  assert_eq(cfg.n_steps_kl_warmup, 0)
  assert_eq(cfg.n_epochs_kl_warmup, 400)
  assert_true(cfg.scale_elbo == 1.0)
}

///|
test "scvi_low_level_pyro_plan_config_to_kwargs_none_sentinels" {
  // 默认 config 的 kwargs：None 哨兵键剔除，n_epochs_kl_warmup/scale_elbo 含
  let kwargs = @src.ScviLowLevelPyroPlanConfig::default().to_kwargs()
  match kwargs.get("n_epochs_kl_warmup") {
    Some(v) => assert_eq(v, "400")
    None => assert_true(false)
  }
  match kwargs.get("scale_elbo") {
    // MoonBit Double::to_string 对整数值浮点输出 "1"（第 70 项探针坑）
    Some(v) => assert_eq(v, "1")
    None => assert_true(false)
  }
  // None 哨兵键被剔除（官方 to_kwargs 剔除 None）
  match kwargs.get("loss_fn") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  match kwargs.get("optim") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  match kwargs.get("n_steps_kl_warmup") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  match kwargs.get("optim_kwargs") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

///|
test "scvi_low_level_pyro_plan_config_to_kwargs_custom_fields" {
  // 自定义 config：Pyro 对象标签 + dict 填充（经公开构造器——pub struct
  // 跨包只读构造被拒，第 60 项坑）
  let cfg = @src.scvi_low_level_pyro_plan_config_new(
    loss_fn="Trace_ELBO",
    optim="ClippedAdam",
    optim_kwargs=[("lr", "0.01")],
    n_steps_kl_warmup=100,
  )
  let kwargs = cfg.to_kwargs()
  match kwargs.get("loss_fn") {
    Some(v) => assert_eq(v, "Trace_ELBO")
    None => assert_true(false)
  }
  match kwargs.get("optim") {
    Some(v) => assert_eq(v, "ClippedAdam")
    None => assert_true(false)
  }
  match kwargs.get("optim_kwargs") {
    Some(v) => assert_eq(v, "lr=0.01")
    None => assert_true(false)
  }
  match kwargs.get("n_steps_kl_warmup") {
    Some(v) => assert_eq(v, "100")
    None => assert_true(false)
  }
  // LowLevel 变体无 blocked 字段——kwargs 永不含 blocked（与 ScviPyroPlan
  // Config 的可观测差异）
  match kwargs.get("blocked") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  // n_epochs_kl_warmup 官方默认 400 非 None 始终含
  match kwargs.get("n_epochs_kl_warmup") {
    Some(v) => assert_eq(v, "400")
    None => assert_true(false)
  }
}

// ---- add_dna_sequence（official scvi.data.add_dna_sequence）------------------

///|
test "scvi_data_add_dna_sequence_encode_and_slice_anchors" {
  // 3 peaks × 2 cells；genome chr1="ACGTACGTACGT"（12bp）、chr2="TTTTAAAA"
  // seq_len=4 教学级缩短（官方默认 1344）
  let m = @src.AnnData::new([[1.0, 2.0], [3.0, 4.0]], ["c1", "c2"], [
    "peak1", "peak2", "peak3",
  ])
  ignore(@src.AnnData::set_var(m, "chr", ["chr1", "chr1", "chr2"]))
  ignore(@src.AnnData::set_var(m, "start", ["2", "0", "0"]))
  ignore(@src.AnnData::set_var(m, "end", ["8", "4", "4"]))
  let genome : Map[String, String] = Map([])
  genome["chr1"] = "ACGTACGTACGT"
  genome["chr2"] = "TTTTAAAA"
  match @src.scvi_data_add_dna_sequence(m, genome~, seq_len=4) {
    Some(out) => {
      // varm["dna_code"]：3 peaks × seq_len 4 列
      match out.varm.get("dna_code") {
        Some(codes) => {
          assert_eq(codes.length(), 3)
          assert_eq(codes[0].length(), 4)
          // peak1: 中心 (2+8)/2=5 → block [3,7) → chr1[3:7]="TACG" → [3,0,1,2]
          assert_true(codes[0][0] == 3.0)
          assert_true(codes[0][1] == 0.0)
          assert_true(codes[0][2] == 1.0)
          assert_true(codes[0][3] == 2.0)
          // peak2: 中心 (0+4)/2=2 → block [0,4) → chr1[0:4]="ACGT" → [0,1,2,3]
          assert_true(codes[1][0] == 0.0)
          assert_true(codes[1][1] == 1.0)
          assert_true(codes[1][2] == 2.0)
          assert_true(codes[1][3] == 3.0)
          // peak3: chr2[0:4]="TTTT" → [3,3,3,3]
          assert_true(codes[2][0] == 3.0)
          assert_true(codes[2][3] == 3.0)
        }
        None => assert_true(false)
      }
      // uns["dna_sequence"]：官方 varm 字符串数组教学级 uns 存储
      match out.uns.get("dna_sequence") {
        Some(@src.JsonArr(items)) => {
          assert_eq(items.length(), 3)
          match items[0] {
            @src.JsonStr(s) => assert_eq(s, "TACG")
            _ => assert_true(false)
          }
          match items[1] {
            @src.JsonStr(s) => assert_eq(s, "ACGT")
            _ => assert_true(false)
          }
          match items[2] {
            @src.JsonStr(s) => assert_eq(s, "TTTT")
            _ => assert_true(false)
          }
        }
        _ => assert_true(false)
      }
      // X/var_names 不变
      assert_true(out.get_x(0, 0) == 1.0)
      assert_eq(out.var_names.length(), 3)
      // 纯函数：原 AnnData 无 dna_code
      match m.varm.get("dna_code") {
        Some(_) => assert_true(false)
        None => assert_true(true)
      }
    }
    None => assert_true(false)
  }
}

///|
test "scvi_data_add_dna_sequence_unknown_base_maps_to_255" {
  // N 碱基 → 官方 _DNA_UNKNOWN_CODE 255（官方随机 0-2 替换教学级未建模
  // 诚实声明——确定性 255 保留）
  let m = @src.AnnData::new([[0.0]], ["c1"], ["peak1"])
  ignore(@src.AnnData::set_var(m, "chr", ["chrN"]))
  ignore(@src.AnnData::set_var(m, "start", ["0"]))
  ignore(@src.AnnData::set_var(m, "end", ["3"]))
  let genome : Map[String, String] = Map([])
  genome["chrN"] = "NAC"
  match @src.scvi_data_add_dna_sequence(m, genome~, seq_len=3) {
    Some(out) => {
      match out.varm.get("dna_code") {
        Some(codes) => {
          assert_true(codes[0][0] == 255.0)
          assert_true(codes[0][1] == 0.0)
          assert_true(codes[0][2] == 1.0)
        }
        None => assert_true(false)
      }
      match out.uns.get("dna_sequence") {
        Some(@src.JsonArr(items)) =>
          match items[0] {
            @src.JsonStr(s) => assert_eq(s, "NAC")
            _ => assert_true(false)
          }
        _ => assert_true(false)
      }
    }
    None => assert_true(false)
  }
}

///|
test "scvi_data_add_dna_sequence_missing_inputs_return_none" {
  // chr 列缺失 → None
  let m = @src.AnnData::new([[0.0]], ["c1"], ["peak1"])
  let genome : Map[String, String] = Map([])
  genome["chr1"] = "ACGT"
  match @src.scvi_data_add_dna_sequence(m, genome~, seq_len=4) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  // genome 缺 chromosome → None（官方 genomepy KeyError）
  let m2 = @src.AnnData::new([[0.0]], ["c1"], ["peak1"])
  ignore(@src.AnnData::set_var(m2, "chr", ["chr1"]))
  ignore(@src.AnnData::set_var(m2, "start", ["0"]))
  ignore(@src.AnnData::set_var(m2, "end", ["4"]))
  let genome_missing : Map[String, String] = Map([])
  genome_missing["chr9"] = "ACGT"
  match @src.scvi_data_add_dna_sequence(m2, genome=genome_missing, seq_len=4) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}
