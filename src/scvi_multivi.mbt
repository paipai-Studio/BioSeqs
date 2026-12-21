// scvi_multivi.mbt - Multi-omics integration (RNA + ATAC)
// Inspired by scvi-tools MULTIVI model
// Joint latent space with modality-specific decoders

///|
pub struct MultiVIConfig {
  n_hidden : Int32
  n_latent : Int32
  learning_rate : Double
  max_epochs : Int32
}

///|
pub struct MultiVIModel {
  config : MultiVIConfig
  // Shared encoder
  rna_encoder_w : Array[Array[Double]]
  rna_encoder_b : Array[Double]
  atac_encoder_w : Array[Array[Double]]
  atac_encoder_b : Array[Double]
  // Combined -> latent
  latent_w : Array[Array[Double]]
  latent_b : Array[Double]
  // RNA decoder
  rna_decoder_w : Array[Array[Double]]
  rna_decoder_b : Array[Double]
  // ATAC decoder (Bernoulli logits)
  atac_decoder_w : Array[Array[Double]]
  atac_decoder_b : Array[Double]
  n_rna_genes : Int32
  n_atac_peaks : Int32
  mut trained : Bool
}

///|
pub fn multivi_init(
  n_rna_genes : Int32,
  n_atac_peaks : Int32,
  config : MultiVIConfig,
) -> MultiVIModel {
  let init_w = fn(rows : Int32, cols : Int32) -> Array[Array[Double]] {
    let scale = 6.0 / (rows.to_double().sqrt() + cols.to_double())
    let r = Array(capacity=rows)
    for i in 0..<rows {
      let row = Array(capacity=cols)
      for j in 0..<cols {
        row.push((scvi_rand(i * cols + j + 800) * 2.0 - 1.0) * scale)
      }
      r.push(row)
    }
    r
  }
  let init_b = fn(n : Int32) -> Array[Double] {
    let r = Array(capacity=n)
    for _i in 0..<n {
      r.push(0.0)
    }
    r
  }
  {
    config,
    // 第一维 = 输出维度（tape dense 与 matvec 语义：out[o] = Σ w[o][j]·x[j]）
    rna_encoder_w: init_w(config.n_hidden, n_rna_genes),
    rna_encoder_b: init_b(config.n_hidden),
    atac_encoder_w: init_w(config.n_hidden, n_atac_peaks),
    atac_encoder_b: init_b(config.n_hidden),
    latent_w: init_w(config.n_latent, config.n_hidden * 2),
    latent_b: init_b(config.n_latent),
    rna_decoder_w: init_w(n_rna_genes, config.n_latent),
    rna_decoder_b: init_b(n_rna_genes),
    atac_decoder_w: init_w(n_atac_peaks, config.n_latent),
    atac_decoder_b: init_b(n_atac_peaks),
    n_rna_genes,
    n_atac_peaks,
    trained: false,
  }
}

///|
/// Encode multi-omics data to shared latent space
pub fn multivi_encode(
  model : MultiVIModel,
  rna : Array[Double],
  atac : Array[Double],
) -> Array[Double] {
  let rna_hidden = scvi_matvec_mul(
    model.rna_encoder_w,
    rna,
    model.rna_encoder_b,
  )
  let atac_hidden = scvi_matvec_mul(
    model.atac_encoder_w,
    atac,
    model.atac_encoder_b,
  )
  let combined = Array(capacity=rna_hidden.length() + atac_hidden.length())
  for i in 0..<rna_hidden.length() {
    combined.push(rna_hidden[i])
  }
  for i in 0..<atac_hidden.length() {
    combined.push(atac_hidden[i])
  }
  scvi_matvec_linear(model.latent_w, combined, model.latent_b)
}

///|
/// Decode to RNA expression (NB rates)
pub fn multivi_decode_rna(
  model : MultiVIModel,
  z : Array[Double],
) -> Array[Double] {
  let raw = scvi_matvec_linear(model.rna_decoder_w, z, model.rna_decoder_b)
  // Softmax
  let max_val = scvi_array_max(raw)
  let mut sum_exp = 0.0
  for i in 0..<raw.length() {
    sum_exp += @math.exp(raw[i] - max_val)
  }
  let result = Array(capacity=raw.length())
  for i in 0..<raw.length() {
    result.push(@math.exp(raw[i] - max_val) / sum_exp)
  }
  result
}

///|
/// Decode to ATAC accessibility (Bernoulli probabilities)
pub fn multivi_decode_atac(
  model : MultiVIModel,
  z : Array[Double],
) -> Array[Double] {
  let logits = scvi_matvec_linear(model.atac_decoder_w, z, model.atac_decoder_b)
  // Sigmoid
  let result = Array(capacity=logits.length())
  for i in 0..<logits.length() {
    result.push(1.0 / (1.0 + @math.exp(-logits[i])))
  }
  result
}

///|
/// Get latent representation for all cells
pub fn multivi_get_latent(
  model : MultiVIModel,
  rna : Array[Array[Double]],
  atac : Array[Array[Double]],
) -> Array[Array[Double]] {
  let n_cells = rna.length()
  let result = Array(capacity=n_cells)
  for i in 0..<n_cells {
    let z = multivi_encode(model, rna[i], atac[i])
    result.push(z)
  }
  result
}

///|
/// Get accessibility estimates
pub fn multivi_get_accessibility(
  model : MultiVIModel,
  latent : Array[Array[Double]],
) -> Array[Array[Double]] {
  let result = Array(capacity=latent.length())
  for i in 0..<latent.length() {
    result.push(multivi_decode_atac(model, latent[i]))
  }
  result
}

///|
/// Get normalized RNA expression
pub fn multivi_get_normalized_expression(
  model : MultiVIModel,
  latent : Array[Array[Double]],
) -> Array[Array[Double]] {
  let result = Array(capacity=latent.length())
  for i in 0..<latent.length() {
    result.push(multivi_decode_rna(model, latent[i]))
  }
  result
}

///|
/// Organize multiome AnnData objects
pub fn multivi_organize_multiome(
  rna_counts : Array[Array[Double]],
  atac_counts : Array[Array[Double]],
  rna_var_names : Array[String],
  atac_var_names : Array[String],
) -> (Array[Array[Double]], Array[Array[Double]], Array[String], Array[String]) {
  // Ensure same cells in both modalities
  let n_cells = if rna_counts.length() < atac_counts.length() {
    rna_counts.length()
  } else {
    atac_counts.length()
  }
  let rna_filtered = Array(capacity=n_cells)
  let atac_filtered = Array(capacity=n_cells)
  for i in 0..<n_cells {
    rna_filtered.push(rna_counts[i])
    atac_filtered.push(atac_counts[i])
  }
  (rna_filtered, atac_filtered, rna_var_names, atac_var_names)
}

///|
/// Train MULTIVI with real gradients (ScviAgTape reverse-mode AD + Adam):
/// RNA (NB, softmax rates × library size) + ATAC (Bernoulli BCE) joint
/// reconstruction through the shared latent space. Replaces the earlier
/// random-perturbation pseudo-training.
pub fn multivi_train(
  model : MultiVIModel,
  rna : Array[Array[Double]],
  atac : Array[Array[Double]],
  n_epochs : Int32,
) -> MultiVIModel {
  let m = model
  if rna.length() == 0 {
    m.trained = true
    return m
  }
  let n_cells = if rna.length() < atac.length() {
    rna.length()
  } else {
    atac.length()
  }
  let theta = Array::make(m.n_rna_genes, 1.0)
  // Adam moment buffers in model parameter registration order
  let template = ScviAgTape::new()
  ignore(template.matrix_param(m.rna_encoder_w))
  ignore(template.vector_param(m.rna_encoder_b))
  ignore(template.matrix_param(m.atac_encoder_w))
  ignore(template.vector_param(m.atac_encoder_b))
  ignore(template.matrix_param(m.latent_w))
  ignore(template.vector_param(m.latent_b))
  ignore(template.matrix_param(m.rna_decoder_w))
  ignore(template.vector_param(m.rna_decoder_b))
  ignore(template.matrix_param(m.atac_decoder_w))
  ignore(template.vector_param(m.atac_decoder_b))
  let adam = scvi_adam_init(template, m.config.learning_rate)
  for _epoch in 0..<n_epochs {
    let t = ScviAgTape::new()
    let rew = t.matrix_param(m.rna_encoder_w)
    let reb = t.vector_param(m.rna_encoder_b)
    let aew = t.matrix_param(m.atac_encoder_w)
    let aeb = t.vector_param(m.atac_encoder_b)
    let lw = t.matrix_param(m.latent_w)
    let lb = t.vector_param(m.latent_b)
    let rdw = t.matrix_param(m.rna_decoder_w)
    let rdb = t.vector_param(m.rna_decoder_b)
    let adw = t.matrix_param(m.atac_decoder_w)
    let adb = t.vector_param(m.atac_decoder_b)
    let one = t.leaf(Array::make(m.n_atac_peaks, 1.0))
    let mut total = t.leaf([0.0])
    for i in 0..<n_cells {
      let rna_in = t.leaf(rna[i])
      let atac_in = t.leaf(atac[i])
      let rna_hidden = t.relu(t.dense(rna_in, rew, reb))
      let atac_hidden = t.relu(t.dense(atac_in, aew, aeb))
      let combined = t.concat(rna_hidden, atac_hidden)
      let z = t.dense(combined, lw, lb)
      // RNA: NB reconstruction
      let rates = t.softmax(t.dense(z, rdw, rdb))
      let lib = scvi_array_sum(rna[i])
      let lib_size = if lib <= 0.0 { 1.0 } else { lib }
      let mean_counts = t.scale(rates, lib_size)
      let rna_nll = t.nb_nll(mean_counts, rna[i], theta)
      // ATAC: Bernoulli BCE
      let probs = t.sigmoid(t.dense(z, adw, adb))
      let xnode = t.leaf(atac[i])
      let logp = t.log(probs)
      let log1mp = t.log(t.sub(one, probs))
      let bce = t.neg(
        t.add(t.mul(xnode, logp), t.mul(t.sub(one, xnode), log1mp)),
      )
      total = t.add(total, t.add(rna_nll, bce))
    }
    let loss = t.scale(total, 1.0 / n_cells.to_double())
    t.backward(loss)
    ignore(t.clip_grad_norm(5.0))
    scvi_adam_step(t, adam)
  }
  m.trained = true
  m
}

///|
pub fn MultiVIConfig::new(
  n_hidden : Int32,
  n_latent : Int32,
  learning_rate : Double,
  max_epochs : Int32,
) -> MultiVIConfig {
  { n_hidden, n_latent, learning_rate, max_epochs, }
}

///|
/// Official defaults (scvi-tools MULTIVI: lr=0.001, max_epochs=400).
pub fn MultiVIConfig::default() -> MultiVIConfig {
  { n_hidden: 128, n_latent: 10, learning_rate: 0.001, max_epochs: 400, }
}
