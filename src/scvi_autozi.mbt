// scvi_autozi.mbt - AUTOZI: automatic zero-inflation detection
// Inspired by scvi-tools AUTOZI model
// Learns per-gene zero-inflation probabilities for gene selection

///|
pub struct AutoZIConfig {
  learning_rate : Double
  max_epochs : Int32
  alpha_prior : Double
  beta_prior : Double
}

///|
pub struct AutoZIModel {
  config : AutoZIConfig
  // Per-gene Bernoulli dropout parameters (logit)
  gene_logits : Array[Double]
  // Decoder
  decoder_w : Array[Array[Double]]
  decoder_b : Array[Double]
  // Encoder
  encoder_w : Array[Array[Double]]
  encoder_b : Array[Double]
  n_genes : Int32
  mut trained : Bool
}

///|
pub fn autozi_init(n_genes : Int32, config : AutoZIConfig) -> AutoZIModel {
  let init_w = fn(rows : Int32, cols : Int32) -> Array[Array[Double]] {
    let scale = 6.0 / (rows.to_double().sqrt() + cols.to_double())
    let r = Array(capacity=rows)
    for i in 0..<rows {
      let row = Array(capacity=cols)
      for j in 0..<cols {
        row.push((scvi_rand(i * cols + j + 700) * 2.0 - 1.0) * scale)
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
  let gene_logits = Array(capacity=n_genes)
    |> a => {
      for _i in 0..<n_genes {
        a.push(0.0) // Start with 50% dropout
      }
      a
    }
  {
    config,
    gene_logits,
    // 第一维 = 输出维度（tape dense 与 matvec 语义）
    decoder_w: init_w(n_genes, config.max_epochs.min(10)),
    decoder_b: init_b(n_genes),
    encoder_w: init_w(config.max_epochs.min(10), n_genes),
    encoder_b: init_b(config.max_epochs.min(10)),
    n_genes,
    trained: false,
  }
}

///|
/// Get alpha/beta parameters (zero-inflation probabilities)
pub fn autozi_get_alphas_betas(
  model : AutoZIModel,
) -> (Array[Double], Array[Double]) {
  let n_genes = model.n_genes
  let alphas = Array(capacity=n_genes)
  let betas = Array(capacity=n_genes)
  for g in 0..<n_genes {
    // Sigmoid to get dropout probability
    let logit = model.gene_logits[g]
    let prob = 1.0 / (1.0 + @math.exp(-logit))
    // Alpha = probability of gene being "active" (1 - dropout)
    alphas.push(1.0 - prob)
    // Beta = dropout probability
    betas.push(prob)
  }
  (alphas, betas)
}

///|
/// Get per-gene dropout probabilities
pub fn autozi_get_dropout_probs(model : AutoZIModel) -> Array[Double] {
  let result = Array(capacity=model.n_genes)
  for g in 0..<model.n_genes {
    let logit = model.gene_logits[g]
    result.push(1.0 / (1.0 + @math.exp(-logit)))
  }
  result
}

///|
/// Select genes based on zero-inflation (low dropout = informative)
pub fn autozi_select_genes(
  model : AutoZIModel,
  n_top_genes : Int32,
) -> Array[Int32] {
  let dropout_probs = autozi_get_dropout_probs(model)
  let indexed = Array(capacity=model.n_genes)
    |> a => {
      for g in 0..<model.n_genes {
        a.push((g, dropout_probs[g]))
      }
      a
    }
  // Sort by dropout probability (ascending = least dropout first)
  indexed.sort_by(fn(a, b) {
    if a.1 < b.1 {
      -1
    } else if a.1 > b.1 {
      1
    } else {
      0
    }
  })
  let result = Array(capacity=n_top_genes)
  for i in 0..<n_top_genes {
    if i < indexed.length() {
      result.push(indexed[i].0)
    }
  }
  result
}

///|
/// Train AUTOZI with real gradients (ScviAgTape reverse-mode AD + Adam):
/// the per-gene dropout logits are learnable parameters; the loss combines
/// the zero-inflated reconstruction term ((1−p_zero)·μ NB NLL through the
/// encoder/decoder with a softplus rate head) and a prior-pull regulariser
/// towards the Beta(alpha_prior, beta_prior) mean logit. Replaces the
/// earlier zero-fraction heuristic update.
pub fn autozi_train(
  model : AutoZIModel,
  x : Array[Array[Double]],
  n_epochs : Int32,
) -> AutoZIModel {
  let m = model
  if x.length() == 0 {
    m.trained = true
    return m
  }
  let n_cells = x.length()
  let theta = Array::make(m.n_genes, 1.0)
  // Beta(alpha_prior, beta_prior) mean → logit prior target
  let prior_logit = @math.ln(m.config.alpha_prior + 0.0000000001) -
    @math.ln(m.config.beta_prior + 0.0000000001)
  // Adam moment buffers in model parameter registration order
  let template = ScviAgTape::new()
  ignore(template.matrix_param(m.encoder_w))
  ignore(template.vector_param(m.encoder_b))
  ignore(template.matrix_param(m.decoder_w))
  ignore(template.vector_param(m.decoder_b))
  ignore(template.vector_param(m.gene_logits))
  let adam = scvi_adam_init(template, m.config.learning_rate)
  for _epoch in 0..<n_epochs {
    let t = ScviAgTape::new()
    let ew = t.matrix_param(m.encoder_w)
    let eb = t.vector_param(m.encoder_b)
    let dw = t.matrix_param(m.decoder_w)
    let db = t.vector_param(m.decoder_b)
    let lg_id = t.vector_param(m.gene_logits)
    // dropout logits 作为可微输入节点（vecs ID ≠ vals 节点空间）
    let lg = t.param_vector(lg_id)
    let one = t.leaf(Array::make(m.n_genes, 1.0))
    let prior = t.leaf(Array::make(m.n_genes, prior_logit))
    let mut total = t.leaf([0.0])
    for i in 0..<n_cells {
      let xi = t.leaf(x[i])
      let hidden = t.relu(t.dense(xi, ew, eb))
      let rates = t.softplus(t.dense(hidden, dw, db))
      let p_zero = t.sigmoid(lg)
      let keep = t.sub(one, p_zero)
      // zero-inflated mean: (1 - p_zero) · rate
      let eff = t.mul(keep, rates)
      let lib = scvi_array_sum(x[i])
      let lib_size = if lib <= 0.0 { 1.0 } else { lib }
      let mu = t.scale(eff, lib_size)
      let nll = t.nb_nll(mu, x[i], theta)
      total = t.add(total, nll)
    }
    // Prior-pull regulariser: mean squared deviation from the prior logit
    let reg = t.scale(t.mean(t.square(t.sub(lg, prior))), 0.01)
    let loss = t.scale(
      t.add(total, t.scale(reg, n_cells.to_double())),
      1.0 / n_cells.to_double(),
    )
    t.backward(loss)
    ignore(t.clip_grad_norm(5.0))
    scvi_adam_step(t, adam)
  }
  m.trained = true
  m
}

///|
/// Classify genes as dropout-inflated vs truly zero
pub fn autozi_classify_genes(
  model : AutoZIModel,
  threshold : Double,
) -> Array[Bool] {
  let dropout_probs = autozi_get_dropout_probs(model)
  let result = Array(capacity=model.n_genes)
  for g in 0..<model.n_genes {
    // True = gene is significantly zero-inflated
    result.push(dropout_probs[g] > threshold)
  }
  result
}

///|
pub fn AutoZIConfig::new(
  learning_rate : Double,
  max_epochs : Int32,
  alpha_prior : Double,
  beta_prior : Double,
) -> AutoZIConfig {
  { learning_rate, max_epochs, alpha_prior, beta_prior, }
}

///|
/// Official defaults (scvi-tools AUTOZI: lr=0.001, max_epochs=400,
/// Beta(1.0, 1.0) prior on the dropout probability).
pub fn AutoZIConfig::default() -> AutoZIConfig {
  { learning_rate: 0.001, max_epochs: 400, alpha_prior: 1.0, beta_prior: 1.0, }
}
