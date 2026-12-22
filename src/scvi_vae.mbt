// scvi_vae.mbt - scVI core: Variational Autoencoder for single-cell RNA-seq
// Inspired by scvi-tools SCVI model (Lopez et al. 2018)
// Provides dimensionality reduction, batch correction, and denoising

///|
pub struct ScVIConfig {
  n_hidden : Int32
  n_latent : Int32
  n_layers : Int32
  dropout_rate : Double
  dispersion : String
  gene_likelihood : String
  latent_distribution : String
  learning_rate : Double
  max_epochs : Int32
}

///|
pub struct ScVIModel {
  config : ScVIConfig
  // Encoder weights: input -> hidden
  encoder_w1 : Array[Array[Double]]
  encoder_b1 : Array[Double]
  // Encoder -> latent mean
  encoder_w_mu : Array[Array[Double]]
  encoder_b_mu : Array[Double]
  // Encoder -> latent log_var
  encoder_w_lv : Array[Array[Double]]
  encoder_b_lv : Array[Double]
  // Decoder weights: latent -> hidden
  decoder_w1 : Array[Array[Double]]
  decoder_b1 : Array[Double]
  // Decoder -> output (gene dispersion rates)
  decoder_w_out : Array[Array[Double]]
  decoder_b_out : Array[Double]
  // Gene-specific dispersion (log theta)
  log_theta : Array[Double]
  // Library size log mean/let mut per batch
  library_log_mean : Array[Double]
  library_log_var : Array[Double]
  n_batch : Int32
  n_genes : Int32
  mut trained : Bool
}

///|
pub fn ScVIConfig::default() -> ScVIConfig {
  {
    n_hidden: 128,
    n_latent: 10,
    n_layers: 1,
    dropout_rate: 0.1,
    dispersion: "gene",
    gene_likelihood: "zinb",
    latent_distribution: "normal",
    learning_rate: 0.001,
    max_epochs: 100,
  }
}

///|
pub fn scvi_init_model(
  n_genes : Int32,
  n_batch : Int32,
  config : ScVIConfig,
) -> ScVIModel {
  let rng_seed = 42
  // Xavier initialization
  let init_w = fn(rows : Int32, cols : Int32) -> Array[Array[Double]] {
    let scale = 6.0 / (rows.to_double().sqrt() + cols.to_double())
    let result = Array(capacity=rows)
    for i in 0..<rows {
      let row = Array(capacity=cols)
      for j in 0..<cols {
        let val = scvi_rand(rng_seed + i * cols + j) * 2.0 * scale - scale
        row.push(val)
      }
      result.push(row)
    }
    result
  }
  let init_b = fn(n : Int32) -> Array[Double] {
    let result = Array(capacity=n)
    for _i in 0..<n {
      result.push(0.0)
    }
    result
  }
  {
    config,
    encoder_w1: init_w(config.n_hidden, n_genes),
    encoder_b1: init_b(config.n_hidden),
    encoder_w_mu: init_w(config.n_latent, config.n_hidden),
    encoder_b_mu: init_b(config.n_latent),
    encoder_w_lv: init_w(config.n_latent, config.n_hidden),
    encoder_b_lv: init_b(config.n_latent),
    decoder_w1: init_w(config.n_hidden, config.n_latent),
    decoder_b1: init_b(config.n_hidden),
    decoder_w_out: init_w(n_genes, config.n_hidden),
    decoder_b_out: init_b(n_genes),
    log_theta: init_b(n_genes),
    library_log_mean: init_b(n_batch),
    library_log_var: init_b(n_batch),
    n_batch,
    n_genes,
    trained: false,
  }
}

///|
fn scvi_rand(seed : Int32) -> Double {
  let s = (seed * 1103515245 + 12345).reinterpret_as_uint()
  (s % 10000).to_double() / 10000.0
}

///|
fn scvi_relu(x : Double) -> Double {
  if x > 0.0 {
    x
  } else {
    0.0
  }
}

///|
fn scvi_matvec_mul(
  weights : Array[Array[Double]],
  input : Array[Double],
  bias : Array[Double],
) -> Array[Double] {
  let n_out = weights.length()
  let result = Array(capacity=n_out)
  for i in 0..<n_out {
    let mut sum = bias[i]
    let row = weights[i]
    for j in 0..<row.length() {
      sum += row[j] * input[j]
    }
    result.push(scvi_relu(sum))
  }
  result
}

///|
fn scvi_matvec_linear(
  weights : Array[Array[Double]],
  input : Array[Double],
  bias : Array[Double],
) -> Array[Double] {
  let n_out = weights.length()
  let result = Array(capacity=n_out)
  for i in 0..<n_out {
    let mut sum = bias[i]
    let row = weights[i]
    for j in 0..<row.length() {
      sum += row[j] * input[j]
    }
    result.push(sum)
  }
  result
}

///|
/// Encode a single cell to latent space (mean and log_var)
pub fn scvi_encode(
  model : ScVIModel,
  x : Array[Double],
) -> (Array[Double], Array[Double]) {
  let hidden = scvi_matvec_mul(model.encoder_w1, x, model.encoder_b1)
  let mu = scvi_matvec_linear(model.encoder_w_mu, hidden, model.encoder_b_mu)
  let log_var = scvi_matvec_linear(
    model.encoder_w_lv,
    hidden,
    model.encoder_b_lv,
  )
  (mu, log_var)
}

///|
/// Decode latent to gene expression rates
pub fn scvi_decode(model : ScVIModel, z : Array[Double]) -> Array[Double] {
  let hidden = scvi_matvec_mul(model.decoder_w1, z, model.decoder_b1)
  let raw = scvi_matvec_linear(model.decoder_w_out, hidden, model.decoder_b_out)
  // Softmax to get normalized rates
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
fn scvi_array_max(arr : Array[Double]) -> Double {
  let mut m = arr[0]
  for i in 1..<arr.length() {
    if arr[i] > m {
      m = arr[i]
    }
  }
  m
}

///|
/// Get latent representation for all cells
pub fn scvi_get_latent_representation(
  model : ScVIModel,
  x : Array[Array[Double]],
) -> Array[Array[Double]] {
  let n_cells = x.length()
  let result = Array(capacity=n_cells)
  for i in 0..<n_cells {
    let (mu, _log_var) = scvi_encode(model, x[i])
    result.push(mu)
  }
  result
}

///|
/// Get normalized (denoised) expression
pub fn scvi_get_normalized_expression(
  model : ScVIModel,
  x : Array[Array[Double]],
) -> Array[Array[Double]] {
  let n_cells = x.length()
  let result = Array(capacity=n_cells)
  for i in 0..<n_cells {
    let (mu, log_var) = scvi_encode(model, x[i])
    // Sample z from N(mu, exp(log_var))
    let z = Array(capacity=mu.length())
    for j in 0..<mu.length() {
      let std = @math.exp(log_var[j] * 0.5)
      z.push(mu[j] + std * scvi_rand(i * 100 + j))
    }
    let rates = scvi_decode(model, z)
    result.push(rates)
  }
  result
}

///|
/// Compute reconstruction loss (negative log-likelihood)
pub fn scvi_reconstruction_loss(
  model : ScVIModel,
  x : Array[Double],
  z : Array[Double],
) -> Double {
  let rates = scvi_decode(model, z)
  let library = scvi_array_sum(x)
  let mut loss = 0.0
  for g in 0..<model.n_genes {
    let mu = rates[g] * library
    let theta = @math.exp(model.log_theta[g])
    // Negative binomial log-likelihood (simplified)
    let x_g = x[g]
    if x_g > 0.0 {
      loss += -(x_g * @math.ln(mu + 0.0000000001) -
        mu -
        theta * @math.ln(theta + mu + 0.0000000001) +
        x_g * @math.ln(theta + mu + 0.0000000001))
    } else {
      loss += -(-mu - theta * @math.ln(theta + mu + 0.0000000001))
    }
  }
  loss
}

///|
fn scvi_array_sum(arr : Array[Double]) -> Double {
  let mut s = 0.0
  for i in 0..<arr.length() {
    s += arr[i]
  }
  s
}

///|
/// KL divergence between latent posterior and prior N(0, I)
pub fn scvi_kl_divergence(
  mu : Array[Double],
  log_var : Array[Double],
) -> Double {
  let mut kl = 0.0
  for i in 0..<mu.length() {
    kl += 0.5 * (@math.exp(log_var[i]) + mu[i] * mu[i] - 1.0 - log_var[i])
  }
  kl
}

///|
/// Compute ELBO (Evidence Lower Bound) for a cell
pub fn scvi_compute_elbo(model : ScVIModel, x : Array[Double]) -> Double {
  let (mu, log_var) = scvi_encode(model, x)
  let z = mu // Use mean for deterministic estimate
  let recon = scvi_reconstruction_loss(model, x, z)
  let kl = scvi_kl_divergence(mu, log_var)
  -(recon + kl)
}

///|
/// Train the VAE on count data (simplified gradient-free optimization)
pub fn scvi_train(
  model : ScVIModel,
  x : Array[Array[Double]],
  n_epochs : Int32,
) -> ScVIModel {
  let m = model
  if x.length() == 0 {
    m.trained = true
    return m
  }
  // Gene-wise inverse dispersion is kept fixed during this training pass.
  let theta = Array(capacity=m.n_genes)
  for g in 0..<m.n_genes {
    theta.push(@math.exp(m.log_theta[g]))
  }
  // Allocate Adam moments with shapes matching the model parameters.
  let template = ScviAgTape::new()
  ignore(template.matrix_param(m.encoder_w1))
  ignore(template.vector_param(m.encoder_b1))
  ignore(template.matrix_param(m.encoder_w_mu))
  ignore(template.vector_param(m.encoder_b_mu))
  ignore(template.matrix_param(m.encoder_w_lv))
  ignore(template.vector_param(m.encoder_b_lv))
  ignore(template.matrix_param(m.decoder_w1))
  ignore(template.vector_param(m.decoder_b1))
  ignore(template.matrix_param(m.decoder_w_out))
  ignore(template.vector_param(m.decoder_b_out))
  let adam = scvi_adam_init(template, m.config.learning_rate)
  let n_cells = x.length().to_double()
  for _epoch in 0..<n_epochs {
    let t = ScviAgTape::new()
    let w1 = t.matrix_param(m.encoder_w1)
    let b1 = t.vector_param(m.encoder_b1)
    let w_mu = t.matrix_param(m.encoder_w_mu)
    let b_mu = t.vector_param(m.encoder_b_mu)
    let w_lv = t.matrix_param(m.encoder_w_lv)
    let b_lv = t.vector_param(m.encoder_b_lv)
    let wd1 = t.matrix_param(m.decoder_w1)
    let bd1 = t.vector_param(m.decoder_b1)
    let w_out = t.matrix_param(m.decoder_w_out)
    let b_out = t.vector_param(m.decoder_b_out)
    let mut total = t.leaf([0.0])
    for i in 0..<x.length() {
      let xi = x[i]
      let lib = scvi_array_sum(xi)
      let lib_size = if lib <= 0.0 { 1.0 } else { lib }
      let xin = t.leaf(xi)
      let hidden = t.relu(t.dense(xin, w1, b1))
      let mu = t.dense(hidden, w_mu, b_mu)
      let log_var = t.dense(hidden, w_lv, b_lv)
      let decoded = t.relu(t.dense(mu, wd1, bd1))
      let raw = t.dense(decoded, w_out, b_out)
      let rates = t.softmax(raw)
      let mean_counts = t.scale(rates, lib_size)
      let nll = t.nb_nll(mean_counts, xi, theta)
      let kl = t.kl_divergence(mu, log_var)
      total = t.add(total, t.add(nll, kl))
    }
    let loss = t.scale(total, 1.0 / n_cells)
    t.backward(loss)
    ignore(t.clip_grad_norm(5.0))
    scvi_adam_step(t, adam)
  }
  m.trained = true
  m
}

///|
/// Get marginal log-likelihood estimate
pub fn scvi_get_marginal_ll(
  model : ScVIModel,
  x : Array[Array[Double]],
  n_samples : Int32,
) -> Double {
  let mut total_ll = 0.0
  for i in 0..<x.length() {
    let mut sample_ll = 0.0
    for _s in 0..<n_samples {
      sample_ll += scvi_compute_elbo(model, x[i])
    }
    total_ll += sample_ll / n_samples.to_double()
  }
  total_ll
}

// ================================================================
// mlxSCVI (official scvi.model.mlxSCVI — MLX backend variant)
// ================================================================

///|
/// MLX-backend SCVI configuration — the MoonBit mapping of the official
/// `scvi.model.mlxSCVI(adata, n_hidden=128, n_latent=10, dropout_rate=0.1,
/// gene_likelihood='nb')` constructor.  MoonBit has neither the MLX nor the
/// PyTorch framework: the VAE math is shared with `ScVIModel` (the MLX
/// backend runs the same encoder/decoder/NB likelihood), and the backend
/// difference is modeled as a backend tag plus the official
/// method-availability differences (`get_normalized_expression` and
/// `differential_abundance` are "Not implemented for this model class" in
/// the official MLX variant).
pub struct MlxScviConfig {
  /// Number of nodes per hidden layer (official n_hidden=128).
  n_hidden : Int32
  /// Dimensionality of the latent space (official n_latent=10).
  n_latent : Int32
  /// Dropout rate, recorded but not modeled (official dropout_rate=0.1).
  dropout_rate : Double
  /// Gene likelihood: "nb" (official default) or "poisson" — the MLX
  /// variant does not offer "zinb" (unlike the PyTorch ScVIConfig default).
  gene_likelihood : String
}

///|
/// MLX-backend SCVI model wrapping the shared VAE math.  The official
/// `device` attribute notes "MLX automatically handles device placement",
/// so device selection is unified (see `scvi_mlx_device`).
pub struct MlxScviModel {
  config : MlxScviConfig
  /// Shared VAE math — identical encoder/decoder to the PyTorch-backed
  /// ScVIModel (same seed-42 deterministic initialization).
  inner : ScVIModel
}

///|
/// Construct an MLX-backend SCVI model with the official default parameters
/// (n_hidden=128, n_latent=10, dropout_rate=0.1, gene_likelihood='nb').
/// Returns None when gene_likelihood is not "nb" or "poisson" (the official
/// Literal['nb', 'poisson'] restriction).
pub fn scvi_mlx_init_model(
  n_genes : Int32,
  n_batch~ : Int32 = 1,
  n_hidden~ : Int32 = 128,
  n_latent~ : Int32 = 10,
  dropout_rate~ : Double = 0.1,
  gene_likelihood~ : String = "nb",
) -> MlxScviModel? {
  if gene_likelihood != "nb" && gene_likelihood != "poisson" {
    return None
  }
  let config : ScVIConfig = {
    n_hidden,
    n_latent,
    n_layers: 1,
    dropout_rate,
    dispersion: "gene",
    gene_likelihood,
    latent_distribution: "normal",
    learning_rate: 0.001,
    max_epochs: 100,
  }
  let inner = scvi_init_model(n_genes, n_batch, config)
  Some({
    config: { n_hidden, n_latent, dropout_rate, gene_likelihood, },
    inner,
  })
}

///|
/// Switch the backend of an existing ScVIModel to MLX — the weights (and
/// therefore all deterministic downstream math) are shared, matching the
/// official claim that the MLX variant implements the same single-cell
/// variational inference model on a different framework.
pub fn scvi_mlx_from_scvi(
  inner : ScVIModel,
  dropout_rate~ : Double = 0.1,
  gene_likelihood~ : String = "nb",
) -> MlxScviModel? {
  if gene_likelihood != "nb" && gene_likelihood != "poisson" {
    return None
  }
  Some({
    config: {
      n_hidden: inner.config.n_hidden,
      n_latent: inner.config.n_latent,
      dropout_rate,
      gene_likelihood,
    },
    inner,
  })
}

///|
/// Get the latent representation for each cell (official
/// `get_latent_representation(..., give_mean=True, ...)`): the posterior
/// mean via the encoder.  Takes one cell's expression vector; the returned
/// vector has length `n_latent`.  The official `give_mean=False` posterior
/// sampling path is not modeled at teaching level.
pub fn scvi_mlx_get_latent_representation(
  model : MlxScviModel,
  x : Array[Double],
) -> Array[Double] {
  let (mu, _log_var) = scvi_encode(model.inner, x)
  mu
}

///|
/// Official `get_normalized_expression` is "Not implemented for this model
/// class" (raises NotImplementedError) — mapped to None here.
pub fn scvi_mlx_get_normalized_expression(
  model : MlxScviModel,
) -> Array[Array[Double]]? {
  let _ = model
  None
}

///|
/// Official `differential_abundance` is "Not implemented for this model
/// class" (raises NotImplementedError) — mapped to None here.
pub fn scvi_mlx_differential_abundance(model : MlxScviModel) -> Array[Double]? {
  let _ = model
  None
}

///|
/// Official `device` attribute: "MLX automatically handles device placement"
/// — the MoonBit teaching mapping reports the unified device identifier.
pub fn scvi_mlx_device(model : MlxScviModel) -> String {
  let _ = model
  "mlx-unified"
}

///|
/// Backend tag: "mlx" (vs the PyTorch-backed ScVIModel).
pub fn scvi_mlx_backend(model : MlxScviModel) -> String {
  let _ = model
  "mlx"
}

// ================================================================
// JointEmbeddingSCVI (official scvi.external.JointEmbeddingSCVI)
// ================================================================

///|
/// JointEmbeddingSCVI configuration — the official constructor parameters
/// beyond the shared VAE math (Svensson, 2026: binomial thinning + CCO).
/// The official model augments standard SCVI training with a
/// cross-correlation objective (CCO) loss encouraging the embedding of a
/// thinned view of the counts to match the embedding of the original data,
/// promoting robustness to count dropout in low-count cells.  Note the
/// naming collision with the pre-existing multi-modal `JointEmbeddingModel`
/// (scvi_joint_vivs.mbt), which integrates several modalities instead —
/// this implementation maps the official single-modal thinning/CCO model.
pub struct JointEmbScviConfig {
  /// Weight for the CCO loss (official joint_embedding_weight=100.0).
  joint_embedding_weight : Double
  /// Off-diagonal penalty in the CCO loss (official lambda_off_diag=0.01).
  lambda_off_diag : Double
  /// Minimum target library size for thinning (official min_library_size=10.0).
  min_library_size : Double
  /// Weight for reconstruction loss (official reconstruction_weight=1.0).
  reconstruction_weight : Double
  /// VICReg-style variance regularization weight (official variance_weight=0.0).
  variance_weight : Double
  /// Whether the joint embedding loss is used (official use_joint_embedding=True;
  /// False trains as standard SCVI).
  use_joint_embedding : Bool
}

///|
/// JointEmbeddingSCVI model wrapping the shared VAE math (same seed-42
/// deterministic initialization as ScVIModel).
pub struct JointEmbScviModel {
  config : JointEmbScviConfig
  /// Shared VAE math — identical encoder/decoder to ScVIModel.
  inner : ScVIModel
}

///|
/// Construct a JointEmbeddingSCVI model with the official default parameters
/// (joint_embedding_weight=100.0, lambda_off_diag=0.01, min_library_size=10.0,
/// reconstruction_weight=1.0, variance_weight=0.0, use_joint_embedding=True).
/// Returns None when gene_likelihood is not one of the official
/// Literal['zinb', 'nb', 'poisson', 'normal'].
pub fn scvi_joint_embedding_init(
  n_genes : Int32,
  n_batch~ : Int32 = 1,
  joint_embedding_weight~ : Double = 100.0,
  lambda_off_diag~ : Double = 0.01,
  min_library_size~ : Double = 10.0,
  reconstruction_weight~ : Double = 1.0,
  variance_weight~ : Double = 0.0,
  use_joint_embedding~ : Bool = true,
  gene_likelihood~ : String = "zinb",
) -> JointEmbScviModel? {
  if gene_likelihood != "zinb" &&
    gene_likelihood != "nb" &&
    gene_likelihood != "poisson" &&
    gene_likelihood != "normal" {
    return None
  }
  let config : ScVIConfig = {
    n_hidden: 128,
    n_latent: 10,
    n_layers: 1,
    dropout_rate: 0.1,
    dispersion: "gene",
    gene_likelihood,
    latent_distribution: "normal",
    learning_rate: 0.001,
    max_epochs: 100,
  }
  let inner = scvi_init_model(n_genes, n_batch, config)
  Some({
    config: {
      joint_embedding_weight,
      lambda_off_diag,
      min_library_size,
      reconstruction_weight,
      variance_weight,
      use_joint_embedding,
    },
    inner,
  })
}

///|
/// Thinning ratio for a cell with the given observed library size — the
/// teaching-level deterministic mapping of the official dynamically sampled
/// thinning probabilities (sampled log-uniformly between min_library_size
/// and the observed library size): the ratio targets the minimum library
/// size.  Returns 1.0 (no thinning) when the observed size is at or below
/// the minimum or non-positive.
pub fn scvi_joint_embedding_thinning_ratio(
  observed_lib_size : Double,
  min_library_size~ : Double = 10.0,
) -> Double {
  if observed_lib_size <= 0.0 || observed_lib_size <= min_library_size {
    return 1.0
  }
  min_library_size / observed_lib_size
}

///|
/// Expected binomial thinning of counts by the given ratio — the
/// teaching-level expectation of the official Binomial sampling (each count
/// independently thinned with probability `ratio`).
pub fn scvi_joint_embedding_thin_counts(
  counts : Array[Double],
  ratio : Double,
) -> Array[Double] {
  let out = Array(capacity=counts.length())
  for v in counts {
    out.push(v * ratio)
  }
  out
}

///|
/// Teaching-level CCO (cross-correlation objective) loss: the diagonal term
/// is the mean squared difference between the original and thinned-view
/// embeddings (embedding matching), plus `lambda_off_diag` times the mean
/// absolute off-diagonal cross-product (the official penalizes
/// off-diagonal entries of the cross-correlation matrix).  For a single
/// latent dimension there is no off-diagonal term.
pub fn scvi_joint_embedding_cco_loss(
  z_orig : Array[Double],
  z_thinned : Array[Double],
  lambda_off_diag~ : Double = 0.01,
) -> Double {
  let n = if z_orig.length() < z_thinned.length() {
    z_orig.length()
  } else {
    z_thinned.length()
  }
  if n == 0 {
    return 0.0
  }
  let mut diag = 0.0
  for i in 0..<n {
    let d = z_orig[i] - z_thinned[i]
    diag += d * d
  }
  diag /= n.to_double()
  if n == 1 {
    return diag
  }
  let mut off = 0.0
  for i in 0..<n {
    for j in 0..<n {
      if i != j {
        off += (z_orig[i] * z_thinned[j]).abs()
      }
    }
  }
  off /= (n * (n - 1)).to_double()
  diag + lambda_off_diag * off
}

///|
/// Thinned view of a cell's counts: the thinning ratio is derived from the
/// observed library size and `min_library_size` in the model config.
pub fn scvi_joint_embedding_thinned_view(
  model : JointEmbScviModel,
  counts : Array[Double],
) -> Array[Double] {
  let mut lib = 0.0
  for v in counts {
    lib += v
  }
  let ratio = scvi_joint_embedding_thinning_ratio(
    lib,
    min_library_size=model.config.min_library_size,
  )
  scvi_joint_embedding_thin_counts(counts, ratio)
}

///|
/// Compute both embeddings for CCO training — the original and the thinned
/// view (official `JointEmbeddingVAE` forward with the augmented view).
pub fn scvi_joint_embedding_cco_pair(
  model : JointEmbScviModel,
  counts : Array[Double],
) -> (Array[Double], Array[Double]) {
  let z_orig = scvi_encode(model.inner, counts).0
  let thinned = scvi_joint_embedding_thinned_view(model, counts)
  let z_thinned = scvi_encode(model.inner, thinned).0
  (z_orig, z_thinned)
}

///|
/// Latent representation (posterior mean) — shared VAE math with
/// ScVIModel.
pub fn scvi_joint_embedding_get_latent_representation(
  model : JointEmbScviModel,
  x : Array[Double],
) -> Array[Double] {
  scvi_encode(model.inner, x).0
}
