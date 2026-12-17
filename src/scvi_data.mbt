// scvi_data.mbt - Data preparation helpers mirroring scvi.data
//
// Provides a lightweight AnnData bundle, field registration, synthetic data
// generation and multiome merging. The real AnnData container lives in
// anndata.mbt; this module focuses on the setup_anndata workflow used by
// scvi-tools models.

// ===========================================================================
// Bundle
// ===========================================================================

///|
/// Minimal in-memory single-cell data set used by the scVI model family.
pub struct ScviAnnDataBundle {
  x : Array[Array[Double]]
  obs_names : Array[String]
  var_names : Array[String]
  batch : Array[String]
  labels : Array[String]
  protein : Array[Array[Double]]
}

///|
pub fn ScviAnnDataBundle::new(
  x : Array[Array[Double]],
  obs_names : Array[String],
  var_names : Array[String],
  batch : Array[String],
  labels : Array[String],
  protein : Array[Array[Double]],
) -> ScviAnnDataBundle {
  { x, obs_names, var_names, batch, labels, protein, }
}

///|
pub fn ScviAnnDataBundle::n_obs(self : ScviAnnDataBundle) -> Int32 {
  self.x.length()
}

///|
pub fn ScviAnnDataBundle::n_vars(self : ScviAnnDataBundle) -> Int32 {
  if self.x.length() == 0 {
    0
  } else {
    self.x[0].length()
  }
}

///|
/// Ensure every bundle has a batch column (scvi-tools uses a single
/// synthetic batch when none is provided).
pub fn scvi_data_ensure_batch(bundle : ScviAnnDataBundle) -> ScviAnnDataBundle {
  let n = bundle.x.length()
  let batch = if bundle.batch.length() == n {
    bundle.batch
  } else {
    let out = Array(capacity=n)
    for _i in 0..<n {
      out.push("batch_0")
    }
    out
  }
  ScviAnnDataBundle::new(
    bundle.x,
    bundle.obs_names,
    bundle.var_names,
    batch,
    bundle.labels,
    bundle.protein,
  )
}

///|
fn scvi_data_unique(values : Array[String]) -> Array[String] {
  let out = Array(capacity=values.length())
  for i in 0..<values.length() {
    let mut seen = false
    for j in 0..<out.length() {
      if out[j] == values[i] {
        seen = true
      }
    }
    if not(seen) {
      out.push(values[i])
    }
  }
  out
}

// ===========================================================================
// Registry (setup_anndata)
// ===========================================================================

///|
/// Bookkeeping returned by `setup_anndata`: registered fields and categories.
pub struct ScviDataRegistry {
  n_obs : Int32
  n_vars : Int32
  batch_categories : Array[String]
  label_categories : Array[String]
  fields : Array[String]
  registered : Bool
}

///|
pub fn scvi_data_setup_anndata(bundle : ScviAnnDataBundle) -> ScviDataRegistry {
  let prepared = scvi_data_ensure_batch(bundle)
  let fields = Array(capacity=0)
  fields.push("X")
  fields.push("batch")
  if prepared.labels.length() > 0 {
    fields.push("labels")
  }
  {
    n_obs: prepared.x.length(),
    n_vars: prepared.n_vars(),
    batch_categories: scvi_data_unique(prepared.batch),
    label_categories: scvi_data_unique(prepared.labels),
    fields,
    registered: true,
  }
}

///|
pub fn scvi_data_setup_anndata_scvi(
  bundle : ScviAnnDataBundle,
) -> ScviDataRegistry {
  scvi_data_setup_anndata(bundle)
}

///|
pub fn scvi_data_setup_anndata_scanvi(
  bundle : ScviAnnDataBundle,
) -> ScviDataRegistry {
  scvi_data_setup_anndata(bundle)
}

///|
pub fn scvi_data_setup_anndata_totalvi(
  bundle : ScviAnnDataBundle,
) -> ScviDataRegistry {
  let registry = scvi_data_setup_anndata(bundle)
  scvi_data_register_field(registry, "protein_expression")
  registry
}

///|
pub fn scvi_data_register_field(
  registry : ScviDataRegistry,
  name : String,
) -> Unit {
  let mut seen = false
  for i in 0..<registry.fields.length() {
    if registry.fields[i] == name {
      seen = true
    }
  }
  if not(seen) {
    registry.fields.push(name)
  }
}

///|
pub fn scvi_data_registry_has_field(
  registry : ScviDataRegistry,
  name : String,
) -> Bool {
  for i in 0..<registry.fields.length() {
    if registry.fields[i] == name {
      return true
    }
  }
  false
}

///|
pub fn scvi_data_registry_summary(registry : ScviDataRegistry) -> String {
  let parts = Array(capacity=registry.fields.length())
  for i in 0..<registry.fields.length() {
    parts.push(registry.fields[i])
  }
  let mut joined = ""
  for i in 0..<parts.length() {
    if i > 0 {
      joined = joined + ","
    }
    joined = joined + parts[i]
  }
  "n_obs=" +
  registry.n_obs.to_string() +
  ";n_vars=" +
  registry.n_vars.to_string() +
  ";fields=" +
  joined
}

///|
/// Copy batch / label columns between two bundles (scvi.data.transfer_fields).
pub fn scvi_data_transfer_fields(
  target : ScviAnnDataBundle,
  source : ScviAnnDataBundle,
) -> ScviAnnDataBundle {
  let n = if target.x.length() < source.x.length() {
    target.x.length()
  } else {
    source.x.length()
  }
  let batch = Array(capacity=n)
  let labels = Array(capacity=n)
  for i in 0..<n {
    if i < source.batch.length() {
      batch.push(source.batch[i])
    } else {
      batch.push("batch_0")
    }
    if i < source.labels.length() {
      labels.push(source.labels[i])
    } else {
      labels.push("unknown")
    }
  }
  ScviAnnDataBundle::new(
    target.x,
    target.obs_names,
    target.var_names,
    batch,
    labels,
    target.protein,
  )
}

// ===========================================================================
// Synthetic data
// ===========================================================================

///|
/// Generate an `synthetic_iid`-style count matrix with batch-specific scaling
/// factors and repeating cell-type labels.
pub fn scvi_data_synthetic_iid(
  n_cells : Int32,
  n_genes : Int32,
  n_batches : Int32,
  seed : Int32,
) -> ScviAnnDataBundle {
  let x = Array(capacity=n_cells)
  let obs_names = Array(capacity=n_cells)
  let batch = Array(capacity=n_cells)
  let labels = Array(capacity=n_cells)
  let var_names = Array(capacity=n_genes)
  for g in 0..<n_genes {
    var_names.push("gene_" + g.to_string())
  }
  let n_b = if n_batches < 1 { 1 } else { n_batches }
  for i in 0..<n_cells {
    let b = i % n_b
    let batch_scale = 0.6 + 0.4 * (b + 1).to_double()
    let row = Array(capacity=n_genes)
    for g in 0..<n_genes {
      let gene_scale = 0.5 + 2.5 * scvi_dist_uniform(seed + g * 31)
      let rate = batch_scale * gene_scale
      row.push(scvi_dist_poisson_sample(rate, seed + i * 131 + g * 7))
    }
    x.push(row)
    obs_names.push("cell_" + i.to_string())
    if b == 0 {
      batch.push("batch_0")
    } else if b == 1 {
      batch.push("batch_1")
    } else if b == 2 {
      batch.push("batch_2")
    } else {
      batch.push("batch_" + b.to_string())
    }
    if i % 3 == 0 {
      labels.push("type_A")
    } else if i % 3 == 1 {
      labels.push("type_B")
    } else {
      labels.push("type_C")
    }
  }
  { x, obs_names, var_names, batch, labels, protein: Array(capacity=0), }
}

// ===========================================================================
// Multiome / multi-modal input
// ===========================================================================

///|
/// Merge RNA and ATAC count matrices column-wise (scvi.data.read_10x_multiome
/// keeps modality-specific feature names).
pub fn scvi_data_read_10x_multiome(
  rna_x : Array[Array[Double]],
  rna_names : Array[String],
  atac_x : Array[Array[Double]],
  atac_names : Array[String],
) -> ScviAnnDataBundle {
  let n = if rna_x.length() < atac_x.length() {
    rna_x.length()
  } else {
    atac_x.length()
  }
  let x = Array(capacity=n)
  let obs_names = Array(capacity=n)
  for i in 0..<n {
    let row = Array(capacity=rna_names.length() + atac_names.length())
    for g in 0..<rna_names.length() {
      if g < rna_x[i].length() {
        row.push(rna_x[i][g])
      } else {
        row.push(0.0)
      }
    }
    for g in 0..<atac_names.length() {
      if g < atac_x[i].length() {
        row.push(atac_x[i][g])
      } else {
        row.push(0.0)
      }
    }
    x.push(row)
    obs_names.push("cell_" + i.to_string())
  }
  let var_names = Array(capacity=rna_names.length() + atac_names.length())
  for g in 0..<rna_names.length() {
    var_names.push(rna_names[g])
  }
  for g in 0..<atac_names.length() {
    var_names.push(atac_names[g])
  }
  {
    x,
    obs_names,
    var_names,
    batch: Array(capacity=0),
    labels: Array(capacity=0),
    protein: Array(capacity=0),
  }
}

///|
/// Stack a protein (CITE-seq) matrix onto a bundle.
pub fn scvi_data_attach_protein(
  bundle : ScviAnnDataBundle,
  protein : Array[Array[Double]],
) -> ScviAnnDataBundle {
  ScviAnnDataBundle::new(
    bundle.x,
    bundle.obs_names,
    bundle.var_names,
    bundle.batch,
    bundle.labels,
    protein,
  )
}

// ================================================================
// read_10x_atac (official scvi.data.read_10x_atac)
// ================================================================

///|
/// MoonBit mapping of the official `scvi.data.read_10x_atac(base_path)`
/// (src/scvi/data/_read.py L9-L38): read a 10x Genomics scATAC-seq output
/// directory and return an AnnData whose X is the peaks × barcodes count
/// matrix, var_names are the peaks, and obs_names are the barcodes.
///
/// MoonBit teaching-level mapping: there is no filesystem IO, so the three
/// files of the 10x output directory are passed as in-memory strings —
/// `mtx` is the Matrix Market text (peaks × barcodes counts, plain text),
/// `barcodes` is the barcodes.tsv text (one barcode per line), and `peaks`
/// is the peaks.bed text (at least chrom/start/end columns; var_names
/// become "chrom:start-end" peak identifiers).  The Matrix Market parsing
/// is delegated to the shared `scanpy_parse_mtx`.  Returns None when the
/// three inputs have inconsistent shapes (barcode count in the mtx vs
/// barcodes lines, or peak count in the mtx vs bed lines) — the official
/// reader lets the underlying scanpy call surface these as exceptions.
///
/// Unlike `peakvi_read_10x_atac` (which binarizes accessibility for the
/// PEAKVI model), this preserves the raw fragment counts.
pub fn scvi_data_read_10x_atac(
  mtx : String,
  barcodes : String,
  peaks : String,
) -> AnnData? {
  let (counts, n_peaks, n_cells) = scanpy_parse_mtx(mtx)
  // barcodes.tsv：每行一个 barcode（去空行）
  let obs_names : Array[String] = []
  for line in barcodes.split("\n").to_array() {
    let t = line.trim()
    if t.length() > 0 {
      obs_names.push(t.to_owned())
    }
  }
  // peaks.bed：var_names = "chrom:start-end"（前 3 列）
  let var_names : Array[String] = []
  for line in peaks.split("\n").to_array() {
    let t = line.trim()
    if t.length() > 0 {
      let cols = t.split("\t").to_array()
      let first = if cols.length() > 0 { cols[0].to_owned() } else { "" }
      let second = if cols.length() > 1 { cols[1].to_owned() } else { "" }
      let third = if cols.length() > 2 { cols[2].to_owned() } else { "" }
      var_names.push(first + ":" + second + "-" + third)
    }
  }
  if obs_names.length() != n_cells || var_names.length() != n_peaks {
    return None
  }
  Some(AnnData::new(counts, obs_names, var_names))
}

// ================================================================
// reads_to_fragments (official scvi.data.reads_to_fragments)
// ================================================================

///|
/// MoonBit mapping of the official `scvi.data.reads_to_fragments`
/// (src/scvi/data/_preprocessing.py L489-515): convert scATAC-seq read
/// counts to approximate fragment counts.
///
/// Official semantics: each fragment produces two reads (paired-end), so
/// the approximate fragment count is `ceil(reads / 2)` element-wise.  The
/// reads come from `.layers[read_layer]` when given, otherwise from `.X`
/// (densified through `x_matrix` when the X is stored as a sparse array);
/// the result is stored in `.layers[fragment_layer]` (default
/// 'fragments').
///
/// MoonBit teaching-level mapping: a new AnnData is returned with the
/// added layer (the official mutates `adata.layers` in place; MoonBit
/// struct fields are not mutable here).  Returns None when `read_layer`
/// is given but not present in `.layers` (the official surfaces a
/// KeyError).
pub fn scvi_data_reads_to_fragments(
  adata : AnnData,
  read_layer~ : String = "",
  fragment_layer~ : String = "fragments",
) -> AnnData? {
  let reads : Array[Array[Double]] = if read_layer == "" {
    adata.x_matrix()
  } else {
    match adata.layers.get(read_layer) {
      Some(m) => m
      None => return None
    }
  }
  // fragments = ceil(reads / 2) element-wise (official np.ceil(reads / 2))
  let fragments : Array[Array[Double]] = []
  for row in reads {
    let out_row = Array(capacity=row.length())
    for v in row {
      out_row.push((v / 2.0).ceil())
    }
    fragments.push(out_row)
  }
  // Copy the existing layers, then add the fragment layer.
  let new_layers : Map[String, Array[Array[Double]]] = Map([])
  for kv in adata.layers {
    new_layers[kv.0] = kv.1
  }
  new_layers[fragment_layer] = fragments
  Some(AnnData::{
    x: adata.x,
    x_sparse: adata.x_sparse,
    obs: adata.obs,
    variables: adata.variables,
    layers: new_layers,
    obsm: adata.obsm,
    varm: adata.varm,
    obsp: adata.obsp,
    varp: adata.varp,
    obs_names: adata.obs_names,
    var_names: adata.var_names,
    uns: adata.uns,
    raw: adata.raw,
  })
}

// ================================================================
// organize_cite_seq_10x (official scvi.data.organize_cite_seq_10x)
// ================================================================

///|
/// MoonBit mapping of the official `scvi.data.organize_cite_seq_10x`
/// (src/scvi/data/_preprocessing.py): organize an AnnData loaded from 10x
/// (X mixing RNA and protein features) for scvi models — the Antibody
/// Capture columns are moved into `.obsm[protein_obsm_key]` and the
/// AnnData is subset to the remaining (Gene Expression) features.
///
/// Official semantics (line-by-line): `pro_array` is the X subset at the
/// "Antibody Capture" columns (copied and densified), `pro_names` their
/// var_names; the AnnData is subset in place to the non-protein features
/// (`_inplace_subset_var`, which in anndata also trims layers/varm/varp
/// along the var axis); and `.obsm["protein_expression"]` holds the
/// protein matrix (obs × proteins).
///
/// MoonBit teaching-level mapping: a new AnnData is returned (the official
/// mutates in place unless copy=True); the var-axis structures
/// (layers/varm/varp) are trimmed to match anndata subset semantics; a
/// sparse X is densified first (teaching-level; the official keeps the
/// sparse backing, so the returned AnnData always has a dense X); returns
/// None when the `feature_types_key` column is missing from `.var`, when
/// its length mismatches var_names, or when no protein columns exist (the
/// official would yield an unchanged subset with an empty obsm frame).
pub fn scvi_data_organize_cite_seq_10x(
  adata : AnnData,
  feature_types_key~ : String = "feature_types",
  protein_obsm_key~ : String = "protein_expression",
) -> AnnData? {
  // Official adata.var[feature_types] column.
  let feature_types = match adata.variables.get(feature_types_key) {
    Some(col) => col
    None => return None
  }
  if feature_types.length() != adata.var_names.length() {
    return None
  }
  // Split Antibody Capture / remaining column indices.
  let pro_cols : Array[Int32] = []
  let gene_cols : Array[Int32] = []
  for j in 0..<feature_types.length() {
    if feature_types[j] == "Antibody Capture" {
      pro_cols.push(j)
    } else {
      gene_cols.push(j)
    }
  }
  if pro_cols.length() == 0 {
    return None
  }
  // Densify X (official .X.copy().toarray(); sparse input goes dense here).
  let x = adata.x_matrix()
  // Protein column subset (official pro_array).
  let pro_array : Array[Array[Double]] = []
  for row in x {
    let pro_row = Array(capacity=pro_cols.length())
    for j in pro_cols {
      pro_row.push(row[j])
    }
    pro_array.push(pro_row)
  }
  // var_names trimmed to the gene subset (official _inplace_subset_var).
  let new_var_names : Array[String] = []
  for j in gene_cols {
    new_var_names.push(adata.var_names[j])
  }
  // X trimmed to the gene columns.
  let new_x : Array[Array[Double]] = []
  for row in x {
    let gene_row = Array(capacity=gene_cols.length())
    for j in gene_cols {
      gene_row.push(row[j])
    }
    new_x.push(gene_row)
  }
  // layers trimmed along the var axis (anndata subset semantics).
  let new_layers : Map[String, Array[Array[Double]]] = Map([])
  for kv in adata.layers {
    let trimmed : Array[Array[Double]] = []
    for row in kv.1 {
      let row2 = Array(capacity=gene_cols.length())
      for j in gene_cols {
        row2.push(row[j])
      }
      trimmed.push(row2)
    }
    new_layers[kv.0] = trimmed
  }
  // varm trimmed along the var axis.
  let new_varm : Map[String, Array[Array[Double]]] = Map([])
  for kv in adata.varm {
    let trimmed : Array[Array[Double]] = []
    for row in kv.1 {
      let row2 = Array(capacity=gene_cols.length())
      for j in gene_cols {
        row2.push(row[j])
      }
      trimmed.push(row2)
    }
    new_varm[kv.0] = trimmed
  }
  // varp trimmed along both var axes (var × var square matrices).
  let new_varp : Map[String, Array[Array[Double]]] = Map([])
  for kv in adata.varp {
    let trimmed : Array[Array[Double]] = []
    for i in gene_cols {
      let row2 = Array(capacity=gene_cols.length())
      let row = kv.1[i]
      for j in gene_cols {
        row2.push(row[j])
      }
      trimmed.push(row2)
    }
    new_varp[kv.0] = trimmed
  }
  // obsm: keep existing entries, add the protein matrix.
  let new_obsm : Map[String, Array[Array[Double]]] = Map([])
  for kv in adata.obsm {
    new_obsm[kv.0] = kv.1
  }
  new_obsm[protein_obsm_key] = pro_array
  Some(AnnData::{
    x: new_x,
    x_sparse: None,
    obs: adata.obs,
    variables: adata.variables,
    layers: new_layers,
    obsm: new_obsm,
    varm: new_varm,
    obsp: adata.obsp,
    varp: new_varp,
    obs_names: adata.obs_names,
    var_names: new_var_names,
    uns: adata.uns,
    raw: adata.raw,
  })
}
