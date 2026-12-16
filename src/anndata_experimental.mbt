/// anndata_experimental.mbt — Experimental API namespace
/// Item 22: experimental API (AnnCollection, concat_on_disk, read_dispatched, IOSpec)

///|
/// AnnCollection: lazy virtual concatenation of multiple AnnData objects.
/// Does not copy data; indexes across source objects.
pub struct AnnCollection {
  sources : Array[AnnData]
  offsets : Array[Int32] // cumulative obs counts
  total_obs : Int32
  total_vars : Int32
  label : String
}

///|
/// Create an AnnCollection from multiple AnnData objects.
pub fn AnnCollection::from(
  sources : Array[AnnData],
  label~ : String = "batch",
) -> AnnCollection {
  let offsets : Array[Int32] = Array(capacity=sources.length() + 1)
  let mut total = 0
  offsets.push(0)
  for s in sources {
    total = total + s.n_obs()
    offsets.push(total)
  }
  let total_vars = if sources.length() > 0 { sources[0].n_vars() } else { 0 }
  AnnCollection::{ sources, offsets, total_obs: total, total_vars, label, }
}

///|
/// Get total number of observations.
pub fn AnnCollection::n_obs(self : AnnCollection) -> Int32 {
  self.total_obs
}

///|
/// Get total number of variables.
pub fn AnnCollection::n_vars(self : AnnCollection) -> Int32 {
  self.total_vars
}

///|
/// Get a single observation by global index.
pub fn AnnCollection::get_obs(
  self : AnnCollection,
  global_idx : Int32,
) -> Array[Double]? {
  if global_idx < 0 || global_idx >= self.total_obs {
    return None
  }
  // Find which source contains this index
  for s = 0; s < self.sources.length(); s = s + 1 {
    if global_idx < self.offsets[s + 1] {
      let local_idx = global_idx - self.offsets[s]
      let x = self.sources[s].x_matrix()
      if local_idx < x.length() {
        return Some(x[local_idx])
      }
    }
  }
  None
}

///|
/// Get a specific cell value by global obs index and var index.
pub fn AnnCollection::get_x(
  self : AnnCollection,
  global_idx : Int32,
  var_idx : Int32,
) -> Double? {
  if global_idx < 0 || global_idx >= self.total_obs {
    return None
  }
  for s = 0; s < self.sources.length(); s = s + 1 {
    if global_idx < self.offsets[s + 1] {
      let local_idx = global_idx - self.offsets[s]
      return Some(self.sources[s].get_x(local_idx, var_idx))
    }
  }
  None
}

///|
/// Get batch label for a global index.
pub fn AnnCollection::get_batch(
  self : AnnCollection,
  global_idx : Int32,
) -> String {
  for s = 0; s < self.sources.length(); s = s + 1 {
    if global_idx < self.offsets[s + 1] {
      return self.label + "_" + s.to_string()
    }
  }
  self.label + "_unknown"
}

///|
/// Materialize the AnnCollection into a single AnnData.
pub fn AnnCollection::to_adata(self : AnnCollection) -> AnnData {
  let x : Array[Array[Double]] = Array(capacity=self.total_obs)
  let obs_names : Array[String] = Array(capacity=self.total_obs)
  let var_names : Array[String] = if self.sources.length() > 0 {
    self.sources[0].var_names
  } else {
    Array(capacity=0)
  }
  for s in self.sources {
    let sx = s.x_matrix()
    for i = 0; i < sx.length(); i = i + 1 {
      x.push(sx[i])
      obs_names.push(s.obs_names[i])
    }
  }
  AnnData::new(x, obs_names, var_names)
}

///|
/// concat_on_disk: memory-efficient concatenation (proxy: concat in memory).
pub fn anndata_concat_on_disk(
  adatas : Array[AnnData],
  join~ : String = "inner",
  label~ : String? = None,
  keys~ : Array[String] = Array(capacity=0),
) -> AnnData {
  // Simplified: just concatenate along obs axis
  let n_vars = if adatas.length() > 0 { adatas[0].n_vars() } else { 0 }
  let x : Array[Array[Double]] = Array(capacity=0)
  let obs_names : Array[String] = Array(capacity=0)
  let var_names : Array[String] = if adatas.length() > 0 {
    adatas[0].var_names
  } else {
    Array(capacity=0)
  }
  for i = 0; i < adatas.length(); i = i + 1 {
    let a = adatas[i]
    let ax = a.x_matrix()
    let prefix = if i < keys.length() {
      keys[i] + "_"
    } else if label is Some(l) {
      l + "_" + i.to_string() + "_"
    } else {
      ""
    }
    for j = 0; j < ax.length(); j = j + 1 {
      x.push(ax[j])
      obs_names.push(prefix + a.obs_names[j])
    }
  }
  ignore(n_vars)
  ignore(join)
  AnnData::new(x, obs_names, var_names)
}

///|
/// read_dispatched: read with a user callback for each element.
pub fn anndata_read_dispatched(
  adata : AnnData,
  callback_id : Int32,
) -> Array[String] {
  let result : Array[String] = Array(capacity=0)
  // Report what was "dispatched"
  result.push("X:" + callback_id.to_string())
  let obs_keys = adata.obs.keys().collect()
  for k in obs_keys {
    result.push("obs/" + k + ":" + callback_id.to_string())
  }
  let var_keys = adata.variables.keys().collect()
  for k in var_keys {
    result.push("var/" + k + ":" + callback_id.to_string())
  }
  result
}

///|
/// write_dispatched: write with a user callback for each element.
pub fn anndata_write_dispatched(
  adata : AnnData,
  callback_id : Int32,
) -> Array[String] {
  anndata_read_dispatched(adata, callback_id)
}

///|
pub fn anndata_experimental_dummy() -> Unit {
  ignore(AnnCollection::{
    sources: Array(capacity=0),
    offsets: Array(capacity=0),
    total_obs: 0,
    total_vars: 0,
    label: "",
  })
}

// ============================================================================
// AnnCollectionView — AnnCollection 的轻量 view 包装层
// ============================================================================

///|
/// AnnCollection 的轻量 view：持有 AnnCollection + 可选 obs/var 索引过滤器。
/// 不复制数据，仅通过索引映射访问底层 AnnCollection。
pub struct AnnCollectionView {
  coll : AnnCollection
  obs_idx : Array[Int32] // 若非空 → 只暴露这些 obs；空 → 全部
  var_idx : Array[Int32] // 若非空 → 只暴露这些 var；空 → 全部
}

///|
/// 从 AnnCollection 创建完整 view（无过滤）。
pub fn AnnCollectionView::from(coll : AnnCollection) -> AnnCollectionView {
  AnnCollectionView::{
    coll,
    obs_idx: Array(capacity=0),
    var_idx: Array(capacity=0),
  }
}

///|
/// 创建 view 并指定 obs 过滤索引。
pub fn AnnCollectionView::with_obs(
  coll : AnnCollection,
  obs_idx : Array[Int32],
) -> AnnCollectionView {
  AnnCollectionView::{ coll, obs_idx, var_idx: Array(capacity=0), }
}

///|
/// 创建 view 并指定 var 过滤索引。
pub fn AnnCollectionView::with_vars(
  coll : AnnCollection,
  var_idx : Array[Int32],
) -> AnnCollectionView {
  AnnCollectionView::{ coll, obs_idx: Array(capacity=0), var_idx, }
}

///|
/// 创建 view 并同时指定 obs + var 过滤索引。
pub fn AnnCollectionView::with_both(
  coll : AnnCollection,
  obs_idx : Array[Int32],
  var_idx : Array[Int32],
) -> AnnCollectionView {
  AnnCollectionView::{ coll, obs_idx, var_idx, }
}

///|
/// view 中的 obs 数量。
pub fn AnnCollectionView::n_obs(self : AnnCollectionView) -> Int32 {
  if self.obs_idx.length() > 0 {
    self.obs_idx.length()
  } else {
    self.coll.n_obs()
  }
}

///|
/// view 中的 var 数量。
pub fn AnnCollectionView::n_vars(self : AnnCollectionView) -> Int32 {
  if self.var_idx.length() > 0 {
    self.var_idx.length()
  } else {
    self.coll.n_vars()
  }
}

///|
/// 取 view 中第 `i` 个 obs 的完整表达向量。
pub fn AnnCollectionView::get_obs(
  self : AnnCollectionView,
  i : Int32,
) -> Array[Double]? {
  // 映射 i → global obs idx
  let global_i = if self.obs_idx.length() > 0 {
    if i >= 0 && i < self.obs_idx.length() {
      self.obs_idx[i]
    } else {
      return None
    }
  } else {
    i
  }
  let full_row = match self.coll.get_obs(global_i) {
    None => return None
    Some(r) => r
  }
  // 再按 var_idx 过滤
  if self.var_idx.length() == 0 {
    return Some(full_row)
  }
  let out : Array[Double] = Array(capacity=self.var_idx.length())
  for j = 0; j < self.var_idx.length(); j = j + 1 {
    let vj = self.var_idx[j]
    if vj >= 0 && vj < full_row.length() {
      out.push(full_row[vj])
    } else {
      out.push(0.0)
    }
  }
  Some(out)
}

///|
/// 取 view 中第 i 个 obs、第 j 个 var 的值。
pub fn AnnCollectionView::get_x(
  self : AnnCollectionView,
  i : Int32,
  j : Int32,
) -> Double? {
  // obs 映射 + 边界
  let global_i = if self.obs_idx.length() > 0 {
    if i >= 0 && i < self.obs_idx.length() {
      self.obs_idx[i]
    } else {
      return None
    }
  } else {
    if i < 0 || i >= self.coll.n_obs() {
      return None
    }
    i
  }
  // var 映射 + 边界
  let global_j = if self.var_idx.length() > 0 {
    if j >= 0 && j < self.var_idx.length() {
      self.var_idx[j]
    } else {
      return None
    }
  } else {
    if j < 0 || j >= self.coll.n_vars() {
      return None
    }
    j
  }
  self.coll.get_x(global_i, global_j)
}

///|
/// Materialize view → AnnData（带过滤后的 obs/var_names）。
pub fn AnnCollectionView::to_adata(self : AnnCollectionView) -> AnnData {
  let n_o = self.n_obs()
  let n_v = self.n_vars()
  let x : Array[Array[Double]] = Array(capacity=n_o)
  let obs_names : Array[String] = Array(capacity=n_o)
  // 取原 var_names（需要先拿到 full 源数据）
  // 先从 coll.to_adata 取一次完整的，方便拿 var_names + obs_names
  let full = self.coll.to_adata()
  let full_var = full.var_names
  let full_obs = full.obs_names
  // 构造过滤后的 var_names
  let var_names : Array[String] = Array(capacity=n_v)
  if self.var_idx.length() > 0 {
    for j in self.var_idx {
      if j >= 0 && j < full_var.length() {
        var_names.push(full_var[j])
      } else {
        var_names.push("var_" + j.to_string())
      }
    }
  } else {
    for v in full_var {
      var_names.push(v)
    }
  }
  // 构造过滤后的 x + obs_names
  for i = 0; i < n_o; i = i + 1 {
    let global_i = if self.obs_idx.length() > 0 { self.obs_idx[i] } else { i }
    // obs name
    if global_i >= 0 && global_i < full_obs.length() {
      obs_names.push(full_obs[global_i])
    } else {
      obs_names.push("obs_" + global_i.to_string())
    }
    // 表达向量
    match self.get_obs(i) {
      Some(row) => x.push(row)
      // obs_idx 含越界值时零填充整行，保持矩阵矩形（行长 = n_v）
      None => x.push(Array::make(n_v, 0.0))
    }
  }
  AnnData::new(x, obs_names, var_names)
}

// ================================================================
// register_anndata_namespace (official anndata.experimental)
// via scverse_misc.make_register_namespace_decorator(AnnData, "adata")
// ================================================================

///|
/// A registered AnnData extension namespace — the MoonBit mapping of the
/// official `AccessorNameSpace` descriptor machinery (scverse_misc
/// `_extensions.py`): the namespace class instance is cached on the AnnData
/// instance under `name` on first `adata.<name>` attribute access.
pub struct AnnNamespace {
  /// The attribute name under which the namespace is registered.
  name : String
  /// Method names exposed by the namespace class (MoonBit has no runtime
  /// class registry, so the official namespace class is represented by the
  /// list of its public method names).
  methods : Array[String]
  /// Number of times this name had been re-registered over an existing
  /// custom namespace when this entry was produced (the official machinery
  /// emits a UserWarning on each override instead).
  overrides : Int32
}

///|
/// Reserved namespace names — the MoonBit mapping of the official
/// `reserved_namespaces = set(dir(AnnData))` snapshot: names already present
/// on the AnnData surface cannot be overridden by a custom namespace.
pub fn anndata_reserved_namespace_names() -> Array[String] {
  [
    "X", "obs", "var", "obsm", "varm", "obsp", "varp", "layers", "uns", "obs_names",
    "var_names", "shape", "n_obs", "n_vars", "T", "write", "to_df", "subset", "copy",
    "raw", "filename", "file", "is_view", "keys", "obs_column", "var_column", "x_matrix",
  ]
}

///|
/// Global registry of AnnData extension namespaces (the official machinery
/// stores namespaces as class attributes on AnnData itself; MoonBit maps
/// this class-level state to a package-level registry).
let ann_namespace_registry : Map[String, AnnNamespace] = Map([])

///|
/// Register an extension namespace under `name` — MoonBit mapping of the
/// official decorator `@register_anndata_namespace(name)` applied to a
/// namespace class.  MoonBit has no runtime class registry or decorators,
/// so the namespace class is represented by its public `methods` list.
///
/// Behavior alignment with the official machinery:
/// - reserved names (already on the AnnData surface) return `None` — the
///   official raises `AttributeError("cannot override reserved attribute")`
/// - re-registering over an existing custom namespace succeeds with an
///   incremented `overrides` count — the official emits a UserWarning
/// - the official also validates the namespace class `__init__` signature
///   (second parameter named `adata`, annotated AnnData, five error paths);
///   MoonBit has no signature inspection, so this check is not modeled
pub fn anndata_register_namespace(
  name : String,
  methods~ : Array[String] = [],
) -> AnnNamespace? {
  for reserved in anndata_reserved_namespace_names() {
    if reserved == name {
      return None
    }
  }
  let overrides = match ann_namespace_registry.get(name) {
    Some(existing) => existing.overrides + 1
    None => 0
  }
  let copied : Array[String] = []
  for m in methods {
    copied.push(m)
  }
  let ns = AnnNamespace::{ name, methods: copied, overrides, }
  ann_namespace_registry[name] = ns
  Some(ns)
}

///|
/// Look up a registered namespace by name — the MoonBit mapping of the
/// `adata.<name>` attribute access that returns the namespace instance
/// (cached on the instance after first access by the official descriptor).
pub fn anndata_namespace(name : String) -> AnnNamespace? {
  ann_namespace_registry.get(name)
}

// ================================================================
// sparse_dataset (official anndata.experimental.sparse_dataset)
// ================================================================

///|
/// Discriminated backed sparse dataset — the MoonBit mapping of the official
/// `sparse_dataset(group) -> CSRDataset | CSCDataset` return union.
pub(all) enum AnnBackedSparse {
  BackedCSR(AnnDataCSR)
  BackedCSC(AnnDataCSC)
}

///|
/// Matrix shape (n_rows, n_cols) of the backed dataset.
pub fn AnnBackedSparse::dims(self : AnnBackedSparse) -> (Int32, Int32) {
  match self {
    BackedCSR(m) => (m.n_rows, m.n_cols)
    BackedCSC(m) => (m.n_rows, m.n_cols)
  }
}

///|
/// Format string: "csr" or "csc" (the official `_get_group_format` result
/// after removing the "_matrix" suffix).
pub fn AnnBackedSparse::format(self : AnnBackedSparse) -> String {
  match self {
    BackedCSR(_) => "csr"
    BackedCSC(_) => "csc"
  }
}

///|
/// Number of stored elements (nnz).
pub fn AnnBackedSparse::nnz(self : AnnBackedSparse) -> Int32 {
  match self {
    BackedCSR(m) => m.data.length()
    BackedCSC(m) => m.data.length()
  }
}

///|
/// `get_compressed_vector(idx)` — the data/indices buffers for major-axis
/// row/column `idx` (official `BaseCompressedSparseDataset
/// .get_compressed_vector`); the major axis is rows for CSR, columns for
/// CSC.  Returns None when `idx` is out of bounds.
pub fn AnnBackedSparse::get_compressed_vector(
  self : AnnBackedSparse,
  idx : Int32,
) -> (Array[Double], Array[Int32])? {
  let (data, indices, indptr, major_size) = match self {
    BackedCSR(m) => (m.data, m.indices, m.indptr, m.n_rows)
    BackedCSC(m) => (m.data, m.indices, m.indptr, m.n_cols)
  }
  if idx < 0 || idx >= major_size {
    return None
  }
  let start = indptr[idx]
  let stop = indptr[idx + 1]
  if start < 0 || start > stop || stop > data.length() {
    return None
  }
  let slice_data : Array[Double] = []
  let slice_indices : Array[Int32] = []
  for k = start; k < stop; k = k + 1 {
    slice_data.push(data[k])
    slice_indices.push(indices[k])
  }
  Some((slice_data, slice_indices))
}

///|
/// `get_element(i, j)` — scalar element access (the official `__getitem__`
/// scalar path); returns None when the element is not stored or out of
/// bounds.  The major axis is rows for CSR and columns for CSC.
pub fn AnnBackedSparse::get_element(
  self : AnnBackedSparse,
  i : Int32,
  j : Int32,
) -> Double? {
  let (n_rows, n_cols) = self.dims()
  if i < 0 || i >= n_rows || j < 0 || j >= n_cols {
    return None
  }
  let is_csr = self.format() == "csr"
  let (data, indices, indptr) = match self {
    BackedCSR(m) => (m.data, m.indices, m.indptr)
    BackedCSC(m) => (m.data, m.indices, m.indptr)
  }
  let major = if is_csr { i } else { j }
  let minor = if is_csr { j } else { i }
  if major < 0 || major + 1 >= indptr.length() {
    return None
  }
  let start = indptr[major]
  let stop = indptr[major + 1]
  for k = start; k < stop; k = k + 1 {
    if indices[k] == minor {
      return Some(data[k])
    }
  }
  None
}

///|
/// `append(other)` — append another same-format matrix (official
/// `BaseCompressedSparseDataset.append`): CSR appends rows (same n_cols
/// required), CSC appends columns (same n_rows required); the other
/// matrix's indptr tail is shifted by the current nnz offset.  Returns the
/// new dataset, or None when formats/shapes mismatch — the official raises
/// ValueError/NotImplementedError for these cases.
pub fn AnnBackedSparse::append(
  self : AnnBackedSparse,
  other : AnnBackedSparse,
) -> AnnBackedSparse? {
  if self.format() != other.format() {
    return None
  }
  let offset = match self {
    BackedCSR(m) => m.indptr[m.indptr.length() - 1]
    BackedCSC(m) => m.indptr[m.indptr.length() - 1]
  }
  let (tail_data, tail_indices, tail_indptr) = match other {
    BackedCSR(m) => (m.data, m.indices, m.indptr)
    BackedCSC(m) => (m.data, m.indices, m.indptr)
  }
  if tail_indptr.length() == 0 {
    return None
  }
  // Copy self's buffers, then append the other matrix's buffers with the
  // shifted indptr tail (official: indptr[orig:] = other.indptr[1:] + offset).
  let data : Array[Double] = []
  let indices : Array[Int32] = []
  let indptr : Array[Int32] = []
  match self {
    BackedCSR(m) => {
      for v in m.data {
        data.push(v)
      }
      for v in m.indices {
        indices.push(v)
      }
      for v in m.indptr {
        indptr.push(v)
      }
    }
    BackedCSC(m) => {
      for v in m.data {
        data.push(v)
      }
      for v in m.indices {
        indices.push(v)
      }
      for v in m.indptr {
        indptr.push(v)
      }
    }
  }
  for v in tail_data {
    data.push(v)
  }
  for v in tail_indices {
    indices.push(v)
  }
  for k = 1; k < tail_indptr.length(); k = k + 1 {
    indptr.push(tail_indptr[k] + offset)
  }
  match (self, other) {
    (BackedCSR(a), BackedCSR(b)) => {
      if a.n_cols != b.n_cols {
        return None
      }
      Some(
        BackedCSR({
          data,
          indices,
          indptr,
          n_rows: a.n_rows + b.n_rows,
          n_cols: a.n_cols,
        }),
      )
    }
    (BackedCSC(a), BackedCSC(b)) => {
      if a.n_rows != b.n_rows {
        return None
      }
      Some(
        BackedCSC({
          data,
          indices,
          indptr,
          n_rows: a.n_rows,
          n_cols: a.n_cols + b.n_cols,
        }),
      )
    }
    _ => None
  }
}

///|
/// Dense conversion — the teaching-level mapping of the official
/// `to_memory()` (which returns an in-memory scipy CSR/CSC matrix; MoonBit
/// materializes the full dense matrix).
pub fn AnnBackedSparse::to_dense(
  self : AnnBackedSparse,
) -> Array[Array[Double]] {
  match self {
    BackedCSR(m) => anndata_csr_to_dense(m)
    BackedCSC(m) => {
      // Column-major fill; nested arrays cannot use Array::make (shared row
      // references), so rows are pushed individually.
      let out : Array[Array[Double]] = []
      for r = 0; r < m.n_rows; r = r + 1 {
        out.push(Array::make(m.n_cols, 0.0))
      }
      for c = 0; c < m.n_cols; c = c + 1 {
        for k = m.indptr[c]; k < m.indptr[c + 1]; k = k + 1 {
          out[m.indices[k]][c] = m.data[k]
        }
      }
      out
    }
  }
}

///|
/// Official `__repr__` teaching mapping: `CSRDataset: backend hdf5, shape
/// (700, 765), data_dtype float32`.  MoonBit datasets live in memory, so
/// the backend is honestly reported as "memory" and nnz stands in for the
/// dtype field.
pub fn AnnBackedSparse::repr(self : AnnBackedSparse) -> String {
  let (n_rows, n_cols) = self.dims()
  let kind = if self.format() == "csr" { "CSRDataset" } else { "CSCDataset" }
  kind +
  ": backend memory, shape (" +
  n_rows.to_string() +
  ", " +
  n_cols.to_string() +
  "), nnz " +
  self.nnz().to_string()
}

///|
/// Read an encoding-type string the way the official `_get_group_format`
/// does: only "csr_matrix"/"csc_matrix" are recognized (the official removes
/// the "_matrix" suffix); anything else is unknown.
fn ann_backed_encoding(fmt : String) -> String? {
  if fmt == "csr_matrix" {
    Some("csr")
  } else if fmt == "csc_matrix" {
    Some("csc")
  } else {
    None
  }
}

///|
/// Extract a JSON numeric array as Int32 values (indices/indptr/shape).
fn ann_backed_ints(value : JsonValue) -> Array[Int32]? {
  match value {
    JsonArr(items) => {
      let out : Array[Int32] = []
      for item in items {
        match item {
          JsonNum(v) => out.push(v.to_int())
          _ => return None
        }
      }
      Some(out)
    }
    _ => None
  }
}

///|
/// Extract a JSON numeric array as Double values (data).
fn ann_backed_doubles(value : JsonValue) -> Array[Double]? {
  match value {
    JsonArr(items) => {
      let out : Array[Double] = []
      for item in items {
        match item {
          JsonNum(v) => out.push(v)
          _ => return None
        }
      }
      Some(out)
    }
    _ => None
  }
}

///|
/// Build a backed sparse dataset from a spec element — MoonBit mapping of
/// the official `anndata.experimental.sparse_dataset(group)`.
///
/// The official reads an HDF5/zarr group whose `encoding-type` attribute is
/// "csr_matrix" or "csc_matrix" and dispatches to `_CSRDataset`/
/// `_CSCDataset`; unknown formats raise `ValueError("Unknown encoding type")`,
/// which maps to `None` here.  The group buffers map onto the spec element
/// layout produced by `anndata_h5ad_encode`: an attrs object carrying
/// "encoding-type" plus a "value" object with shape/data/indices/indptr.
///
/// Structural checks performed here (the official defers some of these to
/// later reads): shape must be length 2, and `indptr` must have length
/// major + 1 (rows for CSR, columns for CSC).
pub fn anndata_sparse_dataset(elem : JsonValue) -> AnnBackedSparse? {
  let attrs = match elem {
    JsonObj(map) => map
    _ => return None
  }
  let encoding = match attrs.get("encoding-type") {
    Some(JsonStr(s)) =>
      match ann_backed_encoding(s) {
        Some(fmt) => fmt
        None => return None
      }
    _ => return None
  }
  let inner = match attrs.get("value") {
    Some(JsonObj(map)) => map
    _ => return None
  }
  let shape = match inner.get("shape") {
    Some(v) =>
      match ann_backed_ints(v) {
        Some(nums) =>
          if nums.length() == 2 {
            (nums[0], nums[1])
          } else {
            return None
          }
        None => return None
      }
    None => return None
  }
  let data = match inner.get("data") {
    Some(v) =>
      match ann_backed_doubles(v) {
        Some(d) => d
        None => return None
      }
    None => return None
  }
  let indices = match inner.get("indices") {
    Some(v) =>
      match ann_backed_ints(v) {
        Some(d) => d
        None => return None
      }
    None => return None
  }
  let indptr = match inner.get("indptr") {
    Some(v) =>
      match ann_backed_ints(v) {
        Some(d) => d
        None => return None
      }
    None => return None
  }
  let major = if encoding == "csr" { shape.0 } else { shape.1 }
  if indptr.length() != major + 1 {
    return None
  }
  if encoding == "csr" {
    Some(
      BackedCSR({ data, indices, indptr, n_rows: shape.0, n_cols: shape.1, }),
    )
  } else {
    Some(
      BackedCSC({ data, indices, indptr, n_rows: shape.0, n_cols: shape.1, }),
    )
  }
}
