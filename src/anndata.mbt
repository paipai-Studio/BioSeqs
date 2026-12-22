///|
/// AnnData container (scanpy/anndata) — the single-cell data object that
/// scanpy's preprocessing, tools and plotting layers operate on. Mirrors
/// anndata's field set: `x` (n_obs × n_vars), per-observation annotation `obs`,
/// per-variable annotation `var`, named alternative matrices `layers`, cell
/// embeddings `obsm` / `varm` and pairwise matrices `obsp` / `varp`, plus
/// `obs_names` / `var_names` and unstructured annotation `uns` (string-valued
/// simplification of anndata's arbitrary nested dict).

///|
pub struct AnnData {
  mut x : Array[Array[Double]]
  mut x_sparse : SparseArray? // sparse storage (when set, x is empty)
  obs : Map[String, Array[String]]
  variables : Map[String, Array[String]]
  layers : Map[String, Array[Array[Double]]]
  obsm : Map[String, Array[Array[Double]]]
  varm : Map[String, Array[Array[Double]]]
  obsp : Map[String, Array[Array[Double]]]
  varp : Map[String, Array[Array[Double]]]
  obs_names : Array[String]
  var_names : Array[String]
  uns : Map[String, JsonValue]
  mut raw : AnnDataRaw? // frozen pre-processing snapshot (adata.raw)
}

///|
/// Construct an AnnData from a dense `n_obs × n_vars` matrix `x` (rows are
/// observations/cells, columns are variables/genes) with the observation and
/// variable names. All metadata slots start empty.
pub fn AnnData::new(
  x : Array[Array[Double]],
  obs_names : Array[String],
  var_names : Array[String],
) -> AnnData {
  AnnData::{
    x,
    x_sparse: None,
    obs: Map([], capacity=4),
    variables: Map([], capacity=4),
    layers: Map([], capacity=4),
    obsm: Map([], capacity=4),
    varm: Map([], capacity=4),
    obsp: Map([], capacity=4),
    varp: Map([], capacity=4),
    obs_names,
    var_names,
    uns: Map([], capacity=4),
    raw: None,
  }
}

///|
pub fn AnnData::n_obs(self : AnnData) -> Int32 {
  match self.x_sparse {
    Some(s) => {
      let dims = s.dim()
      if dims.length() >= 1 {
        dims[0]
      } else {
        0
      }
    }
    None => self.x.length()
  }
}

///|
pub fn AnnData::n_vars(self : AnnData) -> Int32 {
  match self.x_sparse {
    Some(s) => {
      let dims = s.dim()
      if dims.length() >= 2 {
        dims[1]
      } else {
        0
      }
    }
    None => if self.x.length() == 0 { 0 } else { self.x[0].length() }
  }
}

///|
/// (n_obs, n_vars) shape, matching `AnnData.shape`.
pub fn AnnData::shape(self : AnnData) -> (Int32, Int32) {
  (self.n_obs(), self.n_vars())
}

///|
/// Set an observation (cell) annotation column. Returns `self` for chaining.
pub fn AnnData::set_obs(
  self : AnnData,
  key : String,
  values : Array[String],
) -> AnnData {
  self.obs[key] = values
  self
}

///|
/// Set a variable (gene) annotation column. Returns `self` for chaining.
pub fn AnnData::set_var(
  self : AnnData,
  key : String,
  values : Array[String],
) -> AnnData {
  self.variables[key] = values
  self
}

///|
/// Set a named alternative matrix layer (`n_obs × n_vars`). Returns `self`.
pub fn AnnData::set_layer(
  self : AnnData,
  name : String,
  mat : Array[Array[Double]],
) -> AnnData {
  self.layers[name] = mat
  self
}

///|
/// Set a cell-embedding matrix under `name` (`n_obs × d`). Returns `self`.
pub fn AnnData::set_obsm(
  self : AnnData,
  name : String,
  mat : Array[Array[Double]],
) -> AnnData {
  self.obsm[name] = mat
  self
}

///|
/// Set a cell × cell pairwise matrix under `name`. Returns `self`.
pub fn AnnData::set_obsp(
  self : AnnData,
  name : String,
  mat : Array[Array[Double]],
) -> AnnData {
  self.obsp[name] = mat
  self
}

///|
/// Set a gene-embedding matrix under `name` (`n_vars × d`). Returns `self`.
pub fn AnnData::set_varm(
  self : AnnData,
  name : String,
  mat : Array[Array[Double]],
) -> AnnData {
  self.varm[name] = mat
  self
}

///|
/// Set a gene × gene pairwise matrix under `name`. Returns `self`.
pub fn AnnData::set_varp(
  self : AnnData,
  name : String,
  mat : Array[Array[Double]],
) -> AnnData {
  self.varp[name] = mat
  self
}

///|
/// Set an unstructured annotation (`uns`) key-value pair. The value can be any
/// `JsonValue` (string, number, array, nested object, etc.), mirroring anndata's
/// arbitrary nested-dict `uns`. Returns `self`.
pub fn AnnData::set_uns(
  self : AnnData,
  key : String,
  value : JsonValue,
) -> AnnData {
  self.uns[key] = value
  self
}

///|
/// Obs (cell) annotation column, or `None` if absent.
pub fn AnnData::obs_column(self : AnnData, key : String) -> Array[String]? {
  match self.obs.get(key) {
    Some(v) => Some(v)
    None => None
  }
}

///|
/// Var (gene) annotation column, or `None` if absent.
pub fn AnnData::var_column(self : AnnData, key : String) -> Array[String]? {
  match self.variables.get(key) {
    Some(v) => Some(v)
    None => None
  }
}

///|
fn pick_strs(a : Array[String], idx : Array[Int32]) -> Array[String] {
  let out : Array[String] = Array(capacity=0)
  for i in idx {
    if i < a.length() {
      out.push(a[i])
    } else {
      out.push("")
    }
  }
  out
}

///|
fn pick_rows(
  mat : Array[Array[Double]],
  idx : Array[Int32],
) -> Array[Array[Double]] {
  let out : Array[Array[Double]] = Array(capacity=0)
  for i in idx {
    if i < mat.length() {
      out.push(mat[i].copy())
    } else {
      out.push(Array(capacity=0))
    }
  }
  out
}

///|
fn pick_rc(
  mat : Array[Array[Double]],
  r_idx : Array[Int32],
  c_idx : Array[Int32],
) -> Array[Array[Double]] {
  let out : Array[Array[Double]] = Array(capacity=0)
  for r in r_idx {
    let row : Array[Double] = Array(capacity=0)
    if r < mat.length() {
      for c in c_idx {
        if c < mat[r].length() {
          row.push(mat[r][c])
        } else {
          row.push(0.0)
        }
      }
    }
    out.push(row)
  }
  out
}

///|
fn pick_str_map_rows(
  m : Map[String, Array[String]],
  idx : Array[Int32],
) -> Map[String, Array[String]] {
  let keys = m.keys().collect()
  let out : Map[String, Array[String]] = Map([], capacity=keys.length())
  for k in keys {
    out[k] = pick_strs(m[k], idx)
  }
  out
}

///|
fn pick_rows_map(
  m : Map[String, Array[Array[Double]]],
  idx : Array[Int32],
) -> Map[String, Array[Array[Double]]] {
  let keys = m.keys().collect()
  let out : Map[String, Array[Array[Double]]] = Map([], capacity=keys.length())
  for k in keys {
    out[k] = pick_rows(m[k], idx)
  }
  out
}

///|
fn pick_rc_map(
  m : Map[String, Array[Array[Double]]],
  r_idx : Array[Int32],
  c_idx : Array[Int32],
) -> Map[String, Array[Array[Double]]] {
  let keys = m.keys().collect()
  let out : Map[String, Array[Array[Double]]] = Map([], capacity=keys.length())
  for k in keys {
    out[k] = pick_rc(m[k], r_idx, c_idx)
  }
  out
}

///|
fn pick_square_map(
  m : Map[String, Array[Array[Double]]],
  idx : Array[Int32],
) -> Map[String, Array[Array[Double]]] {
  let keys = m.keys().collect()
  let out : Map[String, Array[Array[Double]]] = Map([], capacity=keys.length())
  for k in keys {
    out[k] = pick_rc(m[k], idx, idx)
  }
  out
}

///|
/// Subset observations and variables by index (`AnnData[...]` slicing). Returns
/// a new AnnData whose `x`/`layers` are sliced on both axes, `obs`/`obsm`/`obsp`
/// along observations, `var`/`varm`/`varp` along variables, and `obs_names`/
/// `var_names` reindexed. `uns` is carried over unchanged.
pub fn AnnData::subset(
  self : AnnData,
  obs_idx : Array[Int32],
  var_idx : Array[Int32],
) -> AnnData {
  let x_sparse_new = match self.x_sparse {
    Some(s) => Some(s.subset([obs_idx, var_idx]) catch { _ => s })
    None => None
  }
  AnnData::{
    x: match x_sparse_new {
      Some(_) => []
      None => pick_rc(self.x, obs_idx, var_idx)
    },
    x_sparse: x_sparse_new,
    obs: pick_str_map_rows(self.obs, obs_idx),
    variables: pick_str_map_rows(self.variables, var_idx),
    layers: pick_rc_map(self.layers, obs_idx, var_idx),
    obsm: pick_rows_map(self.obsm, obs_idx),
    varm: pick_rows_map(self.varm, var_idx),
    obsp: pick_square_map(self.obsp, obs_idx),
    varp: pick_square_map(self.varp, var_idx),
    obs_names: pick_strs(self.obs_names, obs_idx),
    var_names: pick_strs(self.var_names, var_idx),
    uns: self.uns,
    raw: match self.raw {
      Some(r) => Some(r.subset_obs(obs_idx))
      None => None
    },
  }
}

///|
fn copy_str_map(m : Map[String, Array[String]]) -> Map[String, Array[String]] {
  let keys = m.keys().collect()
  let out : Map[String, Array[String]] = Map([], capacity=keys.length())
  for k in keys {
    out[k] = m[k].copy()
  }
  out
}

///|
fn copy_mat_map(
  m : Map[String, Array[Array[Double]]],
) -> Map[String, Array[Array[Double]]] {
  let keys = m.keys().collect()
  let out : Map[String, Array[Array[Double]]] = Map([], capacity=keys.length())
  for k in keys {
    out[k] = pick_rows(m[k], range(m[k].length()))
  }
  out
}

///|
/// Deep copy of the AnnData object.
pub fn AnnData::copy(self : AnnData) -> AnnData {
  AnnData::{
    x: match self.x_sparse {
      Some(_) => []
      None => pick_rows(self.x, range(self.x.length()))
    },
    x_sparse: self.x_sparse,
    obs: copy_str_map(self.obs),
    variables: copy_str_map(self.variables),
    layers: copy_mat_map(self.layers),
    obsm: copy_mat_map(self.obsm),
    varm: copy_mat_map(self.varm),
    obsp: copy_mat_map(self.obsp),
    varp: copy_mat_map(self.varp),
    obs_names: self.obs_names.copy(),
    var_names: self.var_names.copy(),
    uns: copy_uns_map(self.uns),
    raw: self.raw,
  }
}

///|
/// Indices `0..n-1`.
fn range(n : Int32) -> Array[Int32] {
  let out : Array[Int32] = Array(capacity=0)
  let mut i = 0
  while i < n {
    out.push(i)
    i = i + 1
  }
  out
}

///|
fn copy_uns_map(m : Map[String, JsonValue]) -> Map[String, JsonValue] {
  let keys = m.keys().collect()
  let out : Map[String, JsonValue] = Map([], capacity=keys.length())
  for k in keys {
    out[k] = m[k]
  }
  out
}

///|
/// Return the dense `n_obs × n_vars` expression matrix.
/// If sparse storage is used, materializes the dense matrix on demand.
pub fn AnnData::x_matrix(self : AnnData) -> Array[Array[Double]] {
  match self.x_sparse {
    Some(s) => s.to_dense_matrix() catch { _ => [] }
    None => self.x
  }
}

///|
/// Observation (cell) names — official API attribute name.
pub fn AnnData::obs_names(self : AnnData) -> Array[String] {
  self.obs_names
}

///|
/// Observation (cell) names.
pub fn AnnData::get_obs_names(self : AnnData) -> Array[String] {
  self.obs_names
}

///|
/// Variable (gene) names — official API attribute name.
pub fn AnnData::var_names(self : AnnData) -> Array[String] {
  self.var_names
}

///|
/// Variable (gene) names.
pub fn AnnData::get_var_names(self : AnnData) -> Array[String] {
  self.var_names
}

///|
/// Unstructured annotation value, or `None` if absent.
pub fn AnnData::get_uns(self : AnnData, key : String) -> JsonValue? {
  match self.uns.get(key) {
    Some(v) => Some(v)
    None => None
  }
}

///|
/// Layer matrix, or `None` if absent.
pub fn AnnData::get_layer(
  self : AnnData,
  name : String,
) -> Array[Array[Double]]? {
  match self.layers.get(name) {
    Some(v) => Some(v)
    None => None
  }
}

///|
/// Cell embedding matrix, or `None` if absent.
pub fn AnnData::get_obsm(
  self : AnnData,
  name : String,
) -> Array[Array[Double]]? {
  match self.obsm.get(name) {
    Some(v) => Some(v)
    None => None
  }
}

///|
/// Gene embedding matrix, or `None` if absent.
pub fn AnnData::get_varm(
  self : AnnData,
  name : String,
) -> Array[Array[Double]]? {
  match self.varm.get(name) {
    Some(v) => Some(v)
    None => None
  }
}

// ============================================================================
// Sparse storage support (P3 optimization)
//
// Single-cell expression matrices are ~90% zeros.  Storing them as a dense
// Array[Array[Double]] wastes memory: 10K cells × 20K genes ≈ 1.6 GB dense
// vs ~50 MB sparse.  When `x_sparse` is `Some(s)`, the dense `x` field is
// empty and all shape/matrix queries are served from the SparseArray.
// ============================================================================

///|
/// Construct an AnnData backed by a SparseArray (CSR-like COO internally).
/// The dense `x` field is left empty; `x_matrix()` materializes on demand.
pub fn AnnData::new_sparse(
  x_sparse : SparseArray,
  obs_names : Array[String],
  var_names : Array[String],
) -> AnnData {
  AnnData::{
    x: [],
    x_sparse: Some(x_sparse),
    obs: Map([], capacity=4),
    variables: Map([], capacity=4),
    layers: Map([], capacity=4),
    obsm: Map([], capacity=4),
    varm: Map([], capacity=4),
    obsp: Map([], capacity=4),
    varp: Map([], capacity=4),
    obs_names,
    var_names,
    uns: Map([], capacity=4),
    raw: None,
  }
}

///|
/// True when the expression matrix is stored sparsely.
pub fn AnnData::is_sparse(self : AnnData) -> Bool {
  match self.x_sparse {
    Some(_) => true
    None => false
  }
}

///|
/// Underlying SparseArray, or `None` if dense storage is used.
pub fn AnnData::get_sparse(self : AnnData) -> SparseArray? {
  self.x_sparse
}

///|
/// Number of non-zero entries in the expression matrix.
/// For dense storage, counts non-zero elements in `x`.
pub fn AnnData::nnz(self : AnnData) -> Int32 {
  match self.x_sparse {
    Some(s) => s.nnzero()
    None => {
      let mut count = 0
      for row in self.x {
        for v in row {
          if v != 0.0 {
            count = count + 1
          }
        }
      }
      count
    }
  }
}

///|
/// Fill density (nnz / total).  Returns 0.0 for empty matrices.
pub fn AnnData::density(self : AnnData) -> Double {
  let n = self.n_obs()
  let m = self.n_vars()
  if n == 0 || m == 0 {
    return 0.0
  }
  let total = n * m
  self.nnz().to_double() / total.to_double()
}

///|
/// Row (per-cell) sums of the expression matrix.
/// Uses sparse-native operation when available.
pub fn AnnData::row_sums(self : AnnData) -> Array[Double] {
  match self.x_sparse {
    Some(s) => s.row_sums() catch { _ => [] }
    None => {
      let out : Array[Double] = Array(capacity=self.x.length())
      for row in self.x {
        let mut sum = 0.0
        for v in row {
          sum = sum + v
        }
        out.push(sum)
      }
      out
    }
  }
}

///|
/// Column (per-gene) sums of the expression matrix.
/// Uses sparse-native operation when available.
pub fn AnnData::col_sums(self : AnnData) -> Array[Double] {
  match self.x_sparse {
    Some(s) => s.column_sums() catch { _ => [] }
    None => {
      let n = self.n_vars()
      let out : Array[Double] = Array::make(n, 0.0)
      for row in self.x {
        for j in 0..<row.length() {
          out[j] = out[j] + row[j]
        }
      }
      out
    }
  }
}

///|
/// Row (per-cell) means of the expression matrix.
pub fn AnnData::row_means(self : AnnData) -> Array[Double] {
  let n_vars = self.n_vars().to_double()
  let sums = self.row_sums()
  if n_vars == 0.0 {
    return Array::make(sums.length(), 0.0)
  }
  let out : Array[Double] = Array(capacity=sums.length())
  for s in sums {
    out.push(s / n_vars)
  }
  out
}

///|
/// Column (per-gene) means of the expression matrix.
pub fn AnnData::col_means(self : AnnData) -> Array[Double] {
  let n_obs = self.n_obs().to_double()
  let sums = self.col_sums()
  if n_obs == 0.0 {
    return Array::make(sums.length(), 0.0)
  }
  let out : Array[Double] = Array(capacity=sums.length())
  for s in sums {
    out.push(s / n_obs)
  }
  out
}

///|
/// Convert dense storage to sparse.  Returns a new AnnData whose `x_sparse`
/// is populated and `x` is empty.  If already sparse, returns a copy.
pub fn AnnData::to_sparse(self : AnnData) -> AnnData {
  match self.x_sparse {
    Some(_) => self.copy()
    None => {
      let sparse = SparseArray::from_matrix(self.x) catch {
        _ => return self.copy()
      }
      AnnData::{
        x: [],
        x_sparse: Some(sparse),
        obs: copy_str_map(self.obs),
        variables: copy_str_map(self.variables),
        layers: copy_mat_map(self.layers),
        obsm: copy_mat_map(self.obsm),
        varm: copy_mat_map(self.varm),
        obsp: copy_mat_map(self.obsp),
        varp: copy_mat_map(self.varp),
        obs_names: self.obs_names.copy(),
        var_names: self.var_names.copy(),
        uns: copy_uns_map(self.uns),
        raw: self.raw,
      }
    }
  }
}

///|
/// Convert sparse storage to dense.  Returns a new AnnData whose `x` is
/// populated and `x_sparse` is `None`.  If already dense, returns a copy.
pub fn AnnData::to_dense(self : AnnData) -> AnnData {
  match self.x_sparse {
    None => self.copy()
    Some(s) => {
      let dense = s.to_dense_matrix() catch { _ => [] }
      AnnData::{
        x: dense,
        x_sparse: None,
        obs: copy_str_map(self.obs),
        variables: copy_str_map(self.variables),
        layers: copy_mat_map(self.layers),
        obsm: copy_mat_map(self.obsm),
        varm: copy_mat_map(self.varm),
        obsp: copy_mat_map(self.obsp),
        varp: copy_mat_map(self.varp),
        obs_names: self.obs_names.copy(),
        var_names: self.var_names.copy(),
        uns: copy_uns_map(self.uns),
        raw: self.raw,
      }
    }
  }
}

///|
/// Get a single element `x[i, j]` from the expression matrix.
/// Works for both sparse and dense storage.
pub fn AnnData::get_x(self : AnnData, i : Int32, j : Int32) -> Double {
  match self.x_sparse {
    Some(s) => s.get([i, j]) catch { _ => 0.0 }
    None =>
      if i < self.x.length() && j < self.x[i].length() {
        self.x[i][j]
      } else {
        0.0
      }
  }
}

///|
/// Total sum of all elements in the expression matrix.
pub fn AnnData::x_sum(self : AnnData) -> Double {
  match self.x_sparse {
    Some(s) => s.sum()
    None => {
      let mut total = 0.0
      for row in self.x {
        for v in row {
          total = total + v
        }
      }
      total
    }
  }
}

///|
/// Attach a raw snapshot (`adata.raw`). Mirrors anndata: capture the
/// pre-processing state once, then keep it through normalization/filtering.
/// Returns `self` for chaining.
pub fn AnnData::set_raw(self : AnnData, raw : AnnDataRaw) -> AnnData {
  self.raw = Some(raw)
  self
}

///|
/// The raw snapshot, or `None` when no raw was attached.
pub fn AnnData::get_raw(self : AnnData) -> AnnDataRaw? {
  self.raw
}

///|
/// True when a raw snapshot is attached.
pub fn AnnData::has_raw(self : AnnData) -> Bool {
  self.raw is Some(_)
}

// ============================================================================
// AnnData 官方 API 方法补充
// ============================================================================

///|
/// 遍历：layers 所有 key.
pub fn AnnData::layers_keys(self : AnnData) -> Array[String] {
  self.layers.keys().collect()
}

///|
/// 遍历：layers 的 (key, matrix) 对.
pub fn AnnData::layers_items(
  self : AnnData,
) -> Array[(String, Array[Array[Double]])] {
  let keys = self.layers.keys().collect()
  let out : Array[(String, Array[Array[Double]])] = Array(
    capacity=keys.length(),
  )
  for k in keys {
    match self.layers.get(k) {
      Some(m) => out.push((k, m))
      None => ()
    }
  }
  out
}

// ============================================================================
// P2 官方 API 实例方法补充
// ============================================================================

///|
/// Concatenate with other AnnData objects along obs axis.
/// `adata.concatenate([other1, other2])` 等价于
/// `anndata_concat_obs([adata, other1, other2])`.
pub fn AnnData::concatenate_obs(
  self : AnnData,
  others : Array[AnnData],
  join~ : AnnDataJoin = AnnDataJoin::Inner,
  label~ : String? = None,
  keys~ : Array[String] = [],
) -> AnnData {
  let all : Array[AnnData] = Array(capacity=others.length() + 1)
  all.push(self)
  for a in others {
    all.push(a)
  }
  anndata_concat_obs(all, join~, label~, keys~)
}

///|
/// Concatenate with other AnnData objects along var axis.
pub fn AnnData::concatenate_var(
  self : AnnData,
  others : Array[AnnData],
  join~ : AnnDataJoin = AnnDataJoin::Inner,
) -> AnnData {
  let all : Array[AnnData] = Array(capacity=others.length() + 1)
  all.push(self)
  for a in others {
    all.push(a)
  }
  anndata_concat_var(all, join~)
}

///|
/// Subset by obs names (cells) and/or var names (genes).
/// `adata.subset_by_names(obsnames=["cell1", "cell2"])` — 按 obs 名字切片.
/// `adata.subset_by_names(varnames=["gene1", "gene2"])` — 按 var 名字切片.
/// `adata.subset_by_names(obsnames=["c1"], varnames=["g1"])` — 双轴.
/// 任何一方为 None 表示保留全部。
pub fn AnnData::subset_by_names(
  self : AnnData,
  obsnames~ : Array[String]? = None,
  varnames~ : Array[String]? = None,
) -> AnnData {
  match obsnames {
    None =>
      match varnames {
        None => self
        Some(vnames) => anndata_subset_var_by_name(self, vnames)
      }
    Some(onames) =>
      match varnames {
        None => anndata_subset_obs_by_name(self, onames)
        Some(vnames) => {
          let obs_sub = anndata_subset_obs_by_name(self, onames)
          anndata_subset_var_by_name(obs_sub, vnames)
        }
      }
  }
}

///|
/// Subset by integer indices (convenience alias for `subset`).
/// 任一参数为 None 表示保留全部。
pub fn AnnData::subset_by_indices(
  self : AnnData,
  obs_idx~ : Array[Int32]? = None,
  var_idx~ : Array[Int32]? = None,
) -> AnnData {
  let obs_i = match obs_idx {
    Some(i) => i
    None => {
      let out : Array[Int32] = Array(capacity=self.n_obs())
      for i = 0; i < self.n_obs(); i = i + 1 {
        out.push(i)
      }
      out
    }
  }
  let var_i = match var_idx {
    Some(i) => i
    None => {
      let out : Array[Int32] = Array(capacity=self.n_vars())
      for i = 0; i < self.n_vars(); i = i + 1 {
        out.push(i)
      }
      out
    }
  }
  self.subset(obs_i, var_i)
}

// ============================================================================
// 遍历：obsm 所有 key.

///|
pub fn AnnData::obsm_keys(self : AnnData) -> Array[String] {
  self.obsm.keys().collect()
}

///|
/// 遍历：varm 所有 key.
pub fn AnnData::varm_keys(self : AnnData) -> Array[String] {
  self.varm.keys().collect()
}

///|
/// 遍历：obsp 所有 key.
pub fn AnnData::obsp_keys(self : AnnData) -> Array[String] {
  self.obsp.keys().collect()
}

///|
/// 遍历：varp 所有 key.
pub fn AnnData::varp_keys(self : AnnData) -> Array[String] {
  self.varp.keys().collect()
}

// --- obsp / varp 语义化命名（scanpy neighbors 默认写这两个 key） ---

///|
/// Get / Set for the canonical pairwise-distance matrix (obs × obs).
/// scanpy's neighbors / paga / umap store this under `obsp['distances']`.
pub fn AnnData::obsp_distances(self : AnnData) -> Array[Array[Double]]? {
  self.obsp.get("distances")
}

///|
pub fn AnnData::set_obsp_distances(
  self : AnnData,
  mat : Array[Array[Double]],
) -> AnnData {
  self.set_obsp("distances", mat)
}

///|
/// Get / Set for the canonical connectivities matrix (obs × obs).
/// scanpy neighbors / umap store this under `obsp['connectivities']`.
pub fn AnnData::obsp_connectivities(self : AnnData) -> Array[Array[Double]]? {
  self.obsp.get("connectivities")
}

///|
pub fn AnnData::set_obsp_connectivities(
  self : AnnData,
  mat : Array[Array[Double]],
) -> AnnData {
  self.set_obsp("connectivities", mat)
}

///|
/// Convenience for retrieving a 1-D array of values of length `n_obs`.
///
/// 搜索顺序：
/// 1. 若 `layer` 参数非空 → `layers[layer][:, k]`（k = var index 或 var name）
/// 2. k 作为 var name → `X[:, k]`
/// 3. k 作为整数索引字符串 → `X[:, int(k)]`
/// 找不到返回 `None`。
pub fn AnnData::obs_vector(
  self : AnnData,
  k : String,
  layer~ : String = "",
) -> Array[Double]? {
  // 1. layer 模式
  if layer.length() > 0 {
    match self.get_layer(layer) {
      None => return None
      Some(layer_mat) => {
        let j = find_var_index(self, k)
        if j >= 0 && j < self.n_vars() {
          let out : Array[Double] = Array(capacity=self.n_obs())
          for row in layer_mat {
            if j < row.length() {
              out.push(row[j])
            } else {
              out.push(0.0)
            }
          }
          return Some(out)
        }
        return None
      }
    }
  }

  // 2. k 作为 var 名或整数索引 → X[:, k_idx]
  let j = find_var_index(self, k)
  if j >= 0 && j < self.n_vars() {
    let x = self.x_matrix()
    let out : Array[Double] = Array(capacity=x.length())
    for row in x {
      if j < row.length() {
        out.push(row[j])
      } else {
        out.push(0.0)
      }
    }
    return Some(out)
  }

  None
}

///|
/// Convenience for retrieving a 1-D array of values of length `n_vars`.
/// 与 obs_vector 对称，沿 obs 轴取值。
///
/// 搜索顺序：
/// 1. 若 `layer` 参数非空 → `layers[layer][k, :]`（k = obs index 或 obs name）
/// 2. k 作为 obs name → `X[k, :]`
/// 3. k 作为整数索引字符串 → `X[int(k), :]`
/// 找不到返回 `None`。
pub fn AnnData::var_vector(
  self : AnnData,
  k : String,
  layer~ : String = "",
) -> Array[Double]? {
  // 1. layer 模式
  if layer.length() > 0 {
    match self.get_layer(layer) {
      None => return None
      Some(layer_mat) => {
        let i = find_obs_index(self, k)
        if i >= 0 && i < layer_mat.length() {
          let row = layer_mat[i]
          let out : Array[Double] = Array(capacity=self.n_vars())
          for j = 0; j < self.n_vars(); j = j + 1 {
            if j < row.length() {
              out.push(row[j])
            } else {
              out.push(0.0)
            }
          }
          return Some(out)
        }
        return None
      }
    }
  }

  // 2. k 作为 obs 名或整数索引 → X[i_idx, :]
  let i = find_obs_index(self, k)
  if i >= 0 && i < self.n_obs() {
    let x = self.x_matrix()
    let row = x[i]
    let out : Array[Double] = Array(capacity=self.n_vars())
    for j = 0; j < self.n_vars(); j = j + 1 {
      if j < row.length() {
        out.push(row[j])
      } else {
        out.push(0.0)
      }
    }
    return Some(out)
  }

  None
}

///|
/// 根据名字或字符串整数找 var 索引，找不到返回 -1
fn find_var_index(adata : AnnData, k : String) -> Int32 {
  let var_names = adata.get_var_names()
  for i = 0; i < var_names.length(); i = i + 1 {
    if var_names[i] == k {
      return i
    }
  }
  match parse_int_string(k) {
    Some(idx) => idx
    None => -1
  }
}

///|
/// 根据名字或字符串整数找 obs 索引，找不到返回 -1
fn find_obs_index(adata : AnnData, k : String) -> Int32 {
  let obs_names = adata.get_obs_names()
  for i = 0; i < obs_names.length(); i = i + 1 {
    if obs_names[i] == k {
      return i
    }
  }
  match parse_int_string(k) {
    Some(idx) => idx
    None => -1
  }
}

///|
/// 小工具：解析字符串为 Int32
fn parse_int_string(s : String) -> Int32? {
  if s.length() == 0 {
    return None
  }
  // skip leading blanks (whitespace-prefixed numbers must not be rejected)
  let mut start : Int32 = 0
  while start < s.length() && s.unsafe_get(start).unsafe_to_char() == ' ' {
    start = start + 1
  }
  if start >= s.length() {
    return None
  }
  let first_c = s.unsafe_get(start).unsafe_to_char()
  let first_i : Int32 = first_c.to_int()
  let mut is_num = (first_i >= 48 && first_i <= 57) || first_i == 45
  let mut i : Int32 = start + 1
  while i < s.length() && is_num {
    let ci : Int32 = s.unsafe_get(i).unsafe_to_char().to_int()
    if !(ci >= 48 && ci <= 57) {
      is_num = false
    }
    i = i + 1
  }
  if !is_num {
    return None
  }
  let neg = first_i == 45
  let mut val : Int32 = 0
  let mut j = if neg { start + 1 } else { start }
  // a lone sign with no digits is not a number — keep the pre-hardening
  // None contract so "  -" does not collapse to Some(0)
  if neg && j >= s.length() {
    return None
  }
  while j < s.length() {
    let ci : Int32 = s.unsafe_get(j).unsafe_to_char().to_int()
    let digit = ci - 48
    // Int32 溢出防护：超长数字串（如 20 位）会静默回绕，
    // 回绕值可能碰巧落在合法索引区间导致取到错误数据，故直接判 None
    if val > (2147483647 - digit) / 10 {
      return None
    }
    val = val * 10 + digit
    j = j + 1
  }
  if neg {
    val = -val
  }
  Some(val)
}

// ================================================================
// unwriteable (official anndata.AnnData.unwriteable)
// ================================================================

///|
/// True when the double is non-finite (NaN or ±Infinity) — the teaching-level
/// JSON encoding layer cannot represent these values, unlike the official
/// HDF5/zarr stores.
fn ann_unwriteable_scalar(v : Double) -> Bool {
  v != v || v.abs() == 1.0 / 0.0
}

///|
/// Scan a dense matrix for non-finite values.
fn ann_unwriteable_matrix(matrix : Array[Array[Double]]) -> Bool {
  for row in matrix {
    for v in row {
      if ann_unwriteable_scalar(v) {
        return true
      }
    }
  }
  false
}

///|
/// Recursively scan a JSON value for non-finite numbers (uns payloads).
fn ann_unwriteable_json(value : JsonValue) -> Bool {
  match value {
    JsonNum(v) => ann_unwriteable_scalar(v)
    JsonArr(items) => {
      for item in items {
        if ann_unwriteable_json(item) {
          return true
        }
      }
      false
    }
    JsonObj(map) => {
      for kv in map {
        if ann_unwriteable_json(kv.1) {
          return true
        }
      }
      false
    }
    _ => false
  }
}

///|
/// Whether the AnnData object can be written to disk for a given store type
/// — MoonBit mapping of the official `AnnData.unwriteable(*, store_type=None,
/// compat=WriteCompat.DEFAULT) -> bool` (returns True when the object
/// *cannot* be written; the official docstring's "writeable" wording in the
/// Returns section is misleading — the method body returns early with `True`
/// for non-2D X/layers and accumulates for non-writeable element types).
///
/// Official checks: X or any layer exceeding 2D, or any element whose type
/// falls outside `_REGISTRY.writeable_types(compat, store_type)`.  MoonBit
/// teaching-level mapping:
/// - `store_type` accepts "", "h5", "zarr" ("" maps the official None, which
///   means "writeable to either"); unknown values return True
/// - `compat` accepts the official WriteCompatStr values "0.13"/"0.14"
///   (WriteCompat.DEFAULT = V0_13); unknown values return True
/// - in-memory MoonBit AnnData has no backed elements and no >2D slots, so
///   the registry check collapses to a finite-value scan: the teaching-level
///   JSON encoding layer cannot represent NaN/±Infinity, so non-finite
///   values anywhere in X / x_sparse / layers / obsm / varm / obsp / varp /
///   uns / raw.X make the object unwriteable here (the official h5/zarr
///   stores can write NaN/Inf fine)
pub fn AnnData::unwriteable(
  self : AnnData,
  store_type~ : String = "",
  compat~ : String = "0.13",
) -> Bool {
  if store_type != "" && store_type != "h5" && store_type != "zarr" {
    return true
  }
  if compat != "0.13" && compat != "0.14" {
    return true
  }
  if ann_unwriteable_matrix(self.x) {
    return true
  }
  match self.x_sparse {
    Some(sparse) =>
      for entry in sparse.entries {
        if ann_unwriteable_scalar(entry.value) {
          return true
        }
      }
    None => ()
  }
  for kv in self.layers {
    if ann_unwriteable_matrix(kv.1) {
      return true
    }
  }
  for kv in self.obsm {
    if ann_unwriteable_matrix(kv.1) {
      return true
    }
  }
  for kv in self.varm {
    if ann_unwriteable_matrix(kv.1) {
      return true
    }
  }
  for kv in self.obsp {
    if ann_unwriteable_matrix(kv.1) {
      return true
    }
  }
  for kv in self.varp {
    if ann_unwriteable_matrix(kv.1) {
      return true
    }
  }
  for kv in self.uns {
    if ann_unwriteable_json(kv.1) {
      return true
    }
  }
  match self.raw {
    Some(r) => if ann_unwriteable_matrix(r.x) { return true }
    None => ()
  }
  false
}
