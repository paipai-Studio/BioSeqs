// scanpy_datasets.mbt - scanpy.datasets port (scverse/scanpy@main)
//
// Official semantics verified against upstream source on 2026-12-21:
// - src/scanpy/datasets/_datasets.py (blobs / krumsiek11 / toggleswitch)
// - src/anndata/_io/read.py `_read_text` (comment lines, header detection,
//   first-column obs names, comment-derived column names, width trimming,
//   quote stripping)
// - sklearn/datasets/_samples_generator.py `make_blobs` (uniform centers in
//   center_box, per-cluster normal blocks, remainder samples to the first
//   clusters, shuffle=True)
//
// Network-fetched datasets (pbmc3k, pbmc3k_processed, pbmc68k_reduced,
// paul15, moignard15, burczynski06, visium_sge, ebi_expression_atlas) are out
// of scope: the teaching port has no download/zarr/h5ad machinery.

///|
/// Whitespace field split of one line (official `line.split(delimiter)` with
/// `delimiter=None` means arbitrary whitespace runs).
fn scanpy_datasets_split_ws(line : String) -> Array[String] {
  let out : Array[String] = Array(capacity=0)
  let sb = StringBuilder()
  let mut has_token = false
  for ch in line {
    if ch == ' ' || ch == '\t' {
      if has_token {
        out.push(sb.to_string())
        sb.reset()
        has_token = false
      }
    } else {
      sb.write_char(ch)
      has_token = true
    }
  }
  if has_token {
    out.push(sb.to_string())
  }
  out
}

///|
/// Official `line.lstrip("# ")`: strip leading `#` and space characters.
fn scanpy_datasets_lstrip_hash(line : String) -> String {
  let sb = StringBuilder()
  let mut stripped = false
  for ch in line {
    if !stripped && (ch == '#' || ch == ' ') {
      continue
    }
    stripped = true
    sb.write_char(ch)
  }
  sb.to_string()
}

///|
/// Official `is_float` helper of anndata `_read_text`.
fn scanpy_datasets_is_float(field : String) -> Bool {
  match parse_double(field) {
    Some(_) => true
    None => false
  }
}

///|
/// Official `name.strip('"')`: strip leading/trailing double-quote chars.
fn scanpy_datasets_strip_quotes(name : String) -> String {
  let sb = StringBuilder()
  let mut quoting = false
  for ch in name {
    if ch == '"' {
      quoting = !quoting
      continue
    }
    if !quoting {
      sb.write_char(ch)
    }
  }
  sb.to_string()
}

///|
/// Data row from the fields starting at column `start` (non-numeric fields
/// fall back to 0.0, mirroring the loose float32 coercion of the official
/// reader's dtype conversion).
fn scanpy_datasets_fields_to_row(
  fields : Array[String],
  start : Int32,
) -> Array[Double] {
  let row : Array[Double] = Array(capacity=fields.length() - start)
  for c = start; c < fields.length(); c = c + 1 {
    match parse_double(fields[c]) {
      Some(v) => row.push(v)
      None => row.push(0.0)
    }
  }
  row
}

///|
/// anndata `_read_text` (whitespace text → AnnData), ported from
/// anndata src/anndata/_io/read.py. `#` lines are comments; the column names
/// come from the first (header) line when its last field is not a float,
/// otherwise from the last comment line, otherwise `0..n-1`; the first data
/// column becomes obs_names when it is not numeric or `first_column_names`
/// is set; a column-name list one wider than the data (e.g. krumsiek11's
/// `it` index column) is trimmed to the data width via `cols[1:]`.
pub fn scanpy_read_text(
  content : String,
  first_column_names~ : Bool = false,
) -> AnnData {
  let comments : Array[String] = Array(capacity=0)
  let obs_names : Array[String] = Array(capacity=0)
  let rows : Array[Array[Double]] = Array(capacity=0)
  let mut col_names : Array[String] = []
  let mut first_col = first_column_names
  let mut data_started = false
  for raw in content.split("\n") {
    let line = raw.trim().to_owned()
    if line.length() == 0 {
      continue
    }
    if line.has_prefix("#") {
      let comment = scanpy_datasets_lstrip_hash(line)
      if comment.length() > 0 {
        comments.push(comment)
      }
      continue
    }
    let fields = scanpy_datasets_split_ws(line)
    if !data_started {
      data_started = true
      // official: the first non-comment line is a header when its last field
      // is not a float; otherwise it is a data line
      if !scanpy_datasets_is_float(fields[fields.length() - 1]) {
        col_names = fields
        continue
      }
    }
    if first_col || !scanpy_datasets_is_float(fields[0]) {
      first_col = true
      obs_names.push(fields[0])
      rows.push(scanpy_datasets_fields_to_row(fields, 1))
    } else {
      rows.push(scanpy_datasets_fields_to_row(fields, 0))
    }
  }
  let n_cols = if rows.length() > 0 { rows[0].length() } else { 0 }
  // column names: header line → last comment line → "0..n-1" (official order)
  let cols : Array[String] = if col_names.length() > 0 {
    col_names
  } else if comments.length() > 0 {
    scanpy_datasets_split_ws(comments[comments.length() - 1])
  } else {
    let defaults : Array[String] = Array(capacity=n_cols)
    for j = 0; j < n_cols; j = j + 1 {
      defaults.push(j.to_string())
    }
    defaults
  }
  // official: if cols.size > data.shape[1] → cols = cols[1:]
  if cols.length() > n_cols && n_cols > 0 {
    let trimmed : Array[String] = Array(capacity=n_cols)
    for j = 0; j < n_cols; j = j + 1 {
      trimmed.push(cols[j + 1])
    }
    // fall through with the trimmed list
    let names = trimmed
    for j = 0; j < names.length(); j = j + 1 {
      names[j] = scanpy_datasets_strip_quotes(names[j])
    }
    return scanpy_datasets_assemble(rows, obs_names, names)
  }
  for j = 0; j < cols.length(); j = j + 1 {
    cols[j] = scanpy_datasets_strip_quotes(cols[j])
  }
  scanpy_datasets_assemble(rows, obs_names, cols)
}

///|
/// AnnData assembly with the official default-name fallbacks: obs names
/// default to `0..n-1` when the first column held no names; var names keep
/// whatever the caller resolved.
fn scanpy_datasets_assemble(
  rows : Array[Array[Double]],
  obs_names : Array[String],
  var_names : Array[String],
) -> AnnData {
  let final_obs = if obs_names.length() == rows.length() {
    obs_names
  } else {
    let defaults : Array[String] = Array(capacity=rows.length())
    for i = 0; i < rows.length(); i = i + 1 {
      defaults.push(i.to_string())
    }
    defaults
  }
  AnnData::new(rows, final_obs, var_names)
}

///|
/// Join the embedded data lines back into the official text layout.
fn scanpy_datasets_join_lines(lines : Array[String]) -> String {
  let sb = StringBuilder()
  for i = 0; i < lines.length(); i = i + 1 {
    if i > 0 {
      sb.write("\n")
    }
    sb.write(lines[i])
  }
  sb.to_string()
}

///|
/// Simulated myeloid progenitors (official `scanpy.datasets.krumsiek11`):
/// parse the embedded official `krumsiek11.txt` (640 obs × 11 vars) with
/// `first_column_names=True`, then apply the official post-processing —
/// `uns["iroot"] = 0`, `uns["highlights"] = {0: "Stem", 159: "Mo", 319:
/// "Ery", 459: "Mk", 619: "Neu"}` and the `obs["cell_type"]` slices
/// `[80:160]=Mo, [240:320]=Ery, [400:480]=Mk, [560:640]=Neu` (the rest stays
/// "progenitor").
pub fn scanpy_krumsiek11() -> AnnData {
  let adata = scanpy_read_text(
    scanpy_datasets_join_lines(scanpy_krumsiek11_lines),
    first_column_names=true,
  )
  ignore(adata.set_uns("iroot", JsonNum(0.0)))
  let highlights : Map[String, JsonValue] = Map([])
  highlights["0"] = JsonStr("Stem")
  highlights["159"] = JsonStr("Mo")
  highlights["319"] = JsonStr("Ery")
  highlights["459"] = JsonStr("Mk")
  highlights["619"] = JsonStr("Neu")
  ignore(adata.set_uns("highlights", JsonObj(highlights)))
  let cell_type = Array::make(adata.n_obs(), "progenitor")
  for i = 80; i < 160; i = i + 1 {
    cell_type[i] = "Mo"
  }
  for i = 240; i < 320; i = i + 1 {
    cell_type[i] = "Ery"
  }
  for i = 400; i < 480; i = i + 1 {
    cell_type[i] = "Mk"
  }
  for i = 560; i < 640; i = i + 1 {
    cell_type[i] = "Neu"
  }
  ignore(adata.set_obs("cell_type", cell_type))
  adata
}

///|
/// Simulated toggleswitch (official `scanpy.datasets.toggleswitch`, marked
/// deprecated in scanpy 1.13.0): parse the embedded official
/// `toggleswitch.txt` (200 obs × 2 vars) with `first_column_names=True` and
/// set `uns["iroot"] = 0`.
pub fn scanpy_toggleswitch() -> AnnData {
  let adata = scanpy_read_text(
    scanpy_datasets_join_lines(scanpy_toggleswitch_lines),
    first_column_names=true,
  )
  ignore(adata.set_uns("iroot", JsonNum(0.0)))
  adata
}

///|
/// Uniform draw for the teaching generator: xorshift32 state advance plus a
/// splitmix32 finalizer. The finalizer is essential — a raw LCG/xorshift
/// output stream is affine in its state, and feeding two adjacent outputs to
/// the Box-Muller transform (as `normal` does) breaks the required uniform
/// independence: u2 ≈ a·u1 (mod 1) pairs small u1 with small cos factors and
/// inflates the tail (measured group std ≈ 4.26 for cluster_std = 1.0).
fn scanpy_datasets_next(state : UInt32) -> (UInt32, Double) {
  let mut x = state
  x = x ^ (x << 13)
  x = x ^ (x >> 17)
  x = x ^ (x << 5)
  let mut z = x + 0x9e3779b9
  z = z ^ (z >> 16)
  z = z * 0x21f0aaad
  z = z ^ (z >> 15)
  z = z * 0x735a2d97
  z = z ^ (z >> 15)
  (x, z.to_double() / 4294967296.0)
}

///|
/// Standard-normal draw (Box-Muller over two independent mixer-uniforms),
/// the teaching equivalent of `generator.normal(loc, scale)`.
fn scanpy_datasets_normal(
  state : UInt32,
  loc : Double,
  scale : Double,
) -> (UInt32, Double) {
  let (s1, u1) = scanpy_datasets_next(state)
  let u1c = if u1 <= 0.0 { 0.5 } else { u1 }
  let (s2, u2) = scanpy_datasets_next(s1)
  let z = (-2.0 * @math.ln(u1c)).sqrt() * @math.cos(6.283185307179586 * u2)
  (s2, loc + scale * z)
}

///|
/// Gaussian blobs (official `scanpy.datasets.blobs`, a wrapper around
/// sklearn `make_blobs`): uniform cluster centers in `[-10, 10]`
/// (official `center_box`), Gaussian samples per cluster block with
/// `cluster_std`, remainder observations added to the first clusters
/// (`[n // c] * c`, first `n % c` get +1), then a shuffle (official
/// `shuffle=True`) before the cluster ids become `obs["blobs"]` strings.
pub fn scanpy_blobs(
  n_variables~ : Int32 = 11,
  n_centers~ : Int32 = 5,
  cluster_std~ : Double = 1.0,
  n_observations~ : Int32 = 640,
  seed~ : Int32 = 0,
) -> AnnData {
  // xorshift32 state: | 1 avoids the all-zero fixed point (official default
  // seed 0 would otherwise never advance)
  let mut rng = seed.reinterpret_as_uint() | 1
  // official: centers = generator.uniform(-10.0, 10.0, (n_centers, n_variables))
  let centers : Array[Array[Double]] = Array(capacity=n_centers)
  for _i = 0; _i < n_centers; _i = _i + 1 {
    let row : Array[Double] = Array(capacity=n_variables)
    for _j = 0; _j < n_variables; _j = _j + 1 {
      let (s, u) = scanpy_datasets_next(rng)
      rng = s
      row.push(-10.0 + 20.0 * u)
    }
    centers.push(row)
  }
  let base = n_observations / n_centers
  let rem = n_observations % n_centers
  let x : Array[Array[Double]] = Array(capacity=n_observations)
  let y : Array[Int32] = Array(capacity=n_observations)
  for ci = 0; ci < n_centers; ci = ci + 1 {
    let n_i = if ci < rem { base + 1 } else { base }
    for _s = 0; _s < n_i; _s = _s + 1 {
      let row : Array[Double] = Array(capacity=n_variables)
      for _j = 0; _j < n_variables; _j = _j + 1 {
        let (s, v) = scanpy_datasets_normal(rng, centers[ci][_j], cluster_std)
        rng = s
        row.push(v)
      }
      x.push(row)
      y.push(ci)
    }
  }
  // official shuffle=True: Fisher–Yates over the concatenated blocks
  let n = n_observations
  let n_swap = n - 1
  for i = 0; i < n_swap; i = i + 1 {
    let (s, u) = scanpy_datasets_next(rng)
    rng = s
    let j = i + (u * (n - i).to_double()).to_int() % (n - i)
    let tx = x[i]
    x[i] = x[j]
    x[j] = tx
    let ty = y[i]
    y[i] = y[j]
    y[j] = ty
  }
  let adata = AnnData::new(
    x,
    scanpy_datasets_default_index(n),
    scanpy_datasets_default_index(n_variables),
  )
  let labels : Array[String] = Array(capacity=n)
  for i = 0; i < n; i = i + 1 {
    labels.push(y[i].to_string())
  }
  ignore(adata.set_obs("blobs", labels))
  adata
}

///|
/// Default index names `"0".."n-1"` (anndata's default obs/var index).
fn scanpy_datasets_default_index(n : Int32) -> Array[String] {
  let out : Array[String] = Array(capacity=n)
  for i = 0; i < n; i = i + 1 {
    out.push(i.to_string())
  }
  out
}
