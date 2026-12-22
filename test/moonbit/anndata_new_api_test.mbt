///|
/// Tests for 5 new AnnData features:
///   1. obs_vector(k) / var_vector(k)
///   2. rename_categories(key, mapping)
///   3. read_mtx / write_mtx
///   4. AnnCollectionView

// ============================================================================
// Fixture: small 3x2 AnnData with obs/var names + one layer
// ============================================================================

fn make_fixture() -> @src.AnnData {
  let x = [[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]]
  let ad = @src.AnnData::new(x, ["Cell_1", "Cell_2", "Cell_3"], [
    "Gene_1", "Gene_2",
  ])
  let layer_mat = [[10.0, 20.0], [30.0, 40.0], [50.0, 60.0]]
  let _ = ad.set_layer("counts", layer_mat)
  ad
}

// ============================================================================
// 1. obs_vector(k) tests
// ============================================================================

///|
test "obs_vector_by_var_name" {
  let ad = make_fixture()
  let v = match ad.obs_vector("Gene_1") {
    Some(v) => v
    None => fail("expected Some")
  }
  assert_eq(v.length(), 3)
  assert_true(@moonbit.assert_num_close(v[0], 1.0, 1.0e-10))
  assert_true(@moonbit.assert_num_close(v[1], 3.0, 1.0e-10))
  assert_true(@moonbit.assert_num_close(v[2], 5.0, 1.0e-10))
}

///|
test "obs_vector_by_var_int_index_string" {
  let ad = make_fixture()
  let v0 = match ad.obs_vector("0") {
    Some(v) => v
    None => fail("expected Some")
  }
  let v1 = match ad.obs_vector("1") {
    Some(v) => v
    None => fail("expected Some")
  }
  assert_eq(v0.length(), 3)
  assert_true(@moonbit.assert_num_close(v0[0], 1.0, 1.0e-10))
  assert_true(@moonbit.assert_num_close(v1[0], 2.0, 1.0e-10))
  assert_true(@moonbit.assert_num_close(v1[2], 6.0, 1.0e-10))
}

///|
test "obs_vector_with_layer" {
  let ad = make_fixture()
  let v = match ad.obs_vector("Gene_2", layer="counts") {
    Some(v) => v
    None => fail("expected Some")
  }
  assert_eq(v.length(), 3)
  assert_true(@moonbit.assert_num_close(v[0], 20.0, 1.0e-10))
  assert_true(@moonbit.assert_num_close(v[1], 40.0, 1.0e-10))
  assert_true(@moonbit.assert_num_close(v[2], 60.0, 1.0e-10))
}

///|
test "obs_vector_not_found_returns_none" {
  let ad = make_fixture()
  match ad.obs_vector("Gene_XYZ") {
    Some(_) => fail("should be None")
    None => ()
  }
  match ad.obs_vector("Gene_1", layer="nonexistent") {
    Some(_) => fail("bad layer should be None")
    None => ()
  }
}

// ============================================================================
// 2. var_vector(k) tests
// ============================================================================

///|
test "var_vector_by_obs_name" {
  let ad = make_fixture()
  let v = match ad.var_vector("Cell_2") {
    Some(v) => v
    None => fail("expected Some")
  }
  assert_eq(v.length(), 2)
  assert_true(@moonbit.assert_num_close(v[0], 3.0, 1.0e-10))
  assert_true(@moonbit.assert_num_close(v[1], 4.0, 1.0e-10))
}

///|
test "var_vector_by_obs_int_index_string" {
  let ad = make_fixture()
  let v = match ad.var_vector("2") {
    Some(v) => v
    None => fail("expected Some")
  }
  assert_eq(v.length(), 2)
  assert_true(@moonbit.assert_num_close(v[0], 5.0, 1.0e-10))
  assert_true(@moonbit.assert_num_close(v[1], 6.0, 1.0e-10))
}

///|
test "var_vector_with_layer" {
  let ad = make_fixture()
  let v = match ad.var_vector("Cell_1", layer="counts") {
    Some(v) => v
    None => fail("expected Some")
  }
  assert_eq(v.length(), 2)
  assert_true(@moonbit.assert_num_close(v[0], 10.0, 1.0e-10))
  assert_true(@moonbit.assert_num_close(v[1], 20.0, 1.0e-10))
}

///|
test "var_vector_not_found_returns_none" {
  let ad = make_fixture()
  match ad.var_vector("Cell_Nope") {
    Some(_) => fail("should be None")
    None => ()
  }
}

// ============================================================================
// 3. rename_categories tests
// ============================================================================

///|
test "rename_categories_roundtrip" {
  let ad = make_fixture().set_obs("batch", ["WT", "KO", "WT"])
  @src.anndata_obs_factorize(ad, "batch")
  let before = match ad.obs_column("batch") {
    Some(c) => c
    None => fail("batch missing")
  }
  assert_eq(before[0], "0")
  assert_eq(before[1], "1")
  assert_eq(before[2], "0")
  let ok = ad.rename_categories("batch", [
    ("WT", "WildType"),
    ("KO", "Knockout"),
  ])
  assert_true(ok)
  let after = match ad.obs_column("batch") {
    Some(c) => c
    None => fail("batch missing after rename")
  }
  assert_eq(after[0], "WildType")
  assert_eq(after[1], "Knockout")
  assert_eq(after[2], "WildType")
  match ad.get_uns("batch_categories") {
    Some(@src.JsonArr(arr)) => {
      match arr[0] {
        @src.JsonStr(s) => assert_eq(s, "WildType")
        _ => fail("first cat wrong")
      }
      match arr[1] {
        @src.JsonStr(s) => assert_eq(s, "Knockout")
        _ => fail("second cat wrong")
      }
    }
    _ => fail("uns categories missing")
  }
}

///|
test "rename_categories_list_syntax" {
  let ad = make_fixture().set_obs("batch", ["A", "B", "A"])
  @src.anndata_obs_factorize(ad, "batch")
  let ok = ad.rename_categories_list("batch", ["Alpha", "Beta"])
  assert_true(ok)
  let col = match ad.obs_column("batch") {
    Some(c) => c
    None => fail("missing")
  }
  assert_eq(col[0], "Alpha")
  assert_eq(col[1], "Beta")
  assert_eq(col[2], "Alpha")
}

///|
test "AnnDataCategorical_rename_method" {
  let cat = @src.anndata_encode_categorical(["A", "B", "A", "C"])
  assert_eq(cat.n_categories(), 3)
  let renamed = cat.rename([("A", "Alpha"), ("C", "Charlie")])
  assert_eq(renamed.n_categories(), 3)
  assert_eq(renamed.category(0), "Alpha")
  assert_eq(renamed.category(1), "B")
  assert_eq(renamed.category(2), "Charlie")
  assert_eq(renamed.codes.length(), cat.codes.length())
}

// ============================================================================
// 4. read_mtx / write_mtx roundtrip
// ============================================================================

///|
test "write_mtx_header_format" {
  let ad = make_fixture()
  let mtx = @src.anndata_write_mtx(ad)
  let lines = mtx.split("\n").to_array()
  // 直接检查行内容
  let first_line = lines[0].to_owned()
  assert_true(first_line.has_prefix("%%MatrixMarket"))
  let second_line = lines[1].to_owned()
  assert_eq(second_line, "%")
  let header = lines[2].to_owned().split(" ").to_array()
  assert_eq(header[0], "3")
  assert_eq(header[1], "2")
  assert_eq(header[2], "6")
}

///|
test "read_mtx_basic" {
  let mtx = "%%MatrixMarket matrix coordinate real general\n%\n3 2 6\n1 1 1\n1 2 2\n2 1 3\n2 2 4\n3 1 5\n3 2 6\n"
  let ad = match @src.anndata_read_mtx(mtx) {
    Some(a) => a
    None => fail("expected Some AnnData")
  }
  assert_eq(ad.n_obs(), 3)
  assert_eq(ad.n_vars(), 2)
  let x = ad.x_matrix()
  assert_true(@moonbit.assert_num_close(x[0][0], 1.0, 1.0e-10))
  assert_true(@moonbit.assert_num_close(x[0][1], 2.0, 1.0e-10))
  assert_true(@moonbit.assert_num_close(x[2][0], 5.0, 1.0e-10))
  assert_true(@moonbit.assert_num_close(x[2][1], 6.0, 1.0e-10))
  assert_eq(ad.obs_names[0], "Cell_1")
  assert_eq(ad.var_names[1], "Gene_2")
}

///|
test "read_mtx_sparse_zeros" {
  let mtx = "%%MatrixMarket matrix coordinate real general\n%\n3 3 4\n1 1 10\n2 2 20\n3 3 30\n1 3 5\n"
  let ad = match @src.anndata_read_mtx(mtx) {
    Some(a) => a
    None => fail("expected Some")
  }
  let x = ad.x_matrix()
  assert_true(@moonbit.assert_num_close(x[0][0], 10.0, 1.0e-10))
  assert_true(@moonbit.assert_num_close(x[0][2], 5.0, 1.0e-10))
  assert_true(@moonbit.assert_num_close(x[1][1], 20.0, 1.0e-10))
  assert_true(@moonbit.assert_num_close(x[2][2], 30.0, 1.0e-10))
  assert_true(@moonbit.assert_num_close(x[0][1], 0.0, 1.0e-10))
  assert_true(@moonbit.assert_num_close(x[1][0], 0.0, 1.0e-10))
}

///|
test "mtx_roundtrip_write_read" {
  let ad_orig = make_fixture()
  let mtx = @src.anndata_write_mtx(ad_orig)
  let ad_back = match @src.anndata_read_mtx(mtx) {
    Some(a) => a
    None => fail("roundtrip failed")
  }
  assert_eq(ad_back.n_obs(), ad_orig.n_obs())
  assert_eq(ad_back.n_vars(), ad_orig.n_vars())
  let xo = ad_orig.x_matrix()
  let xb = ad_back.x_matrix()
  for i = 0; i < xo.length(); i = i + 1 {
    for j = 0; j < xo[i].length(); j = j + 1 {
      assert_true(@moonbit.assert_num_close(xo[i][j], xb[i][j], 1.0e-10))
    }
  }
}

///|
test "read_mtx_empty_or_bad_returns_none" {
  match @src.anndata_read_mtx("") {
    None => ()
    Some(_) => fail("empty should be None")
  }
}

// ============================================================================
// 5. AnnCollectionView tests
// ============================================================================

///|
fn make_two_collections() -> (@src.AnnData, @src.AnnData, @src.AnnCollection) {
  let a = @src.AnnData::new([[1.0, 2.0], [3.0, 4.0]], ["c1", "c2"], ["g1", "g2"])
  let b = @src.AnnData::new([[5.0, 6.0]], ["c3"], ["g1", "g2"])
  let coll = @src.AnnCollection::from([a, b], label="batch")
  (a, b, coll)
}

///|
test "AnnCollectionView_full_no_filter" {
  let (_, _, coll) = make_two_collections()
  let view = @src.AnnCollectionView::from(coll)
  assert_eq(view.n_obs(), 3)
  assert_eq(view.n_vars(), 2)
  let v = match view.get_x(0, 0) {
    Some(v) => v
    None => fail("expected Some")
  }
  assert_true(@moonbit.assert_num_close(v, 1.0, 1.0e-10))
  let v2 = match view.get_x(2, 1) {
    Some(v) => v
    None => fail("expected Some")
  }
  assert_true(@moonbit.assert_num_close(v2, 6.0, 1.0e-10))
}

///|
test "AnnCollectionView_with_obs_filter" {
  let (_, _, coll) = make_two_collections()
  let view = @src.AnnCollectionView::with_obs(coll, [1, 2])
  assert_eq(view.n_obs(), 2)
  assert_eq(view.n_vars(), 2)
  let row0 = match view.get_obs(0) {
    Some(r) => r
    None => fail("expected Some")
  }
  assert_true(@moonbit.assert_num_close(row0[0], 3.0, 1.0e-10))
  assert_true(@moonbit.assert_num_close(row0[1], 4.0, 1.0e-10))
  let row1 = match view.get_obs(1) {
    Some(r) => r
    None => fail("expected Some")
  }
  assert_true(@moonbit.assert_num_close(row1[0], 5.0, 1.0e-10))
}

///|
test "AnnCollectionView_with_var_filter" {
  let (_, _, coll) = make_two_collections()
  let view = @src.AnnCollectionView::with_vars(coll, [1])
  assert_eq(view.n_obs(), 3)
  assert_eq(view.n_vars(), 1)
  let v0 = match view.get_x(0, 0) {
    Some(v) => v
    None => fail("expected Some")
  }
  assert_true(@moonbit.assert_num_close(v0, 2.0, 1.0e-10))
  let v2 = match view.get_x(2, 0) {
    Some(v) => v
    None => fail("expected Some")
  }
  assert_true(@moonbit.assert_num_close(v2, 6.0, 1.0e-10))
}

///|
test "AnnCollectionView_with_both_filters" {
  let (_, _, coll) = make_two_collections()
  let view = @src.AnnCollectionView::with_both(coll, [0, 2], [1])
  assert_eq(view.n_obs(), 2)
  assert_eq(view.n_vars(), 1)
  let v0 = match view.get_x(0, 0) {
    Some(v) => v
    None => fail("expected Some")
  }
  assert_true(@moonbit.assert_num_close(v0, 2.0, 1.0e-10))
  let v1 = match view.get_x(1, 0) {
    Some(v) => v
    None => fail("expected Some")
  }
  assert_true(@moonbit.assert_num_close(v1, 6.0, 1.0e-10))
}

///|
test "AnnCollectionView_to_adata" {
  let (_, _, coll) = make_two_collections()
  let view = @src.AnnCollectionView::with_both(coll, [1, 2], [0])
  let ad = view.to_adata()
  assert_eq(ad.n_obs(), 2)
  assert_eq(ad.n_vars(), 1)
  let x = ad.x_matrix()
  assert_true(@moonbit.assert_num_close(x[0][0], 3.0, 1.0e-10))
  assert_true(@moonbit.assert_num_close(x[1][0], 5.0, 1.0e-10))
  assert_eq(ad.var_names[0], "g1")
  assert_eq(ad.obs_names[0], "c2")
  assert_eq(ad.obs_names[1], "c3")
}

///|
test "AnnCollectionView_out_of_bounds_returns_none" {
  let (_, _, coll) = make_two_collections()
  let view = @src.AnnCollectionView::from(coll)
  match view.get_obs(99) {
    None => ()
    Some(_) => fail("out of bounds should be None")
  }
  match view.get_x(0, 99) {
    None => ()
    Some(_) => fail("out of bounds should be None")
  }
}

// ============================================================================
// 6. 边界健壮性（审查修复回归测试）
// ============================================================================

///|
test "read_mtx_header_only_returns_none_no_panic" {
  // 仅含 MTX header、缺尺寸行 → 应回退 None 而非 panic（dims 空数组越界）
  match
    @src.anndata_read_mtx("%%MatrixMarket matrix coordinate real general\n") {
    None => ()
    Some(_) => fail("header-only input should be None")
  }
  // 尺寸行只有 1 个 token → 同样安全返回 None
  match
    @src.anndata_read_mtx(
      "%%MatrixMarket matrix coordinate real general\n%\n3\n",
    ) {
    None => ()
    Some(_) => fail("incomplete dims line should be None")
  }
  // scanpy_parse_mtx 本身对畸形输入返回空矩阵而非 panic
  let (mat, nr, nc) = @src.scanpy_parse_mtx(
    "%%MatrixMarket matrix coordinate real general\n",
  )
  assert_eq(nr, 0)
  assert_eq(nc, 0)
  assert_eq(mat.length(), 0)
}

///|
test "obs_vector_overflow_index_returns_none" {
  let ad = make_fixture()
  // 20 位数字串溢出 Int32 → 不应回绕误命中合法索引，应返回 None
  match ad.obs_vector("99999999999999999999") {
    Some(_) => fail("overflow index should be None")
    None => ()
  }
  match ad.var_vector("-99999999999999999999") {
    Some(_) => fail("overflow negative index should be None")
    None => ()
  }
}

///|
test "AnnCollectionView_to_adata_out_of_range_obs_zero_fills" {
  let (_, _, coll) = make_two_collections()
  // obs_idx 含越界值 99 → 该行零填充且行长 = n_vars，保持矩形
  let view = @src.AnnCollectionView::with_obs(coll, [99])
  let ad = view.to_adata()
  assert_eq(ad.n_obs(), 1)
  assert_eq(ad.n_vars(), 2)
  let x = ad.x_matrix()
  assert_eq(x.length(), 1)
  assert_eq(x[0].length(), 2)
  assert_true(@moonbit.assert_num_close(x[0][0], 0.0, 1.0e-10))
  assert_true(@moonbit.assert_num_close(x[0][1], 0.0, 1.0e-10))
}

// ---- anndata_register_namespace (official anndata.experimental) ------------

///|
test "anndata_register_namespace: fresh registration and lookup" {
  // 唯一名避免全局 registry 跨测试污染
  let ns = @src.anndata_register_namespace("tools_regns_fresh", methods=[
    "describe", "normalize",
  ])
  match ns {
    Some(n) => {
      assert_eq(n.name, "tools_regns_fresh")
      assert_eq(n.methods.length(), 2)
      assert_eq(n.methods[0], "describe")
      assert_eq(n.methods[1], "normalize")
      assert_eq(n.overrides, 0)
    }
    None => assert_true(false)
  }
  match @src.anndata_namespace("tools_regns_fresh") {
    Some(n) => assert_eq(n.name, "tools_regns_fresh")
    None => assert_true(false)
  }
}

///|
test "anndata_register_namespace: reserved names rejected" {
  // 官方 AttributeError "cannot override reserved attribute"
  match @src.anndata_register_namespace("X") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  match @src.anndata_register_namespace("obs") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  match @src.anndata_register_namespace("uns") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

///|
test "anndata_register_namespace: re-registration increments overrides" {
  let first = @src.anndata_register_namespace("tools_regns_re")
  match first {
    Some(n) => assert_eq(n.overrides, 0)
    None => assert_true(false)
  }
  let second = @src.anndata_register_namespace("tools_regns_re", methods=["m1"])
  match second {
    Some(n) => {
      assert_eq(n.overrides, 1)
      assert_eq(n.methods.length(), 1)
    }
    None => assert_true(false)
  }
  let third = @src.anndata_register_namespace("tools_regns_re")
  match third {
    Some(n) => assert_eq(n.overrides, 2)
    None => assert_true(false)
  }
}

///|
test "anndata_reserved_namespace_names: core AnnData surface" {
  let reserved = @src.anndata_reserved_namespace_names()
  assert_true(reserved.contains("X"))
  assert_true(reserved.contains("obs"))
  assert_true(reserved.contains("var"))
  assert_true(reserved.contains("obsm"))
  assert_true(reserved.contains("uns"))
  assert_true(reserved.contains("n_obs"))
  assert_true(reserved.contains("write"))
}

///|
test "anndata_namespace: unregistered name returns None" {
  match @src.anndata_namespace("never_registered_ns") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

// ---- anndata_sparse_dataset (official anndata.experimental) ----------------

///|
/// 手工构造官方 spec elem（io_spec_wrap 输出格式：attrs+value）。
/// CSR 3x4：行 0 = col1:5.0, col3:2.0；行 1 = col0:1.0；行 2 空。
fn ns7_csr_elem() -> @src.JsonValue {
  let inner : Map[String, @src.JsonValue] = Map([], capacity=4)
  inner["shape"] = @src.JsonArr([@src.JsonNum(3.0), @src.JsonNum(4.0)])
  inner["data"] = @src.JsonArr([
    @src.JsonNum(5.0),
    @src.JsonNum(2.0),
    @src.JsonNum(1.0),
  ])
  inner["indices"] = @src.JsonArr([
    @src.JsonNum(1.0),
    @src.JsonNum(3.0),
    @src.JsonNum(0.0),
  ])
  inner["indptr"] = @src.JsonArr([
    @src.JsonNum(0.0),
    @src.JsonNum(2.0),
    @src.JsonNum(3.0),
    @src.JsonNum(3.0),
  ])
  let attrs : Map[String, @src.JsonValue] = Map([], capacity=2)
  attrs["encoding-type"] = @src.JsonStr("csr_matrix")
  attrs["encoding-version"] = @src.JsonStr("0.1.0")
  attrs["value"] = @src.JsonObj(inner)
  @src.JsonObj(attrs)
}

///|
test "anndata_sparse_dataset: CSR dispatch, dims and nnz" {
  match @src.anndata_sparse_dataset(ns7_csr_elem()) {
    Some(BackedCSR(m)) => {
      assert_eq(m.n_rows, 3)
      assert_eq(m.n_cols, 4)
      assert_eq(m.data.length(), 3)
      assert_eq(m.indptr.length(), 4)
    }
    _ => assert_true(false)
  }
}

///|
test "anndata_sparse_dataset: format and repr" {
  match @src.anndata_sparse_dataset(ns7_csr_elem()) {
    Some(ds) => {
      assert_eq(ds.format(), "csr")
      assert_eq(ds.nnz(), 3)
      assert_eq(ds.repr(), "CSRDataset: backend memory, shape (3, 4), nnz 3")
    }
    None => assert_true(false)
  }
}

///|
test "anndata_sparse_dataset: get_compressed_vector slices" {
  match @src.anndata_sparse_dataset(ns7_csr_elem()) {
    Some(ds) => {
      match ds.get_compressed_vector(0) {
        Some((d, idx)) => {
          assert_eq(d.length(), 2)
          assert_eq(d[0], 5.0)
          assert_eq(d[1], 2.0)
          assert_eq(idx[0], 1)
          assert_eq(idx[1], 3)
        }
        None => assert_true(false)
      }
      // 空行：行 2 无存储元素
      match ds.get_compressed_vector(2) {
        Some((d, idx)) => {
          assert_eq(d.length(), 0)
          assert_eq(idx.length(), 0)
        }
        None => assert_true(false)
      }
      // 越界
      match ds.get_compressed_vector(3) {
        Some(_) => assert_true(false)
        None => assert_true(true)
      }
    }
    None => assert_true(false)
  }
}

///|
test "anndata_sparse_dataset: get_element scalar path" {
  match @src.anndata_sparse_dataset(ns7_csr_elem()) {
    Some(ds) => {
      match ds.get_element(0, 1) {
        Some(v) => assert_true(v == 5.0)
        None => assert_true(false)
      }
      match ds.get_element(1, 0) {
        Some(v) => assert_true(v == 1.0)
        None => assert_true(false)
      }
      // 未存储元素 → None
      match ds.get_element(0, 0) {
        Some(_) => assert_true(false)
        None => assert_true(true)
      }
      match ds.get_element(2, 2) {
        Some(_) => assert_true(false)
        None => assert_true(true)
      }
      // 越界
      match ds.get_element(3, 0) {
        Some(_) => assert_true(false)
        None => assert_true(true)
      }
    }
    None => assert_true(false)
  }
}

///|
test "anndata_sparse_dataset: to_dense CSR" {
  match @src.anndata_sparse_dataset(ns7_csr_elem()) {
    Some(ds) => {
      let dense = ds.to_dense()
      assert_eq(dense.length(), 3)
      assert_eq(dense[0].length(), 4)
      assert_true(@moonbit.assert_num_close(dense[0][1], 5.0, 1.0e-10))
      assert_true(@moonbit.assert_num_close(dense[0][3], 2.0, 1.0e-10))
      assert_true(@moonbit.assert_num_close(dense[1][0], 1.0, 1.0e-10))
      assert_true(@moonbit.assert_num_close(dense[0][0], 0.0, 1.0e-10))
    }
    None => assert_true(false)
  }
}

///|
test "anndata_sparse_dataset: CSC dispatch and column-major access" {
  let inner : Map[String, @src.JsonValue] = Map([], capacity=4)
  inner["shape"] = @src.JsonArr([@src.JsonNum(3.0), @src.JsonNum(4.0)])
  // 列主：列 0 row1=1.0；列 1 row0=5.0；列 2 空；列 3 row0=2.0
  inner["data"] = @src.JsonArr([
    @src.JsonNum(1.0),
    @src.JsonNum(5.0),
    @src.JsonNum(2.0),
  ])
  inner["indices"] = @src.JsonArr([
    @src.JsonNum(1.0),
    @src.JsonNum(0.0),
    @src.JsonNum(0.0),
  ])
  inner["indptr"] = @src.JsonArr([
    @src.JsonNum(0.0),
    @src.JsonNum(1.0),
    @src.JsonNum(2.0),
    @src.JsonNum(2.0),
    @src.JsonNum(3.0),
  ])
  let attrs : Map[String, @src.JsonValue] = Map([], capacity=2)
  attrs["encoding-type"] = @src.JsonStr("csc_matrix")
  attrs["encoding-version"] = @src.JsonStr("0.1.0")
  attrs["value"] = @src.JsonObj(inner)
  match @src.anndata_sparse_dataset(@src.JsonObj(attrs)) {
    Some(ds) => {
      assert_eq(ds.format(), "csc")
      assert_eq(ds.repr(), "CSCDataset: backend memory, shape (3, 4), nnz 3")
      match ds.get_element(0, 1) {
        Some(v) => assert_true(v == 5.0)
        None => assert_true(false)
      }
      match ds.get_element(1, 0) {
        Some(v) => assert_true(v == 1.0)
        None => assert_true(false)
      }
      match ds.get_element(0, 2) {
        Some(_) => assert_true(false)
        None => assert_true(true)
      }
      let dense = ds.to_dense()
      assert_true(@moonbit.assert_num_close(dense[0][1], 5.0, 1.0e-10))
      assert_true(@moonbit.assert_num_close(dense[1][0], 1.0, 1.0e-10))
      assert_true(@moonbit.assert_num_close(dense[0][3], 2.0, 1.0e-10))
    }
    None => assert_true(false)
  }
}

///|
test "anndata_sparse_dataset: append CSR rows" {
  let second_inner : Map[String, @src.JsonValue] = Map([], capacity=4)
  second_inner["shape"] = @src.JsonArr([@src.JsonNum(2.0), @src.JsonNum(4.0)])
  second_inner["data"] = @src.JsonArr([@src.JsonNum(7.0)])
  second_inner["indices"] = @src.JsonArr([@src.JsonNum(2.0)])
  second_inner["indptr"] = @src.JsonArr([
    @src.JsonNum(0.0),
    @src.JsonNum(1.0),
    @src.JsonNum(1.0),
  ])
  let second_attrs : Map[String, @src.JsonValue] = Map([], capacity=2)
  second_attrs["encoding-type"] = @src.JsonStr("csr_matrix")
  second_attrs["encoding-version"] = @src.JsonStr("0.1.0")
  second_attrs["value"] = @src.JsonObj(second_inner)
  match @src.anndata_sparse_dataset(ns7_csr_elem()) {
    Some(ds) =>
      match @src.anndata_sparse_dataset(@src.JsonObj(second_attrs)) {
        Some(ds2) =>
          match ds.append(ds2) {
            Some(appended) => {
              let (n_rows, n_cols) = appended.dims()
              assert_eq(n_rows, 5)
              assert_eq(n_cols, 4)
              assert_eq(appended.nnz(), 4)
              // 追加的行 3：col2 = 7.0；行 4 空
              match appended.get_element(3, 2) {
                Some(v) => assert_true(v == 7.0)
                None => assert_true(false)
              }
              match appended.get_element(4, 0) {
                Some(_) => assert_true(false)
                None => assert_true(true)
              }
              match appended.get_compressed_vector(3) {
                Some((d, idx)) => {
                  assert_eq(d.length(), 1)
                  assert_eq(d[0], 7.0)
                  assert_eq(idx[0], 2)
                }
                None => assert_true(false)
              }
            }
            None => assert_true(false)
          }
        None => assert_true(false)
      }
    None => assert_true(false)
  }
}

///|
test "anndata_sparse_dataset: format mismatch append returns None" {
  // CSR append CSC → None（官方 ValueError "Matrices must have same format"）
  match @src.anndata_sparse_dataset(ns7_csr_elem()) {
    Some(ds) => {
      let csc_inner : Map[String, @src.JsonValue] = Map([], capacity=4)
      csc_inner["shape"] = @src.JsonArr([@src.JsonNum(3.0), @src.JsonNum(4.0)])
      csc_inner["data"] = @src.JsonArr([@src.JsonNum(1.0)])
      csc_inner["indices"] = @src.JsonArr([@src.JsonNum(1.0)])
      csc_inner["indptr"] = @src.JsonArr([
        @src.JsonNum(0.0),
        @src.JsonNum(1.0),
        @src.JsonNum(1.0),
        @src.JsonNum(1.0),
        @src.JsonNum(1.0),
      ])
      let csc_attrs : Map[String, @src.JsonValue] = Map([], capacity=2)
      csc_attrs["encoding-type"] = @src.JsonStr("csc_matrix")
      csc_attrs["encoding-version"] = @src.JsonStr("0.1.0")
      csc_attrs["value"] = @src.JsonObj(csc_inner)
      match @src.anndata_sparse_dataset(@src.JsonObj(csc_attrs)) {
        Some(csc) =>
          match ds.append(csc) {
            Some(_) => assert_true(false)
            None => assert_true(true)
          }
        None => assert_true(false)
      }
    }
    None => assert_true(false)
  }
}

///|
test "anndata_sparse_dataset: unknown encoding and bad indptr return None" {
  // 未知 encoding-type（官方 ValueError "Unknown encoding type"）
  let coo_attrs : Map[String, @src.JsonValue] = Map([], capacity=2)
  coo_attrs["encoding-type"] = @src.JsonStr("coo_matrix")
  coo_attrs["encoding-version"] = @src.JsonStr("0.1.0")
  coo_attrs["value"] = @src.JsonObj(Map([], capacity=0))
  match @src.anndata_sparse_dataset(@src.JsonObj(coo_attrs)) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  // indptr 长度 ≠ major+1 → None（结构校验）
  let bad_inner : Map[String, @src.JsonValue] = Map([], capacity=4)
  bad_inner["shape"] = @src.JsonArr([@src.JsonNum(3.0), @src.JsonNum(4.0)])
  bad_inner["data"] = @src.JsonArr([@src.JsonNum(1.0)])
  bad_inner["indices"] = @src.JsonArr([@src.JsonNum(1.0)])
  bad_inner["indptr"] = @src.JsonArr([
    @src.JsonNum(0.0),
    @src.JsonNum(1.0),
    @src.JsonNum(1.0),
  ])
  let bad_attrs : Map[String, @src.JsonValue] = Map([], capacity=2)
  bad_attrs["encoding-type"] = @src.JsonStr("csr_matrix")
  bad_attrs["encoding-version"] = @src.JsonStr("0.1.0")
  bad_attrs["value"] = @src.JsonObj(bad_inner)
  match @src.anndata_sparse_dataset(@src.JsonObj(bad_attrs)) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

// ---- AnnData::unwriteable (official anndata.AnnData.unwriteable) ------------

///|
test "AnnData_unwriteable_clean_object_is_writeable" {
  let ad = @src.AnnData::new([[1.0, 2.0], [3.0, 4.0]], ["c1", "c2"], [
    "g1", "g2",
  ])
  // 默认参数（store_type 空串=官方 None，compat="0.13"=WriteCompat.DEFAULT）
  assert_true(!ad.unwriteable())
  assert_true(!ad.unwriteable(store_type="h5"))
  assert_true(!ad.unwriteable(store_type="zarr", compat="0.14"))
}

///|
test "AnnData_unwriteable_nonfinite_X_and_layers" {
  // X 含 NaN → 不可写（教学级 Json 编码层无法表示）
  let ad_nan = @src.AnnData::new([[1.0, 0.0 / 0.0]], ["c1"], ["g1", "g2"])
  assert_true(ad_nan.unwriteable())
  // X 含 +Infinity → 不可写
  let ad_inf = @src.AnnData::new([[1.0 / 0.0]], ["c1"], ["g1"])
  assert_true(ad_inf.unwriteable())
  // layer 含 Inf → 不可写
  let base = @src.AnnData::new([[1.0]], ["c1"], ["g1"])
  ignore(base.set_layer("counts", [[0.0, 1.0 / 0.0]]))
  assert_true(base.unwriteable())
}

///|
test "AnnData_unwriteable_nonfinite_obsm_and_uns" {
  let ad = @src.AnnData::new([[1.0]], ["c1"], ["g1"])
  ignore(ad.set_obsm("pca", [[0.0, 0.0 / 0.0]]))
  assert_true(ad.unwriteable())
  // uns 中的 JsonNum NaN → 不可写（递归扫描）
  let ad2 = @src.AnnData::new([[1.0]], ["c1"], ["g1"])
  ignore(ad2.set_uns("stats", @src.JsonNum(0.0 / 0.0)))
  assert_true(ad2.unwriteable())
  // uns 中的有限 JsonNum → 可写
  let ad3 = @src.AnnData::new([[1.0]], ["c1"], ["g1"])
  ignore(ad3.set_uns("stats", @src.JsonNum(42.0)))
  assert_true(!ad3.unwriteable())
}

///|
test "AnnData_unwriteable_x_sparse_scan" {
  // 稀疏 X 含非有限值 → 不可写（SparseArray 跨包只读 + mut 字段包内语义，
  // 经公开构造器 from_matrix + new_sparse 构造）
  let sparse_nan = Some(@src.SparseArray::from_matrix([[0.0, 0.0 / 0.0]])) catch {
    _ => None
  }
  match sparse_nan {
    Some(s) => {
      let ad = @src.AnnData::new_sparse(s, ["c1"], ["g1", "g2"])
      assert_true(ad.unwriteable())
    }
    None => assert_true(false)
  }
  // 稀疏 X 全有限 → 可写
  let sparse_ok = Some(@src.SparseArray::from_matrix([[0.0, 3.5]])) catch {
    _ => None
  }
  match sparse_ok {
    Some(s) => {
      let ad2 = @src.AnnData::new_sparse(s, ["c1"], ["g1", "g2"])
      assert_true(!ad2.unwriteable())
    }
    None => assert_true(false)
  }
}

///|
test "AnnData_unwriteable_invalid_store_type_and_compat" {
  let ad = @src.AnnData::new([[1.0]], ["c1"], ["g1"])
  // 未知 store_type → True（官方 Literal["h5","zarr"]|None）
  assert_true(ad.unwriteable(store_type="hdf5"))
  assert_true(ad.unwriteable(store_type="s3"))
  // 未知 compat → True（官方 WriteCompatStr 只有 "0.13"/"0.14"）
  assert_true(ad.unwriteable(compat="legacy"))
  assert_true(ad.unwriteable(compat="v0_13"))
  // 合法参数组合 → 可写
  assert_true(!ad.unwriteable(store_type="h5", compat="0.13"))
}
