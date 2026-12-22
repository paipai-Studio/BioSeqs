///|
/// scanpy.pp.hashsolo 对照测试 — 手算锚点固化
/// （HB 似然分类：单信号 [100,2,1]→singlet(0)〔HTO0 信号 μ=100 高似然，
/// HTO1/2 计数 2/1 作背景〕；双信号 [100,90,1]→doublet(0,1)〔两通道信号〕；
/// 全低计数 [1,2,1]→negative〔无通道达 signal_min，单/双模型无候选〕）

///|
test "test_hashsolo_singlet" {
  // 单细胞 [100,2,1]，signal_min=10 → 仅 HTO0 达信号阈 → singlet(0)
  let counts : Array[Array[Double]] = [[100.0, 2.0, 1.0]]
  let res = @src.hashsolo_classify(counts~).unwrap()
  assert_eq(res.classes.length(), 1)
  match res.classes[0] {
    @src.HashsoloSinglet(k) => assert_eq(k, 0)
    _ => abort("expected singlet HTO0")
  }
  assert_eq(res.assignments[0], "singlet_HTO0")
}

///|
test "test_hashsolo_doublet" {
  // [100,90,1] → 两通道达阈 → doublet(0,1)（singlet 模型下 HTO1=90 作背景
  // 似然极低，故双信号模型胜）
  let counts : Array[Array[Double]] = [[100.0, 90.0, 1.0]]
  let res = @src.hashsolo_classify(counts~).unwrap()
  match res.classes[0] {
    @src.HashsoloDoublet(a, b) => {
      assert_eq(a, 0)
      assert_eq(b, 1)
    }
    _ => abort("expected doublet HTO0+HTO1")
  }
  assert_eq(res.assignments[0], "doublet_HTO0_HTO1")
}

///|
test "test_hashsolo_negative" {
  // [1,2,1] 全低于 signal_min → singlet/doublet 无候选 → negative
  let counts : Array[Array[Double]] = [[1.0, 2.0, 1.0]]
  let res = @src.hashsolo_classify(counts~).unwrap()
  match res.classes[0] {
    @src.HashsoloNegative => ()
    _ => abort("expected negative")
  }
  assert_eq(res.assignments[0], "negative")
}

///|
test "test_hashsolo_mixed_cells" {
  // 3 细胞：singlet / doublet / negative → 计数各 1
  let counts : Array[Array[Double]] = [
    [100.0, 2.0, 1.0],
    [100.0, 90.0, 1.0],
    [1.0, 2.0, 1.0],
  ]
  let res = @src.hashsolo_classify(counts~).unwrap()
  assert_eq(res.classes.length(), 3)
  assert_eq(res.count_singlet(), 1)
  assert_eq(res.count_doublet(), 1)
  assert_eq(res.count_negative(), 1)
  assert_eq(res.assignments[0], "singlet_HTO0")
  assert_eq(res.assignments[1], "doublet_HTO0_HTO1")
  assert_eq(res.assignments[2], "negative")
}

///|
test "test_hashsolo_signal_min_threshold" {
  // signal_min 调高到 200 → [100,90,1] 两通道都不达阈 → negative
  let counts : Array[Array[Double]] = [[100.0, 90.0, 1.0]]
  let res = @src.hashsolo_classify(counts~, signal_min=200.0).unwrap()
  match res.classes[0] {
    @src.HashsoloNegative => ()
    _ => abort("expected negative under high signal_min")
  }
}

///|
test "test_hashsolo_validation" {
  // 空矩阵 → None
  assert_true(@src.hashsolo_classify(counts=[]) is None)
  // 空列 → None
  assert_true(@src.hashsolo_classify(counts=[[]]) is None)
  // 行长度不一致 → None
  assert_true(@src.hashsolo_classify(counts=[[1.0, 2.0], [1.0]]) is None)
  // 负计数 → None
  assert_true(@src.hashsolo_classify(counts=[[-1.0, 2.0]]) is None)
  // priors 长度 ≠ 3 → None
  assert_true(
    @src.hashsolo_classify(counts=[[1.0, 2.0]], priors=[0.5, 0.5]) is None,
  )
  // priors 和 ≠ 1 → None
  assert_true(
    @src.hashsolo_classify(counts=[[1.0, 2.0]], priors=[0.1, 0.5, 0.5]) is None,
  )
  // 参数非正 → None
  assert_true(
    @src.hashsolo_classify(counts=[[1.0, 2.0]], background_mu=0.0) is None,
  )
  assert_true(
    @src.hashsolo_classify(counts=[[1.0, 2.0]], signal_theta=0.0) is None,
  )
  // 全 0 计数（signal_mu=0）→ None
  assert_true(@src.hashsolo_classify(counts=[[0.0, 0.0]]) is None)
}
