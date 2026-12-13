///|
/// Tests for structure_search: TM-align iterative correspondence search,
/// batch TM matrices, fold clustering, neighbor retrieval, the AtomArray
/// CA-level API and the SVG renderings.

// --- fixtures ---------------------------------------------------------------

///|
/// 拼接两个坐标集.
fn tms_join(a : Array[@src.QsPoint], b : Array[@src.QsPoint]) -> Array[@src.QsPoint] {
  let out : Array[@src.QsPoint] = Array(capacity=a.length() + b.length())
  for p in a {
    out.push(p)
  }
  for p in b {
    out.push(p)
  }
  out
}

///|
/// 构造一个只含 CA 原子的 AtomArray (坐标来自 pts).
fn tms_make_ca_array(pts : Array[@src.QsPoint]) -> @src.AtomArray {
  let atoms : Array[@src.Atom] = Array(capacity=pts.length())
  let mut i = 0
  while i < pts.length() {
    atoms.push(
      @src.Atom::new(
        name="CA",
        coord=@src.Vector3::new(pts[i].x, pts[i].y, pts[i].z),
        resname="ALA",
        resseq=i + 1,
        element="C",
      ),
    )
    i = i + 1
  }
  @src.AtomArray::from_atoms(atoms)
}

// --- fixture geometry -------------------------------------------------------

///|
test "tms_sample_helix_geometry" {
  let h = @src.tms_sample_helix(12)
  assert_eq(h.length(), 12)
  // 相邻残基距离: 100° 转角 + 1.5 Å 上升 ≈ 3.83 Å
  let dx = h[1].x - h[0].x
  let dy = h[1].y - h[0].y
  let dz = h[1].z - h[0].z
  let d = (dx * dx + dy * dy + dz * dz).sqrt()
  assert_true(d > 3.5 && d < 4.1)
  // 螺旋半径
  let r = (h[0].x * h[0].x + h[0].y * h[0].y).sqrt()
  assert_true(@moonbit.assert_close_e6(r, 2.3))
}

///|
test "tms_sample_beta_geometry" {
  let b = @src.tms_sample_beta(10)
  assert_eq(b.length(), 10)
  // 沿链残基间距: 3.3 Å 伸直 + 1.2 Å 锯齿 → sqrt(3.3^2+1.2^2) ≈ 3.51
  let dx = b[1].x - b[0].x
  let dy = b[1].y - b[0].y
  let d = (dx * dx + dy * dy).sqrt()
  assert_true(d > 3.4 && d < 3.6)
  // 第二条链 z=5
  assert_true(@moonbit.assert_close_e6(b[5].z, 5.0))
}

///|
test "tms_perturbed_deterministic" {
  let h = @src.tms_sample_helix(20)
  let a = @src.tms_perturbed(h, noise=0.4, seed=3)
  let b = @src.tms_perturbed(h, noise=0.4, seed=3)
  assert_eq(a.length(), 20)
  let mut i = 0
  while i < 20 {
    assert_true(@moonbit.assert_close_e6(a[i].x, b[i].x))
    assert_true(@moonbit.assert_close_e6(a[i].z, b[i].z))
    i = i + 1
  }
}

// --- tm_align core ----------------------------------------------------------

///|
test "tm_align_self_perfect" {
  let h = @src.tms_sample_helix(30)
  let r = @src.tm_align(h, h)
  assert_eq(r.n_aligned, 30)
  assert_true(r.tm_ref > 0.999)
  assert_true(r.tm_mob > 0.999)
  assert_true(r.rmsd < 1.0e-6)
  // 恒等映射
  let mut i = 0
  while i < 30 {
    assert_eq(r.ref_map[i], i)
    assert_eq(r.mob_map[i], i)
    i = i + 1
  }
}

///|
test "tm_align_rigid_perturbed" {
  let h = @src.tms_sample_helix(40)
  let q = @src.tms_perturbed(h, noise=0.25, seed=11)
  let r = @src.tm_align(h, q)
  assert_eq(r.n_aligned, 40)
  assert_true(r.tm_ref > 0.9)
  assert_true(r.tm_mob > 0.9)
  assert_true(r.rmsd < 0.9)
  // 双向对称 TM 均值
  assert_true(
    @moonbit.assert_close_e6(
      r.symmetric_tm(),
      (r.tm_ref + r.tm_mob) / 2.0,
    ),
  )
  // 对齐残基数与距离数组平行
  assert_eq(r.aligned_dists.length(), r.n_aligned)
}

///|
test "tm_align_partial_homolog" {
  // 45 残基复合结构 (25 螺旋 + 20 β) 中检索 25 残基螺旋片段
  let full = tms_join(@src.tms_sample_helix(25), @src.tms_sample_beta(20))
  let query = @src.tms_perturbed(@src.tms_sample_helix(25), noise=0.3, seed=5)
  let r = @src.tm_align(query, full)
  assert_true(r.n_aligned >= 18)
  assert_true(r.tm_ref > 0.55)
  // 参考映射全部落在 query 范围内
  for idx in r.ref_map {
    assert_true(idx >= 0 && idx < 25)
  }
  for idx in r.mob_map {
    assert_true(idx >= 0 && idx < 45)
  }
  assert_eq(r.ref_map.length(), r.n_aligned)
  assert_eq(r.mob_map.length(), r.n_aligned)
}

///|
test "tm_align_dissimilar_folds" {
  let h = @src.tms_sample_helix(30)
  let b = @src.tms_sample_beta(30)
  let r = @src.tm_align(h, b)
  assert_true(r.symmetric_tm() < 0.6)
}

///|
test "tm_align_edge_cases" {
  let h = @src.tms_sample_helix(10)
  let r0 = @src.tm_align([], h)
  assert_eq(r0.n_aligned, 0)
  assert_true(r0.tm_ref == 0.0)
  let r2 = @src.tm_align(@src.tms_sample_helix(2), h)
  assert_eq(r2.n_aligned, 0)
  // 空结果也带单位旋转
  assert_true(@moonbit.assert_close_e6(r2.rotation[0][0], 1.0))
}

// --- batch & matrix ---------------------------------------------------------

///|
test "tm_align_batch_shape" {
  let a = @src.tms_sample_helix(20)
  let b = @src.tms_sample_beta(20)
  let batch = @src.tm_align_batch([a, b], [a, b])
  assert_eq(batch.length(), 2)
  assert_eq(batch[0].length(), 2)
  // 对角元素为自身对齐
  assert_eq(batch[0][0].n_aligned, 20)
  assert_eq(batch[1][1].n_aligned, 20)
  assert_true(batch[1][0].symmetric_tm() < 0.6)
}

///|
test "tm_similarity_matrix_symmetric" {
  let structs = [
    @src.tms_sample_helix(20),
    @src.tms_perturbed(@src.tms_sample_helix(20), noise=0.3, seed=1),
    @src.tms_sample_beta(20),
  ]
  let m = @src.tm_similarity_matrix(structs)
  assert_eq(m.length(), 3)
  let mut i = 0
  while i < 3 {
    assert_true(@moonbit.assert_close_e6(m[i][i], 1.0))
    let mut j = i + 1
    while j < 3 {
      assert_true(@moonbit.assert_close_e6(m[i][j], m[j][i]))
      assert_true(m[i][j] >= 0.0 && m[i][j] <= 1.0)
      j = j + 1
    }
    i = i + 1
  }
  // 同折叠变体相似度高于跨折叠
  assert_true(m[0][1] > m[0][2])
}

// --- fold clustering --------------------------------------------------------

///|
test "tm_fold_clusters_two_folds" {
  let structs = [
    @src.tms_perturbed(@src.tms_sample_helix(30), noise=0.3, seed=1),
    @src.tms_perturbed(@src.tms_sample_helix(30), noise=0.3, seed=2),
    @src.tms_perturbed(@src.tms_sample_helix(30), noise=0.3, seed=3),
    @src.tms_perturbed(@src.tms_sample_beta(30), noise=0.3, seed=4),
    @src.tms_perturbed(@src.tms_sample_beta(30), noise=0.3, seed=5),
  ]
  let c = @src.tm_fold_clusters(structs, cutoff=0.5)
  assert_eq(c.clusters.length(), 2)
  // 簇划分: {0,1,2} 与 {3,4}
  assert_eq(c.labels[0], c.labels[1])
  assert_eq(c.labels[1], c.labels[2])
  assert_eq(c.labels[3], c.labels[4])
  assert_true(c.labels[2] != c.labels[3])
  // medoid 属于本簇, mean_tm 为高相似
  for cl in c.clusters {
    let mut found = false
    for m in cl.members {
      if m == cl.representative {
        found = true
      }
    }
    assert_true(found)
    assert_true(cl.mean_tm > 0.8 && cl.mean_tm <= 1.0)
  }
  // 矩阵随结果返回
  assert_eq(c.tm_matrix.length(), 5)
}

///|
test "tm_fold_clusters_single_and_empty" {
  let c1 = @src.tm_fold_clusters([@src.tms_sample_helix(15)], cutoff=0.5)
  assert_eq(c1.clusters.length(), 1)
  assert_eq(c1.clusters[0].members.length(), 1)
  assert_eq(c1.clusters[0].representative, 0)
  assert_true(@moonbit.assert_close_e6(c1.clusters[0].mean_tm, 1.0))
  let c0 = @src.tm_fold_clusters([], cutoff=0.5)
  assert_eq(c0.clusters.length(), 0)
  assert_eq(c0.labels.length(), 0)
}

///|
test "tm_fold_clusters_cutoff_strictness" {
  let structs = [
    @src.tms_perturbed(@src.tms_sample_helix(30), noise=0.3, seed=1),
    @src.tms_perturbed(@src.tms_sample_helix(30), noise=0.3, seed=2),
  ]
  // 高 cutoff 更严格, 簇数不减少
  let loose = @src.tm_fold_clusters(structs, cutoff=0.3)
  let strict = @src.tm_fold_clusters(structs, cutoff=0.95)
  assert_true(strict.clusters.length() >= loose.clusters.length())
}

// --- neighbor search --------------------------------------------------------

///|
test "tm_neighbor_search_top_k" {
  let library = [
    @src.tms_perturbed(@src.tms_sample_helix(30), noise=0.15, seed=7),
    @src.tms_sample_beta(30),
    @src.tms_perturbed(@src.tms_sample_helix(30), noise=0.2, seed=7),
    @src.tms_perturbed(@src.tms_sample_beta(30), noise=0.3, seed=3),
  ]
  let query = @src.tms_perturbed(@src.tms_sample_helix(30), noise=0.4, seed=7)
  let hits = @src.tm_neighbor_search(query, library, k=3)
  assert_eq(hits.length(), 3)
  // top-1 是螺旋成员之一
  assert_true(hits[0].index == 0 || hits[0].index == 2)
  assert_true(hits[0].tm > 0.85)
  assert_eq(hits[0].n_aligned, 30)
  // TM 降序
  let mut i = 1
  while i < 3 {
    assert_true(hits[i - 1].tm >= hits[i].tm)
    i = i + 1
  }
}

///|
test "tm_neighbor_search_empty_library" {
  let hits = @src.tm_neighbor_search(@src.tms_sample_helix(15), [], k=3)
  assert_eq(hits.length(), 0)
}

// --- AtomArray layer --------------------------------------------------------

///|
test "atomarray_ca_qpoints" {
  // 3 残基, 第 2 个无 CA
  let atoms : Array[@src.Atom] = [
    @src.Atom::new(
      name="CA",
      coord=@src.Vector3::new(0.0, 0.0, 0.0),
      resname="ALA",
      resseq=1,
      element="C",
    ),
    @src.Atom::new(
      name="N",
      coord=@src.Vector3::new(9.0, 9.0, 9.0),
      resname="GLY",
      resseq=2,
      element="N",
    ),
    @src.Atom::new(
      name="CA",
      coord=@src.Vector3::new(3.3, 0.0, 0.0),
      resname="GLY",
      resseq=3,
      element="C",
    ),
  ]
  let arr = @src.AtomArray::from_atoms(atoms)
  let cas = arr.ca_qpoints()
  assert_eq(cas.length(), 2)
  assert_true(@moonbit.assert_close_e6(cas[0].x, 0.0))
  assert_true(@moonbit.assert_close_e6(cas[1].x, 3.3))
}

///|
test "atomarray_tm_align_to" {
  let ref_arr = tms_make_ca_array(@src.tms_sample_helix(25))
  let mob_arr = tms_make_ca_array(
    @src.tms_perturbed(@src.tms_sample_helix(25), noise=0.2, seed=9),
  )
  let r = mob_arr.tm_align_to(ref_arr)
  assert_eq(r.n_aligned, 25)
  assert_eq(r.ref_len, 25)
  assert_eq(r.mob_len, 25)
  assert_true(r.tm_ref > 0.85)
  assert_true(r.iterations >= 0)
}

///|
test "atomarray_tm_similarity_and_clusters" {
  let list = [
    tms_make_ca_array(@src.tms_sample_helix(20)),
    tms_make_ca_array(@src.tms_sample_beta(20)),
    tms_make_ca_array(
      @src.tms_perturbed(@src.tms_sample_helix(20), noise=0.3, seed=1),
    ),
  ]
  let m = @src.AtomArray::tm_similarity_matrix(list)
  assert_eq(m.length(), 3)
  assert_true(@moonbit.assert_close_e6(m[0][0], 1.0))
  assert_true(m[0][2] > m[0][1])
  let c = @src.AtomArray::tm_fold_clusters(list, cutoff=0.5)
  assert_eq(c.clusters.length(), 2)
  assert_eq(c.labels[0], c.labels[2])
}

///|
test "atomarray_tm_search" {
  let query = tms_make_ca_array(
    @src.tms_perturbed(@src.tms_sample_helix(20), noise=0.1, seed=6),
  )
  let library = [
    tms_make_ca_array(@src.tms_sample_helix(20)),
    tms_make_ca_array(@src.tms_sample_beta(20)),
    tms_make_ca_array(
      @src.tms_perturbed(@src.tms_sample_helix(20), noise=0.25, seed=6),
    ),
  ]
  let hits = query.tm_search(library, k=2)
  assert_eq(hits.length(), 2)
  assert_true(hits[0].index == 0 || hits[0].index == 2)
  assert_true(hits[0].tm > 0.8)
}

// --- SVG --------------------------------------------------------------------

///|
test "tm_plot_fold_clusters_svg" {
  let structs = [
    @src.tms_perturbed(@src.tms_sample_helix(20), noise=0.3, seed=1),
    @src.tms_perturbed(@src.tms_sample_helix(20), noise=0.3, seed=2),
    @src.tms_sample_beta(20),
  ]
  let c = @src.tm_fold_clusters(structs, cutoff=0.5)
  let svg = @src.tm_plot_fold_clusters(c, names=["A1", "A2", "B1"])
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("fold clustering"))
  assert_true(svg.contains("stroke="))
  assert_true(svg.contains("TM-score"))
  assert_true(svg.contains("A1"))
}

///|
test "tm_plot_search_svg" {
  let library = [
    @src.tms_sample_helix(20),
    @src.tms_sample_beta(20),
  ]
  let hits = @src.tm_neighbor_search(@src.tms_sample_helix(20), library, k=2)
  let svg = @src.tm_plot_search(hits, query_name="4HHB_A")
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("neighbors of 4HHB_A"))
  assert_true(svg.contains("TM="))
  assert_true(svg.contains("0.5"))
}

///|
test "tm_plot_alignment_svg" {
  let h = @src.tms_sample_helix(25)
  let r = @src.tm_align(h, @src.tms_perturbed(h, noise=0.3, seed=4))
  let svg = @src.tm_plot_alignment(r, ref_name="1A", mob_name="1B")
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("polyline"))
  assert_true(svg.contains("d0="))
  // 空对齐不崩溃
  let empty = @src.tm_align([], h)
  let svg0 = @src.tm_plot_alignment(empty)
  assert_true(svg0.contains("<svg"))
}

///|
test "tm_plot_alignment_svg_empty_safe" {
  let h = @src.tms_sample_helix(10)
  let r = @src.tm_align(h, @src.tms_sample_beta(10))
  // 不同构象低相似对齐也可渲染
  let svg = @src.tm_plot_alignment(r)
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("polyline"))
}
