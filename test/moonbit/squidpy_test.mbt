///|
/// Tests for the squidpy teaching port (hand-computed anchors).

///|
test "sq_spatial_neighbors_knn_union" {
  let coords = [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (5.0, 5.0)]
  let r = match @src.sq_gr_spatial_neighbors(coords, @src.Knn(1)) {
    Some(v) => v
    None => {
      assert_true(false)
      abort("unreachable")
    }
  }
  // k=1 votes: 0->1, 1->0, 2->0, 3->1 (tie 1 vs 2 broken by index);
  // the union-symmetric adjacency adds the reverse direction of each vote
  assert_true(r.adjacency[0].length() == 2) // 1 (own vote) + 2 (2's vote)
  let has = fn(row : Array[Int32], v : Int32) -> Bool {
    let mut ok = false
    for x in row {
      if x == v {
        ok = true
        break
      }
    }
    ok
  }
  assert_true(has(r.adjacency[0], 1))
  assert_true(has(r.adjacency[0], 2))
  assert_true(has(r.adjacency[3], 1))
  assert_true(r.adjacency[3].length() == 1)
  // distances for pair (0,1) are 1.0
  let mut d01 = -1.0
  for i in 0..<r.adjacency[0].length() {
    if r.adjacency[0][i] == 1 {
      d01 = r.distances[0][i]
    }
  }
  assert_true((d01 - 1.0).abs() < 1.0e-9)
}

///|
test "sq_spatial_neighbors_radius_and_diag" {
  let coords = [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (5.0, 5.0)]
  let plain = match @src.sq_gr_spatial_neighbors(coords, @src.Radius(1.5)) {
    Some(v) => v
    None => {
      assert_true(false)
      abort("unreachable")
    }
  }
  // pairs within 1.5: (0,1)=1, (0,2)=1.4142, (1,2)=1.4142
  assert_true(plain.adjacency[0].length() == 2)
  assert_true(plain.adjacency[1].length() == 2)
  assert_true(plain.adjacency[2].length() == 2)
  assert_true(plain.adjacency[3].length() == 0)
  let diag = match
    @src.sq_gr_spatial_neighbors(coords, @src.Radius(1.5), set_diag=true) {
    Some(v) => v
    None => {
      assert_true(false)
      abort("unreachable")
    }
  }
  assert_true(diag.adjacency[3].length() == 1)
  assert_true(diag.adjacency[3][0] == 3)
}

///|
test "sq_spatial_neighbors_delaunay_inner_point" {
  let coords = [(0.0, 0.0), (2.0, 0.0), (0.0, 2.0), (0.5, 0.5)]
  let r = match @src.sq_gr_spatial_neighbors(coords, @src.Delaunay) {
    Some(v) => v
    None => {
      assert_true(false)
      abort("unreachable")
    }
  }
  let has = fn(row : Array[Int32], v : Int32) -> Bool {
    let mut ok = false
    for x in row {
      if x == v {
        ok = true
        break
      }
    }
    ok
  }
  // the inner point triangulates to all three hull vertices
  assert_true(has(r.adjacency[3], 0))
  assert_true(has(r.adjacency[3], 1))
  assert_true(has(r.adjacency[3], 2))
  // hull edges of the outer triangle
  assert_true(has(r.adjacency[0], 1))
  assert_true(has(r.adjacency[0], 2))
  assert_true(has(r.adjacency[1], 2))
}

///|
test "sq_centrality_paths_and_triangle" {
  // triangle
  let tri = [[1, 2], [0, 2], [0, 1]]
  let deg = @src.sq_gr_degree_centrality(tri)
  assert_true((deg[0] - 1.0).abs() < 1.0e-12) // 2/(3-1)
  let clu = @src.sq_gr_clustering_coefficient(tri)
  for v in clu {
    assert_true((v - 1.0).abs() < 1.0e-12)
  }
  // path 0-1-2
  let path = [[1], [0, 2], [1]]
  let bet = @src.sq_gr_betweenness_centrality(path)
  // networkx path_graph(3): the middle node lies on the single shortest
  // 0-2 path; the undirected standardization gives raw*1/((n-1)(n-2)) = 1
  assert_true((bet[1] - 1.0).abs() < 1.0e-12)
  assert_true(bet[0].abs() < 1.0e-12)
  let clo = @src.sq_gr_closeness_centrality(path)
  // node 0: (3-1)/3 * (3-1)/(3-1) = 2/3
  assert_true((clo[0] - 2.0 / 3.0).abs() < 1.0e-12)
}

///|
test "sq_interaction_and_centrality_scores" {
  let tri = [[1], [0, 2], [1]]
  let labels = ["A", "A", "B"]
  let (counts, classes) = @src.sq_gr_interaction_matrix(tri, labels)
  assert_true(classes.length() == 2)
  assert_true(classes[0] == "A" && classes[1] == "B")
  // edges 0-1 (A-A, both directions) and 1-2 (A-B, one directed entry each)
  assert_true((counts[0][0] - 2.0).abs() < 1.0e-12)
  assert_true((counts[0][1] - 1.0).abs() < 1.0e-12)
  assert_true((counts[1][1] - 0.0).abs() < 1.0e-12)
  let scores = @src.sq_gr_centrality_scores(tri, labels)
  match scores.get("A") {
    Some((d, _c, _b, k)) => {
      // cells 0 and 1: degrees 1 and 2 -> mean 1.5 -> /2 = 0.75
      assert_true((d - 0.75).abs() < 1.0e-12)
      assert_true((k - 0.0).abs() < 1.0e-12)
    }
    None => assert_true(false)
  }
}

///|
test "sq_nhood_enrichment_structure" {
  let tri = [[1], [0, 2], [1]]
  let labels = ["A", "A", "B"]
  match @src.sq_gr_nhood_enrichment(tri, labels, n_perms=100) {
    Some((counts, zscore, classes)) => {
      assert_true(classes.length() == 2)
      assert_true((counts[0][0] - 2.0).abs() < 1.0e-12)
      // z-scores are finite
      for a in 0..<2 {
        for b in 0..<2 {
          assert_true(!zscore[a][b].is_nan())
        }
      }
    }
    None => assert_true(false)
  }
}

///|
test "sq_co_occurrence_two_labels" {
  let coords = [(0.0, 0.0), (1.0, 0.0), (3.0, 0.0)]
  let labels = ["A", "A", "B"]
  match
    @src.sq_gr_co_occurrence(coords, labels, interval=@src.SqCoVals([1.5, 4.0])) {
    Some((occ, interval, classes)) => {
      assert_true(classes.length() == 2)
      assert_true(interval.length() == 2)
      // counting thresholds are interval[1:] -> only r = 4.0
      // counts[A][A] = ordered pairs among {(0,0),(1,0)} with d<=4 minus 2
      // self pairs = 2; counts[A][B] = 2; counts[B][A] = 2; counts[B][B] = 0-1? B has 1
      // point: only the self pair at distance 0, minus 1 -> 0
      // row_sums[c]=sum_i counts[i][c]; probs; occ[c][i]=counts[i][c]/(row_sums[c]*probs[c])
      // at r=4: counts[A][A]=2, counts[A][B]=2, counts[B][A]=2, counts[B][B]=0
      // row_sums[A]=4, row_sums[B]=2; probs[A]=4/6, probs[B]=2/6
      // occ[c][i] = counts[i][c] / (row_sums[c] * probs[c]):
      // occ[A][A]=2/(4*4/6)=0.75; occ[A][B]=counts[B][A]/(4*4/6)=0.75;
      // occ[B][A]=counts[A][B]/(2*2/6)=3.0; occ[B][B]=0
      assert_true((occ[0][0][0] - 0.75).abs() < 1.0e-9)
      assert_true((occ[0][1][0] - 0.75).abs() < 1.0e-9)
      assert_true((occ[1][0][0] - 3.0).abs() < 1.0e-9)
      assert_true((occ[1][1][0] - 0.0).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
}

///|
test "sq_ripley_structure_small" {
  let coords = [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0)]
  let labels = ["A", "A", "A", "A"]
  match
    @src.sq_gr_ripley(
      coords,
      labels,
      mode="L",
      n_simulations=5,
      n_observations=50,
      n_steps=10,
    ) {
    Some(r) => {
      assert_true(r.mode == "L")
      assert_true(r.bins[0] == 0.0)
      assert_true(r.labels.length() == 1)
      // L(0) = 0: no non-self pairs within distance 0
      assert_true(r.stat[0][0].abs() < 1.0e-12)
      // p-values folded into [0, 0.5]
      for b in 0..<r.pvalues[0].length() {
        assert_true(r.pvalues[0][b] >= 0.0 && r.pvalues[0][b] <= 0.5 + 1.0e-12)
      }
    }
    None => assert_true(false)
  }
}

///|
test "sq_ripley_g_starts_at_zero" {
  let coords = [(0.0, 0.0), (2.0, 0.0), (5.0, 5.0)]
  let labels = ["A", "A", "B"]
  match
    @src.sq_gr_ripley(
      coords,
      labels,
      mode="G",
      n_simulations=3,
      n_observations=20,
      n_steps=8,
    ) {
    Some(r) => {
      assert_true(r.labels.length() == 2)
      // G for cluster A: distance 0 does not occur (query points are
      // outside the cluster)
      assert_true(r.stat[0][0] == 0.0)
    }
    None => assert_true(false)
  }
}

///|
test "sq_autocorr_moran_uniform_complete_graph" {
  // 4-node path graph 0-1-2-3, unnormalized weights (transformation=false)
  let n = 4
  let w = []
  for _i in 0..<n {
    w.push(Array::make(n, 0.0))
  }
  w[0][1] = 1.0
  w[1][0] = 1.0
  w[1][2] = 1.0
  w[2][1] = 1.0
  w[2][3] = 1.0
  w[3][2] = 1.0
  let vals = [[1.0], [2.0], [3.0], [4.0]]
  match
    @src.sq_gr_spatial_autocorr(
      w,
      vals,
      mode="moran",
      transformation=false,
      n_perms=0,
    ) {
    Some(r) => {
      // I = (n/s0) * sum_ij w_ij z_i z_j / sum z^2, z = [-1.5,-0.5,0.5,1.5]
      // num = 2*(0.75 - 0.25 + 0.75) = 2.5; s0 = 6; den = 5
      // I = (4/6)*(2.5/5) = 1/3
      assert_true((r.score[0] - 1.0 / 3.0).abs() < 1.0e-9)
      // expected = -1/(n-1) = -1/3; Cliff & Ord variance with
      // s1 = 12, s2 = 40, s0 = 6: V = 140/540 - 1/9 = 0.148148
      // z = (2/3)/sqrt(V) = 1.73205 -> one-tailed p = 1 - Phi(1.73205)
      let v = 140.0 / 540.0 - 1.0 / 9.0
      let z = 2.0 / 3.0 / @math.pow(v, 0.5)
      // p must match the one-tailed normal tail of z (< 0.05, > 0.04)
      assert_true(r.pval_norm[0] > 0.0 && r.pval_norm[0] < 0.05)
      // monotone consistency: larger z gives smaller p; z = 1.732
      // corresponds to p in (0.040, 0.044) under the A&S erf approximation
      assert_true(r.pval_norm[0] > 0.040 && r.pval_norm[0] < 0.044)
      let _ = z
    }
    None => assert_true(false)
  }
}

///|
test "sq_autocorr_permutation_and_geary" {
  let n = 4
  let w = []
  for _i in 0..<n {
    w.push(Array::make(n, 0.0))
  }
  for i in 0..<n {
    for j in 0..<n {
      if i != j {
        w[i][j] = 1.0
      }
    }
  }
  let vals = [[1.0], [2.0], [3.0], [4.0]]
  match
    @src.sq_gr_spatial_autocorr(
      w,
      vals,
      mode="geary",
      transformation=false,
      n_perms=50,
    ) {
    Some(r) => {
      // Geary's C: num = sum_ij w (v_i - v_j)^2 = 2 * (1+4+9+1+4+1) = 40
      // (ordered pairs); den = sum z^2 = 5; s0 = 12
      // C = ((4-1)/(2*12)) * 40/5 = (3/24)*8 = 1.0 (zero spatial structure
      // on a complete graph, matching the permutation null expectation)
      assert_true((r.score[0] - 1.0).abs() < 1.0e-9)
      assert_true(r.pval_sim[0] > 0.0 && r.pval_sim[0] <= 1.0)
      assert_true(!r.pval_z_sim[0].is_nan())
    }
    None => assert_true(false)
  }
}

///|
test "sq_image_features_and_segment" {
  // 2x2 grayscale checker
  let px : Array[Array[Array[Double]]] = [[[0.0], [1.0]], [[1.0], [0.0]]]
  let img = match @src.sq_im_image(px) {
    Some(v) => v
    None => {
      assert_true(false)
      abort("unreachable")
    }
  }
  match
    @src.sq_im_calculate_image_features(img, features=["summary", "histogram"]) {
    Some(f) => {
      // summary (1 channel) over values {0, 0, 1, 1}:
      // mean=0.5, std=0.5, q25=0 (interpolated at pos 0.75), q75=1.0
      assert_true((f[0] - 0.5).abs() < 1.0e-12)
      assert_true((f[1] - 0.5).abs() < 1.0e-12)
      assert_true((f[2] - 0.0).abs() < 1.0e-12)
      assert_true((f[3] - 1.0).abs() < 1.0e-12)
      // histogram: two 0.0 and two 1.0 values -> bins 0 and 9 at 0.5 each
      assert_true((f[4] - 0.5).abs() < 1.0e-12)
      assert_true((f[4 + 9] - 0.5).abs() < 1.0e-12)
    }
    None => assert_true(false)
  }
  // texture: contrast on the checker (0-1 pairs at distance 1)
  match @src.sq_im_calculate_image_features(img, features=["texture"]) {
    Some(f) =>
      // grayscale 1.0 quantizes to level 7 (8 levels); the 4 axis offsets
      // yield 6 valid co-occurrence pairs: [0,7] twice, [7,0] twice,
      // [0,0] once, [7,7] once -> p(0,7)=p(7,0)=1/3
      // contrast = 2 * (1/3) * (0-7)^2 = 2*49/3 = 32.666...
      assert_true((f[0] - 2.0 * 49.0 / 3.0).abs() < 1.0e-9)
    None => assert_true(false)
  }
  // segmentation: three foreground pixels form one component
  let px2 : Array[Array[Array[Double]]] = [[[1.0], [1.0]], [[0.0], [1.0]]]
  let img2 = match @src.sq_im_image(px2) {
    Some(v) => v
    None => {
      assert_true(false)
      abort("unreachable")
    }
  }
  let labels = @src.sq_im_segment(img2, threshold=0.5)
  assert_true(labels[0][0] == 1)
  assert_true(labels[0][1] == 1)
  assert_true(labels[1][0] == 0)
  assert_true(labels[1][1] == 1)
}
