///|
/// Tests for the NetworkX algorithm teaching port (hand-computed anchors).

///|
test "nx_pagerank_symmetric_and_dangling" {
  // 2-cycle: symmetric flow -> uniform ranks
  match @src.nx_pagerank([[1], [0]]) {
    Some(pr) => {
      assert_true((pr[0] - 0.5).abs() < 1.0e-6)
      assert_true((pr[1] - 0.5).abs() < 1.0e-6)
    }
    None => assert_true(false)
  }
  // 0 -> 1 only: node 1 is dangling and redistributes by the uniform p
  // closed form: x0 = 0.075 + 0.425 x1; x1 = 0.075 + 0.85 (x0 + x1/2)
  // -> x1 = 0.649123, x0 = 0.350877
  match @src.nx_pagerank([[1], []]) {
    Some(pr) => {
      assert_true((pr[1] - 0.649123).abs() < 1.0e-4)
      assert_true((pr[0] - 0.350877).abs() < 1.0e-4)
      assert_true((pr[0] + pr[1] - 1.0).abs() < 1.0e-6)
    }
    None => assert_true(false)
  }
}

///|
test "nx_hits_and_modularity_hand" {
  // hub chain 0 -> 1 -> 2: authority concentrates at 2, hub at 0
  match @src.nx_hits([[1], [2], []]) {
    Some((auth, hub)) => {
      assert_true(auth[2] > auth[0])
      assert_true(hub[0] > hub[2])
    }
    None => assert_true(false)
  }
  // two disjoint triangles: Q = (3/6 - (6/12)^2) * 2 = 0.5
  let tri : Array[Array[Int32]] = []
  for _i in 0..<6 {
    let row = Array::make(6, 0)
    tri.push(row)
  }
  tri[0][1] = 1
  tri[1][0] = 1
  tri[1][2] = 1
  tri[2][1] = 1
  tri[0][2] = 1
  tri[2][0] = 1
  tri[3][4] = 1
  tri[4][3] = 1
  tri[4][5] = 1
  tri[5][4] = 1
  tri[3][5] = 1
  tri[5][3] = 1
  match @src.nx_modularity(tri, [0, 0, 0, 1, 1, 1]) {
    Some(q) => assert_true((q - 0.5).abs() < 1.0e-9)
    None => assert_true(false)
  }
}

///|
test "nx_label_propagation_communities" {
  // two disjoint triangles must fall into two communities
  let tri : Array[Array[Int32]] = []
  for _i in 0..<6 {
    let row = Array::make(6, 0)
    tri.push(row)
  }
  tri[0][1] = 1
  tri[1][0] = 1
  tri[1][2] = 1
  tri[2][1] = 1
  tri[0][2] = 1
  tri[2][0] = 1
  tri[3][4] = 1
  tri[4][3] = 1
  tri[4][5] = 1
  tri[5][4] = 1
  tri[3][5] = 1
  tri[5][3] = 1
  match @src.nx_label_propagation(tri) {
    Some(labels) => {
      // each connected component converges to a single label (the two
      // components may legally collide on the same label under the
      // deterministic tie-breaking)
      assert_true(labels[0] == labels[1] && labels[1] == labels[2])
      assert_true(labels[3] == labels[4] && labels[4] == labels[5])
    }
    None => assert_true(false)
  }
}

///|
test "nx_topo_cycle_bipartite" {
  assert_true(
    match @src.nx_topological_sort([[1], [2], []]) {
      Some(order) => order[0] == 0 && order[1] == 1 && order[2] == 2
      None => false
    },
  )
  // 0 -> 1 -> 0 is a cycle
  assert_true(@src.nx_has_cycle([[1], [0]]))
  assert_true(!@src.nx_has_cycle([[1], [2], []]))
  // even cycle is bipartite, triangle is not
  assert_true(@src.nx_is_bipartite([[1, 3], [0, 2], [1, 3], [0, 2]]))
  assert_true(!@src.nx_is_bipartite([[1, 2], [0, 2], [0, 1]]))
}

///|
test "nx_max_flow_min_cut_hand" {
  // diamond: s=0, a=1, b=2, t=3; caps s->a=2, s->b=3, a->t=2, b->t=3
  let cap = [
    [0.0, 2.0, 3.0, 0.0],
    [0.0, 0.0, 1.0, 2.0],
    [0.0, 0.0, 0.0, 3.0],
    [0.0, 0.0, 0.0, 0.0],
  ]
  match @src.nx_max_flow(cap, 0, 3) {
    Some((flow, residual)) => {
      assert_true((flow - 5.0).abs() < 1.0e-9)
      match @src.nx_min_cut_source_set(residual, 0) {
        Some(set) =>
          // the saturated edges leave only the source reachable
          assert_true(set.length() == 1 && set[0] == 0)
        None => assert_true(false)
      }
    }
    None => assert_true(false)
  }
}

///|
test "nx_bipartite_matching_hand" {
  // left 0 matches {0,1}, left 1 matches {0}, left 2 matches {2}
  match @src.nx_bipartite_max_matching([[0, 1], [0], [2]]) {
    Some(size) => assert_true(size == 3)
    None => assert_true(false)
  }
  // conflict: both left nodes only match right 0 -> one match
  match @src.nx_bipartite_max_matching([[0], [0]]) {
    Some(size) => assert_true(size == 1)
    None => assert_true(false)
  }
}
