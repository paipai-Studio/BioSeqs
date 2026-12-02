///|
/// Regression tests for bf3_graph.mbt.

///|
test "bf3_overlap_graph: only same-chrom overlaps become edges" {
  let intervals = [("chr1", 0, 10), ("chr1", 5, 15), ("chr2", 0, 10)]
  let edges = @src.bf3_overlap_graph(intervals)
  assert_eq(edges.length(), 1)
  assert_eq(edges[0].from_idx, 0)
  assert_eq(edges[0].to_idx, 1)
  assert_eq(edges[0].overlap_start, 5)
  assert_eq(edges[0].overlap_end, 10)
  assert_eq(edges[0].overlap_length, 5)
}

///|
test "bf3_connected_components: chains merge, chromosomes stay separate" {
  let intervals = [
    ("chr1", 0, 10),
    ("chr1", 5, 15),
    ("chr1", 14, 20),
    ("chr2", 0, 5),
  ]
  let comps = @src.bf3_connected_components(intervals)
  assert_eq(comps.length(), 2)
  let mut chain = false
  let mut singleton = false
  for c in comps {
    if c.size == 3 {
      chain = true
      assert_eq(c.members.length(), 3)
    }
    if c.size == 1 {
      singleton = true
    }
  }
  assert_true(chain)
  assert_true(singleton)
}

///|
test "bf3_overlap_matrix: boolean and weighted matrices" {
  let a = [("chr1", 0, 10)]
  let b = [("chr1", 5, 15), ("chr2", 0, 5)]
  let matrix = @src.bf3_overlap_matrix(a, b)
  assert_eq(matrix.length(), 1)
  assert_eq(matrix[0].length(), 2)
  assert_true(matrix[0][0])
  assert_true(!matrix[0][1])
  let weighted = @src.bf3_overlap_matrix_weighted(a, b)
  assert_eq(weighted[0][0], 5)
  assert_eq(weighted[0][1], 0)
}
