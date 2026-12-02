///|
/// Tests for the P2-31 CSR-backed BondList.

///|
fn bl_has(values : Array[Int32], value : Int32) -> Bool {
  for x in values {
    if x == value {
      return true
    }
  }
  false
}

///|
fn bl_same_set(a : Array[Int32], b : Array[Int32]) -> Bool {
  if a.length() != b.length() {
    return false
  }
  for x in a {
    if !bl_has(b, x) {
      return false
    }
  }
  for x in b {
    if !bl_has(a, x) {
      return false
    }
  }
  true
}

///|
fn bl_sample() -> @src.BondList {
  let bl = @src.BondList::new(n_atoms=6)
  let bl = bl.add(0, 1)
  let bl = bl.add(1, 2)
  let bl = bl.add(2, 3)
  let bl = bl.add(3, 4)
  let bl = bl.add(2, 5)
  bl
}

///|
test "p2_31_neighbors_use_csr_degrees" {
  let bl = bl_sample()
  assert_eq(bl.len(), 5)
  assert_true(bl_same_set(bl.get_neighbors(0), [1]))
  assert_true(bl_same_set(bl.get_neighbors(2), [1, 3, 5]))
  assert_true(bl_same_set(bl.get_neighbors(4), [3]))
  assert_eq(bl.get_neighbors(0).length(), 1)
  assert_eq(bl.get_neighbors(-1).length(), 0)
  assert_eq(bl.get_neighbors(6).length(), 0)
}

///|
test "p2_31_bond_queries_and_types" {
  let bl = bl_sample()
  assert_true(bl.are_bonded(0, 1))
  assert_true(bl.are_bonded(1, 0))
  assert_false(bl.are_bonded(0, 2))
  assert_false(bl.are_bonded(-1, 0))
  assert_false(bl.are_bonded(0, 99))
  let typed = bl.add(4, 5, bond_type=@src.bond_type_double())
  match typed.get_bond_type(5, 4) {
    Some(t) => assert_eq(t.to_string(), "DOUBLE")
    None => abort("missing bond type")
  }
  match typed.get_bond_type(0, 1) {
    Some(t) => assert_eq(t.to_string(), "SINGLE")
    None => abort("missing bond type")
  }
  assert_true(typed.get_bond_type(0, 2) is None)
}

///|
test "p2_31_connectivity_components" {
  let bl = @src.BondList::new(n_atoms=6)
  let bl = bl.add(0, 1)
  let bl = bl.add(1, 2)
  let bl = bl.add(3, 4)
  let bl = bl.add(4, 5)
  assert_true(bl_same_set(bl.find_connected(0), [0, 1, 2]))
  assert_true(bl_same_set(bl.find_connected(5), [3, 4, 5]))
  assert_eq(bl.count_components(), 2)
}

///|
test "p2_31_from_bonds_matches_add" {
  let added = @src.BondList::new(n_atoms=4)
  let added = added.add(0, 1)
  let added = added.add(2, 3)
  let bonds : Array[@src.Bond] = [
    @src.Bond::new(atom1=0, atom2=1),
    @src.Bond::new(atom1=2, atom2=3),
  ]
  let bulk = @src.BondList::from_bonds(n_atoms=4, bonds~)
  assert_eq(bulk.len(), added.len())
  assert_true(bl_same_set(bulk.get_neighbors(0), added.get_neighbors(0)))
  assert_true(bl_same_set(bulk.get_neighbors(3), added.get_neighbors(3)))
  assert_eq(bulk.count_components(), 2)
}

///|
test "p2_31_add_invalidates_cached_csr" {
  let bl = bl_sample()
  let first = bl.get_neighbors(0)
  assert_eq(first.length(), 1)
  let extended = bl.add(0, 5)
  assert_eq(extended.get_neighbors(0).length(), 2)
  assert_true(bl_same_set(extended.get_neighbors(0), [1, 5]))
  assert_eq(bl.get_neighbors(0).length(), 1)
}

///|
test "p2_31_large_chain_traversal" {
  let n = 5000
  let bonds : Array[@src.Bond] = Array(capacity=n - 1)
  for i = 0; i < n - 1; i = i + 1 {
    bonds.push(@src.Bond::new(atom1=i, atom2=i + 1))
  }
  let bl = @src.BondList::from_bonds(n_atoms=n, bonds~)
  assert_eq(bl.len(), n - 1)
  assert_eq(bl.get_neighbors(2500).length(), 2)
  assert_true(bl.are_bonded(0, 1))
  assert_false(bl.are_bonded(0, 2))
  assert_eq(bl.find_connected(0).length(), n)
  assert_eq(bl.count_components(), 1)
}

///|
test "p2_31_rotatable_bonds_still_correct" {
  let bl = bl_sample()
  let rotatable = bl.find_rotatable_bonds()
  assert_eq(rotatable.length(), 2)
  let chain = @src.BondList::new(n_atoms=4)
  let chain = chain.add(0, 1)
  let chain = chain.add(2, 1)
  let chain = chain.add(2, 3)
  assert_eq(chain.find_rotatable_bonds().length(), 1)
}
