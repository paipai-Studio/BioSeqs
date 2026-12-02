///|
/// Tests for the P2-34 Substructure view.

///|
let substructure_pdb : String = "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 10.00           N\n" +
  "ATOM      2  CA  ALA A   1       1.500   0.000   0.000  1.00 10.00           C\n" +
  "ATOM      3  CA  GLY A   2       3.000   0.000   0.000  1.00 10.00           C\n" +
  "END\n"

///|
fn substructure_accepts_index(index : Int32) -> Bool {
  let array = @src.load_structure(substructure_pdb, format="pdb") catch {
    _ => return false
  }
  let _ = array.substructure([index]) catch { _ => return false }
  true
}

///|
test "p2_34_view_reads_selected_atoms" {
  let array = @src.load_structure(substructure_pdb, format="pdb") catch {
    _ => abort("load pdb")
  }
  let view = array.substructure([0, 2]) catch { _ => abort("substructure") }
  assert_eq(view.len(), 2)
  assert_eq(view.get_indices(), [0, 2])
  assert_eq(view.get_atom_name(0), "N")
  assert_eq(view.get_atom_name(1), "CA")
  assert_eq(view.get_res_name(1), "GLY")
  assert_eq(view.get_chain_id(0), 'A')
  assert_eq(view.get_res_id(1), 2)
  assert_eq(view.get_element(0), "N")
  assert_eq(view.get_coord(1).x, 3.0)
}

///|
test "p2_34_view_writes_through_to_parent" {
  let array = @src.load_structure(substructure_pdb, format="pdb") catch {
    _ => abort("load pdb")
  }
  let view = array.substructure([0, 2]) catch { _ => abort("substructure") }
  view.set_coord(0, @src.Vector3::new(9.0, 8.0, 7.0)) catch {
    _ => abort("set_coord")
  }
  assert_eq(array.coords[0].x, 9.0)
  assert_eq(array.coords[0].y, 8.0)
  assert_eq(array.coords[2].x, 3.0)
  view.update_coords([
    @src.Vector3::new(1.0, 1.0, 1.0),
    @src.Vector3::new(2.0, 2.0, 2.0),
  ]) catch {
    _ => abort("update_coords")
  }
  assert_eq(array.coords[0].z, 1.0)
  assert_eq(array.coords[2].z, 2.0)
}

///|
test "p2_34_materialise_copy_and_filter" {
  let array = @src.load_structure(substructure_pdb, format="pdb") catch {
    _ => abort("load pdb")
  }
  let view = array.substructure([0, 1, 2]) catch { _ => abort("substructure") }
  let copy = view.to_atom_array()
  assert_eq(copy.len(), 3)
  copy.coords[0] = @src.Vector3::new(5.0, 5.0, 5.0)
  assert_eq(array.coords[0].x, 0.0)
  let filtered = view.filter([true, false, true]) catch { _ => abort("filter") }
  assert_eq(filtered.len(), 2)
  assert_eq(filtered.get_indices(), [0, 2])
  assert_eq(filtered.to_atom_array().len(), 2)
}

///|
test "p2_34_bounds_are_validated" {
  assert_true(substructure_accepts_index(0))
  assert_true(substructure_accepts_index(2))
  assert_false(substructure_accepts_index(-1))
  assert_false(substructure_accepts_index(3))
  let array = @src.load_structure(substructure_pdb, format="pdb") catch {
    _ => abort("load pdb")
  }
  let view = array.substructure([0]) catch { _ => abort("substructure") }
  let mut rejected = false
  let _ = view.update_coords([
    @src.Vector3::new(1.0, 0.0, 0.0),
    @src.Vector3::new(2.0, 0.0, 0.0),
  ]) catch {
    _ => rejected = true
  }
  assert_true(rejected)
}
