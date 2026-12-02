///|
/// Tests for Q1 (i8/u8 full 64-bit), Q2 (hetero/atom_id/ins_code annotations),
/// and Q3 (Fortran-order NPY reordering).

///|
let q1_npy_i8 = "k05VTVBZAQB2AHsnZGVzY3InOiAnPGk4JywgJ2ZvcnRyYW5fb3JkZXInOiBGYWxzZSwgJ3NoYXBlJzogKDMsKSwgfSAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgIAoA8gUqAQAAAP3/////////AQAAAAEAAAA="

///|
let q3_npy_fortran = "k05VTVBZAQB2AHsnZGVzY3InOiAnPGk0JywgJ2ZvcnRyYW5fb3JkZXInOiBUcnVlLCAnc2hhcGUnOiAoMiwgMyksIH0gICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgIAoBAAAABAAAAAIAAAAFAAAAAwAAAAYAAAA="

///|
test "Q1: i8 keeps full 64-bit values" {
  let arr = @src.npy_parse(@src.base64_decode(q1_npy_i8)) catch {
    _ => abort("q1 parse")
  }
  let values = arr.to_doubles() catch { _ => abort("q1 doubles") }
  assert_eq(values.length(), 3)
  assert_true((values[0] - 5000000000.0).abs() < 1.0)
  assert_true((values[1] + 3.0).abs() < 0.000001)
  assert_true((values[2] - 4294967297.0).abs() < 1.0)
}

///|
test "Q3: Fortran order reordered to C order" {
  let arr = @src.npy_parse(@src.base64_decode(q3_npy_fortran)) catch {
    _ => abort("q3 parse")
  }
  assert_true(arr.fortran_order())
  let values = arr.to_ints() catch { _ => abort("q3 ints") }
  assert_eq(values.length(), 6)
  assert_eq(values[0], 1)
  assert_eq(values[1], 2)
  assert_eq(values[2], 3)
  assert_eq(values[3], 4)
  assert_eq(values[4], 5)
  assert_eq(values[5], 6)
}

///|
test "Q2: hetero/atom_id/ins_code annotations round-trip" {
  let atoms = [
    @src.Atom::new(
      name="N",
      coord=@src.Vector3::new(0.0, 0.0, 0.0),
      resname="ALA",
      chainid='A',
      resseq=1,
      element="N",
    ),
    @src.Atom::new(
      name="C",
      coord=@src.Vector3::new(1.0, 0.0, 0.0),
      resname="ALA",
      chainid='A',
      resseq=1,
      element="C",
    ),
  ]
  let array = @src.AtomArray::from_atoms(atoms)
  array.set_annotation_bool("hetero", [true, false])
  array.set_annotation_int("atom_id", [10, 20])
  array.set_annotation_char("ins_code", ['A', ' '])
  let content = @src.npz_save_atom_array(array)
  let back = @src.npz_load_atom_array(content) catch { _ => abort("q2 load") }
  let back_hetero = back.get_annotation_bool("hetero").unwrap()
  assert_eq(back_hetero.length(), 2)
  assert_true(back_hetero[0])
  assert_false(back_hetero[1])
  let back_ids = back.get_annotation_int("atom_id").unwrap()
  assert_eq(back_ids[1], 20)
  let back_ins = back.get_annotation_char("ins_code").unwrap()
  assert_eq(back_ins[0], 'A')
}
