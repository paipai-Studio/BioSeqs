///|
/// Tests for the P2-32 NPZ / NPY batch.

///|
fn npz_test_close(a : Double, b : Double) -> Bool {
  let d = a - b
  let abs = if d < 0.0 { -d } else { d }
  abs < 0.001
}

///|
let npz_test_pdb : String = "ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 12.79           N\n" +
  "ATOM      2  CA  ALA A   1      10.200   6.900  -6.000  1.00 13.00           C\n" +
  "ATOM      3  CA  GLY B   2      12.000   7.000  -5.000  1.00 14.00           C\n" +
  "END\n"

///|
let npz_test_deflate_archive : String = "\u{0050}\u{004b}\u{0003}\u{0004}\u{0014}\u{0000}\u{0000}\u{0000}\u{0008}\u{0000}\u{0000}\u{0000}\u{0021}\u{0000}\u{003d}\u{001d}" +
  "\u{003e}\u{006b}\u{0058}\u{0000}\u{0000}\u{0000}\u{0068}\u{0000}\u{0000}\u{0000}\u{000a}\u{0000}\u{0000}\u{0000}\u{0063}\u{006f}" +
  "\u{006f}\u{0072}\u{0064}\u{0073}\u{002e}\u{006e}\u{0070}\u{0079}\u{009b}\u{00ec}\u{0017}\u{00ea}\u{001b}\u{0010}\u{00c9}\u{00c8}" +
  "\u{00e0}\u{00c6}\u{0050}\u{00ad}\u{009e}\u{0092}\u{005a}\u{009c}\u{005c}\u{00a4}\u{006e}\u{00a5}\u{00a0}\u{006e}\u{0093}\u{0066}" +
  "\u{00a2}\u{00ae}\u{00a3}\u{00a0}\u{009e}\u{0096}\u{005f}\u{0054}\u{0052}\u{0094}\u{0098}\u{0017}\u{009f}\u{005f}\u{0094}\u{0092}" +
  "\u{000a}\u{0012}\u{0077}\u{004b}\u{00cc}\u{0029}\u{004e}\u{0005}\u{008a}\u{0017}\u{0067}\u{0024}\u{0016}\u{00a4}\u{0002}\u{00f9}" +
  "\u{001a}\u{0046}\u{003a}\u{000a}\u{00c6}\u{009a}\u{003a}\u{000a}\u{00b5}\u{000a}\u{0070}\u{00c0}\u{00c5}\u{00c0}\u{00d0}\u{0060}" +
  "\u{00cf}\u{00c0}\u{00c0}\u{00e0}\u{0000}\u{0044}\u{0040}\u{00dc}\u{0000}\u{00c4}\u{000b}\u{0080}\u{00f8}\u{0080}\u{0003}\u{0000}" +
  "\u{0050}\u{004b}\u{0001}\u{0002}\u{0014}\u{0000}\u{0014}\u{0000}\u{0000}\u{0000}\u{0008}\u{0000}\u{0000}\u{0000}\u{0021}\u{0000}" +
  "\u{003d}\u{001d}\u{003e}\u{006b}\u{0058}\u{0000}\u{0000}\u{0000}\u{0068}\u{0000}\u{0000}\u{0000}\u{000a}\u{0000}\u{0000}\u{0000}" +
  "\u{0000}\u{0000}\u{0000}\u{0000}\u{0000}\u{0000}\u{0000}\u{0000}\u{0000}\u{0000}\u{0000}\u{0000}\u{0000}\u{0000}\u{0063}\u{006f}" +
  "\u{006f}\u{0072}\u{0064}\u{0073}\u{002e}\u{006e}\u{0070}\u{0079}\u{0050}\u{004b}\u{0005}\u{0006}\u{0000}\u{0000}\u{0000}\u{0000}" +
  "\u{0001}\u{0000}\u{0001}\u{0000}\u{0038}\u{0000}\u{0000}\u{0000}\u{0080}\u{0000}\u{0000}\u{0000}\u{0000}\u{0000}"

///|
test "p2_32_npy_float32_roundtrip" {
  let npy = @src.npy_build_float32([2, 3], [1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
  let arr = @src.npy_parse(npy) catch { _ => abort("npy_parse") }
  assert_eq(arr.descr(), "<f4")
  assert_eq(arr.shape(), [2, 3])
  assert_eq(arr.element_count(), 6)
  let values = arr.to_doubles() catch { _ => abort("to_doubles") }
  assert_eq(values.length(), 6)
  assert_true(npz_test_close(values[0], 1.0))
  assert_true(npz_test_close(values[5], 6.0))
}

///|
test "p2_32_npy_unicode_roundtrip" {
  let npy = @src.npy_build_unicode([3], ["CA", "N", "OG1"])
  let arr = @src.npy_parse(npy) catch { _ => abort("npy_parse") }
  assert_eq(arr.descr(), "<U3")
  let values = arr.to_strings() catch { _ => abort("to_strings") }
  assert_eq(values, ["CA", "N", "OG1"])
}

///|
test "p2_32_npz_stored_roundtrip" {
  let entries : Array[(String, String)] = [
    ("coords", @src.npy_build_float32([1, 3], [1.5, 2.5, 3.5])),
    ("res_id", @src.npy_build_int32([1], [7])),
  ]
  let archive = @src.npz_build(entries)
  let parsed = @src.npz_parse(archive) catch { _ => abort("npz_parse") }
  assert_eq(parsed.names(), ["coords", "res_id"])
  let coords = parsed.get("coords").unwrap()
  let coord_values = coords.to_doubles() catch { _ => abort("to_doubles") }
  assert_true(npz_test_close(coord_values[2], 3.5))
  let ids = parsed.get("res_id").unwrap().to_ints() catch {
      _ => abort("to_ints")
    }
  assert_eq(ids, [7])
  assert_true(parsed.get("missing").is_none())
}

///|
test "p2_32_npz_deflate_entry" {
  let parsed = @src.npz_parse(npz_test_deflate_archive) catch {
    _ => abort("npz_parse deflate")
  }
  let coords = parsed.get("coords").unwrap()
  assert_eq(coords.shape(), [2, 3])
  let values = coords.to_doubles() catch { _ => abort("to_doubles") }
  assert_true(npz_test_close(values[5], 6.0))
}

///|
test "p2_32_atom_array_roundtrip" {
  let array = @src.load_structure(npz_test_pdb, format="pdb") catch {
    _ => abort("load pdb")
  }
  let saved = @src.save_structure(array, format="npz") catch {
    _ => abort("save npz")
  }
  let back = @src.load_structure(saved, format="npz") catch {
    _ => abort("load npz")
  }
  assert_eq(back.len(), array.len())
  assert_true(npz_test_close(back.coords[0].x, array.coords[0].x))
  assert_true(npz_test_close(back.coords[2].z, array.coords[2].z))
  assert_eq(back.names, array.names)
  assert_eq(back.res_names, array.res_names)
  assert_eq(back.chain_ids, array.chain_ids)
  assert_eq(back.res_ids, array.res_ids)
  assert_eq(back.elements, array.elements)
}

///|
test "p2_32_box_roundtrip" {
  let array = @src.load_structure(npz_test_pdb, format="pdb") catch {
    _ => abort("load pdb")
  }
  array.set_box(
    Some(
      @src.BiotiteBox::from_vectors([10.0, 0.0, 0.0], [0.0, 20.0, 0.0], [
        0.0, 0.0, 30.0,
      ]),
    ),
  )
  let saved = @src.save_structure(array, format="npz") catch {
    _ => abort("save npz")
  }
  let back = @src.load_structure(saved, format="npz") catch {
    _ => abort("load npz")
  }
  let box = back.box.unwrap()
  assert_true(npz_test_close(box.vectors[0], 10.0))
  assert_true(npz_test_close(box.vectors[4], 20.0))
  assert_true(npz_test_close(box.vectors[8], 30.0))
}
