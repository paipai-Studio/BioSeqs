// pdb_negative_coords_test.mbt — R17 回归锚：pdb_parse_double_fast 负号
// 解析（PDB 数字列右对齐，"  -0.581" 的前导空格后负号曾被告吞掉导致坐标
// 符号全反）。单元锚 + parse_pdb 集成锚。

///|
test "pdb_parse_double_fast_negative_columns" {
  // blank-prefixed negative (右对齐负值——修复前翻正)
  assert_true(
    @moonbit.assert_num_close(
      @src.pdb_parse_double_fast("  -0.581"),
      -0.581,
      1.0e-12,
    ),
  )
  // blank-prefixed positive (unchanged)
  assert_true(
    @moonbit.assert_num_close(
      @src.pdb_parse_double_fast("  27.333"),
      27.333,
      1.0e-12,
    ),
  )
  // no blank, leading minus
  assert_true(
    @moonbit.assert_num_close(
      @src.pdb_parse_double_fast("-3.200"),
      -3.2,
      1.0e-12,
    ),
  )
  // no sign at all
  assert_true(
    @moonbit.assert_num_close(
      @src.pdb_parse_double_fast("0.581"),
      0.581,
      1.0e-12,
    ),
  )
  // all blanks / empty → 0
  assert_true(
    @moonbit.assert_num_close(
      @src.pdb_parse_double_fast("      "),
      0.0,
      1.0e-12,
    ),
  )
  assert_true(
    @moonbit.assert_num_close(@src.pdb_parse_double_fast(""), 0.0, 1.0e-12),
  )
  // PDBQT-style plus sign (ignored, value positive)
  assert_true(
    @moonbit.assert_num_close(
      @src.pdb_parse_double_fast("+0.345"),
      0.345,
      1.0e-12,
    ),
  )
}

///|
test "pdb_parse_negative_coordinates_integration" {
  // one atom with negative x/y/z (right-aligned columns)
  let pdb = "ATOM      1  CA  ALA A   1      -1.500  -2.250  -3.750  1.00 10.00           C\nEND\n"
  let arr = @src.load_structure(pdb, format="pdb") catch {
    _ => abort("parse failed")
  }
  assert_eq(arr.len(), 1)
  let c = arr.coords[0]
  assert_true(@moonbit.assert_num_close(c.x, -1.5, 1.0e-9))
  assert_true(@moonbit.assert_num_close(c.y, -2.25, 1.0e-9))
  assert_true(@moonbit.assert_num_close(c.z, -3.75, 1.0e-9))
}
