///|
/// Regression anchor for `anndata_categorical.parse_int_string_local`, which is a
/// private copy of `anndata.parse_int_string`. It must mirror the main parser's
/// hardening: a blank-prefixed integer decodes normally, and a lone minus must
/// NOT collapse to code 0 (`Some(0)`) but stay a non-numeric token.
test "anndata_obs_restore_codes_blank_and_lone_minus" {
  let x = [[1.0], [2.0], [3.0]]
  let ad = @src.AnnData::new(x, ["c1", "c2", "c3"], ["g1"])
    .set_obs("grp", ["0", "  1", "-"])
    .set_uns(
      "grp_categories",
      @src.JsonArr([@src.JsonStr("A"), @src.JsonStr("B")]),
    )
  let ok = @src.anndata_obs_restore(ad, "grp")
  assert_true(ok)
  match ad.obs_column("grp") {
    Some(col) => {
      // "0" -> category 0
      assert_eq(col[0], "A")
      // "  1" (blank-prefixed) -> category 1 (before fix: None -> raw "  1")
      assert_eq(col[1], "B")
      // lone minus -> None -> raw "-" (before fix: Some(0) -> "A")
      assert_eq(col[2], "-")
    }
    None => fail("grp column missing after restore")
  }
}
