///|
/// Tests for the AlphaFold / ESMFold predicted-structure integration:
/// pLDDT parsing/classification/palette, PAE matrix parsing (JSON + mmCIF),
/// model fetchers and parsers, the ESMFold folding API client, and the
/// confidence-colored SVG rendering.

// --- pLDDT classification & palette -----------------------------------------

///|
test "alphafold_plddt_confidence_tiers" {
  assert_eq(@src.alphafold_plddt_confidence(90.51), "very high")
  assert_eq(@src.alphafold_plddt_confidence(90.0), "confident")
  assert_eq(@src.alphafold_plddt_confidence(89.99), "confident")
  assert_eq(@src.alphafold_plddt_confidence(70.0), "confident")
  assert_eq(@src.alphafold_plddt_confidence(69.99), "low")
  assert_eq(@src.alphafold_plddt_confidence(50.0), "low")
  assert_eq(@src.alphafold_plddt_confidence(49.99), "very low")
  assert_eq(@src.alphafold_plddt_confidence(10.0), "very low")
}

///|
test "alphafold_plddt_official_palette" {
  assert_eq(@src.alphafold_plddt_color(95.5), "#0053D6")
  assert_eq(@src.alphafold_plddt_color(88.1), "#65CBF3")
  assert_eq(@src.alphafold_plddt_color(65.3), "#FFDB13")
  assert_eq(@src.alphafold_plddt_color(31.2), "#FF7D45")
}

///|
test "alphafold_plddt_summarize_and_text" {
  let scores = [95.5, 88.1, 65.3, 42.7, 31.2]
  let s = @src.alphafold_plddt_summarize(scores)
  assert_eq(s.n_residues, 5)
  let counts = s.get_counts()
  assert_eq(counts[0], 1)
  assert_eq(counts[1], 1)
  assert_eq(counts[2], 1)
  assert_eq(counts[3], 2)
  let pcts = s.get_percents()
  assert_true(@moonbit.assert_close_e6(pcts[0], 20.0))
  assert_true(@moonbit.assert_close_e6(pcts[3], 40.0))
  assert_true(
    @moonbit.assert_close_e6(s.mean, (95.5 + 88.1 + 65.3 + 42.7 + 31.2) / 5.0),
  )
  assert_true(s.to_text().contains("mean pLDDT 64.6 (5 residues)"))
  assert_true(s.to_text().contains("40.0% very low"))
}

///|
test "alphafold_plddt_summary_empty" {
  let s = @src.alphafold_plddt_summarize([])
  assert_eq(s.n_residues, 0)
  assert_true(@moonbit.assert_close_e6(s.mean, 0.0))
}

///|
test "alphafold_plddt_first_low_residue" {
  let model = @src.alphafold_parse_model_pdb(@src.alphafold_sample_model_pdb()) catch {
    _ => abort("sample PDB should parse")
  }
  assert_eq(
    @src.alphafold_plddt_first_low_residue(model.atom_array, threshold=70.0),
    3,
  )
  assert_eq(
    @src.alphafold_plddt_first_low_residue(model.atom_array, threshold=50.0),
    4,
  )
  assert_eq(
    @src.alphafold_plddt_first_low_residue(model.atom_array, threshold=10.0),
    -1,
  )
}

// --- PAE JSON ---------------------------------------------------------------

///|
test "alphafold_parse_pae_json_bare_matrix" {
  let pae = @src.alphafold_parse_pae_json("[[0.5, 1.2], [1.2, 0.4]]") catch {
    _ => abort("bare matrix should parse")
  }
  assert_eq(pae.get_n_res(), 2)
  assert_true(@moonbit.assert_close_e6(pae.at(1, 1), 0.5))
  assert_true(@moonbit.assert_close_e6(pae.at(2, 1), 1.2))
  assert_true(pae.get_max_predicted_aligned_error() is None)
}

///|
test "alphafold_parse_pae_json_alphafold_result_shape" {
  let json = "{\"predicted_aligned_error\": [[0.5, 2.5], [2.5, 0.6]], \"max_predicted_aligned_error\": 2.5, \"ranking_confidence\": 0.87}"
  let pae = @src.alphafold_parse_pae_json(json) catch {
    _ => abort("AF result JSON should parse")
  }
  assert_eq(pae.get_n_res(), 2)
  assert_true(@moonbit.assert_close_e6(pae.at(1, 2), 2.5))
  let max_err = pae.get_max_predicted_aligned_error().unwrap_or(0.0)
  assert_true(@moonbit.assert_close_e6(max_err, 2.5))
}

///|
test "alphafold_parse_pae_json_esmfold_scores_shape" {
  let json = "{\"pae\": [[0.1, 3.0], [3.0, 0.2]], \"ptm\": 0.5}"
  let pae = @src.alphafold_parse_pae_json(json) catch {
    _ => abort("ESM scores JSON should parse")
  }
  assert_eq(pae.get_n_res(), 2)
  assert_true(@moonbit.assert_close_e6(pae.at(2, 1), 3.0))
}

///|
test "alphafold_parse_pae_json_afdb_matrix_key" {
  let json = "{\"pae_matrix\": [[0.0, 1.0], [1.0, 0.0]]}"
  let pae = @src.alphafold_parse_pae_json(json) catch {
    _ => abort("AFDB errors JSON should parse")
  }
  assert_eq(pae.get_n_res(), 2)
}

///|
test "alphafold_parse_pae_json_errors" {
  let r1 = try {
    ignore(@src.alphafold_parse_pae_json("not json"))
    false
  } catch {
    AlphafoldError(_) => true
  }
  assert_true(r1)
  let r2 = try {
    ignore(@src.alphafold_parse_pae_json("[[0.5, 1.0]]"))
    false
  } catch {
    AlphafoldError(_) => true
  }
  assert_true(r2)
  let r3 = try {
    ignore(@src.alphafold_parse_pae_json("{\"ptm\": 0.5}"))
    false
  } catch {
    AlphafoldError(_) => true
  }
  assert_true(r3)
}

///|
test "alphafold_pae_max_per_position_and_max_value" {
  let pae = @src.alphafold_parse_pae_json("[[0.5, 4.0], [2.0, 0.6]]") catch {
    _ => abort("matrix should parse")
  }
  let maxes = @src.alphafold_pae_max_per_position(pae)
  assert_true(@moonbit.assert_close_e6(maxes[0], 4.0))
  assert_true(@moonbit.assert_close_e6(maxes[1], 2.0))
  assert_true(@moonbit.assert_close_e6(@src.alphafold_pae_max_value(pae), 4.0))
}

// --- PAE from mmCIF ---------------------------------------------------------

///|
test "alphafold_parse_pae_mmcif_text" {
  let pae = @src.alphafold_parse_pae_mmcif_text(
    @src.alphafold_sample_model_cif(),
  ) catch {
    _ => abort("sample CIF should carry a PAE loop")
  }
  assert_eq(pae.get_n_res(), 5)
  assert_true(@moonbit.assert_close_e6(pae.at(1, 1), 0.49))
  assert_true(@moonbit.assert_close_e6(pae.at(1, 5), 14.2))
  assert_true(@moonbit.assert_close_e6(pae.at(5, 4), 4.3))
  let maxes = @src.alphafold_pae_max_per_position(pae)
  assert_true(@moonbit.assert_close_e6(maxes[4], 14.2))
}

///|
test "alphafold_parse_pae_from_mmcif_block" {
  let block = @src.parse_mmcif(@src.alphafold_sample_model_cif())
  let pae = @src.alphafold_parse_pae_from_mmcif(block) catch {
    _ => abort("PAE loop committed as ma_qa_metric should parse")
  }
  assert_eq(pae.get_n_res(), 5)
  assert_true(@moonbit.assert_close_e6(pae.at(2, 3), 3.05))
}

///|
test "alphafold_parse_pae_mmcif_text_missing" {
  let r = try {
    ignore(@src.alphafold_parse_pae_mmcif_text("data_x\n#"))
    false
  } catch {
    AlphafoldError(_) => true
  }
  assert_true(r)
}

// --- model URLs & fetchers --------------------------------------------------

///|
test "alphafold_model_urls" {
  assert_eq(
    @src.alphafold_model_pdb_url("P00520", version=4),
    "https://alphafold.ebi.ac.uk/files/AF-P00520-F1-model_v4.pdb",
  )
  assert_eq(
    @src.alphafold_model_cif_url("P69905", version=4, fragment=2),
    "https://alphafold.ebi.ac.uk/files/AF-P69905-F2-model_v4.cif",
  )
}

///|
test "alphafold_fetch_model_with_injected_fetch" {
  let preds = @src.alphafold_parse_predictions(@src.alphafold_sample_json()) catch {
    _ => abort("sample JSON should parse")
  }
  let p = preds[0]
  let calls : Array[String] = []
  let text = @src.alphafold_fetch_model(
    fetch=fn(url : String, _post : String?) -> String {
      calls.push(url)
      @src.alphafold_sample_model_pdb()
    },
    prediction=p,
  ) catch {
    _ => abort("fetch should succeed")
  }
  assert_eq(calls[0], p.pdb_url)
  assert_true(text.contains("ATOM      2  CA  MET"))

  let calls2 : Array[String] = []
  let _cif = @src.alphafold_fetch_model_cif(
    fetch=fn(url : String, _post : String?) -> String {
      calls2.push(url)
      @src.alphafold_sample_model_cif()
    },
    prediction=p,
  ) catch {
    _ => abort("cif fetch should succeed")
  }
  assert_eq(calls2[0], p.cif_url)
}

///|
test "alphafold_fetch_model_missing_url" {
  let bare = @src.alphafold_parse_predictions("[{\"entryId\":\"X\"}]") catch {
    _ => abort("minimal JSON should parse")
  }
  let r = try {
    ignore(
      @src.alphafold_fetch_model(
        fetch=fn(_url : String, _post : String?) -> String { "" },
        prediction=bare[0],
      ),
    )
    false
  } catch {
    AlphafoldError(msg) => msg == "Prediction carries no pdbUrl"
  }
  assert_true(r)
}

// --- model parsers ----------------------------------------------------------

///|
test "alphafold_parse_model_pdb" {
  let model = @src.alphafold_parse_model_pdb(@src.alphafold_sample_model_pdb()) catch {
    _ => abort("sample PDB should parse")
  }
  assert_eq(model.title, "ALPHA TRIO PHOSPHATASE")
  assert_eq(model.atom_array.len(), 10)
  assert_eq(model.plddt.length(), 5)
  assert_true(@moonbit.assert_close_e6(model.plddt[0], 95.5))
  assert_true(@moonbit.assert_close_e6(model.plddt[4], 31.2))
  assert_true(model.pae is None)
  assert_eq(@src.alphafold_plddt_confidence(model.plddt[0]), "very high")
}

///|
test "alphafold_parse_model_cif" {
  let model = @src.alphafold_parse_model_cif(@src.alphafold_sample_model_cif()) catch {
    _ => abort("sample CIF should parse")
  }
  assert_eq(model.title, "Alpha Trio Phosphatase")
  assert_eq(model.atom_array.len(), 10)
  assert_eq(model.plddt.length(), 5)
  assert_true(@moonbit.assert_close_e6(model.plddt[3], 42.7))
  let pae = match model.pae {
    Some(p) => p
    None => abort("CIF should carry PAE")
  }
  assert_eq(pae.get_n_res(), 5)
  assert_true(@moonbit.assert_close_e6(pae.at(1, 3), 4.1))
}

///|
test "alphafold_parse_model_pdb_empty" {
  let r = try {
    ignore(@src.alphafold_parse_model_pdb("END"))
    false
  } catch {
    AlphafoldError(_) => true
  }
  assert_true(r)
}

// --- ESMFold API ------------------------------------------------------------

///|
test "esmfold_fold_url" {
  assert_eq(
    @src.esmfold_fold_url(),
    "https://api.esmatlas.com/foldSequence/v1/pdb/",
  )
}

///|
test "esmfold_fold_with_injected_fetch" {
  let calls : Array[(String, String)] = []
  let text = @src.esmfold_fold(
    fetch=fn(url : String, post : String?) -> String {
      calls.push((url, post.unwrap_or("")))
      @src.esmfold_sample_model_pdb()
    },
    sequence="MVLSEGEWQLVLHVWAKVEADVAGHGQDILIRLFKSHPETLEKFDRFKHLK",
  ) catch {
    _ => abort("fold should succeed")
  }
  assert_eq(calls[0].0, "https://api.esmatlas.com/foldSequence/v1/pdb/")
  assert_true(
    calls[0].1.contains(
      ">seq\nMVLSEGEWQLVLHVWAKVEADVAGHGQDILIRLFKSHPETLEKFDRFKHLK",
    ),
  )
  assert_true(text.contains("CA  GLY"))

  // custom endpoint passes through
  let calls2 : Array[String] = []
  let _t2 = @src.esmfold_fold(
    fetch=fn(url : String, _post : String?) -> String {
      calls2.push(url)
      "END"
    },
    sequence="MGV",
    endpoint="https://esm.local/fold",
  ) catch {
    _ => abort("fold with custom endpoint should succeed")
  }
  assert_eq(calls2[0], "https://esm.local/fold")
}

///|
test "esmfold_fold_validation" {
  let r1 = try {
    ignore(
      @src.esmfold_fold(
        fetch=fn(_u : String, _p : String?) -> String { "" },
        sequence="",
      ),
    )
    false
  } catch {
    AlphafoldError(msg) => msg == "Empty sequence"
  }
  assert_true(r1)
  let r2 = try {
    ignore(
      @src.esmfold_fold(
        fetch=fn(_u : String, _p : String?) -> String { "" },
        sequence="mgv",
      ),
    )
    false
  } catch {
    AlphafoldError(msg) =>
      msg == "Sequence must be uppercase amino-acid letters"
  }
  assert_true(r2)
  let long = "A".repeat(401)
  let r3 = try {
    ignore(
      @src.esmfold_fold(
        fetch=fn(_u : String, _p : String?) -> String { "" },
        sequence=long,
      ),
    )
    false
  } catch {
    AlphafoldError(msg) => msg == "Sequence exceeds the 400-residue Atlas limit"
  }
  assert_true(r3)
  // exactly 400 residues is accepted
  let ok = "A".repeat(400)
  let r4 = @src.esmfold_fold(
    fetch=fn(_u : String, _p : String?) -> String { "END" },
    sequence=ok,
  ) catch {
    _ => ""
  }
  assert_eq(r4, "END")
}

///|
test "esmfold_parse_model" {
  let model = @src.esmfold_parse_model(@src.esmfold_sample_model_pdb()) catch {
    _ => abort("ESM sample should parse")
  }
  assert_eq(model.atom_array.len(), 3)
  assert_eq(model.plddt.length(), 3)
  assert_true(@moonbit.assert_close_e6(model.plddt[2], 55.4))
  assert_true(model.pae is None)
}

// --- SVG rendering ----------------------------------------------------------

///|
test "alphafold_plot_plddt_svg" {
  let model = @src.alphafold_parse_model_pdb(@src.alphafold_sample_model_pdb()) catch {
    _ => abort("sample PDB should parse")
  }
  let svg = @src.alphafold_plot_plddt(model)
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("fill=\"#0053D6\""))
  assert_true(svg.contains("fill=\"#65CBF3\""))
  assert_true(svg.contains("fill=\"#FFDB13\""))
  assert_true(svg.contains("fill=\"#FF7D45\""))
  assert_true(svg.contains("MET 1 pLDDT 95.5"))
  // four legend swatches
  assert_true(svg.contains("very high 20.0%"))
  assert_true(svg.contains("very low 40.0%"))
}

///|
test "alphafold_plot_pae_svg" {
  let pae = @src.alphafold_parse_pae_json("[[0.5, 4.0], [4.0, 0.6]]") catch {
    _ => abort("matrix should parse")
  }
  let svg = @src.alphafold_plot_pae(pae)
  assert_true(svg.contains("<svg"))
  // 4 cells + 24 colorbar swatches
  let rects = svg.split("<rect").count() - 1
  assert_eq(rects, 4 + 24)
}

///|
test "alphafold_plot_pae_svg_manual_scale" {
  let pae = @src.alphafold_parse_pae_json("[[1.0, 2.0], [2.0, 1.0]]") catch {
    _ => abort("matrix should parse")
  }
  let svg = @src.alphafold_plot_pae(pae, max_value=32.0)
  assert_true(svg.contains("rgb("))
}

// --- P0 regression: truncated/malformed PAE JSON must raise, not crash -------

///|
/// 截断/畸形 PAE JSON 输入应受控 raise AlphafoldError 而非数组越界 panic
/// (此前 "{"/"[[1.0"/"[[" 等输入直接触发 RuntimeError 进程终止).
fn sti_af_expect_err(payload : String) -> String {
  let result = @src.alphafold_parse_pae_json(payload) catch {
    _ => return "raised"
  }
  let _ = result
  "returned"
}

///|
test "alphafold_pae_json_truncated_inputs_raise" {
  assert_eq(sti_af_expect_err("{"), "raised")
  assert_eq(sti_af_expect_err("[[1.0"), "raised")
  assert_eq(sti_af_expect_err("[["), "raised")
  assert_eq(sti_af_expect_err("{\"ptm\": 0.5"), "raised")
  assert_eq(sti_af_expect_err("{\"a\""), "raised")
  assert_eq(sti_af_expect_err(""), "raised")
  assert_eq(sti_af_expect_err("   "), "raised")
  // 截断但恰好闭合的输入 (哨兵消费) 也判定截断
  assert_eq(sti_af_expect_err("[[1.0, 2.0"), "raised")
}

///|
test "alphafold_pae_json_valid_still_works_after_sentinel" {
  // 正常输入在哨兵修复后仍解析正确 (next 未消费哨兵)
  let pae = @src.alphafold_parse_pae_json("[[0.5, 1.2], [1.2, 0.4]]") catch {
    _ => abort("valid matrix should parse")
  }
  assert_eq(pae.n_res, 2)
  let obj = @src.alphafold_parse_pae_json(
    "{\"pae\": [[1.0, 2.0], [2.0, 1.0]], \"max_predicted_aligned_error\": 31.75}",
  ) catch {
    _ => abort("valid object should parse")
  }
  assert_eq(obj.n_res, 2)
  assert_true(obj.max_predicted_aligned_error is Some(_))
}
