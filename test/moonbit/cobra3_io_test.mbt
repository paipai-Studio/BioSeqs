// ===========================================================================
// cobra3_io_test.mbt — JSON / YAML / TSV / SBML(FBC v2) roundtrip
// ===========================================================================

///|
test "cobra3 io json roundtrip" {
  let m = cobra3_toy()
  let text = @src.cobra3_model_to_json(m)
  let back = @src.cobra3_model_from_json(text).unwrap()
  assert_eq(back.id, "toy")
  assert_eq(back.metabolites.length(), 2)
  assert_eq(back.reactions.length(), 3)
  let r1 = @src.cobra3_model_get_reaction(back, "R1").unwrap()
  assert_eq(r1.lower_bound, 0.0)
  assert_eq(r1.upper_bound, 1000.0)
  let gpr = @src.cobra3_gpr_to_string(r1.gpr.unwrap())
  assert_true(gpr.contains("g1"))
  assert_true(gpr.contains("g2"))
  let r2 = @src.cobra3_model_get_reaction(back, "R2").unwrap()
  assert_true((r2.objective - 1.0).abs() < 1.0e-9)
}

///|
test "cobra3 io json parser nested" {
  let doc = "{\"a\":[1,2,{\"b\":true}],\"c\":\"x\\ny\",\"d\":null}"
  let v = @src.cobra3_json_parse(doc).unwrap()
  match v {
    JObj(_) => assert_true(true)
    _ => fail("expected object")
  }
}

///|
test "cobra3 io json unicode escape" {
  match @src.cobra3_json_parse("\"\\u4e2d\"") {
    Some(@src.JStr(s)) => assert_eq(s, "中")
    _ => fail("expect string")
  }
}

///|
test "cobra3 io legacy sbml roundtrip keeps notes bounds" {
  let m = legacy_branch_model()
  let xml = @src.cobra_write_sbml(m)
  let back = @src.cobra_read_sbml(xml).unwrap()
  let mut lb = -999.0
  let mut ub = -1.0
  let mut obj = 0.0
  for r in back.reactions {
    if r.id == "R1" {
      lb = r.lower_bound
      ub = r.upper_bound
    }
    if r.id == "BIO" {
      obj = r.objective
    }
  }
  assert_true((lb - 0.0).abs() < 1.0e-9)
  assert_true((ub - 10.0).abs() < 1.0e-9)
  assert_true((obj - 1.0).abs() < 1.0e-9)
}

///|
test "cobra3 io json rejects trailing content" {
  match @src.cobra3_json_parse("{}x") {
    None => assert_true(true)
    Some(_) => fail("trailing content should be rejected")
  }
}

///|
test "cobra3 io json escapes control characters" {
  let mut m = @src.cobra3_model_new("ctrl")
  let ch = (1).to_char().unwrap_or('?')
  let name = "a" + Char::to_string(ch) + "b"
  let met : @src.Cobra3Metabolite = {
    id: "m1",
    name,
    formula: "",
    charge: 0.0,
    compartment: "c",
    boundary: false,
    annotation: Map([], capacity=1),
  }
  m = @src.cobra3_model_add_metabolite(m, met)
  let text = @src.cobra3_model_to_json(m)
  assert_true(text.contains("\\u0001"))
}

///|
test "cobra3 io yaml roundtrip" {
  let m = cobra3_toy()
  let text = @src.cobra3_model_to_yaml(m)
  let back = @src.cobra3_model_from_yaml(text).unwrap()
  assert_eq(back.reactions.length(), 3)
}

///|
test "cobra3 io tsv roundtrip" {
  let m = cobra3_toy()
  let text = @src.cobra3_model_to_tsv(m)
  let back = @src.cobra3_model_from_tsv(text).unwrap()
  assert_eq(back.metabolites.length(), 2)
  assert_eq(back.reactions.length(), 3)
  let r1 = @src.cobra3_model_get_reaction(back, "R1").unwrap()
  assert_true((r1.metabolites["A"] + 1.0).abs() < 1.0e-9)
  assert_true((r1.metabolites["B"] - 1.0).abs() < 1.0e-9)
}

///|
test "cobra3 io sbml fbc roundtrip" {
  let m = cobra3_toy()
  let xml = @src.cobra3_model_to_sbml(m)
  assert_true(xml.contains("<fbc:listOfGeneProducts>"))
  assert_true(xml.contains("fbc:lowerFluxBound"))
  assert_true(xml.contains("<fbc:geneProductAssociation>"))
  let back = @src.cobra3_read_sbml(xml).unwrap()
  assert_eq(back.metabolites.length(), 2)
  assert_eq(back.reactions.length(), 3)
  let r1 = @src.cobra3_model_get_reaction(back, "R1").unwrap()
  assert_true((r1.lower_bound - 0.0).abs() < 1.0e-9)
  assert_true((r1.upper_bound - 1000.0).abs() < 1.0e-9)
  let r2 = @src.cobra3_model_get_reaction(back, "R2").unwrap()
  assert_true((r2.objective - 1.0).abs() < 1.0e-9)
  let gpr = @src.cobra3_gpr_to_string(r1.gpr.unwrap())
  assert_true(gpr.contains("g1"))
}

///|
test "cobra3 io sbml preserves formula and charge" {
  let mut m = @src.cobra3_model_new("fbc")
  let met : @src.Cobra3Metabolite = {
    id: "atp_c",
    name: "ATP",
    formula: "C10H16N5O13P3",
    charge: -4.0,
    compartment: "c",
    boundary: false,
    annotation: Map([], capacity=1),
  }
  m = @src.cobra3_model_add_metabolite(m, met)
  m = @src.cobra3_model_add_reaction_simple(
    m,
    "R",
    [("atp_c", -1.0)],
    0.0,
    1000.0,
  )
  let xml = @src.cobra3_model_to_sbml(m)
  let back = @src.cobra3_read_sbml(xml).unwrap()
  let bm = @src.cobra3_model_get_metabolite(back, "atp_c").unwrap()
  assert_eq(bm.formula, "C10H16N5O13P3")
  assert_true((bm.charge + 4.0).abs() < 1.0e-9)
}

// ============================================================
// 第 40 项：validate_sbml（cobra.io.validate_sbml_model 对照教学级）
// ============================================================

///|
test "cobra_validate_sbml_valid" {
  // 最小合法 SBML（species 定义 + 引用闭合）
  let text = "<?xml version=\"1.0\"?>\n<sbml level=\"3\">\n  <model id=\"m\">\n    <listOfSpecies>\n      <species id=\"A\" compartment=\"c\"/>\n    </listOfSpecies>\n    <listOfReactions>\n      <reaction id=\"R1\">\n        <listOfReactants>\n          <speciesReference species=\"A\" stoichiometry=\"1\"/>\n        </listOfReactants>\n      </reaction>\n    </listOfReactions>\n  </model>\n</sbml>\n"
  let (valid, errors) = @src.cobra_validate_sbml(text)
  assert_true(valid)
  assert_eq(errors.length(), 0)
}

///|
test "cobra_validate_sbml_undeclared_ref" {
  // speciesReference 引用未声明 species → error
  let text = "<?xml version=\"1.0\"?>\n<sbml level=\"3\">\n  <model id=\"m\">\n    <listOfSpecies>\n      <species id=\"A\" compartment=\"c\"/>\n    </listOfSpecies>\n    <listOfReactions>\n      <reaction id=\"R1\">\n        <listOfReactants>\n          <speciesReference species=\"X\" stoichiometry=\"1\"/>\n        </listOfReactants>\n      </reaction>\n    </listOfReactions>\n  </model>\n</sbml>\n"
  let (valid, errors) = @src.cobra_validate_sbml(text)
  assert_true(valid is false)
  assert_true(errors.length() > 0)
  assert_true(errors[0].contains("undeclared species: X"))
}

///|
test "cobra_validate_sbml_no_root" {
  // 非 SBML 文本 → errors
  let (valid, errors) = @src.cobra_validate_sbml("just some text")
  assert_true(valid is false)
  assert_true(errors.length() >= 2)
}

// ---- io/web 模型仓库（official cobra.io.web.*）------------------------------

///|
test "cobra web repository names and urls" {
  // 官方 name/url 属性逐仓库锚点
  assert_eq(@src.cobra_web_repository_name(@src.CobrapyRepo), "Cobrapy")
  assert_eq(@src.cobra_web_repository_name(@src.BiGGRepo), "BiGG Models")
  assert_eq(@src.cobra_web_repository_name(@src.BioModelsRepo), "BioModels")
  assert_eq(@src.cobra_web_repository_url(@src.CobrapyRepo), "file://")
  assert_eq(
    @src.cobra_web_repository_url(@src.BiGGRepo),
    "https://bigg.ucsd.edu/static/models/",
  )
  assert_eq(
    @src.cobra_web_repository_url(@src.BioModelsRepo),
    "https://www.biomodels.org/model/",
  )
}

///|
test "cobra web default repositories order" {
  // 官方 DEFAULT_REPOSITORIES：Cobrapy 本地优先 → BiGG → BioModels
  // enum 无自动派生 Eq——match 模式比较
  let repos = @src.cobra_web_default_repositories()
  assert_eq(repos.length(), 3)
  match repos[0] {
    @src.CobrapyRepo => assert_true(true)
    _ => assert_true(false)
  }
  match repos[1] {
    @src.BiGGRepo => assert_true(true)
    _ => assert_true(false)
  }
  match repos[2] {
    @src.BioModelsRepo => assert_true(true)
    _ => assert_true(false)
  }
}

///|
test "cobra web sbml path construction" {
  // 官方 get_sbml 文件名构造：{model_id}.xml.gz
  match @src.cobra_web_repository_sbml_path(@src.CobrapyRepo, "e_coli_core") {
    Some(p) => assert_eq(p, "file://e_coli_core.xml.gz")
    None => assert_true(false)
  }
  match @src.cobra_web_repository_sbml_path(@src.BiGGRepo, "e_coli_core") {
    Some(p) =>
      assert_eq(p, "https://bigg.ucsd.edu/static/models/e_coli_core.xml.gz")
    None => assert_true(false)
  }
  // BioModels 两步流程——静态路径 None
  match
    @src.cobra_web_repository_sbml_path(@src.BioModelsRepo, "MODEL1510010000") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

///|
test "cobra web bio paths" {
  // 官方 BioModels 两步路径构造
  assert_eq(
    @src.cobra_web_bio_files_path("MODEL1510010000"),
    "https://www.biomodels.org/model/files/MODEL1510010000",
  )
  assert_eq(
    @src.cobra_web_bio_download_path("MODEL1510010000", "model.xml"),
    "https://www.biomodels.org/model/download/MODEL1510010000?filename=model.xml",
  )
}

///|
test "cobra web bio files parse" {
  // 官方 BioModelsFilesResponse pydantic 对照：{"main": [{name, fileSize}]}
  // JSON 字面量直构（src 包 JsonValue——JsonObj(Map) 形态）
  let entry1 : Map[String, @src.JsonValue] = Map([])
  entry1["name"] = @src.JsonStr("model.xml")
  entry1["fileSize"] = @src.JsonNum(123.0)
  let entry2 : Map[String, @src.JsonValue] = Map([])
  entry2["name"] = @src.JsonStr("a.omex")
  entry2["fileSize"] = @src.JsonNum(456.0)
  let doc_map : Map[String, @src.JsonValue] = Map([])
  doc_map["main"] = @src.JsonArr([@src.JsonObj(entry1), @src.JsonObj(entry2)])
  let doc : @src.JsonValue = @src.JsonObj(doc_map)
  match @src.cobra_web_bio_files_parse(doc) {
    Some(files) => {
      assert_eq(files.length(), 2)
      assert_eq(files[0].name, "model.xml")
      assert_eq(files[0].size, 123)
      assert_eq(files[1].name, "a.omex")
      assert_eq(files[1].size, 456)
    }
    None => assert_true(false)
  }
  // 缺 fileSize 字段 → None（pydantic 结构校验）
  let bad_entry : Map[String, @src.JsonValue] = Map([])
  bad_entry["name"] = @src.JsonStr("model.xml")
  let bad_map : Map[String, @src.JsonValue] = Map([])
  bad_map["main"] = @src.JsonArr([@src.JsonObj(bad_entry)])
  let bad : @src.JsonValue = @src.JsonObj(bad_map)
  match @src.cobra_web_bio_files_parse(bad) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  // 缺 main 键 → 空列表（官方 default []）
  let empty_map : Map[String, @src.JsonValue] = Map([])
  let empty : @src.JsonValue = @src.JsonObj(empty_map)
  match @src.cobra_web_bio_files_parse(empty) {
    Some(files) => assert_eq(files.length(), 0)
    None => assert_true(false)
  }
}

///|
test "cobra web bio find sbml file" {
  let files : Array[@src.CobraBioModelsFile] = [
    { name: "a.omex", size: 456, },
    { name: "model.xml", size: 123, },
  ]
  // 官方找第一个 .xml 后缀文件
  match @src.cobra_web_bio_find_sbml_file(files) {
    Some(f) => assert_eq(f.name, "model.xml")
    None => assert_true(false)
  }
  // 仅 COMBINE (OMEX) 归档 → None（官方 RuntimeError）
  let omex_only : Array[@src.CobraBioModelsFile] = [
    { name: "a.omex", size: 456, },
  ]
  match @src.cobra_web_bio_find_sbml_file(omex_only) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

///|
test "cobra web fetch model fallback order" {
  // 官方 _fetch_model：按序尝试，None（404/OSError）continue，首个成功返回
  let called : Array[String] = []
  let repos = @src.cobra_web_default_repositories()
  let sbml_cache : Map[String, String] = Map([])
  sbml_cache["BiGG Models"] = "gzipdata"
  let result = @src.cobra_web_fetch_model("e_coli_core", repositories=repos, fetch=fn(
    repo,
    model_id,
  ) {
    called.push(@src.cobra_web_repository_name(repo))
    match sbml_cache.get(@src.cobra_web_repository_name(repo)) {
      Some(data) => Some(data + model_id)
      None => None
    }
  })
  // 第一仓库（Cobrapy 本地）未命中 → BiGG 命中
  match result {
    Some(data) => assert_true(data == "gzipdata" + "e_coli_core")
    None => assert_true(false)
  }
  // 调用顺序：Cobrapy → BiGG（命中后停止）
  assert_eq(called.length(), 2)
  assert_eq(called[0], "Cobrapy")
  assert_eq(called[1], "BiGG Models")
  // 全部未命中 → None（官方最终 RuntimeError）
  let miss = @src.cobra_web_fetch_model("unknown", repositories=repos, fetch=fn(
    _repo,
    _id,
  ) {
    None
  })
  match miss {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  // 空仓库列表 → None
  let none_repos : Array[@src.CobraWebRepository] = []
  let empty = @src.cobra_web_fetch_model(
    "e_coli_core",
    repositories=none_repos,
    fetch=fn(_repo, _id) { Some("x") },
  )
  match empty {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

///|
test "cobra web load model gzip roundtrip" {
  // 官方 load_model = _fetch_model + get_model_from_gzip_sbml：
  // gzip_compress(SBML 文本) → fetch 回调 → gzip_decompress → cobra_read_sbml
  let sbml = "<?xml version=\"1.0\"?>\n<sbml level=\"3\">\n  <model id=\"m\">\n    <listOfSpecies>\n      <species id=\"A\" compartment=\"c\"/>\n    </listOfSpecies>\n    <listOfReactions>\n      <reaction id=\"R1\">\n        <listOfReactants>\n          <speciesReference species=\"A\" stoichiometry=\"1\"/>\n        </listOfReactants>\n      </reaction>\n    </listOfReactions>\n  </model>\n</sbml>\n"
  let gz = @src.gzip_compress(sbml)
  let repos = @src.cobra_web_default_repositories()
  let out = @src.cobra_web_load_model("e_coli_core", repositories=repos, fetch=fn(
    _repo,
    _id,
  ) {
    Some(gz)
  })
  match out {
    Some(m) => {
      // SBML 解析成功（cobra_read_sbml 复用）
      assert_eq(m.metabolites.length(), 1)
      assert_eq(m.reactions.length(), 1)
      assert_eq(m.reactions[0].id, "R1")
    }
    None => assert_true(false)
  }
}

///|
test "cobra web load model failure paths" {
  let repos = @src.cobra_web_default_repositories()
  // 非 gzip 垃圾 → gzip_decompress 失败 catch → None
  let bad = @src.cobra_web_load_model("e_coli_core", repositories=repos, fetch=fn(
    _repo,
    _id,
  ) {
    Some("not gzip")
  })
  match bad {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  // 全部仓库未命中 → None（官方最终 RuntimeError）
  let miss = @src.cobra_web_load_model("unknown", repositories=repos, fetch=fn(
    _repo,
    _id,
  ) {
    None
  })
  match miss {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}
