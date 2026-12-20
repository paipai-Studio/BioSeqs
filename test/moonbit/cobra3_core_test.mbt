// ===========================================================================
// cobra3_core_test.mbt — COBRApy 对象模型 v2 测试
// ===========================================================================

///|
fn cobra3_test_model() -> @src.Cobra3Model {
  let mut model = @src.cobra3_model_new("toy")
  model = @src.cobra3_model_add_reaction_simple(
    model,
    "EX_A",
    [("A", 1.0)],
    -10.0,
    1000.0,
  )
  model = @src.cobra3_model_add_reaction_simple(
    model,
    "R1",
    [("A", -1.0), ("B", 1.0)],
    0.0,
    1000.0,
  )
  model = @src.cobra3_model_add_reaction_simple(
    model,
    "R2",
    [("B", -1.0)],
    0.0,
    1000.0,
  )
  model = @src.cobra3_model_set_objective(model, "R2", 1.0)
  model
}

///|
test "cobra3 core model lookup and counts" {
  let model = cobra3_test_model()
  assert_eq(model.metabolites.length(), 2)
  assert_eq(model.reactions.length(), 3)
  assert_true(@src.cobra3_model_reaction_index(model, "R1") == 1)
  assert_true(@src.cobra3_model_reaction_index(model, "nope") < 0)
  match @src.cobra3_model_get_reaction(model, "R1") {
    Some(r) => assert_eq(r.id, "R1")
    None => fail("R1 should exist")
  }
  assert_eq(@src.cobra3_model_objective_reaction(model).unwrap(), "R2")
}

///|
test "cobra3 core gpr parse and eval" {
  let gpr = @src.cobra3_gpr_parse("(g1 and g2) or g3").unwrap()
  let only_g3 : Map[String, Bool] = Map([("g3", true)])
  let both : Map[String, Bool] = Map([("g1", true), ("g2", true)])
  let only_g1 : Map[String, Bool] = Map([("g1", true)])
  assert_true(@src.cobra3_gpr_eval(gpr, only_g3))
  assert_true(@src.cobra3_gpr_eval(gpr, both))
  assert_true(!@src.cobra3_gpr_eval(gpr, only_g1))
  let genes = @src.cobra3_gpr_genes(gpr)
  assert_eq(genes.length(), 3)
  assert_eq(genes[0], "g1")
  assert_eq(genes[1], "g2")
  assert_eq(genes[2], "g3")
}

///|
test "cobra3 core gpr simplify and string" {
  let gpr = @src.cobra3_gpr_parse("g1 and (g2 and g3)").unwrap()
  let simple = @src.cobra3_gpr_simplify(gpr)
  assert_eq(@src.cobra3_gpr_to_string(simple), "(g1 and g2 and g3)")
}

///|
test "cobra3 core gpr knockout semantics" {
  let gpr = @src.cobra3_gpr_parse("g1 or (g2 and g3)").unwrap()
  let ko = @src.cobra3_gpr_knockout(gpr, "g1")
  let active : Map[String, Bool] = Map([("g2", true), ("g3", true)])
  assert_true(@src.cobra3_gpr_eval(ko, active))
  let ko2 = @src.cobra3_gpr_knockout(ko, "g2")
  let active2 : Map[String, Bool] = Map([("g3", true)])
  assert_true(!@src.cobra3_gpr_eval(ko2, active2))
}

///|
test "cobra3 core knockout reaction activity" {
  let r : @src.Cobra3Reaction = {
    id: "R",
    name: "R",
    metabolites: Map([], capacity=1),
    lower_bound: 0.0,
    upper_bound: 1000.0,
    objective: 0.0,
    subsystem: "",
    gpr: @src.cobra3_gpr_parse("A or B"),
    annotation: Map([], capacity=1),
  }
  assert_true(@src.cobra3_reaction_active_after_knockout(r, ["A"]))
  assert_true(!@src.cobra3_reaction_active_after_knockout(r, ["A", "B"]))
}

///|
test "cobra3 core add remove undo" {
  let model = cobra3_test_model()
  let model2 = @src.cobra3_model_remove_reaction(model, "R1")
  assert_eq(model2.reactions.length(), 2)
  assert_true(@src.cobra3_model_has_history(model2))
  let model3 = @src.cobra3_model_undo(model2)
  assert_eq(model3.reactions.length(), 3)
  assert_true(@src.cobra3_model_has_reaction(model3, "R1"))
}

///|
test "cobra3 core medium get set" {
  let model = cobra3_test_model()
  let medium = @src.cobra3_model_medium(model)
  assert_true((medium["EX_A"] - 10.0).abs() < 1.0e-9)
  let mg : Map[String, Double] = Map([("EX_A", 4.0)])
  let model2 = @src.cobra3_model_set_medium(model, mg)
  let medium2 = @src.cobra3_model_medium(model2)
  assert_true((medium2["EX_A"] - 4.0).abs() < 1.0e-9)
}

///|
test "cobra3 core formula and mass balance" {
  let counts = @src.cobra3_parse_formula("C6H12O6")
  assert_true((counts["C"] - 6.0).abs() < 1.0e-9)
  assert_true((counts["H"] - 12.0).abs() < 1.0e-9)
  assert_true((counts["O"] - 6.0).abs() < 1.0e-9)
  let counts2 = @src.cobra3_parse_formula("Ca(OH)2")
  assert_true((counts2["Ca"] - 1.0).abs() < 1.0e-9)
  assert_true((counts2["O"] - 2.0).abs() < 1.0e-9)
  assert_true((counts2["H"] - 2.0).abs() < 1.0e-9)
}

///|
test "cobra3 core mass balance balanced reaction" {
  let mut model = @src.cobra3_model_new("mb")
  let h2o : @src.Cobra3Metabolite = {
    id: "h2o_c",
    name: "h2o",
    formula: "H2O",
    charge: 0.0,
    compartment: "c",
    boundary: false,
    annotation: Map([], capacity=1),
  }
  let h : @src.Cobra3Metabolite = {
    id: "h_c",
    name: "h",
    formula: "H2",
    charge: 0.0,
    compartment: "c",
    boundary: false,
    annotation: Map([], capacity=1),
  }
  let o : @src.Cobra3Metabolite = {
    id: "o_c",
    name: "o",
    formula: "O2",
    charge: 0.0,
    compartment: "c",
    boundary: false,
    annotation: Map([], capacity=1),
  }
  model = @src.cobra3_model_add_metabolite(model, h2o)
  model = @src.cobra3_model_add_metabolite(model, h)
  model = @src.cobra3_model_add_metabolite(model, o)
  model = @src.cobra3_model_add_reaction_simple(
    model,
    "R",
    [("h2o_c", -1.0), ("h_c", 1.0), ("o_c", 0.5)],
    -1000.0,
    1000.0,
  )
  let mb = @src.cobra3_check_reaction_mass_balance(model, "R").unwrap()
  assert_true(mb.balanced)
}

///|
test "cobra3 core stoich matrix and fba conversion" {
  let model = cobra3_test_model()
  let s = @src.cobra3_model_stoichiometric_matrix(model)
  assert_eq(s.length(), 2)
  assert_eq(s[0].length(), 3)
  // A 行: EX_A +1, R1 -1
  assert_true((s[0][0] - 1.0).abs() < 1.0e-9)
  assert_true((s[0][1] + 1.0).abs() < 1.0e-9)
  let fba = @src.cobra3_to_fba_model(model)
  assert_eq(fba.reactions.length(), 3)
  let back = @src.cobra3_from_fba_model(fba)
  assert_eq(back.reactions.length(), 3)
  assert_eq(back.metabolites.length(), 2)
}

///|
test "cobra3 core exchange classification" {
  let model = cobra3_test_model()
  let ex = @src.cobra3_model_exchange_reactions(model)
  assert_eq(ex.length(), 1)
  assert_eq(ex[0], "EX_A")
}

///|
test "cobra3 core metadata preserved" {
  let met = @src.cobra3_metabolite_new("glc_c")
  assert_eq(met.compartment, "c")
  let gene = @src.cobra3_gene_new("g1")
  assert_true(gene.functional)
  let r = @src.cobra3_reaction_new("R")
  assert_eq(r.lower_bound, 0.0)
  assert_eq(r.upper_bound, 1000.0)
}

///|
test "cobra3 core set medium keeps upper bound" {
  let mut model = @src.cobra3_model_new("medium")
  model = @src.cobra3_model_add_reaction_simple(
    model,
    "EX_A",
    [("A", -1.0)],
    -10.0,
    500.0,
  )
  model = @src.cobra3_model_add_reaction_simple(
    model,
    "EX_B",
    [("B", -1.0)],
    -5.0,
    300.0,
  )
  let mg : Map[String, Double] = Map([("EX_A", 4.0)])
  let next = @src.cobra3_model_set_medium(model, mg)
  let a = @src.cobra3_model_get_reaction(next, "EX_A").unwrap()
  assert_eq(a.upper_bound, 500.0)
  assert_true((a.lower_bound + 4.0).abs() < 1.0e-9)
  let b = @src.cobra3_model_get_reaction(next, "EX_B").unwrap()
  assert_eq(b.upper_bound, 300.0)
  assert_eq(b.lower_bound, 0.0)
}

///|
test "cobra3 core add reaction undo is atomic" {
  let mut model = @src.cobra3_model_new("undo")
  let participants : Array[(String, Double)] = [("A", -1.0), ("B", 1.0)]
  let r : @src.Cobra3Reaction = {
    id: "R",
    name: "R",
    metabolites: Map(participants),
    lower_bound: 0.0,
    upper_bound: 1000.0,
    objective: 0.0,
    subsystem: "",
    gpr: @src.cobra3_gpr_parse("g1 and g2"),
    annotation: Map([], capacity=1),
  }
  model = @src.cobra3_model_add_reaction(model, r)
  assert_eq(model.metabolites.length(), 2)
  assert_eq(model.genes.length(), 2)
  let back = @src.cobra3_model_undo(model)
  assert_eq(back.reactions.length(), 0)
  assert_eq(back.metabolites.length(), 0)
  assert_eq(back.genes.length(), 0)
}

///|
test "cobra3 core gpr constants roundtrip" {
  let empty : Map[String, Bool] = Map([])
  let f = @src.cobra3_gpr_parse("false").unwrap()
  let t = @src.cobra3_gpr_parse("true").unwrap()
  assert_true(!@src.cobra3_gpr_eval(f, empty))
  assert_true(@src.cobra3_gpr_eval(t, empty))
  assert_eq(@src.cobra3_gpr_to_string(f), "false")
  assert_eq(@src.cobra3_gpr_to_string(t), "true")
}

///|
test "cobra3 core nonfunctional gene disables reaction" {
  let mut model = @src.cobra3_model_new("functional")
  model = @src.cobra3_model_add_gene(model, {
    id: "g1",
    name: "g1",
    annotation: Map([], capacity=1),
    functional: false,
  })
  let participants : Array[(String, Double)] = [("A", -1.0)]
  let r : @src.Cobra3Reaction = {
    id: "R",
    name: "R",
    metabolites: Map(participants),
    lower_bound: 0.0,
    upper_bound: 1000.0,
    objective: 0.0,
    subsystem: "",
    gpr: @src.cobra3_gpr_parse("g1"),
    annotation: Map([], capacity=1),
  }
  assert_true(!@src.cobra3_reaction_active_in_model(model, r, []))
  assert_true(@src.cobra3_reaction_active_after_knockout(r, []))
}

///|
test "cobra3 core copy deep copies maps" {
  let model = cobra3_test_model()
  let copy = @src.cobra3_model_copy(model)
  let r = @src.cobra3_model_get_reaction(copy, "R1").unwrap()
  r.metabolites["A"] = -99.0
  let orig = @src.cobra3_model_get_reaction(model, "R1").unwrap()
  assert_true((orig.metabolites["A"] + 1.0).abs() < 1.0e-9)
}

///|
test "cobra3 core undo stack is bounded" {
  let mut model = @src.cobra3_model_new("undo-limit")
  for i in 0..<101 {
    let met : @src.Cobra3Metabolite = {
      id: "m" + i.to_string(),
      name: "m",
      formula: "",
      charge: 0.0,
      compartment: "c",
      boundary: false,
      annotation: Map([], capacity=1),
    }
    model = @src.cobra3_model_add_metabolite(model, met)
  }
  assert_eq(model.undo_stack.length(), 100)
}

///|
test "cobra3 core to fba keeps gpr sidecar" {
  let mut model = @src.cobra3_model_new("gpr")
  let participants : Array[(String, Double)] = [("A", -1.0)]
  let r : @src.Cobra3Reaction = {
    id: "R",
    name: "R",
    metabolites: Map(participants),
    lower_bound: 0.0,
    upper_bound: 1000.0,
    objective: 0.0,
    subsystem: "",
    gpr: @src.cobra3_gpr_parse("g1 and g2"),
    annotation: Map([], capacity=1),
  }
  model = @src.cobra3_model_add_reaction(model, r)
  let (fba, gprs) = @src.cobra3_to_fba_model_with_gpr(model)
  assert_eq(fba.reactions.length(), 1)
  match gprs.get("R") {
    Some(g) => assert_eq(g, "(g1 and g2)")
    None => fail("gpr missing")
  }
}

// ============================================================
// 第 38 项：knock_out 基因敲除（gene.knock_out() 对照）
// ============================================================

///|
fn ko_gene(id : String) -> @src.Cobra3Gene {
  let ann : Map[String, String] = Map([], capacity=2)
  { id, name: id, annotation: ann, functional: true, }
}

///|
fn ko_reaction(id : String, gpr : @src.Cobra3Gpr?) -> @src.Cobra3Reaction {
  let met : Map[String, Double] = Map([], capacity=4)
  let ann : Map[String, String] = Map([], capacity=2)
  {
    id,
    name: id,
    metabolites: met,
    lower_bound: -10.0,
    upper_bound: 10.0,
    objective: 0.0,
    subsystem: "",
    gpr,
    annotation: ann,
  }
}

///|
fn ko_fixture() -> @src.Cobra3Model {
  let met : Array[@src.Cobra3Metabolite] = []
  let genes = [ko_gene("g1"), ko_gene("g2")]
  let gpr_or = @src.Cobra3Gpr::Or([
    @src.Cobra3Gpr::Gene("g1"),
    @src.Cobra3Gpr::Gene("g2"),
  ])
  let gpr_and = @src.Cobra3Gpr::And([
    @src.Cobra3Gpr::Gene("g1"),
    @src.Cobra3Gpr::Gene("g2"),
  ])
  let reactions = [
    ko_reaction("R_or", Some(gpr_or)),
    ko_reaction("R_and", Some(gpr_and)),
    ko_reaction("R_single", Some(@src.Cobra3Gpr::Gene("g1"))),
    ko_reaction("R_nogpr", None),
  ]
  let comp : Map[String, String] = Map([], capacity=2)
  let ann : Map[String, String] = Map([], capacity=2)
  let undo : Array[@src.Cobra3Snapshot] = []
  {
    id: "ko",
    name: "ko",
    metabolites: met,
    genes,
    reactions,
    compartments: comp,
    annotation: ann,
    undo_stack: undo,
  }
}

///|
test "cobra3_knock_out_or_semantics" {
  // Or(Gene g1, Gene g2) knock g1：g2 未敲仍活 → R_or bounds 不变
  let model = ko_fixture()
  let (out, affected) = @src.cobra3_model_knock_out_gene(model, "g1")
  // R_or 在 reactions[0]
  assert_true(out.reactions[0].lower_bound == -10.0)
  assert_true(out.reactions[0].upper_bound == 10.0)
  // affected 不含 R_or
  let mut has_or = false
  for a in affected {
    if a == "R_or" {
      has_or = true
    }
  }
  assert_true(has_or is false)
}

///|
test "cobra3_knock_out_and_semantics" {
  // And knock g1 → false → bounds (0, 0)
  let model = ko_fixture()
  let (out, affected) = @src.cobra3_model_knock_out_gene(model, "g1")
  assert_true(out.reactions[1].lower_bound == 0.0)
  assert_true(out.reactions[1].upper_bound == 0.0)
  let mut has_and = false
  for a in affected {
    if a == "R_and" {
      has_and = true
    }
  }
  assert_true(has_and)
}

///|
test "cobra3_knock_out_single_gene" {
  // Gene(g1) 单基因 knock g1 → false → bounds (0, 0)
  let model = ko_fixture()
  let (out, affected) = @src.cobra3_model_knock_out_gene(model, "g1")
  assert_true(out.reactions[2].lower_bound == 0.0)
  assert_true(out.reactions[2].upper_bound == 0.0)
  let mut has_single = false
  for a in affected {
    if a == "R_single" {
      has_single = true
    }
  }
  assert_true(has_single)
}

///|
test "cobra3_knock_out_functional_flag" {
  // genes 中 g1 的 functional 置 false，g2 保持 true
  let model = ko_fixture()
  let (out, _) = @src.cobra3_model_knock_out_gene(model, "g1")
  assert_true(out.genes[0].functional is false)
  assert_true(out.genes[1].functional is true)
}

///|
test "cobra3_knock_out_no_gpr_and_no_match" {
  // 无 GPR 反应不受影响；knock 不存在基因零反应受影响
  let model = ko_fixture()
  let (out, _) = @src.cobra3_model_knock_out_gene(model, "g1")
  assert_true(out.reactions[3].lower_bound == -10.0)
  assert_true(out.reactions[3].upper_bound == 10.0)
  let (out2, affected2) = @src.cobra3_model_knock_out_gene(model, "nope")
  assert_eq(affected2.length(), 0)
  assert_true(out2.reactions[1].lower_bound == -10.0)
  // affected 精确列表（knock g1）：["R_and", "R_single"]
  let (out3, affected3) = @src.cobra3_model_knock_out_gene(model, "g1")
  assert_eq(out3.reactions.length(), 4)
  assert_eq(affected3.length(), 2)
  assert_eq(affected3[0], "R_and")
  assert_eq(affected3[1], "R_single")
}

// ============================================================
// 第 39 项：build_reaction_from_string（化学计量式字符串解析）
// ============================================================

///|
test "cobra3_build_reaction_basic" {
  // "glucose + o2 -> co2"：底物负、产物正、forward bounds (0, 1000)
  let model = @src.cobra3_build_reaction_from_string(
    @src.cobra3_model_new("br"),
    "glucose + o2 -> co2",
  )
  // 反应 id 自动生成（0 反应 → R_auto_1）
  let idx = @src.cobra3_model_reaction_index(model, "R_auto_1")
  assert_true(idx >= 0)
  let r = model.reactions[idx]
  match r.metabolites.get("glucose") {
    Some(v) => assert_true(@moonbit.assert_num_close(v, -1.0, 1.0e-12))
    None => fail("glucose missing")
  }
  match r.metabolites.get("o2") {
    Some(v) => assert_true(@moonbit.assert_num_close(v, -1.0, 1.0e-12))
    None => fail("o2 missing")
  }
  match r.metabolites.get("co2") {
    Some(v) => assert_true(@moonbit.assert_num_close(v, 1.0, 1.0e-12))
    None => fail("co2 missing")
  }
  assert_true(r.lower_bound == 0.0)
  assert_true(r.upper_bound == 1000.0)
  // metabolite 自动注册
  assert_true(@src.cobra3_model_metabolite_index(model, "glucose") >= 0)
}

///|
test "cobra3_build_reaction_directions" {
  // reversible <=> → (-1000, 1000)
  let m1 = @src.cobra3_build_reaction_from_string(
    @src.cobra3_model_new("br1"),
    "a <=> b",
    id="R_rev",
  )
  let i1 = @src.cobra3_model_reaction_index(m1, "R_rev")
  assert_true(m1.reactions[i1].lower_bound == -1000.0)
  assert_true(m1.reactions[i1].upper_bound == 1000.0)
  // reverse <-- → (-1000, 0)
  let m2 = @src.cobra3_build_reaction_from_string(
    @src.cobra3_model_new("br2"),
    "a <-- b",
    id="R_bwd",
  )
  let i2 = @src.cobra3_model_reaction_index(m2, "R_bwd")
  assert_true(m2.reactions[i2].lower_bound == -1000.0)
  assert_true(m2.reactions[i2].upper_bound == 0.0)
}

///|
test "cobra3_build_reaction_coeffs" {
  // 整数系数: 2 atp + 3 adp -> 5 amp → {atp: -2, adp: -3, amp: 5}
  let model = @src.cobra3_build_reaction_from_string(
    @src.cobra3_model_new("br3"),
    "2 atp + 3 adp -> 5 amp",
  )
  let idx = @src.cobra3_model_reaction_index(model, "R_auto_1")
  let r = model.reactions[idx]
  match r.metabolites.get("atp") {
    Some(v) => assert_true(@moonbit.assert_num_close(v, -2.0, 1.0e-12))
    None => fail("atp missing")
  }
  match r.metabolites.get("adp") {
    Some(v) => assert_true(@moonbit.assert_num_close(v, -3.0, 1.0e-12))
    None => fail("adp missing")
  }
  match r.metabolites.get("amp") {
    Some(v) => assert_true(@moonbit.assert_num_close(v, 5.0, 1.0e-12))
    None => fail("amp missing")
  }
  // 小数系数: 1.5 glucose -> out → {glucose: -1.5, out: 1}
  let model2 = @src.cobra3_build_reaction_from_string(
    @src.cobra3_model_new("br4"),
    "1.5 glucose -> out",
  )
  let idx2 = @src.cobra3_model_reaction_index(model2, "R_auto_1")
  match model2.reactions[idx2].metabolites.get("glucose") {
    Some(v) => assert_true(@moonbit.assert_num_close(v, -1.5, 1.0e-12))
    None => fail("glucose missing")
  }
}

///|
test "cobra3_build_reaction_compartment" {
  // "[c]" 后缀 → met id = name_compartment
  let model = @src.cobra3_build_reaction_from_string(
    @src.cobra3_model_new("br5"),
    "glucose[c] -> co2[c]",
    id="R_comp",
  )
  assert_true(@src.cobra3_model_metabolite_index(model, "glucose_c") >= 0)
  assert_true(@src.cobra3_model_metabolite_index(model, "co2_c") >= 0)
  assert_true(@src.cobra3_model_metabolite_index(model, "glucose") < 0)
  let idx = @src.cobra3_model_reaction_index(model, "R_comp")
  match model.reactions[idx].metabolites.get("glucose_c") {
    Some(v) => assert_true(@moonbit.assert_num_close(v, -1.0, 1.0e-12))
    None => fail("glucose_c missing")
  }
}

///|
test "cobra3_build_reaction_auto_id_and_existing_met" {
  // 自动 id 递增（R_auto_1 → R_auto_2）+ 已存在 metabolite 不重复注册
  let m = @src.cobra3_model_new("br6")
  let m1 = @src.cobra3_build_reaction_from_string(m, "a -> b")
  let m2 = @src.cobra3_build_reaction_from_string(m1, "b -> c")
  let i1 = @src.cobra3_model_reaction_index(m2, "R_auto_1")
  let i2 = @src.cobra3_model_reaction_index(m2, "R_auto_2")
  assert_true(i1 >= 0)
  assert_true(i2 >= 0)
  // a/b/c 三个 metabolite（b 共享不重复）
  assert_true(@src.cobra3_model_metabolite_index(m2, "a") >= 0)
  assert_true(@src.cobra3_model_metabolite_index(m2, "b") >= 0)
  assert_true(@src.cobra3_model_metabolite_index(m2, "c") >= 0)
  assert_eq(m2.metabolites.length(), 3)
}

///|
test "cobra3_build_reaction_custom_bounds" {
  // forward 显式 bounds 覆盖
  let model = @src.cobra3_build_reaction_from_string(
    @src.cobra3_model_new("br7"),
    "a -> b",
    id="R_custom",
    lower_bound=5.0,
    upper_bound=50.0,
  )
  let idx = @src.cobra3_model_reaction_index(model, "R_custom")
  assert_true(model.reactions[idx].lower_bound == 5.0)
  assert_true(model.reactions[idx].upper_bound == 50.0)
}

///|
test "cobra3_build_reaction_no_arrow" {
  // 无方向符 → 原 model 不加（教学级容错）
  let m = @src.cobra3_model_new("br8")
  let out = @src.cobra3_build_reaction_from_string(m, "a b c")
  assert_eq(out.reactions.length(), 0)
  assert_eq(out.metabolites.length(), 0)
}

// ============================================================
// 第 40 项：add_boundary（model.add_boundary 对照——三类型边界反应）
// ============================================================

///|
test "cobra3_add_boundary_exchange" {
  // exchange：id "EX_glucose"、bounds (-1000, 1000)、metabolites {glucose: -1.0}
  let model = @src.cobra3_model_new("bd")
  let out = @src.cobra3_model_add_boundary(model, "glucose")
  let idx = @src.cobra3_model_reaction_index(out, "EX_glucose")
  assert_true(idx >= 0)
  assert_true(out.reactions[idx].lower_bound == -1000.0)
  assert_true(out.reactions[idx].upper_bound == 1000.0)
  match out.reactions[idx].metabolites.get("glucose") {
    Some(v) => assert_true(@moonbit.assert_num_close(v, -1.0, 1.0e-12))
    None => fail("glucose missing")
  }
  // metabolite 自动注册
  assert_true(@src.cobra3_model_metabolite_index(out, "glucose") >= 0)
}

///|
test "cobra3_add_boundary_sink_demand" {
  let model = @src.cobra3_model_new("bd")
  let s1 = @src.cobra3_model_add_boundary(model, "acetate", kind="sink")
  let i1 = @src.cobra3_model_reaction_index(s1, "SK_acetate")
  assert_true(i1 >= 0)
  assert_true(s1.reactions[i1].lower_bound == -1000.0)
  assert_true(s1.reactions[i1].upper_bound == 1000.0)
  let d1 = @src.cobra3_model_add_boundary(s1, "co2", kind="demand")
  let i2 = @src.cobra3_model_reaction_index(d1, "DM_co2")
  assert_true(i2 >= 0)
  assert_true(d1.reactions[i2].lower_bound == 0.0)
  assert_true(d1.reactions[i2].upper_bound == 1000.0)
}

///|
test "cobra3_add_boundary_conflict" {
  // id 已存在 → 原 model 返回（教学级容错，不覆盖既有反应）
  let model = @src.cobra3_model_new("bd")
  let s1 = @src.cobra3_model_add_boundary(model, "glucose")
  let n = s1.reactions.length()
  let s2 = @src.cobra3_model_add_boundary(s1, "glucose")
  assert_eq(s2.reactions.length(), n)
}

///|
test "cobra3 from_fba_model_with_gpr roundtrip preserves and logic" {
  let mut m = @src.cobra3_model_new("gpr_rt")
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("EX_A", [("A", -1.0)], -10.0, 10.0, ""),
  )
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("R1", [("A", -1.0), ("B", 1.0)], 0.0, 10.0, "g1"),
  )
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("R2", [("B", -1.0), ("C", 1.0)], 0.0, 10.0, "g1 and g2"),
  )
  m = @src.cobra3_model_add_reaction(
    m,
    cobra3_make_rxn("BIO", [("C", -1.0)], 0.0, 1000.0, ""),
  )
  let (fba, gprs) = @src.cobra3_to_fba_model_with_gpr(m)
  // sidecar 重建：R2 的 AND 结构无损（字符串还原一致 + 语义正确）
  let back = @src.cobra3_from_fba_model_with_gpr(fba, gprs)
  let all_on : Map[String, Bool] = Map([], capacity=4)
  all_on["g1"] = true
  all_on["g2"] = true
  let g2_off : Map[String, Bool] = Map([], capacity=4)
  g2_off["g1"] = true
  g2_off["g2"] = false
  let mut r2_found = false
  for r in back.reactions {
    if r.id == "R2" {
      r2_found = true
      match r.gpr {
        Some(g) => {
          assert_eq(@src.cobra3_gpr_to_string(g), gprs["R2"])
          // AND 语义：单敲 g2 即关闭 R2（无 sidecar 的 OR 退化版会误判仍活跃）
          assert_true(@src.cobra3_gpr_eval(g, all_on))
          assert_true(!@src.cobra3_gpr_eval(g, g2_off))
        }
        None => assert_true(false)
      }
    }
  }
  assert_true(r2_found)
  // sidecar 缺失的反应回退单层 OR（与 from_fba_model 一致）
  let partial : Map[String, String] = Map([], capacity=1)
  partial["R1"] = "g1"
  let back2 = @src.cobra3_from_fba_model_with_gpr(fba, partial)
  let one_on : Map[String, Bool] = Map([], capacity=4)
  one_on["g1"] = true
  one_on["g2"] = false
  let mut r2_or = false
  for r in back2.reactions {
    if r.id == "R2" {
      match r.gpr {
        Some(g) => {
          // 无 sidecar → OR(g1, g2)：g2 关而 g1 开时仍活跃
          assert_true(@src.cobra3_gpr_eval(g, one_on))
          r2_or = true
        }
        None => assert_true(false)
      }
    }
  }
  assert_true(r2_or)
}
