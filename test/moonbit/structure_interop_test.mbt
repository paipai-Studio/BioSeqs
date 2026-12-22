///|
/// Tests for structure_interop: mmCIF dictionary validation, PDB format
/// validation report, and PyMOL/ChimeraX script export.

// --- fixtures ---------------------------------------------------------------

///|
/// 干净的 CA 结构 (ALA 标准残基).
fn sti_test_good_arr(n : Int32) -> @src.AtomArray {
  let qs = @src.tms_sample_helix(n)
  let atoms : Array[@src.Atom] = Array(capacity=n)
  let mut i = 0
  for p in qs {
    atoms.push(
      @src.Atom::new(
        name="CA",
        coord=@src.Vector3::new(p.x, p.y, p.z),
        resname="ALA",
        chainid='A',
        resseq=i + 1,
        occupancy=1.0,
        bfactor=20.0,
        element="C",
      ),
    )
    i = i + 1
  }
  @src.AtomArray::from_atoms(atoms)
}

///|
/// 问题结构: NaN 坐标 / occupancy 越界 / 负 B / 缺元素 / 缺主链 / 编号下降 /
/// 非标准残基 / 贴脸原子对.
fn sti_test_bad_arr() -> @src.AtomArray {
  let atoms : Array[@src.Atom] = []
  // 残基 1: ALA 只给 N (缺 CA/C/O)
  atoms.push(
    @src.Atom::new(
      name="N",
      coord=@src.Vector3::new(0.0, 0.0, 0.0),
      resname="ALA",
      chainid='A',
      resseq=1,
      occupancy=1.0,
      bfactor=20.0,
      element="N",
    ),
  )
  // 残基 2: UNK 非标准残基, occupancy 1.5, 负 B, 缺元素
  atoms.push(
    @src.Atom::new(
      name="CA",
      coord=@src.Vector3::new(3.8, 0.0, 0.0),
      resname="UNK",
      chainid='A',
      resseq=2,
      occupancy=1.5,
      bfactor=-5.0,
      element="",
    ),
  )
  // 残基 3: 编号下降 (0 < 2), 两个贴脸原子 (0.3 Å) 触发 clash
  atoms.push(
    @src.Atom::new(
      name="CA",
      coord=@src.Vector3::new(1.0, 5.0, 0.0),
      resname="ALA",
      chainid='A',
      resseq=0,
      occupancy=1.0,
      bfactor=20.0,
      element="C",
    ),
  )
  atoms.push(
    @src.Atom::new(
      name="N",
      coord=@src.Vector3::new(1.3, 5.0, 0.0),
      resname="ALA",
      chainid='A',
      resseq=0,
      occupancy=1.0,
      bfactor=20.0,
      element="N",
    ),
  )
  // 残基 4: NaN 坐标
  let nan = 0.0 / 0.0
  atoms.push(
    @src.Atom::new(
      name="CA",
      coord=@src.Vector3::new(nan, 0.0, 0.0),
      resname="ALA",
      chainid='A',
      resseq=4,
      occupancy=1.0,
      bfactor=20.0,
      element="C",
    ),
  )
  @src.AtomArray::from_atoms(atoms)
}

///|
/// 手写好的 mmCIF 文本 (最小 _atom_site loop).
fn sti_test_cif_good() -> String {
  "data_1ABC\n" +
  "_entry.id   1ABC\n" +
  "#\n" +
  "loop_\n" +
  "_atom_site.group_PDB\n" +
  "_atom_site.id\n" +
  "_atom_site.type_symbol\n" +
  "_atom_site.label_atom_id\n" +
  "_atom_site.label_comp_id\n" +
  "_atom_site.label_asym_id\n" +
  "_atom_site.label_seq_id\n" +
  "_atom_site.Cartn_x\n" +
  "_atom_site.Cartn_y\n" +
  "_atom_site.Cartn_z\n" +
  "_atom_site.occupancy\n" +
  "_atom_site.B_iso_or_equiv\n" +
  "_atom_site.auth_seq_id\n" +
  "_atom_site.auth_asym_id\n" +
  "_atom_site.auth_atom_id\n" +
  "ATOM 1 N N ALA A 1 0.000 0.000 0.000 1.00 20.00 1 A N\n" +
  "ATOM 2 C CA ALA A 2 1.500 0.000 0.000 1.00 20.00 2 A CA\n" +
  "#\n"
}

///|
/// 手写问题 mmCIF: 缺 Cartn_x (required) / occupancy 越界 / loop 行长度不齐 /
/// 非数值坐标 / 未知 category.
fn sti_test_cif_bad() -> String {
  "data_1BAD\n" +
  "_software.name  test\n" +
  "#\n" +
  "loop_\n" +
  "_atom_site.group_PDB\n" +
  "_atom_site.id\n" +
  "_atom_site.label_atom_id\n" +
  "_atom_site.label_comp_id\n" +
  "_atom_site.label_asym_id\n" +
  "_atom_site.Cartn_y\n" +
  "_atom_site.Cartn_z\n" +
  "_atom_site.occupancy\n" +
  "_atom_site.B_iso_or_equiv\n" +
  "_atom_site.auth_seq_id\n" +
  "_atom_site.auth_asym_id\n" +
  "ATOM 1 N ALA A 0.0 0.0 1.00 20.00 X1 A\n" +
  "ATOM 2 CA ALA A\n" +
  "ATOM 3 C ALA A 5.0 0.0 1.50 -5.00 3 A\n" +
  "#\n"
}

// --- mmCIF dictionary validation -------------------------------------------

///|
test "sti_cif_validate_good" {
  let report = @src.sti_cif_validate_dictionary(sti_test_cif_good())
  assert_true(report.passed)
  assert_eq(report.n_errors, 0)
  assert_eq(report.n_atom_site_rows, 2)
  assert_true(report.n_categories >= 1)
  // write_mmcif 输出 (自洽往返) 也应通过
  let st = @src.mmcif_sample_structure()
  let text = @src.write_mmcif(st)
  let report2 = @src.sti_cif_validate_dictionary(text)
  assert_true(report2.passed)
  assert_true(report2.n_atom_site_rows >= 8)
}

///|
test "sti_cif_validate_bad" {
  let report = @src.sti_cif_validate_dictionary(sti_test_cif_bad())
  assert_true(!report.passed)
  assert_true(report.n_errors >= 3)
  // 逐项确认
  let mut missing_cartn = false
  let mut bad_occ = false
  let mut row_len = false
  let mut unknown_cat = false
  let mut non_numeric = false
  for iss in report.issues {
    if iss.category == "atom_site" &&
      iss.item == "Cartn_x" &&
      iss.message.contains("required") {
      missing_cartn = true
    }
    if iss.item == "occupancy" && iss.message.contains("outside") {
      bad_occ = true
    }
    if iss.message.contains("loop row length") {
      row_len = true
    }
    if iss.message.contains("not in teaching dictionary") {
      unknown_cat = true
    }
    if iss.message.contains("non-numeric") {
      non_numeric = true
    }
  }
  assert_true(missing_cartn)
  assert_true(bad_occ)
  assert_true(row_len)
  assert_true(unknown_cat)
  assert_true(non_numeric)
  // 负 B 因子
  let mut neg_b = false
  for iss in report.issues {
    if iss.item == "B_iso_or_equiv" && iss.message.contains("negative") {
      neg_b = true
    }
  }
  assert_true(neg_b)
}

///|
test "sti_cif_validate_missing_atom_site" {
  // 无 _atom_site → required category 缺失 error
  let report = @src.sti_cif_validate_dictionary("data_x\n_entry.id x\n")
  assert_true(!report.passed)
  let mut found = false
  for iss in report.issues {
    if iss.category == "atom_site" &&
      iss.message.contains("required category missing") {
      found = true
    }
  }
  assert_true(found)
}

///|
test "sti_cif_report_text" {
  let good = @src.sti_cif_report_text(
    @src.sti_cif_validate_dictionary(sti_test_cif_good()),
  )
  assert_true(good.contains("PASSED"))
  let bad = @src.sti_cif_report_text(
    @src.sti_cif_validate_dictionary(sti_test_cif_bad()),
  )
  assert_true(bad.contains("FAILED"))
  assert_true(bad.contains("[ERROR]"))
  assert_true(bad.contains("[WARN ]"))
}

// --- PDB validation ---------------------------------------------------------

///|
test "sti_pdb_validate_good" {
  let report = @src.sti_pdb_validate(sti_test_good_arr(15))
  assert_true(report.passed)
  assert_eq(report.n_atoms, 15)
  assert_eq(report.n_residues, 15)
  assert_eq(report.n_chains, 1)
  assert_true(report.checks.length() >= 8)
  for c in report.checks {
    assert_true(c.passed)
  }
}

///|
test "sti_pdb_validate_bad" {
  let report = @src.sti_pdb_validate(sti_test_bad_arr())
  assert_true(!report.passed)
  let check_fn = fn(name : String) -> @src.StiPdbCheck? {
    for c in report.checks {
      if c.name == name {
        return Some(c)
      }
    }
    None
  }
  // NaN 坐标
  let finite = check_fn("coordinates_finite").unwrap()
  assert_true(!finite.passed)
  assert_true(finite.issues.length() >= 1)
  // occupancy 越界
  let occ = check_fn("occupancy_range").unwrap()
  assert_true(!occ.passed)
  // 负 B
  let bf = check_fn("bfactor_range").unwrap()
  assert_true(!bf.passed)
  // 缺元素 (warning)
  let elem = check_fn("element_field").unwrap()
  assert_true(elem.passed)
  assert_true(elem.n_warnings >= 1)
  // 缺主链
  let bb = check_fn("backbone_complete").unwrap()
  assert_true(!bb.passed)
  assert_true(bb.issues[0].contains("CA C O"))
  // 编号下降 (warning)
  let order = check_fn("residue_ordering").unwrap()
  assert_true(order.n_warnings >= 1)
  // 非标准残基 (warning)
  let unk = check_fn("known_residues").unwrap()
  assert_true(unk.n_warnings >= 1)
  // 贴脸原子
  let clash = check_fn("steric_clashes").unwrap()
  assert_true(!clash.passed)
}

///|
test "sti_pdb_validate_clash_disabled" {
  let report = @src.sti_pdb_validate(sti_test_bad_arr(), check_clashes=false)
  let mut clash_fail = false
  for c in report.checks {
    if c.name == "steric_clashes" && !c.passed {
      clash_fail = true
    }
  }
  assert_true(!clash_fail)
}

///|
test "sti_pdb_report_text" {
  let text = @src.sti_pdb_report_text(@src.sti_pdb_validate(sti_test_bad_arr()))
  assert_true(text.contains("FAILED"))
  assert_true(text.contains("coordinates_finite"))
  assert_true(text.contains("backbone_complete"))
  let good = @src.sti_pdb_report_text(
    @src.sti_pdb_validate(sti_test_good_arr(10)),
  )
  assert_true(good.contains("PASSED"))
}

// --- PyMOL / ChimeraX export ------------------------------------------------

///|
test "sti_export_pymol_default" {
  let arr = sti_test_good_arr(12)
  let script = @src.sti_export_pymol(
    arr,
    options=@src.StiExportOptions::default(),
  )
  assert_true(script.has_prefix("# PyMOL script generated by BioSeqs"))
  assert_true(script.contains("load structure.pdb, bioseqs\n"))
  assert_true(script.contains("hide everything, bioseqs\n"))
  assert_true(script.contains("show cartoon, bioseqs\n"))
  assert_true(script.contains("spectrum count, bioseqs\n"))
  assert_true(script.contains("zoom bioseqs\n"))
  // 高亮默认空 → 无 select
  assert_true(!script.contains("select "))
}

///|
test "sti_export_pymol_variants" {
  let arr = sti_test_good_arr(12)
  let opts = @src.StiExportOptions::{
    file_name: "1ABC.pdb",
    object_name: "my-model.1",
    style: Sticks,
    coloring: ByChain,
    single_color: "gray",
    highlight_resi: [1, 2, 3, 5],
    highlight_label: "pocket",
  }
  let script = @src.sti_export_pymol(arr, options=opts)
  // 对象名清洗
  assert_true(script.contains("load 1ABC.pdb, my_model_1\n"))
  assert_true(script.contains("show sticks, my_model_1\n"))
  assert_true(script.contains("util.cbc\n"))
  // 高亮区段合并: 1,2,3,5 → "1-3,5"
  assert_true(script.contains("select pocket, my_model_1 and resi 1-3,5\n"))
  assert_true(script.contains("color orange, pocket\n"))
  // BallStick
  let opts2 = @src.StiExportOptions::{
    file_name: "x.pdb",
    object_name: "o",
    style: BallStick,
    coloring: Single,
    single_color: "marine",
    highlight_resi: [],
    highlight_label: "hotspot",
  }
  let s2 = @src.sti_export_pymol(arr, options=opts2)
  assert_true(s2.contains("show spheres, o\n"))
  assert_true(s2.contains("show sticks, o\n"))
  assert_true(s2.contains("color marine, o\n"))
  // Surface + ByElement
  let opts3 = @src.StiExportOptions::{
    file_name: "x.pdb",
    object_name: "o",
    style: Surface,
    coloring: ByElement,
    single_color: "gray",
    highlight_resi: [],
    highlight_label: "hotspot",
  }
  let s3 = @src.sti_export_pymol(arr, options=opts3)
  assert_true(s3.contains("show surface, o\n"))
  assert_true(s3.contains("util.cbag\n"))
}

///|
test "sti_export_chimerax" {
  let arr = sti_test_good_arr(12)
  let opts = @src.StiExportOptions::{
    file_name: "1ABC.pdb",
    object_name: "m",
    style: Cartoon,
    coloring: Spectrum,
    single_color: "gray",
    highlight_resi: [10, 11, 20],
    highlight_label: "hotspot",
  }
  let script = @src.sti_export_chimerax(arr, options=opts)
  assert_true(script.has_prefix("# ChimeraX script generated by BioSeqs"))
  assert_true(script.contains("open 1ABC.pdb name m\n"))
  assert_true(script.contains("style protein cartoon\n"))
  assert_true(script.contains("color rainbow atoms\n"))
  assert_true(script.contains("select add #m:10-11,20\n"))
  assert_true(script.contains("style sel stick\n"))
  assert_true(script.contains("color sel orange\n"))
  assert_true(script.contains("view\n"))
  // ByChain 变体
  let opts2 = @src.StiExportOptions::{
    file_name: "x.pdb",
    object_name: "o",
    style: Sticks,
    coloring: ByChain,
    single_color: "gray",
    highlight_resi: [],
    highlight_label: "hotspot",
  }
  let s2 = @src.sti_export_chimerax(arr, options=opts2)
  assert_true(s2.contains("style stick\n"))
  assert_true(s2.contains("color bychain\n"))
}

///|
test "sti_merge_resi_ranges" {
  // 空输入
  assert_true(@src.sti_merge_resi_ranges([]).length() == 0)
  // 单点
  let single = @src.sti_merge_resi_ranges([7])
  assert_eq(single.length(), 1)
  assert_eq(single[0].0, 7)
  assert_eq(single[0].1, 7)
  // 连续 + 隔断: 1,2,3,5 → (1,3),(5,5)
  let merged = @src.sti_merge_resi_ranges([5, 1, 3, 2])
  assert_eq(merged.length(), 2)
  assert_eq(merged[0].0, 1)
  assert_eq(merged[0].1, 3)
  assert_eq(merged[1].0, 5)
  assert_eq(merged[1].1, 5)
  // 乱序输入已排序
  let shuffled = @src.sti_merge_resi_ranges([42, 1, 2])
  assert_eq(shuffled.length(), 2)
  assert_eq(shuffled[0].0, 1)
  assert_eq(shuffled[1].0, 42)
}

///|
test "sti_export_empty_structure" {
  let empty = @src.AtomArray::new()
  let script = @src.sti_export_pymol(
    empty,
    options=@src.StiExportOptions::default(),
  )
  assert_true(script.contains("atoms: 0"))
  let report = @src.sti_pdb_validate(empty)
  // 空结构: 各格式检查通过 (无原子即无违例)
  assert_true(report.passed)
  assert_eq(report.n_atoms, 0)
}

// --- P0 regression: mmCIF missing-marker exemption + multi-chain ordering ----

///|
test "sti_cif_missing_marker_exempt" {
  // HETATM 的 label_seq_id 按规范为 "." — 不得误报 non-numeric
  let cif = "data_x\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_seq_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.auth_seq_id\n_atom_site.auth_asym_id\n_atom_site.auth_atom_id\nATOM 1 N N ALA A 1 0.0 0.0 0.0 1.0 20.0 1 A N\nHETATM 2 O O HOH B . 5.0 5.0 5.0 1.0 20.0 1 B O\n#\n"
  let report = @src.sti_cif_validate_dictionary(cif)
  assert_true(report.passed)
  assert_eq(report.n_errors, 0)
}

///|
test "sti_pdb_validate_multichain_ordering" {
  // 多链 resseq 重置 (PDB 惯例) 不得误报 numbering decreases
  let atoms : Array[@src.Atom] = []
  let mut i = 1
  while i <= 3 {
    atoms.push(
      @src.Atom::new(
        name="CA",
        coord=@src.Vector3::new(i.to_double(), 0.0, 0.0),
        resname="ALA",
        chainid='A',
        resseq=i,
        element="C",
      ),
    )
    i = i + 1
  }
  let mut j = 1
  while j <= 3 {
    atoms.push(
      @src.Atom::new(
        name="CA",
        coord=@src.Vector3::new(50.0 + j.to_double(), 0.0, 0.0),
        resname="ALA",
        chainid='B',
        resseq=j,
        element="C",
      ),
    )
    j = j + 1
  }
  let arr = @src.AtomArray::from_atoms(atoms)
  let report = @src.sti_pdb_validate(arr)
  for c in report.checks {
    if c.name == "residue_ordering" {
      assert_eq(c.n_warnings, 0)
    }
  }
}

// --- Minor regressions: key-value cif / dup header / NaN / sci-notation / export

///|
test "sti_cif_keyvalue_atom_site_not_loop" {
  // key-value 形式的 _atom_site (单原子 CIF 合法) — 此前误判为 loop
  // 报 14 条 required missing
  let cif = "data_x\n_atom_site.group_PDB ATOM\n_atom_site.id 1\n_atom_site.type_symbol N\n_atom_site.label_atom_id N\n_atom_site.label_comp_id ALA\n_atom_site.label_asym_id A\n_atom_site.label_seq_id 1\n_atom_site.Cartn_x 0.0\n_atom_site.Cartn_y 0.0\n_atom_site.Cartn_z 0.0\n_atom_site.occupancy 1.0\n_atom_site.B_iso_or_equiv 20.0\n_atom_site.auth_seq_id 1\n_atom_site.auth_asym_id A\n_atom_site.auth_atom_id N\n#\n"
  let report = @src.sti_cif_validate_dictionary(cif)
  assert_true(report.passed)
}

///|
test "sti_cif_duplicate_header_error" {
  let cif = "data_x\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_seq_id\n_atom_site.auth_seq_id\n_atom_site.auth_asym_id\n_atom_site.auth_atom_id\nATOM 1 1 1 0.0 0.0 0.0 1.0 20.0 N ALA A 1 A N\n#\n"
  let report = @src.sti_cif_validate_dictionary(cif)
  let mut dup_err = false
  for iss in report.issues {
    if iss.message.contains("duplicate loop header") {
      dup_err = true
    }
  }
  assert_true(dup_err)
}

///|
test "sti_cif_nan_occupancy_error" {
  // NaN occupancy: 比较恒 false 需显式捕获 (此前静默通过)
  let atoms : Array[@src.Atom] = [
    @src.Atom::new(
      name="CA",
      coord=@src.Vector3::new(0.0, 0.0, 0.0),
      resname="ALA",
      resseq=1,
      occupancy=0.0 / 0.0,
      bfactor=20.0,
      element="C",
    ),
  ]
  let arr = @src.AtomArray::from_atoms(atoms)
  let report = @src.sti_pdb_validate(arr)
  for c in report.checks {
    if c.name == "occupancy_range" {
      assert_true(!c.passed)
    }
  }
}

///|
test "sti_cif_scientific_notation_ok" {
  // mmCIF 数值允许指数形式 (此前误报 non-numeric)
  let cif = "data_x\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_seq_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.auth_seq_id\n_atom_site.auth_asym_id\n_atom_site.auth_atom_id\nATOM 1 N N ALA A 1 -1.0E1 0.0 0.0 1.0 2.0E1 1 A N\n#\n"
  let report = @src.sti_cif_validate_dictionary(cif)
  assert_true(report.passed)
}

///|
test "sti_export_sanitize_label_and_leading_digit" {
  let arr = @src.AtomArray::from_atoms([])
  let opts = @src.StiExportOptions::{
    file_name: "x.pdb",
    object_name: "1abc",
    style: Cartoon,
    coloring: Spectrum,
    single_color: "gray",
    highlight_resi: [1],
    highlight_label: "hot spot",
  }
  let script = @src.sti_export_pymol(arr, options=opts)
  // 数字开头对象名补 _
  assert_true(script.contains("load x.pdb, _1abc\n"))
  // 高亮名清洗 (空格 → _)
  assert_true(script.contains("select hot_spot, _1abc"))
  // save 名用清洗后对象名
  let cxc = @src.sti_export_chimerax(arr, options=opts)
  assert_true(cxc.contains("save _1abc.png"))
}
