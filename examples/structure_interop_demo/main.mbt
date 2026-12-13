///|
/// structure_interop demo — mmCIF 字典校验 + PDB 验证报告 + PyMOL/ChimeraX 导出.
///
/// 场景: 一批结构文件的质量门禁与查看器交接.
///   1. mmCIF 字典校验: 自洽往返 (write_mmcif → parse → validate) 与
///      手写问题文件 (缺必需 item / occupancy 越界 / loop 列数不齐 /
///      非数值坐标 / 负 B 因子 / 未知 category) 的 issue 清单;
///   2. PDB 验证: 干净结构 vs 问题结构 (NaN 坐标 / 编号下降 / 缺主链 /
///      贴脸原子) 的 wwPDB 风格报告;
///   3. PyMOL .pml / ChimeraX .cxc 脚本导出 (样式/着色/残基高亮).

///|
fn demo_structure() -> @src.Structure {
  let qs = @src.tms_sample_helix(12)
  let residues : Array[@src.Residue] = []
  let mut i = 0
  for p in qs {
    let atom = @src.Atom::new(
      name="CA",
      coord=@src.Vector3::new(p.x, p.y, p.z),
      resname="ALA",
      chainid='A',
      resseq=i + 1,
      occupancy=1.0,
      bfactor=20.0,
      element="C",
    )
    residues.push(
      @src.Residue::new(resname="ALA", chainid='A', resseq=i + 1, atoms=[atom]),
    )
    i = i + 1
  }
  @src.Structure::new(
    id="1ABC",
    models=[@src.Model::new(id=1, chains=[@src.Chain::new(id='A', residues=residues)])],
  )
}

///|
fn good_cif() -> String {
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
fn bad_cif() -> String {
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

///|
fn clean_arr() -> @src.AtomArray {
  let qs = @src.tms_sample_helix(15)
  let atoms : Array[@src.Atom] = []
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
fn problem_arr() -> @src.AtomArray {
  let atoms : Array[@src.Atom] = []
  // 残基 1: ALA 只有 N (缺 CA/C/O)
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
  // 残基 2: UNK + occupancy 1.5 + 负 B + 缺元素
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
  // 残基 3: 编号下降 + 贴脸原子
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
  // 残基 4: NaN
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
fn main {
  println("=== 1. mmCIF dictionary validation ===")
  let r_good = @src.sti_cif_validate_dictionary(good_cif())
  println(
    "good : passed=\{r_good.passed} errors=\{r_good.n_errors} warnings=\{r_good.n_warnings} categories=\{r_good.n_categories} rows=\{r_good.n_atom_site_rows}",
  )
  let st = demo_structure()
  let roundtrip = @src.sti_cif_validate_dictionary(@src.write_mmcif(st))
  println(
    "round-trip (write_mmcif): passed=\{roundtrip.passed} rows=\{roundtrip.n_atom_site_rows}",
  )
  let r_bad = @src.sti_cif_validate_dictionary(bad_cif())
  println(
    "bad  : passed=\{r_bad.passed} errors=\{r_bad.n_errors} warnings=\{r_bad.n_warnings}",
  )
  println(@src.sti_cif_report_text(r_bad))

  println("=== 2. PDB validation report ===")
  let v_good = @src.sti_pdb_validate(clean_arr())
  println(
    "clean  : passed=\{v_good.passed} atoms=\{v_good.n_atoms} residues=\{v_good.n_residues} chains=\{v_good.n_chains}",
  )
  let v_bad = @src.sti_pdb_validate(problem_arr())
  println("problem: passed=\{v_bad.passed}")
  println(@src.sti_pdb_report_text(v_bad))

  println("=== 3. PyMOL export (.pml) ===")
  let opts = @src.StiExportOptions::{
    file_name: "1ABC.pdb",
    object_name: "1ABC",
    style: Cartoon,
    coloring: Spectrum,
    single_color: "gray",
    highlight_resi: [5, 6, 7, 12],
    highlight_label: "pocket",
  }
  println(@src.sti_export_pymol(clean_arr(), options=opts))

  println("=== 4. ChimeraX export (.cxc) ===")
  let opts2 = @src.StiExportOptions::{
    file_name: "1ABC.pdb",
    object_name: "1ABC",
    style: Cartoon,
    coloring: ByChain,
    single_color: "gray",
    highlight_resi: [5, 6, 7, 12],
    highlight_label: "pocket",
  }
  println(@src.sti_export_chimerax(clean_arr(), options=opts2))
}
