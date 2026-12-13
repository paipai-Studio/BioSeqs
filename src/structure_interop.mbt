/// structure_interop.mbt — 格式与互操作: mmCIF 字典校验 + PDB 验证报告 +
/// PyMOL/ChimeraX 导出.
///
/// 补齐格式栈缺失的三块 (解析/写出见 mmcif.mbt/pdb_io.mbt/mmcifio.mbt,
/// 几何校验见 structure_validate.mbt):
///
/// 1. mmCIF 字典校验: 教学级 mmCIF 词典子集 (_atom_site 必填项/值域/
///    loop 列数一致性/未知 category 警告) — `sti_cif_validate_dictionary`
///    (文本级) 与 `sti_cif_validate_block` (块级), 输出统一 issue 列表与
///    wwPDB 风格文本报告;
/// 2. PDB 验证报告: 格式/完整性层校验 (坐标有限性、occupancy/B 因子范围、
///    元素字段、标准残基主链原子完整性、残基编号顺序、未知残基、原子间距
///    冲突复用 structure_validate 的 detect_clashes) — `sti_pdb_validate` +
///    `sti_pdb_report_text`;
/// 3. 结构查看器脚本导出: 从 AtomArray 生成 PyMOL `.pml` 与 ChimeraX
///    `.cxc` 加载/显示/着色/高亮命令脚本 — `sti_export_pymol` /
///    `sti_export_chimerax`, 支持样式与着色枚举及残基高亮 (连续区段自动合并).
///
/// 诚实声明 (与 wwPDB validation / mmCIF 官方词典 / PyMOL-ChimeraX 的差距):
/// - mmCIF 词典为教学级白名单子集 (核心结构 category), 非完整 mmCIF
///   dictionary (mmcif.4.x 官方万余 item), 未知 category 仅警告不阻断;
/// - PDB 验证为格式/完整性层, 不含 wwPDB 的 RSRZ/进阶几何指标;
///   冲突检测复用 O(n²) 教学级 detect_clashes, 建议 ≤2000 原子;
/// - 导出脚本为常用命令映射的教学级近似 (PyMOL util.cbc/cbag 与
///   ChimeraX color bychain/byelement), 高亮语法以实际查看器版本为准;
/// - 筛查/教学/原型级定位, 不作生产校验服务替代.

// ---------------------------------------------------------------------------
// 1. mmCIF 字典校验
// ---------------------------------------------------------------------------

///|
/// 校验 issue 严重级别: 0 = error, 1 = warning.
pub(all) struct StiCifIssue {
  /// 严重级别 (0=error, 1=warning).
  severity : Int32
  /// category 名 (含下划线前缀, 如 "_atom_site").
  category : String
  /// item 名 (不含 category 前缀; 语法类 issue 为空).
  item : String
  /// 描述.
  message : String
}

///|
/// mmCIF 字典校验报告.
pub(all) struct StiCifValidationReport {
  /// 无 error (warning 不阻断).
  passed : Bool
  /// error 数.
  n_errors : Int32
  /// warning 数.
  n_warnings : Int32
  /// 全部 issue (error 在前).
  issues : Array[StiCifIssue]
  /// 发现的 category 数.
  n_categories : Int32
  /// _atom_site loop 行数 (缺失为 0).
  n_atom_site_rows : Int32
}

///|
/// 已知 category 白名单 (教学级 mmCIF 词典子集; 键名与 parse_mmcif 存储一致,
/// 无下划线前缀).
fn sti_cif_known_categories() -> Array[String] {
  [
    "atom_site",
    "entry",
    "entity",
    "cell",
    "struct_asym",
    "chem_comp",
    "struct",
    "symmetry",
    "struct_conf",
    "struct_sheet",
    "atom_site_anisotrop",
    "pdbx_struct_assembly",
    "pdbx_struct_assembly_gen",
    "em_entity_assembly",
    "refine",
  ]
}

///|
/// _atom_site 必填 item (不含 category 前缀).
fn sti_cif_required_atom_site() -> Array[String] {
  [
    "group_PDB",
    "id",
    "type_symbol",
    "label_atom_id",
    "label_comp_id",
    "label_asym_id",
    "label_seq_id",
    "Cartn_x",
    "Cartn_y",
    "Cartn_z",
    "occupancy",
    "B_iso_or_equiv",
    "auth_seq_id",
    "auth_asym_id",
    "auth_atom_id",
  ]
}

///|
/// 必须可解析为数值的 _atom_site item.
fn sti_cif_numeric_atom_site() -> Array[String] {
  ["id", "label_seq_id", "label_entity_id", "Cartn_x", "Cartn_y", "Cartn_z", "occupancy", "B_iso_or_equiv", "auth_seq_id"]
}

///|
/// 教学级数值解析 (与 web_api 的 web_parse_double 同语义).
fn sti_parse_double(v : String) -> Double? {
  if v == "" {
    return None
  }
  let mut sign = 1.0
  let mut i = 0
  let first = v.unsafe_get(0).unsafe_to_char()
  if first == '-' {
    sign = -1.0
    i = 1
  } else if first == '+' {
    i = 1
  }
  let mut int_part = 0.0
  let mut seen_digit = false
  while i < v.length() {
    let c = v.unsafe_get(i).unsafe_to_char()
    if c >= '0' && c <= '9' {
      int_part = int_part * 10.0 + (c.to_int() - 48).to_double()
      seen_digit = true
      i = i + 1
    } else {
      break
    }
  }
  let mut frac = 0.0
  let mut scale = 0.1
  if i < v.length() && v.unsafe_get(i).unsafe_to_char() == '.' {
    i = i + 1
    while i < v.length() {
      let c = v.unsafe_get(i).unsafe_to_char()
      if c >= '0' && c <= '9' {
        frac = frac + (c.to_int() - 48).to_double() * scale
        scale = scale * 0.1
        seen_digit = true
        i = i + 1
      } else {
        break
      }
    }
  }
  // 科学计数法 (mmCIF 数值语法允许): e/E [+/-] digits
  let mut exponent = 0.0
  let mut exp_sign = 1.0
  if i < v.length() &&
    (v.unsafe_get(i).unsafe_to_char() == 'e' || v.unsafe_get(i).unsafe_to_char() == 'E') {
    let mut k = i + 1
    if k < v.length() {
      let sc = v.unsafe_get(k).unsafe_to_char()
      if sc == '+' {
        k = k + 1
      } else if sc == '-' {
        exp_sign = -1.0
        k = k + 1
      }
    }
    let mut exp_digits = 0.0
    let mut seen_exp = false
    while k < v.length() {
      let c = v.unsafe_get(k).unsafe_to_char()
      if c >= '0' && c <= '9' {
        exp_digits = exp_digits * 10.0 + (c.to_int() - 48).to_double()
        seen_exp = true
        k = k + 1
      } else {
        break
      }
    }
    if seen_exp {
      exponent = exp_sign * exp_digits
      i = k
    } else {
      // e 后无数字 — 整体非法
      return None
    }
  }
  if !seen_digit || i != v.length() {
    return None
  }
  let base = sign * (int_part + frac)
  Some(base * @math.pow(10.0, exponent))
}

///|
/// item 在 headers 中是否存在 (headers 为 "_cat.item" 全名数组).
fn sti_cif_has_item(headers : Array[String], item : String) -> Bool {
  let mut found = false
  for h in headers {
    if sti_cif_item_short(h) == item {
      found = true
      break
    }
  }
  found
}

///|
/// item 在 headers 中的列下标 (缺失 -1).
fn sti_cif_item_col(headers : Array[String], item : String) -> Int {
  let mut col = -1
  let mut i = 0
  while i < headers.length() {
    if sti_cif_item_short(headers[i]) == item {
      col = i
      break
    }
    i = i + 1
  }
  col
}

///|
/// 从 category 数据提取 loop headers (教学级: parse_mmcif 存储键无下划线,
/// 首行 item 形如 "atom_site.xxx"; data.length() >= 2 且首元素含 category
/// 前缀时判定为 loop).
fn sti_cif_loop_parts(
  data : Array[Array[String]],
  cat : String,
) -> (Array[String], Array[Array[String]]) {
  // loop 判定: 首行 (headers) 的**全部**元素都带 "cat." 前缀 —
  // key-value 形式的 category 存储为 [cat.item, value] 两元素行,
  // 其第二元素是值 (不带前缀), 不会误判为 loop
  if data.length() >= 2 {
    let first = data[0]
    let prefix = cat + "."
    let mut all_prefixed = first.length() > 0
    for h in first {
      if !h.contains(prefix) {
        all_prefixed = false
        break
      }
    }
    if all_prefixed {
      let rows : Array[Array[String]] = []
      let mut i = 1
      while i < data.length() {
        rows.push(data[i])
        i = i + 1
      }
      return (first, rows)
    }
  }
  (Array(capacity=0), Array(capacity=0))
}

///|
/// item 全名剥 category 前缀 ("atom_site.Cartn_x" → "Cartn_x").
fn sti_cif_item_short(full : String) -> String {
  let mut dot = -1
  let mut i = 0
  while i < full.length() {
    if full.unsafe_get(i).unsafe_to_char() == '.' {
      dot = i
      break
    }
    i = i + 1
  }
  if dot >= 0 && dot + 1 < full.length() {
    let out = StringBuilder()
    let mut k = dot + 1
    while k < full.length() {
      out.write_char(full.unsafe_get(k).unsafe_to_char())
      k = k + 1
    }
    out.to_string()
  } else {
    full
  }
}

///|
/// mmCIF 字典校验 (块级): loop 列数一致性 + _atom_site 必填/值域 +
/// 未知 category 警告.
pub fn sti_cif_validate_block(block : MmcifDataBlock) -> StiCifValidationReport {
  let issues : Array[StiCifIssue] = []
  // 白名单查找 helper
  let known = sti_cif_known_categories()
  let known_fn = fn(cat : String) -> Bool {
    let mut found = false
    for k in known {
      if k == cat {
        found = true
        break
      }
    }
    found
  }
  // 遍历白名单 category (parse_mmcif 存储键无下划线前缀)
  let seen : Array[String] = []
  for cat in known {
    let data = match block.get_category(cat) {
      Some(d) => d
      None => continue
    }
    if data.length() == 0 {
      continue
    }
    let (headers, rows) = sti_cif_loop_parts(data, cat)
    seen.push(cat)
    // loop 列数一致性
    for row in rows {
      if headers.length() > 0 && row.length() != headers.length() {
        issues.push(
          StiCifIssue::{
            severity: 0,
            category: cat,
            item: "",
            message: "loop row length \{row.length()} != \{headers.length()} columns",
          },
        )
        break
      }
    }
    // _atom_site 专项 (仅 loop 形式 — key-value 形式的 item 即定义本身,
    // 行级 required/值域检查不适用)
    if cat == "atom_site" && headers.length() > 0 {
      // 重复 loop header (非法 CIF) → error
      let mut dup = false
      let mut a = 0
      while a < headers.length() && !dup {
        let mut b = a + 1
        while b < headers.length() {
          if headers[b] == headers[a] {
            dup = true
            break
          }
          b = b + 1
        }
        a = a + 1
      }
      if dup {
        issues.push(
          StiCifIssue::{
            severity: 0,
            category: cat,
            item: "",
            message: "duplicate loop header",
          },
        )
      }
      for req in sti_cif_required_atom_site() {
        if !sti_cif_has_item(headers, req) {
          issues.push(
            StiCifIssue::{
              severity: 0,
              category: cat,
              item: req,
              message: "required item missing",
            },
          )
        }
      }
      // 值域检查 (mmCIF 缺失标记 "." 与 "?" 视为合法缺失, 不参与判定)
      for item in sti_cif_numeric_atom_site() {
        let col = sti_cif_item_col(headers, item)
        if col < 0 {
          continue
        }
        let mut bad = false
        for row in rows {
          if col < row.length() &&
            row[col] != "." &&
            row[col] != "?" &&
            (sti_parse_double(row[col]) is None) {
            bad = true
            break
          }
        }
        if bad {
          issues.push(
            StiCifIssue::{
              severity: 0,
              category: cat,
              item,
              message: "non-numeric value in numeric item",
            },
          )
        }
      }
      // occupancy ∈ [0,1] (缺失标记豁免)
      let occ_col = sti_cif_item_col(headers, "occupancy")
      if occ_col >= 0 {
        let mut bad = false
        for row in rows {
          if occ_col < row.length() && row[occ_col] != "." && row[occ_col] != "?" {
            match sti_parse_double(row[occ_col]) {
              Some(v) => {
                // NaN 对比较恒 false — 显式捕获
                if v != v || v < 0.0 || v > 1.0 {
                  bad = true
                }
              }
              None => bad = true
            }
          }
        }
        if bad {
          issues.push(
            StiCifIssue::{
              severity: 0,
              category: cat,
              item: "occupancy",
              message: "occupancy outside [0,1]",
            },
          )
        }
      }
      // B_iso >= 0 (缺失标记豁免)
      let b_col = sti_cif_item_col(headers, "B_iso_or_equiv")
      if b_col >= 0 {
        let mut bad = false
        for row in rows {
          if b_col < row.length() && row[b_col] != "." && row[b_col] != "?" {
            match sti_parse_double(row[b_col]) {
              Some(v) => {
                if v != v || v < 0.0 {
                  bad = true
                }
              }
              None => bad = true
            }
          }
        }
        if bad {
          issues.push(
            StiCifIssue::{
              severity: 0,
              category: cat,
              item: "B_iso_or_equiv",
              message: "negative B factor",
            },
          )
        }
      }
      // group_PDB ∈ {ATOM, HETATM}
      let g_col = sti_cif_item_col(headers, "group_PDB")
      if g_col >= 0 {
        let mut bad = false
        for row in rows {
          if g_col < row.length() && !(row[g_col] == "ATOM" || row[g_col] == "HETATM") {
            bad = true
            break
          }
        }
        if bad {
          issues.push(
            StiCifIssue::{
              severity: 0,
              category: cat,
              item: "group_PDB",
              message: "value not in {ATOM, HETATM}",
            },
          )
        }
      }
    }
  }
  // _atom_site loop 行数 (get_category 返回含 headers 的数据)
  let n_atom_site_rows = match block.get_category("atom_site") {
    Some(d) => if d.length() > 1 { d.length() - 1 } else { 0 }
    None => 0
  }
  // 必需 category 缺失
  let has_atom_site = {
    let mut found = false
    for c in seen {
      if c == "atom_site" {
        found = true
        break
      }
    }
    found
  }
  if !has_atom_site {
    issues.push(
      StiCifIssue::{
        severity: 0,
        category: "atom_site",
        item: "",
        message: "required category missing",
      },
    )
  }
  // 未知 category 探测 (教学级词典子集之外的常见 category 抽查)
  for extra in ["software", "citation", "diffrn", "reflns", "em_experiment"] {
    let present = match block.get_category(extra) {
      Some(d) => d.length() > 0
      None => false
    }
    if present && !known_fn(extra) {
      issues.push(
        StiCifIssue::{
          severity: 1,
          category: extra,
          item: "",
          message: "category not in teaching dictionary subset",
        },
      )
    }
  }
  // 统计
  let mut n_err = 0
  let mut n_warn = 0
  for iss in issues {
    if iss.severity == 0 {
      n_err = n_err + 1
    } else {
      n_warn = n_warn + 1
    }
  }
  StiCifValidationReport::{
    passed: n_err == 0,
    n_errors: n_err,
    n_warnings: n_warn,
    issues,
    n_categories: seen.length(),
    n_atom_site_rows,
  }
}

///|
/// mmCIF 字典校验 (文本级).
pub fn sti_cif_validate_dictionary(text : String) -> StiCifValidationReport {
  sti_cif_validate_block(parse_mmcif(text))
}

///|
/// mmCIF 校验报告 → wwPDB 风格文本.
pub fn sti_cif_report_text(report : StiCifValidationReport) -> String {
  let sb = StringBuilder()
  sb.write_string("mmCIF dictionary validation\n")
  sb.write_string(
    "  status      : " +
    (if report.passed { "PASSED" } else { "FAILED" }) +
    "\n",
  )
  sb.write_string("  categories  : \{report.n_categories}\n")
  sb.write_string("  atom_site   : \{report.n_atom_site_rows} rows\n")
  sb.write_string("  errors      : \{report.n_errors}\n")
  sb.write_string("  warnings    : \{report.n_warnings}\n")
  if report.issues.length() > 0 {
    sb.write_string("  issues:\n")
    for iss in report.issues {
      let tag = if iss.severity == 0 { "ERROR" } else { "WARN " }
      let item = if iss.item == "" { "" } else { "." + iss.item }
      sb.write_string("    [\{tag}] \{iss.category}\{item}: \{iss.message}\n")
    }
  }
  sb.to_string()
}

// ---------------------------------------------------------------------------
// 2. PDB 验证报告
// ---------------------------------------------------------------------------

///|
/// 一个校验项的结果.
pub(all) struct StiPdbCheck {
  /// 检查名 (如 "coordinates_finite").
  name : String
  /// 是否通过 (无 error).
  passed : Bool
  /// error 数.
  n_errors : Int32
  /// warning 数.
  n_warnings : Int32
  /// 全部 issue 文本 (error 带 [E] 前缀, warning 带 [W]).
  issues : Array[String]
}

///|
/// PDB 验证报告.
pub(all) struct StiPdbValidationReport {
  /// 无任何 error.
  passed : Bool
  /// 各检查项结果.
  checks : Array[StiPdbCheck]
  /// 原子数.
  n_atoms : Int32
  /// 残基数.
  n_residues : Int32
  /// 链数.
  n_chains : Int32
}

///|
/// 标准氨基酸三字母白名单.
fn sti_std_amino_acids() -> Array[String] {
  [
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
  ]
}

///|
/// 常见非氨基酸配体/水/离子白名单.
fn sti_common_het() -> Array[String] {
  ["HOH", "H2O", "DOD", "WAT", "SO4", "PO4", "GOL", "EDO", "ACE", "NME", "CL", "NA", "MG", "ZN", "CA", "K", "FE"]
}

///|
/// 字符串在数组中.
fn sti_in_list(s : String, list : Array[String]) -> Bool {
  let mut found = false
  for x in list {
    if x == s {
      found = true
      break
    }
  }
  found
}

///|
/// AtomArray → Atom 数组 (供复用 detect_clashes 等 Atom 级 API).
fn sti_arr_to_atoms(arr : AtomArray) -> Array[Atom] {
  let n = arr.len()
  let out : Array[Atom] = Array(capacity=n)
  let mut i = 0
  while i < n {
    let c = arr.coords[i]
    out.push(
      Atom::new(
        name=arr.names[i],
        coord=c,
        resname=arr.res_names[i],
        chainid=arr.chain_ids[i],
        resseq=arr.res_ids[i],
        occupancy=arr.occupancies[i],
        bfactor=arr.b_factors[i],
        element=arr.elements[i],
      ),
    )
    i = i + 1
  }
  out
}

///|
/// PDB 验证 (格式/完整性层): 坐标有限性、occupancy/B 因子范围、元素字段、
/// 标准残基主链完整性、残基编号顺序、未知残基、原子间距冲突
/// (复用 structure_validate 的 detect_clashes).
pub fn sti_pdb_validate(
  arr : AtomArray,
  check_clashes~ : Bool = true,
) -> StiPdbValidationReport {
  let n_atoms = arr.len()
  let res_starts = arr.get_residue_starts()
  let n_res = res_starts.length()
  let chain_starts = arr.get_chain_starts()
  // ---- 1. 坐标有限性 ----
  let coord_issues : Array[String] = []
  let mut i = 0
  while i < n_atoms {
    let c = arr.coords[i]
    if !(c.x == c.x) || !(c.y == c.y) || !(c.z == c.z) {
      coord_issues.push("atom \{i} (\{arr.names[i]}) has NaN coordinate")
    } else if c.x.abs() > 1.0e8 || c.y.abs() > 1.0e8 || c.z.abs() > 1.0e8 {
      coord_issues.push("atom \{i} (\{arr.names[i]}) has implausible coordinate magnitude")
    }
    i = i + 1
  }
  // ---- 2. occupancy 范围 (NaN 比较恒 false, 显式捕获) ----
  let occ_issues : Array[String] = []
  i = 0
  while i < n_atoms {
    let o = arr.occupancies[i]
    if o != o || o < 0.0 || o > 1.0 {
      occ_issues.push(
        "atom \{i} (\{arr.names[i]} \{arr.res_names[i]}\{arr.res_ids[i]}) occupancy \{o} outside [0,1]",
      )
    }
    i = i + 1
  }
  // ---- 3. B 因子范围 (NaN 显式捕获) ----
  let bf_issues : Array[String] = []
  i = 0
  while i < n_atoms {
    let b = arr.b_factors[i]
    if b != b {
      bf_issues.push("atom \{i} (\{arr.names[i]}) NaN B factor")
    } else if b < 0.0 {
      bf_issues.push("atom \{i} (\{arr.names[i]}) negative B factor \{b}")
    } else if b > 500.0 {
      bf_issues.push("atom \{i} (\{arr.names[i]}) unusually large B factor \{b}")
    }
    i = i + 1
  }
  // ---- 4. 元素字段 ----
  let elem_issues : Array[String] = []
  i = 0
  while i < n_atoms {
    if arr.elements[i] == "" {
      elem_issues.push("atom \{i} (\{arr.names[i]}) missing element symbol")
      if elem_issues.length() >= 10 {
        break
      }
    }
    i = i + 1
  }
  // ---- 5. 主链完整性 (标准氨基酸) ----
  let backbone_issues : Array[String] = []
  let std = sti_std_amino_acids()
  let mut ri = 0
  while ri < n_res {
    let s = res_starts[ri]
    let e = if ri + 1 < n_res { res_starts[ri + 1] } else { n_atoms }
    let resname = arr.res_names[s]
    if sti_in_list(resname, std) {
      // 收集残基内原子名
      let mut has_n = false
      let mut has_ca = false
      let mut has_c = false
      let mut has_o = false
      let mut j = s
      while j < e {
        let nm = arr.names[j]
        if nm == "N" {
          has_n = true
        } else if nm == "CA" {
          has_ca = true
        } else if nm == "C" {
          has_c = true
        } else if nm == "O" {
          has_o = true
        }
        j = j + 1
      }
      // CA-only 残基 (CA 轨迹) 跳过完整性检查; 含 N/C/O 任一即认为
      // 该残基携带主链信息, 缺失其余主链原子才算违例
      let has_other = has_n || has_c || has_o
      if has_other {
        let missing = StringBuilder()
        if !has_n {
          missing.write_string("N ")
        }
        if !has_ca {
          missing.write_string("CA ")
        }
        if !has_c {
          missing.write_string("C ")
        }
        if !has_o {
          missing.write_string("O ")
        }
        let m = missing.to_string()
        if m != "" {
          backbone_issues.push(
            "residue \{resname}\{arr.res_ids[s]} (chain \{arr.chain_ids[s]}) missing backbone atoms: \{m}",
          )
        }
      }
    }
    ri = ri + 1
  }
  // ---- 6. 残基编号顺序 (仅同链内比较 — 多链 resseq 重置是 PDB 惯例) ----
  let order_issues : Array[String] = []
  ri = 1
  while ri < n_res {
    let prev = arr.res_ids[res_starts[ri - 1]]
    let cur = arr.res_ids[res_starts[ri]]
    if cur < prev && arr.chain_ids[res_starts[ri]] == arr.chain_ids[res_starts[ri - 1]] {
      order_issues.push(
        "residue numbering decreases at \{arr.res_names[res_starts[ri]]}\{cur} (chain \{arr.chain_ids[res_starts[ri]]})",
      )
      if order_issues.length() >= 10 {
        break
      }
    }
    ri = ri + 1
  }
  // ---- 7. 未知残基 ----
  let resname_issues : Array[String] = []
  let het = sti_common_het()
  ri = 0
  while ri < n_res {
    let s = res_starts[ri]
    let rn = arr.res_names[s]
    if !sti_in_list(rn, std) && !sti_in_list(rn, het) {
      resname_issues.push(
        "non-standard residue \{rn}\{arr.res_ids[s]} (chain \{arr.chain_ids[s]}) not in teaching whitelist",
      )
      if resname_issues.length() >= 10 {
        break
      }
    }
    ri = ri + 1
  }
  // ---- 8. 原子间距冲突 (复用 structure_validate) ----
  let clash_issues : Array[String] = []
  if check_clashes && n_atoms > 1 && n_atoms <= 2000 {
    let atoms = sti_arr_to_atoms(arr)
    if has_severe_clashes(atoms) {
      let result = detect_clashes(atoms)
      clash_issues.push(
        "\{result.num_clashes} clashes detected (see detect_clashes for pairs)",
      )
    }
  }
  // ---- 组装报告 ----
  let checks : Array[StiPdbCheck] = []
  checks.push(
    StiPdbCheck::{
      name: "coordinates_finite",
      passed: coord_issues.length() == 0,
      n_errors: coord_issues.length(),
      n_warnings: 0,
      issues: coord_issues,
    },
  )
  checks.push(
    StiPdbCheck::{
      name: "occupancy_range",
      passed: occ_issues.length() == 0,
      n_errors: occ_issues.length(),
      n_warnings: 0,
      issues: occ_issues,
    },
  )
  checks.push(
    StiPdbCheck::{
      name: "bfactor_range",
      passed: bf_issues.length() == 0,
      n_errors: bf_issues.length(),
      n_warnings: 0,
      issues: bf_issues,
    },
  )
  checks.push(
    StiPdbCheck::{
      name: "element_field",
      passed: true,
      n_errors: 0,
      n_warnings: elem_issues.length(),
      issues: elem_issues,
    },
  )
  checks.push(
    StiPdbCheck::{
      name: "backbone_complete",
      passed: backbone_issues.length() == 0,
      n_errors: backbone_issues.length(),
      n_warnings: 0,
      issues: backbone_issues,
    },
  )
  checks.push(
    StiPdbCheck::{
      name: "residue_ordering",
      passed: true,
      n_errors: 0,
      n_warnings: order_issues.length(),
      issues: order_issues,
    },
  )
  checks.push(
    StiPdbCheck::{
      name: "known_residues",
      passed: true,
      n_errors: 0,
      n_warnings: resname_issues.length(),
      issues: resname_issues,
    },
  )
  checks.push(
    StiPdbCheck::{
      name: "steric_clashes",
      passed: clash_issues.length() == 0,
      n_errors: clash_issues.length(),
      n_warnings: 0,
      issues: clash_issues,
    },
  )
  let mut n_err = 0
  let mut passed = true
  for c in checks {
    if !c.passed {
      passed = false
      n_err = n_err + c.n_errors
    }
  }
  StiPdbValidationReport::{
    passed,
    checks,
    n_atoms,
    n_residues: n_res,
    n_chains: chain_starts.length(),
  }
}

///|
/// PDB 验证报告 → wwPDB 风格文本.
pub fn sti_pdb_report_text(report : StiPdbValidationReport) -> String {
  let sb = StringBuilder()
  sb.write_string("PDB validation report\n")
  sb.write_string(
    "  status  : " + (if report.passed { "PASSED" } else { "FAILED" }) + "\n",
  )
  sb.write_string("  atoms   : \{report.n_atoms}\n")
  sb.write_string("  residues: \{report.n_residues}\n")
  sb.write_string("  chains  : \{report.n_chains}\n")
  for c in report.checks {
    let tag = if c.passed { "PASS " } else { "FAIL " }
    sb.write_string("  [\{tag}] \{c.name} (E=\{c.n_errors}, W=\{c.n_warnings})\n")
    for iss in c.issues {
      sb.write_string("        - \{iss}\n")
    }
  }
  sb.to_string()
}

// ---------------------------------------------------------------------------
// 3. PyMOL / ChimeraX 导出
// ---------------------------------------------------------------------------

///|
/// 显示样式.
pub(all) enum StiExportStyle {
  Cartoon
  Sticks
  Surface
  BallStick
}

///|
/// 着色模式.
pub(all) enum StiExportColor {
  /// 按残基序谱色.
  Spectrum
  /// 按链着色.
  ByChain
  /// 按元素着色.
  ByElement
  /// 单色 (single_color 指定).
  Single
}

///|
/// 导出选项.
pub(all) struct StiExportOptions {
  /// 结构文件名 (脚本 load/open 的路径).
  file_name : String
  /// 查看器内对象名.
  object_name : String
  /// 显示样式.
  style : StiExportStyle
  /// 着色模式.
  coloring : StiExportColor
  /// Single 模式的颜色名.
  single_color : String
  /// 高亮残基编号 (连续区段自动合并).
  highlight_resi : Array[Int32]
  /// 高亮选择名.
  highlight_label : String
}

///|
/// 默认导出选项.
pub fn StiExportOptions::default() -> StiExportOptions {
  StiExportOptions::{
    file_name: "structure.pdb",
    object_name: "bioseqs",
    style: Cartoon,
    coloring: Spectrum,
    single_color: "gray",
    highlight_resi: [],
    highlight_label: "hotspot",
  }
}

///|
/// 残基编号 → 连续区段列表 (升序合并).
pub fn sti_merge_resi_ranges(res_ids : Array[Int32]) -> Array[(Int32, Int32)] {
  let sorted : Array[Int32] = []
  for v in res_ids {
    sorted.push(v)
  }
  sorted.sort_by(fn(a, b) {
    if a < b {
      -1
    } else if a > b {
      1
    } else {
      0
    }
  })
  let out : Array[(Int32, Int32)] = []
  let mut i = 0
  while i < sorted.length() {
    let start = sorted[i]
    let mut end = start
    while i + 1 < sorted.length() && sorted[i + 1] == end + 1 {
      end = end + 1
      i = i + 1
    }
    out.push((start, end))
    i = i + 1
  }
  out
}

///|
/// 区段列表 → "10-15,42" 风格串.
fn sti_ranges_text(ranges : Array[(Int32, Int32)]) -> String {
  let sb = StringBuilder()
  let mut i = 0
  for (lo, hi) in ranges {
    if i > 0 {
      sb.write_char(',')
    }
    if lo == hi {
      sb.write_string(lo.to_string())
    } else {
      sb.write_string("\{lo}-\{hi}")
    }
    i = i + 1
  }
  sb.to_string()
}

///|
/// 对象名清洗 (非字母数字下划线 → '_').
fn sti_sanitize_name(name : String) -> String {
  let out = StringBuilder()
  let mut i = 0
  while i < name.length() {
    let c = name.unsafe_get(i).unsafe_to_char()
    let ok = (c >= 'A' && c <= 'Z') ||
      (c >= 'a' && c <= 'z') ||
      (c >= '0' && c <= '9') ||
      c == '_'
    if i == 0 && c >= '0' && c <= '9' {
      // 数字开头: PyMOL 对象名规范要求字母/下划线开头
      out.write_char('_')
    }
    if ok {
      out.write_char(c)
    } else {
      out.write_char('_')
    }
    i = i + 1
  }
  out.to_string()
}

///|
/// 从 AtomArray 收集链 ID (保持首现顺序).
fn sti_chain_list(arr : AtomArray) -> Array[Char] {
  let out : Array[Char] = []
  let starts = arr.get_chain_starts()
  for s in starts {
    out.push(arr.chain_ids[s])
  }
  out
}

///|
/// 导出 PyMOL `.pml` 脚本.
pub fn sti_export_pymol(arr : AtomArray, options~ : StiExportOptions) -> String {
  let obj = sti_sanitize_name(options.object_name)
  // 高亮选择名与单色名同样清洗 (此前原样插入命令 — 注入面)
  let label = sti_sanitize_name(options.highlight_label)
  let color = sti_sanitize_name(options.single_color)
  let sb = StringBuilder()
  sb.write_string("# PyMOL script generated by BioSeqs (structure_interop)\n")
  sb.write_string(
    "# chains: \{sti_chain_list(arr)}  atoms: \{arr.len()}  residues: \{arr.get_residue_starts().length()}\n",
  )
  sb.write_string("load \{options.file_name}, \{obj}\n")
  sb.write_string("hide everything, \{obj}\n")
  // 样式
  match options.style {
    Cartoon => sb.write_string("show cartoon, \{obj}\n")
    Sticks => sb.write_string("show sticks, \{obj}\n")
    Surface => {
      sb.write_string("show surface, \{obj}\n")
    }
    BallStick => {
      sb.write_string("show spheres, \{obj}\n")
      sb.write_string("show sticks, \{obj}\n")
    }
  }
  // 着色 (PyMOL: spectrum count / util.cbc / util.cbag / color <name>)
  match options.coloring {
    Spectrum => sb.write_string("spectrum count, \{obj}\n")
    ByChain => sb.write_string("util.cbc\n")
    ByElement => sb.write_string("util.cbag\n")
    Single => sb.write_string("color \{color}, \{obj}\n")
  }
  // 高亮
  if options.highlight_resi.length() > 0 {
    let ranges = sti_merge_resi_ranges(options.highlight_resi)
    sb.write_string(
      "select \{label}, \{obj} and resi \{sti_ranges_text(ranges)}\n",
    )
    sb.write_string("show sticks, \{label}\n")
    sb.write_string("color orange, \{label}\n")
  }
  sb.write_string("zoom \{obj}\n")
  sb.to_string()
}

///|
/// 导出 ChimeraX `.cxc` 脚本.
pub fn sti_export_chimerax(arr : AtomArray, options~ : StiExportOptions) -> String {
  let obj = sti_sanitize_name(options.object_name)
  let label = sti_sanitize_name(options.highlight_label)
  let color = sti_sanitize_name(options.single_color)
  let sb = StringBuilder()
  sb.write_string("# ChimeraX script generated by BioSeqs (structure_interop)\n")
  sb.write_string(
    "# chains: \{sti_chain_list(arr)}  atoms: \{arr.len()}  residues: \{arr.get_residue_starts().length()}\n",
  )
  sb.write_string("open \{options.file_name} name \{obj}\n")
  // 样式
  match options.style {
    Cartoon => sb.write_string("style protein cartoon\n")
    Sticks => sb.write_string("style stick\n")
    Surface => {
      sb.write_string("surface\n")
    }
    BallStick => {
      sb.write_string("style ball\n")
    }
  }
  // 着色 (ChimeraX: rainbow / bychain / byelement / color <name>)
  match options.coloring {
    Spectrum => sb.write_string("color rainbow atoms\n")
    ByChain => sb.write_string("color bychain\n")
    ByElement => sb.write_string("color byelement\n")
    Single => sb.write_string("color \{color} atoms\n")
  }
  // 高亮
  if options.highlight_resi.length() > 0 {
    let ranges = sti_merge_resi_ranges(options.highlight_resi)
    sb.write_string(
      "select add #\{obj}:\{sti_ranges_text(ranges)}\n",
    )
    sb.write_string("style sel stick\n")
    sb.write_string("color sel orange\n")
  }
  sb.write_string("view\n")
  sb.write_string("save \{obj}.png supersample 3\n")
  sb.to_string()
}
