///|
/// PAML evolver——序列模拟器对照（PAML 四程序之一：codeml/yn00/baseml/evolver，
/// 其余三程序的控制与结果解析已由 paml_codeml/paml_yn00/paml_baseml 覆盖）。
/// 教学级诚实声明：
///   - 控制文件 MC.mt 格式 parse/write 为真实对照（"name: value" 行 + '*' 注释）
///   - 序列模拟为 stub（环境离线，真实 evolver 二进制不可用；status: "stub"
///     标识区分——对齐 biotite stub 工具模式，非真实模拟算法）

///|
pub suberror EvolverError {
  EvolverError(String)
}

///|
fn evolver_fail(message : String) -> Unit raise EvolverError {
  raise EvolverError(message)
}

///|
pub(all) struct EvolverOption {
  name : String
  value : String
}

///|
pub(all) struct EvolverControl {
  options : Array[EvolverOption]
}

///|
/// 非负整数解码（容错：空串/非数字/含负号 → None），复用 codeml 数字工具。
fn evolver_int_value(text : String) -> Int32? {
  let t = codeml_trim(text)
  if t == "" || !codeml_is_number(t) {
    return None
  }
  let mut v = 0
  for i = 0; i < t.length(); i = i + 1 {
    let c = t.unsafe_get(i).to_int()
    if c < 48 || c > 57 {
      return None
    }
    v = v * 10 + (c - 48)
  }
  Some(v)
}

///|
/// 控制文件解析（MC.mt 格式：'name: value' 行，'*' 注释行与空行跳过，
/// 无冒号行报错——seed/seqfile/treefile/replicates/model/alpha 等）。
pub fn evolver_parse_control(
  text : String,
) -> EvolverControl raise EvolverError {
  let options : Array[EvolverOption] = []
  let lines = codeml_lines(text)
  for line_index in 0..<lines.length() {
    let raw = lines[line_index]
    let comment = codeml_index_of_char(raw, '*'.to_int(), 0)
    let uncommented = if comment >= 0 { raw[0:comment].to_owned() } else { raw }
    let line = codeml_trim(uncommented)
    if line.length() == 0 {
      continue
    }
    let colon = codeml_index_of_char(line, ':'.to_int(), 0)
    if colon <= 0 {
      evolver_fail("malformed evolver control line \{(line_index + 1)}")
    }
    let name = codeml_trim(line[0:colon].to_owned())
    let value = codeml_trim(line[colon + 1:line.length()].to_owned())
    if name.length() == 0 || value.length() == 0 {
      evolver_fail("malformed evolver control line \{(line_index + 1)}")
    }
    options.push(EvolverOption::{ name, value, })
  }
  EvolverControl::{ options, }
}

///|
/// 写出规范控制文件（options 顺序保持，"name: value" 每行）。
pub fn evolver_write_control(control : EvolverControl) -> String {
  let out = StringBuilder()
  for o in control.options {
    out.write_string(o.name)
    out.write_string(": ")
    out.write_string(o.value)
    out.write_char('\n')
  }
  out.to_string()
}

///|
/// options 副本（只读用途）。
pub fn EvolverControl::options(self : EvolverControl) -> Array[EvolverOption] {
  let out : Array[EvolverOption] = []
  for o in self.options {
    out.push(EvolverOption::{ name: o.name, value: o.value, })
  }
  out
}

///|
/// 通用选项取值（按名查找，缺失 → None）。
pub fn EvolverControl::option(self : EvolverControl, name : String) -> String? {
  for o in self.options {
    if o.name == name {
      return Some(o.value)
    }
  }
  None
}

///|
/// seed 选项（非数字/缺失 → None）。
pub fn EvolverControl::seed(self : EvolverControl) -> Int32? {
  match self.option("seed") {
    Some(v) => evolver_int_value(v)
    None => None
  }
}

///|
/// seqfile 选项（缺失 → 空串）。
pub fn EvolverControl::sequence_file(self : EvolverControl) -> String {
  match self.option("seqfile") {
    Some(v) => v
    None => ""
  }
}

///|
/// treefile 选项（缺失 → 空串）。
pub fn EvolverControl::tree_file(self : EvolverControl) -> String {
  match self.option("treefile") {
    Some(v) => v
    None => ""
  }
}

///|
/// replicates 选项（缺失/非数字 → 1，evolver 单次模拟默认）。
pub fn EvolverControl::replicates(self : EvolverControl) -> Int32 {
  match self.option("replicates") {
    Some(v) =>
      match evolver_int_value(v) {
        Some(n) => n
        None => 1
      }
    None => 1
  }
}

///|
/// evolver MC 模型编号 → 名称（JC69/K2P/F81/HKY85/GTR/Custom）。
pub fn evolver_model_name(model : Int32) -> String raise EvolverError {
  match model {
    0 => "JC69"
    1 => "K2P"
    2 => "F81"
    3 => "HKY85"
    4 => "GTR"
    5 => "Custom"
    m => {
      evolver_fail("unknown evolver model \{m}")
      ""
    }
  }
}

///|
pub(all) struct EvolverSimResult {
  /// "stub" 标识——诚实声明非真实 evolver 模拟。
  status : String
  message : String
  sequence_count : Int32
  site_count : Int32
  replicates : Int32
}

///|
/// 序列模拟——教学级 stub：环境离线真实 evolver 二进制不可用，status:
/// "stub" 标识占位非真实模拟；仅校验参数语义（replicates 从控制透传，
/// 缺省 1）并返回输出形状约定。
pub fn evolver_simulate(
  control : EvolverControl,
  sequence_count~ : Int32,
  site_count~ : Int32,
) -> EvolverSimResult raise EvolverError {
  if sequence_count < 2 {
    evolver_fail("evolver sequence_count must be at least two")
  }
  if site_count < 1 {
    evolver_fail("evolver site_count must be at least one")
  }
  if sequence_count > 10000 || site_count > 1000000 {
    evolver_fail("evolver sequence/site count exceeds teaching-grade limits")
  }
  EvolverSimResult::{
    status: "stub",
    message: "teaching-grade stub: real evolver simulation unavailable offline",
    sequence_count,
    site_count,
    replicates: control.replicates(),
  }
}
