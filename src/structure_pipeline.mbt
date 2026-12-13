/// structure_pipeline.mbt — 缓存与批量管线: 本地结构库索引 + 断点续跑 + 并发下载.
///
/// 与第 6 项 web_api 的"传输无关"设计互为镜像: 真实文件系统与网络栈均由
/// 宿主注入 (`StpFileSystem` / `fetch~` 回调), 库内提供确定性的调度与状态
/// 管理核心, 离线可测. 三块能力:
///
/// 1. 本地结构库索引: `StpLocalStructureIndex` — 扫描目录 (按扩展名过滤
///    .pdb/.cif)、文件名去扩展名得结构 ID、提取元数据 (大小/mtime/ATOM
///    计数)、增量刷新 (mtime+size 变化重读、消失文件移除)、按 ID 检索与
///    `stp_local_index_load_file` 衔接既有解析栈 (parse_pdb/parse_mmcif);
/// 2. 断点续跑: `StpBatchJournal` — 任务状态机 (pending/running/done/
///    failed + attempts + error), TSV 文本持久化 (`stp_journal_save_text`/
///    `stp_journal_load_text` 与 fs 读写包装), 恢复后 `stp_journal_pending`
///    跳过已完成项;
/// 3. 并发下载: `stp_batch_download` — wave 调度器 (每 wave `concurrency`
///    个任务交错推进, 宿主注入的 fetch 可异步实现真并行), 与 journal 联动
///    实现"跳过已完成 + 失败重试 + 每 wave 后持久化断点", 产出逐任务
///    outcome 报告 (done/failed/skipped).
///
/// 诚实声明 (与 Airflow/Make/snakemake 类管线与真缓存系统的差距):
/// - MoonBit 无原生线程/async 运行时 — "并发"为 wave 划分调度抽象, 同一
///   wave 内任务顺序调用注入 fetch, 真并行取决于宿主实现 (异步 IO 时同
///   wave 任务可重叠); 调度语义 (分组/断点/重试) 与真并发等价且确定性可测;
/// - 文件系统为注入回调抽象, 无路径安全/原子写/锁 — 崩溃恢复依赖 journal
///   每 wave 落盘 (最后一个 wave 可能丢一次写入);
/// - 结构元数据仅数 ATOM/HETATM 前缀行 (PDB 与 mmCIF 数据行通用), 不解析
///   header; .gz 压缩文件不在默认扫描范围 (宿主需先解压);
/// - journal 为 TSV 明文 (error 内 tab/换行替换为空格), 无 schema 版本迁移;
/// - 筛查/教学/原型级定位.

// ---------------------------------------------------------------------------
// 1. 注入式文件系统
// ---------------------------------------------------------------------------

///|
/// 注入式文件系统回调集 (宿主桥接; 教学级全部无 raise, 失败以 None/-1/false
/// 表示). 与第 6 项 handle_raw / 仓库 fetch~ 注入惯例一致.
pub(all) struct StpFileSystem {
  /// 列目录文件名 (不含路径前缀; 失败返回 []).
  list_dir : (String) -> Array[String]
  /// 读文本文件 (失败 None).
  read_file : (String) -> String?
  /// 写文本文件 (成功 true).
  write_file : (String, String) -> Bool
  /// 文件字节数 (失败 -1).
  file_size : (String) -> Int
  /// 文件 mtime (秒; 失败 -1.0).
  file_mtime : (String) -> Double
}

///|
/// 内存文件系统 (测试/演示用): Map 路径 → 内容, mtime 逐次写入递增.
pub fn stp_mem_fs() -> StpFileSystem {
  let files : Map[String, String] = Map([])
  let mtimes : Map[String, Double] = Map([])
  let mut write_clock = 1.0
  StpFileSystem::{
    list_dir: fn(dir) {
      let out : Array[String] = []
      // 尾斜杠归一化 (避免 "structures/" 双斜杠匹配失败)
      let d = if dir.has_suffix("/") {
        web_take_before(dir, 0, dir.length() - 1)
      } else {
        dir
      }
      for kv in files {
        let path = kv.0
        // 前缀匹配 dir
        let dlen = d.length()
        if path.length() > dlen + 1 &&
          web_take_before(path, 0, dlen) == d &&
          path.unsafe_get(dlen).unsafe_to_char() == '/' {
          // 取 dir 之后的第一段
          let rest = web_take_before(path, dlen + 1, path.length())
          // 嵌套子路径 (含 '/') 不是直接子文件 — 跳过
          let mut has_slash = false
          let mut i = 0
          while i < rest.length() {
            if rest.unsafe_get(i).unsafe_to_char() == '/' {
              has_slash = true
              break
            }
            i = i + 1
          }
          if !has_slash {
            // 去重
            let mut dup = false
            for o in out {
              if o == rest {
                dup = true
                break
              }
            }
            if !dup {
              out.push(rest)
            }
          }
        }
      }
      out
    },
    read_file: fn(path) { files.get(path) },
    write_file: fn(path, content) {
      write_clock = write_clock + 1.0
      files.set(path, content)
      mtimes.set(path, write_clock)
      true
    },
    file_size: fn(path) {
      match files.get(path) {
        Some(c) => c.length()
        None => -1
      }
    },
    file_mtime: fn(path) {
      match mtimes.get(path) {
        Some(t) => t
        None => -1.0
      }
    },
  }
}

// ---------------------------------------------------------------------------
// 2. 本地结构库索引
// ---------------------------------------------------------------------------

///|
/// 索引条目 (一个本地结构文件).
pub(all) struct StpIndexEntry {
  /// 结构 ID (文件名去扩展名, 如 "1abc").
  id : String
  /// 文件路径 (root/name).
  file_path : String
  /// 格式 ("pdb" 或 "cif").
  format : String
  /// 字节数.
  size_bytes : Int
  /// mtime (宿主语义).
  mtime : Double
  /// ATOM/HETATM 行计数 (PDB 与 mmCIF 数据行通用).
  n_atoms : Int
}

///|
/// 扫描报告.
pub(all) struct StpScanReport {
  /// 本次新增.
  added : Int32
  /// 元数据更新 (mtime/size 变化).
  updated : Int32
  /// 从索引移除 (文件消失).
  removed : Int32
  /// 未变化.
  unchanged : Int32
  /// 索引总数.
  total : Int32
}

///|
/// 本地结构库索引.
pub struct StpLocalStructureIndex {
  /// 库根目录.
  root : String
  /// 索引条目 (ID → 条目).
  entries : Map[String, StpIndexEntry]
  /// 上传顺序.
  order : Array[String]
  /// 已执行扫描次数.
  mut n_scans : Int32
}

///|
/// 创建空索引.
pub fn StpLocalStructureIndex::new(root~ : String = "structures") -> StpLocalStructureIndex {
  StpLocalStructureIndex::{
    root,
    entries: Map([]),
    order: [],
    n_scans: 0,
  }
}

///|
/// 文件名 → (结构 ID, 格式): 支持名.pdb / 名.cif; 其余 None.
fn stp_split_name(file_name : String) -> (String, String)? {
  if file_name.has_suffix(".pdb") {
    let stem = web_take_before(file_name, 0, file_name.length() - 4)
    if stem != "" {
      return Some((stem, "pdb"))
    }
    return None
  }
  if file_name.has_suffix(".cif") {
    let stem = web_take_before(file_name, 0, file_name.length() - 4)
    if stem != "" {
      return Some((stem, "cif"))
    }
    return None
  }
  None
}

///|
/// ATOM/HETATM 前缀行计数 (PDB 与 mmCIF 数据行通用).
fn stp_count_atom_lines(content : String) -> Int {
  let n = content.length()
  let mut count = 0
  let mut line_start = 0
  let mut i = 0
  while i <= n {
    if i == n || content.unsafe_get(i).unsafe_to_char() == '\n' {
      // 检查 [line_start, i) 行首
      let mut j = line_start
      while j < i && content.unsafe_get(j).unsafe_to_char() == ' ' {
        j = j + 1
      }
      if j + 4 <= i {
        let a = content.unsafe_get(j).unsafe_to_char()
        if a == 'A' &&
          content.unsafe_get(j + 1).unsafe_to_char() == 'T' &&
          content.unsafe_get(j + 2).unsafe_to_char() == 'O' &&
          content.unsafe_get(j + 3).unsafe_to_char() == 'M' {
          count = count + 1
        } else if j + 6 <= i &&
          a == 'H' &&
          content.unsafe_get(j + 1).unsafe_to_char() == 'E' &&
          content.unsafe_get(j + 2).unsafe_to_char() == 'T' &&
          content.unsafe_get(j + 3).unsafe_to_char() == 'A' &&
          content.unsafe_get(j + 4).unsafe_to_char() == 'T' &&
          content.unsafe_get(j + 5).unsafe_to_char() == 'M' {
          count = count + 1
        }
      }
      line_start = i + 1
    }
    i = i + 1
  }
  count
}

///|
/// 扫描目录并增量更新索引: 新文件加入、mtime/size 变化重读元数据、
/// 消失文件移除.
pub fn StpLocalStructureIndex::scan(
  self : StpLocalStructureIndex,
  fs : StpFileSystem,
) -> StpScanReport {
  self.n_scans = self.n_scans + 1
  let names = (fs.list_dir)(self.root)
  let present : Map[String, Bool] = Map([])
  let mut added = 0
  let mut updated = 0
  let mut unchanged = 0
  for name in names {
    match stp_split_name(name) {
      Some((id, fmt)) => {
        let path = self.root + "/" + name
        present.set(id, true)
        let size = (fs.file_size)(path)
        let mtime = (fs.file_mtime)(path)
        match self.entries.get(id) {
          Some(old) => {
            // 增量: mtime 与 size 均不变则跳过
            if old.mtime == mtime && old.size_bytes == size {
              unchanged = unchanged + 1
            } else {
              let meta = match (fs.read_file)(path) {
                Some(c) => stp_count_atom_lines(c)
                None => old.n_atoms
              }
              self.entries.set(
                id,
                StpIndexEntry::{
                  id,
                  file_path: path,
                  format: fmt,
                  size_bytes: size,
                  mtime,
                  n_atoms: meta,
                },
              )
              updated = updated + 1
            }
          }
          None => {
            let meta = match (fs.read_file)(path) {
              Some(c) => stp_count_atom_lines(c)
              None => 0
            }
            self.entries.set(
              id,
              StpIndexEntry::{
                id,
                file_path: path,
                format: fmt,
                size_bytes: size,
                mtime,
                n_atoms: meta,
              },
            )
            self.order.push(id)
            added = added + 1
          }
        }
      }
      None => ()
    }
  }
  // 移除消失的文件
  let removed_ids : Array[String] = []
  for id in self.order {
    if !(present.get(id) is Some(_)) {
      removed_ids.push(id)
    }
  }
  for id in removed_ids {
    let _ = self.entries.remove(id)
    let mut idx = -1
    let mut i = 0
    while i < self.order.length() {
      if self.order[i] == id {
        idx = i
        break
      }
      i = i + 1
    }
    if idx >= 0 {
      let _ = self.order.remove(idx)
    }
  }
  let removed = removed_ids.length()
  StpScanReport::{
    added: added,
    updated: updated,
    removed: removed,
    unchanged: unchanged,
    total: self.order.length(),
  }
}

///|
/// 按 ID 检索.
pub fn StpLocalStructureIndex::get(
  self : StpLocalStructureIndex,
  id : String,
) -> StpIndexEntry? {
  self.entries.get(id)
}

///|
/// 全部条目 (扫描顺序).
pub fn StpLocalStructureIndex::list(self : StpLocalStructureIndex) -> Array[StpIndexEntry] {
  let out : Array[StpIndexEntry] = []
  for id in self.order {
    match self.entries.get(id) {
      Some(e) => out.push(e)
      None => ()
    }
  }
  out
}

///|
/// 索引统计 (文件数 / 总字节 / 格式分布).
pub fn StpLocalStructureIndex::stats(self : StpLocalStructureIndex) -> (Int32, Int, Int32, Int32) {
  let entries = self.list()
  let mut total_bytes = 0
  let mut n_pdb = 0
  let mut n_cif = 0
  for e in entries {
    total_bytes = total_bytes + e.size_bytes
    if e.format == "pdb" {
      n_pdb = n_pdb + 1
    } else {
      n_cif = n_cif + 1
    }
  }
  (entries.length(), total_bytes, n_pdb, n_cif)
}

///|
/// 加载索引条目对应的结构 (按格式分派 parse_pdb / parse_mmcif; 解析失败
/// 或空结构 None).
pub fn StpLocalStructureIndex::load_file(
  self : StpLocalStructureIndex,
  fs : StpFileSystem,
  id : String,
) -> AtomArray? {
  match self.entries.get(id) {
    Some(e) =>
      match (fs.read_file)(e.file_path) {
        Some(content) => {
          let atoms = if e.format == "cif" {
            parse_mmcif(content).to_atoms()
          } else {
            parse_pdb(content).get_models().first_or_empty().get_atoms()
          }
          if atoms.length() == 0 {
            None
          } else {
            Some(AtomArray::from_atoms(atoms))
          }
        }
        None => None
      }
    None => None
  }
}

///|
/// Array 首元素 (空返回空数组 — Model 无 atoms 时的容错).
fn Array::first_or_empty(self : Array[Model]) -> Model {
  if self.length() > 0 {
    self[0]
  } else {
    Model::new(id=1)
  }
}

// ---------------------------------------------------------------------------
// 3. 断点续跑 journal
// ---------------------------------------------------------------------------

///|
/// 任务状态: "pending" / "running" / "done" / "failed".
pub(all) struct StpTaskState {
  /// 任务 ID.
  id : String
  /// 状态.
  status : String
  /// 执行尝试次数.
  attempts : Int32
  /// 最近错误 (空串无).
  error : String
  /// 结果引用 (下载目标路径等).
  result_ref : String
}

///|
/// 断点续跑任务账本.
pub struct StpBatchJournal {
  /// 任务状态 (ID → state).
  tasks : Map[String, StpTaskState]
  /// 任务顺序.
  order : Array[String]
  /// 运行标识.
  run_id : String
}

///|
/// 新建账本 (全部 pending).
pub fn StpBatchJournal::new(ids : Array[String], run_id~ : String = "run") -> StpBatchJournal {
  let j = StpBatchJournal::{ tasks: Map([]), order: [], run_id }
  for id in ids {
    j.tasks.set(
      id,
      StpTaskState::{ id, status: "pending", attempts: 0, error: "", result_ref: "" },
    )
    j.order.push(id)
  }
  j
}

///|
/// 状态标记 (attempts 自增).
pub fn StpBatchJournal::mark(
  self : StpBatchJournal,
  id : String,
  status~ : String,
  error~ : String = "",
  result_ref~ : String = "",
) -> Unit {
  let existing = self.tasks.get(id)
  let (attempts, keep_err, keep_ref) = match existing {
    Some(st) => {
      let attempts = if status == "done" || status == "failed" {
        st.attempts + 1
      } else {
        st.attempts
      }
      // 空 error 不覆盖历史失败原因; 空 result_ref 同理
      let keep_err = if error != "" { error } else { st.error }
      let keep_ref = if result_ref != "" { result_ref } else { st.result_ref }
      (attempts, keep_err, keep_ref)
    }
    None => {
      // 未知 id 自动注册 (specs 含 journal 外的新任务时增量生效)
      self.order.push(id)
      (if status == "done" || status == "failed" { 1 } else { 0 }, error, result_ref)
    }
  }
  self.tasks.set(
    id,
    StpTaskState::{ id, status, attempts, error: keep_err, result_ref: keep_ref },
  )
}

///|
/// 待执行任务 (pending 与僵死 running; failed 不含 — 重试由调用方控制).
pub fn StpBatchJournal::pending(self : StpBatchJournal) -> Array[String] {
  let out : Array[String] = []
  for id in self.order {
    match self.tasks.get(id) {
      Some(st) =>
        if st.status == "pending" || st.status == "running" {
          out.push(id)
        }
      None => ()
    }
  }
  out
}

///|
/// 已完成任务数.
pub fn StpBatchJournal::n_done(self : StpBatchJournal) -> Int32 {
  let mut n = 0
  for id in self.order {
    match self.tasks.get(id) {
      Some(st) => if st.status == "done" { n = n + 1 } else { () }
      None => ()
    }
  }
  n
}

///|
/// journal → TSV 文本: 每行 "id\tstatus\tattempts\terror\tresult_ref"
/// (error 中 tab/换行替换为空格; 首行为 run_id 注释).
pub fn StpBatchJournal::save_text(self : StpBatchJournal) -> String {
  let sb = StringBuilder()
  sb.write_string("#run_id\t" + self.run_id + "\n")
  for id in self.order {
    match self.tasks.get(id) {
      Some(st) => {
        // error 清洗: tab/换行 → 空格
        let err = StringBuilder()
        let mut i = 0
        while i < st.error.length() {
          let c = st.error.unsafe_get(i).unsafe_to_char()
          if c == '\t' || c == '\n' || c == '\r' {
            err.write_char(' ')
          } else {
            err.write_char(c)
          }
          i = i + 1
        }
        sb.write_string(
          st.id +
          "\t" +
          st.status +
          "\t" +
          st.attempts.to_string() +
          "\t" +
          err.to_string() +
          "\t" +
          st.result_ref +
          "\n",
        )
      }
      None => ()
    }
  }
  sb.to_string()
}

///|
/// TSV 文本 → journal (行数不足/字段异常跳过该行).
pub fn StpBatchJournal::load_text(text : String) -> StpBatchJournal? {
  let lines = text.split("\n").collect()
  // 先扫 run_id 注释行
  let mut run_id = "restored"
  for line in lines {
    let l = line.to_owned()
    if l.has_prefix("#run_id\t") {
      let parts = l.split("\t").collect()
      if parts.length() >= 2 {
        run_id = parts[1].to_owned()
      }
      break
    }
  }
  let j = StpBatchJournal::{ tasks: Map([]), order: [], run_id }
  let mut any = false
  for line in lines {
    let l = line.to_owned()
    if l.has_prefix("#run_id\t") || l == "" {
      continue
    }
    let parts = l.split("\t").collect()
    if parts.length() < 2 {
      continue
    }
    let id = parts[0].to_owned()
    let status = parts[1].to_owned()
    let attempts = match web_parse_double(parts[2].to_owned()) {
      Some(d) => @math.floor(d).to_int()
      None => 0
    }
    let error = if parts.length() > 3 { parts[3].to_owned() } else { "" }
    let result = if parts.length() > 4 { parts[4].to_owned() } else { "" }
    j.tasks.set(
      id,
      StpTaskState::{ id, status, attempts: attempts, error, result_ref: result },
    )
    j.order.push(id)
    any = true
  }
  if any {
    Some(j)
  } else {
    None
  }
}

///|
/// journal 落盘 (断点持久化).
pub fn StpBatchJournal::save(
  self : StpBatchJournal,
  fs : StpFileSystem,
  path : String,
) -> Bool {
  (fs.write_file)(path, self.save_text())
}

///|
/// 从文件恢复 (断点续跑入口; 文件不存在或解析失败 None).
pub fn StpBatchJournal::load(
  fs : StpFileSystem,
  path : String,
) -> StpBatchJournal? {
  match (fs.read_file)(path) {
    Some(text) => StpBatchJournal::load_text(text)
    None => None
  }
}

// ---------------------------------------------------------------------------
// 4. 并发下载调度器
// ---------------------------------------------------------------------------

///|
/// 下载任务描述.
pub(all) struct StpDownloadSpec {
  /// 任务 ID (journal 键).
  id : String
  /// 下载 URL (注入 fetch 的参数).
  url : String
  /// 落盘路径.
  dest : String
}

///|
/// 单任务结果.
pub(all) struct StpDownloadOutcome {
  /// 任务 ID.
  id : String
  /// "done" / "failed" / "skipped" (journal 已 done).
  status : String
  /// 写入字节数 (skipped/failed 0).
  bytes : Int
  /// 所属 wave (1-based; skipped 0).
  wave : Int32
  /// 失败原因.
  error : String
}

///|
/// 批量下载报告.
pub(all) struct StpDownloadReport {
  /// 任务总数.
  n_total : Int32
  /// 成功.
  n_done : Int32
  /// 失败.
  n_failed : Int32
  /// 跳过 (journal 已 done).
  n_skipped : Int32
  /// wave 数.
  n_waves : Int32
  /// 逐任务结果.
  outcomes : Array[StpDownloadOutcome]
}

///|
/// 批量下载管线 (断点续跑 + wave 调度):
/// - journal 已 done 的任务 → skipped (断点续跑核心);
/// - 待执行任务按 `concurrency` 划分 wave, 每 wave 顺序调用注入 fetch
///   (宿主可异步实现真并行), 成功 → write_file 落盘 + mark_done;
/// - `retry_failed` 为 true 时 failed 任务再次尝试, 否则跳过;
/// - `journal_path` 非空时每 wave 后持久化 journal (断点落盘).
pub fn stp_batch_download(
  specs : Array[StpDownloadSpec],
  fs~ : StpFileSystem,
  fetch~ : (String) -> String?,
  journal~ : StpBatchJournal? = None,
  journal_path~ : String = "",
  concurrency~ : Int32 = 4,
  retry_failed~ : Bool = true,
) -> StpDownloadReport {
  let conc = if concurrency < 1 { 1 } else { concurrency }
  // journal 语义: 传入则沿用; None 且 journal_path 非空时先尝试从文件
  // 恢复 (load-or-create) — 防止"忘记手动 load"直接覆盖历史断点
  let local_ids : Array[String] = []
  for sp in specs {
    local_ids.push(sp.id)
  }
  let jrn = match journal {
    Some(j) => j
    None =>
      if journal_path != "" {
        match StpBatchJournal::load(fs, journal_path) {
          Some(restored) => restored
          None => StpBatchJournal::new(local_ids, run_id="run")
        }
      } else {
        StpBatchJournal::new(local_ids, run_id="run")
      }
  }
  let outcomes : Array[StpDownloadOutcome] = []
  let mut n_done = 0
  let mut n_failed = 0
  let mut n_skipped = 0
  // 待执行集合 (跳过 journal 已 done; failed 视 retry_failed)
  let todo : Array[StpDownloadSpec] = []
  for sp in specs {
    match jrn.tasks.get(sp.id) {
      Some(st) => {
        if st.status == "done" {
          outcomes.push(
            StpDownloadOutcome::{ id: sp.id, status: "skipped", bytes: 0, wave: 0, error: "" },
          )
          n_skipped = n_skipped + 1
        } else if st.status == "failed" && !retry_failed {
          outcomes.push(
            StpDownloadOutcome::{
              id: sp.id,
              status: "failed",
              bytes: 0,
              wave: 0,
              error: st.error,
            },
          )
          n_failed = n_failed + 1
        } else {
          todo.push(sp)
        }
      }
      None => todo.push(sp)
    }
  }
  // wave 调度
  let n_todo = todo.length()
  let mut offset = 0
  let mut wave = 0
  while offset < n_todo {
    wave = wave + 1
    let size = if offset + conc <= n_todo { conc } else { n_todo - offset }
    let mut k = 0
    while k < size {
      let sp = todo[offset + k]
      jrn.mark(sp.id, status="running")
      match fetch(sp.url) {
        Some(content) => {
          let ok = (fs.write_file)(sp.dest, content)
          if ok {
            jrn.mark(sp.id, status="done", result_ref=sp.dest)
            outcomes.push(
              StpDownloadOutcome::{
                id: sp.id,
                status: "done",
                bytes: content.length(),
                wave: wave,
                error: "",
              },
            )
            n_done = n_done + 1
          } else {
            jrn.mark(sp.id, status="failed", error="write failed: " + sp.dest)
            outcomes.push(
              StpDownloadOutcome::{
                id: sp.id,
                status: "failed",
                bytes: 0,
                wave: wave,
                error: "write failed",
              },
            )
            n_failed = n_failed + 1
          }
        }
        None => {
          jrn.mark(sp.id, status="failed", error="fetch returned none")
          outcomes.push(
            StpDownloadOutcome::{
              id: sp.id,
              status: "failed",
              bytes: 0,
              wave: wave,
              error: "fetch returned none",
            },
          )
          n_failed = n_failed + 1
        }
      }
      k = k + 1
    }
    offset = offset + size
    // 每 wave 后断点落盘
    if journal_path != "" {
      let _ = StpBatchJournal::save(jrn, fs, journal_path)
    }
  }
  StpDownloadReport::{
    n_total: specs.length(),
    n_done: n_done,
    n_failed: n_failed,
    n_skipped: n_skipped,
    n_waves: wave,
    outcomes,
  }
}
