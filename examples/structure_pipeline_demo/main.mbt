///|
/// structure_pipeline demo — 本地结构库索引 + 断点续跑 + 并发下载.
///
/// 场景: 批量拉取一批 PDB 条目到本地结构库 (注入 fetch 模拟网络, 其中一个
/// 条目首次下载失败), 展示:
///   1. 批量下载 (wave 调度, concurrency=2) → 首次报告 (3 done / 1 failed);
///   2. journal 断点持久化 (每 wave 落盘) → TSV 内容;
///   3. 断点续跑: 恢复 journal 二次 run → 已完成 skipped, 失败项重试成功;
///   4. 本地结构库索引: 扫描下载结果目录 → 元数据 (ID/格式/ATOM 计数)
///      → 增量刷新 → 按 ID 加载结构 → 统计.

///|
/// 20 行伪 ATOM 内容 (注入 fetch 的返回).
fn stp_fake_content() -> String? {
  let sb = StringBuilder()
  let mut k = 1
  while k <= 20 {
    sb.write_string("ATOM      ")
    sb.write_string(k.to_string())
    sb.write_string("  CA  ALA A   ")
    sb.write_string(k.to_string())
    sb.write_string("       1.000   0.000   0.000  1.00 20.00           C\n")
    k = k + 1
  }
  Some(sb.to_string())
}

///|
fn main {
  let fs = @src.stp_mem_fs()

  println("=== 1. Batch download (wave scheduling, concurrency=2) ===")
  // 5 个下载任务; pdb4 的 URL 首次返回 None (模拟网络失败)
  let specs : Array[@src.StpDownloadSpec] = []
  let fail_urls : Map[String, Bool] = Map([])
  let mut i = 1
  while i <= 5 {
    let url = "https://files.example.org/pdb" + i.to_string() + ".pdb"
    if i == 4 {
      fail_urls.set(url, true)
    }
    specs.push(@src.StpDownloadSpec::{
      id: "pdb" + i.to_string(),
      url,
      dest: "structures/pdb" + i.to_string() + ".pdb",
    })
    i = i + 1
  }
  let fs_dyn = fs
  let fail_dyn = fail_urls
  // 注入 fetch: 网络故障版本 (pdb4 返回 None) 与恢复版本
  let fetch_broken = fn(url : String) -> String? {
    if fail_dyn.get(url) is Some(_) {
      return None
    }
    stp_fake_content()
  }
  let fetch_ok = fn(_url : String) -> String? { stp_fake_content() }
  let r1 = @src.stp_batch_download(
    specs,
    fs=fs_dyn,
    fetch=fetch_broken,
    journal_path="jobs/journal.tsv",
    concurrency=2,
  )
  println(
    "run 1: total=\{r1.n_total} done=\{r1.n_done} failed=\{r1.n_failed} skipped=\{r1.n_skipped} waves=\{r1.n_waves}",
  )
  for o in r1.outcomes {
    println(
      "  \{o.id}: \{o.status} (wave \{o.wave}, \{o.bytes} bytes) \{o.error}",
    )
  }

  println("\n=== 2. Journal checkpoint (persisted per wave) ===")
  match (fs_dyn.read_file)("jobs/journal.tsv") {
    Some(text) =>
      for line in text.split("\n").collect() {
        if line != "" {
          println("  \{line.to_owned()}")
        }
      }
    None => println("  (missing)")
  }

  println("\n=== 3. Resume run (fetch recovered) ===")
  let restored = @src.StpBatchJournal::load(fs_dyn, "jobs/journal.tsv")
  let r2 = match restored {
    Some(j) =>
      @src.stp_batch_download(
        specs,
        fs=fs_dyn,
        fetch=fetch_ok,
        journal=Some(j),
        journal_path="jobs/journal.tsv",
        concurrency=2,
      )
    None => {
      println("  (journal missing — full re-run)")
      @src.stp_batch_download(specs, fs=fs_dyn, fetch=fetch_ok, concurrency=2)
    }
  }
  println(
    "run 2: total=\{r2.n_total} done=\{r2.n_done} failed=\{r2.n_failed} skipped=\{r2.n_skipped} waves=\{r2.n_waves}",
  )
  for o in r2.outcomes {
    println("  \{o.id}: \{o.status} (wave \{o.wave})")
  }

  println("\n=== 4. Local structure index ===")
  let idx = @src.StpLocalStructureIndex::new(root="structures")
  let scan = idx.scan(fs_dyn)
  println(
    "scan : added=\{scan.added} updated=\{scan.updated} removed=\{scan.removed} unchanged=\{scan.unchanged} total=\{scan.total}",
  )
  let (n_files, total_bytes, n_pdb, n_cif) = idx.stats()
  println(
    "stats: files=\{n_files} bytes=\{total_bytes} pdb=\{n_pdb} cif=\{n_cif}",
  )
  for e in idx.list() {
    println("  \{e.id} [\{e.format}] atoms=\{e.n_atoms} size=\{e.size_bytes}")
  }
  // 增量刷新 (无变化)
  let scan2 = idx.scan(fs_dyn)
  println(
    "rescan: added=\{scan2.added} updated=\{scan2.updated} unchanged=\{scan2.unchanged}",
  )

  println("\n=== 5. Load structure from index ===")
  match idx.load_file(fs_dyn, "pdb1") {
    Some(arr) =>
      println(
        "pdb1 loaded: atoms=\{arr.len()} residues=\{arr.get_residue_starts().length()}",
      )
    None => println("pdb1 load failed")
  }
  match idx.load_file(fs_dyn, "nonexistent") {
    Some(_) => println("nonexistent loaded (unexpected)")
    None => println("nonexistent: None (as expected)")
  }
}
