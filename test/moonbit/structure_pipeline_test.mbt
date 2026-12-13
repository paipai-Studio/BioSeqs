///|
/// Tests for structure_pipeline: injected filesystem, local structure index
/// (scan/incremental/load), resumable batch journal (TSV persistence), and
/// the wave-scheduled batch downloader with checkpoint/resume semantics.

// --- fixtures ---------------------------------------------------------------

///|
/// 可解析的 PDB 文本 (n 个 CA, ALA).
fn stp_test_pdb(n : Int32) -> String {
  let qs = @src.tms_sample_helix(n)
  let residues : Array[@src.Residue] = []
  let mut i = 0
  for p in qs {
    let atom = @src.Atom::new(
      name="CA",
      coord=@src.Vector3::new(p.x, p.y, p.z),
      resname="ALA",
      chainid='A',
      resseq=i + 1,
      bfactor=20.0,
      element="C",
    )
    residues.push(
      @src.Residue::new(resname="ALA", chainid='A', resseq=i + 1, atoms=[atom]),
    )
    i = i + 1
  }
  let st = @src.Structure::new(id="t", models=[
    @src.Model::new(id=1, chains=[@src.Chain::new(id='A', residues~)]),
  ])
  @src.write_pdb(st)
}

///|
/// 可解析的 mmCIF 文本.
fn stp_test_cif() -> String {
  let st = @src.mmcif_sample_structure()
  @src.write_mmcif(st)
}

///|
/// 构造内存 fs 并写入一批结构文件 (root 下).
fn stp_test_fs() -> @src.StpFileSystem {
  let fs = @src.stp_mem_fs()
  let _ = (fs.write_file)("structures/1abc.pdb", stp_test_pdb(20))
  let _ = (fs.write_file)("structures/2def.pdb", stp_test_pdb(25))
  let _ = (fs.write_file)("structures/3ghi.cif", stp_test_cif())
  fs
}

///|
/// 下载任务列表 (root 下 n 个 pdb).
fn stp_test_specs(
  n : Int32,
  root~ : String = "dl",
) -> Array[@src.StpDownloadSpec] {
  let specs : Array[@src.StpDownloadSpec] = []
  let mut i = 1
  while i <= n {
    specs.push(@src.StpDownloadSpec::{
      id: "pdb" + i.to_string(),
      url: "https://files.example.org/pdb" + i.to_string() + ".pdb",
      dest: root + "/pdb" + i.to_string() + ".pdb",
    })
    i = i + 1
  }
  specs
}

///|
/// 确定性 fetch 注入: url 含 "fail" → None, 否则返回占位内容.
fn stp_test_fetch(fail_urls~ : Array[String] = []) -> (String) -> String? {
  let fails : Map[String, Bool] = Map([])
  for u in fail_urls {
    fails.set(u, true)
  }
  fn(url) {
    if fails.get(url) is Some(_) {
      return None
    }
    // 3 行伪 ATOM 内容 (计数验证用)
    Some(
      "ATOM      1  CA  ALA A   1\nATOM      2  CA  ALA A   2\nATOM      3  CA  ALA A   3\n",
    )
  }
}

// --- filesystem -------------------------------------------------------------

///|
test "stp_mem_fs_roundtrip" {
  let fs = @src.stp_mem_fs()
  assert_true((fs.write_file)("a/b.txt", "hello"))
  assert_eq((fs.read_file)("a/b.txt").unwrap(), "hello")
  assert_true((fs.file_size)("a/b.txt") == 5)
  assert_true((fs.file_mtime)("a/b.txt") > 0.0)
  assert_true((fs.read_file)("a/missing.txt") is None)
  assert_true((fs.file_size)("a/missing.txt") == -1)
  // 目录列表
  let _ = (fs.write_file)("a/c.txt", "x")
  let names = (fs.list_dir)("a")
  assert_true(names.length() == 2)
}

// --- local index ------------------------------------------------------------

///|
test "stp_index_scan_and_metadata" {
  let fs = stp_test_fs()
  let idx = @src.StpLocalStructureIndex::new(root="structures")
  let report = idx.scan(fs)
  assert_eq(report.added, 3)
  assert_eq(report.updated, 0)
  assert_eq(report.removed, 0)
  assert_eq(report.total, 3)
  // 元数据
  match idx.get("1abc") {
    Some(e) => {
      assert_eq(e.format, "pdb")
      assert_eq(e.file_path, "structures/1abc.pdb")
      // write_pdb 输出含 MODEL 行包裹, ATOM 行数 = 20
      assert_eq(e.n_atoms, 20)
      assert_true(e.size_bytes > 0)
      assert_true(e.mtime > 0.0)
    }
    None => abort("1abc should be indexed")
  }
  // cif
  match idx.get("3ghi") {
    Some(e) => {
      assert_eq(e.format, "cif")
      assert_true(e.n_atoms >= 8)
    }
    None => abort("3ghi should be indexed")
  }
  // 重复扫描: 全部 unchanged
  let again = idx.scan(fs)
  assert_eq(again.added, 0)
  assert_eq(again.updated, 0)
  assert_eq(again.unchanged, 3)
  // 统计
  let (n_files, total_bytes, n_pdb, n_cif) = idx.stats()
  assert_eq(n_files, 3)
  assert_true(total_bytes > 0)
  assert_eq(n_pdb, 2)
  assert_eq(n_cif, 1)
}

///|
test "stp_index_incremental_refresh" {
  let fs = stp_test_fs()
  let idx = @src.StpLocalStructureIndex::new(root="structures")
  let _ = idx.scan(fs)
  // 新增文件
  let _ = (fs.write_file)("structures/4jkl.pdb", stp_test_pdb(10))
  let r2 = idx.scan(fs)
  assert_eq(r2.added, 1)
  assert_eq(r2.total, 4)
  // 修改已有文件 (mtime/size 变化) → updated
  let _ = (fs.write_file)("structures/1abc.pdb", stp_test_pdb(30))
  let r3 = idx.scan(fs)
  assert_eq(r3.updated, 1)
  match idx.get("1abc") {
    Some(e) => assert_eq(e.n_atoms, 30)
    None => abort("1abc should exist")
  }
  // removed 语义: 新 fs 只含 1 个文件 → 旧索引 (4 条) 全部移除
  let fs2 = @src.stp_mem_fs()
  let _ = (fs2.write_file)("structures/only.pdb", stp_test_pdb(5))
  let idx2 = @src.StpLocalStructureIndex::new(root="structures")
  let _ = idx2.scan(fs2)
  let _ = idx2.scan(fs2)
  assert_eq(idx2.get("1abc") is None, true)
  assert_eq(idx2.get("only") is Some(_), true)
  assert_eq(idx2.list().length(), 1)
}

///|
test "stp_index_load_file" {
  let fs = stp_test_fs()
  let idx = @src.StpLocalStructureIndex::new(root="structures")
  let _ = idx.scan(fs)
  // pdb 加载
  match idx.load_file(fs, "1abc") {
    Some(arr) => assert_eq(arr.len(), 20)
    None => abort("1abc should load")
  }
  // cif 加载
  match idx.load_file(fs, "3ghi") {
    Some(arr) => assert_true(arr.len() >= 8)
    None => abort("3ghi should load")
  }
  // 未知 id
  assert_true(idx.load_file(fs, "nope") is None)
}

// --- journal ----------------------------------------------------------------

///|
test "stp_journal_tsv_roundtrip" {
  let j = @src.StpBatchJournal::new(["t1", "t2", "t3"], run_id="demo_run")
  j.mark("t1", status="done", result_ref="dl/t1.pdb")
  j.mark("t2", status="failed", error="network\ttimeout")
  j.mark("t2", status="done", result_ref="dl/t2.pdb")
  let text = j.save_text()
  // 往返
  match @src.StpBatchJournal::load_text(text) {
    Some(j2) => {
      assert_eq(j2.run_id, "demo_run")
      match j2.tasks.get("t1") {
        Some(st) => {
          assert_eq(st.status, "done")
          assert_eq(st.attempts, 1)
          assert_eq(st.result_ref, "dl/t1.pdb")
        }
        None => abort("t1 restored")
      }
      match j2.tasks.get("t2") {
        Some(st) => {
          // failed(1) + done(1) → attempts 2; error 中 tab 被清洗
          assert_eq(st.status, "done")
          assert_eq(st.attempts, 2)
          assert_true(st.error.contains("network timeout"))
        }
        None => abort("t2 restored")
      }
      match j2.tasks.get("t3") {
        Some(st) => assert_eq(st.status, "pending")
        None => abort("t3 restored")
      }
    }
    None => abort("journal should restore")
  }
  // 空文本 → None
  assert_true(@src.StpBatchJournal::load_text("") is None)
}

///|
test "stp_journal_pending_and_fs" {
  let fs = @src.stp_mem_fs()
  let j = @src.StpBatchJournal::new(["a", "b", "c"], run_id="r1")
  j.mark("a", status="done")
  j.mark("b", status="running")
  // pending: b (running 僵死) + c (pending); a 排除
  let pend = j.pending()
  assert_eq(pend.length(), 2)
  assert_eq(j.n_done(), 1)
  // fs 落盘 + 恢复
  assert_true(j.save(fs, "jobs/journal.tsv"))
  match @src.StpBatchJournal::load(fs, "jobs/journal.tsv") {
    Some(j2) => {
      assert_eq(j2.n_done(), 1)
      assert_eq(j2.pending().length(), 2)
    }
    None => abort("journal should load from fs")
  }
  // 不存在的文件
  assert_true(@src.StpBatchJournal::load(fs, "jobs/nope.tsv") is None)
}

// --- batch download ---------------------------------------------------------

///|
test "stp_download_all_success_waves" {
  let fs = @src.stp_mem_fs()
  let specs = stp_test_specs(6)
  let report = @src.stp_batch_download(
    specs,
    fs~,
    fetch=stp_test_fetch(),
    concurrency=2,
  )
  assert_eq(report.n_total, 6)
  assert_eq(report.n_done, 6)
  assert_eq(report.n_failed, 0)
  assert_eq(report.n_skipped, 0)
  assert_eq(report.n_waves, 3)
  // wave 分配: 每 wave 2 个 (1-based)
  assert_eq(report.outcomes[0].wave, 1)
  assert_eq(report.outcomes[1].wave, 1)
  assert_eq(report.outcomes[2].wave, 2)
  assert_eq(report.outcomes[5].wave, 3)
  // 文件落盘与字节数
  for o in report.outcomes {
    assert_eq(o.status, "done")
    assert_true(o.bytes > 0)
  }
  assert_true((fs.read_file)("dl/pdb1.pdb") is Some(_))
  // journal 全 done
  assert_eq(report.outcomes.length(), 6)
}

///|
test "stp_download_checkpoint_resume" {
  let fs = @src.stp_mem_fs()
  let specs = stp_test_specs(4)
  // 首次: pdb3 下载失败
  let r1 = @src.stp_batch_download(
    specs,
    fs~,
    fetch=stp_test_fetch(fail_urls=["https://files.example.org/pdb3.pdb"]),
    concurrency=2,
    journal_path="jobs/j.tsv",
  )
  assert_eq(r1.n_done, 3)
  assert_eq(r1.n_failed, 1)
  // journal 已落盘 (每 wave 后)
  match (fs.read_file)("jobs/j.tsv") {
    Some(text) => assert_true(text.contains("done"))
    None => abort("journal persisted")
  }
  // 恢复 journal + 二次 run (fetch 全部成功): 3 skipped + 1 重试成功
  let restored = @src.StpBatchJournal::load(fs, "jobs/j.tsv").unwrap()
  let r2 = @src.stp_batch_download(
    specs,
    fs~,
    fetch=stp_test_fetch(),
    journal=Some(restored),
    concurrency=2,
  )
  assert_eq(r2.n_skipped, 3)
  assert_eq(r2.n_done, 1)
  assert_eq(r2.n_failed, 0)
  assert_eq(r2.n_waves, 1)
  // skipped 的任务内容正确
  let mut skip_count = 0
  for o in r2.outcomes {
    if o.status == "skipped" {
      assert_eq(o.wave, 0)
      skip_count = skip_count + 1
    }
  }
  assert_eq(skip_count, 3)
}

///|
test "stp_download_retry_failed_off" {
  let fs = @src.stp_mem_fs()
  let specs = stp_test_specs(3)
  // 首次: pdb1 失败
  let j = @src.StpBatchJournal::new(["pdb1", "pdb2", "pdb3"])
  j.mark("pdb1", status="failed", error="boom")
  j.mark("pdb2", status="done")
  // retry_failed=false → failed 任务不重试; pending 的 pdb3 正常执行
  let report = @src.stp_batch_download(
    specs,
    fs~,
    fetch=stp_test_fetch(),
    journal=Some(j),
    retry_failed=false,
  )
  assert_eq(report.n_done, 1)
  assert_eq(report.n_skipped, 1)
  assert_eq(report.n_failed, 1)
  assert_eq(report.n_waves, 1)
  // retry_failed=true (默认) → 仅 failed 的 pdb1 重试; pdb2/pdb3 skipped
  let report2 = @src.stp_batch_download(
    specs,
    fs~,
    fetch=stp_test_fetch(),
    journal=Some(j),
  )
  assert_eq(report2.n_done, 1)
  assert_eq(report2.n_skipped, 2)
  assert_eq(report2.n_failed, 0)
}

///|
test "stp_download_fetch_none_and_edges" {
  let fs = @src.stp_mem_fs()
  // fetch 恒 None → 全部 failed
  let specs = stp_test_specs(2)
  let r = @src.stp_batch_download(
    specs,
    fs~,
    fetch=fn(_url) { None },
    concurrency=1,
  )
  assert_eq(r.n_failed, 2)
  for o in r.outcomes {
    assert_true(o.error.contains("fetch returned none"))
  }
  // 空 specs
  let empty = @src.stp_batch_download([], fs~, fetch=stp_test_fetch())
  assert_eq(empty.n_total, 0)
  assert_eq(empty.n_waves, 0)
  // concurrency 0 → clamp 1
  let r2 = @src.stp_batch_download(
    stp_test_specs(2),
    fs~,
    fetch=stp_test_fetch(),
    concurrency=0,
  )
  assert_eq(r2.n_done, 2)
  assert_eq(r2.n_waves, 2)
}

///|
test "stp_download_writes_parseable_pdb" {
  let fs = @src.stp_mem_fs()
  let specs = stp_test_specs(1)
  let _ = @src.stp_batch_download(
    specs,
    fs~,
    fetch=stp_test_fetch(),
    concurrency=1,
  )
  // 下载内容为 3 行 ATOM → 索引扫描应计入 n_atoms=3
  let idx = @src.StpLocalStructureIndex::new(root="dl")
  let _ = idx.scan(fs)
  match idx.get("pdb1") {
    Some(e) => assert_eq(e.n_atoms, 3)
    None => abort("pdb1 indexed")
  }
}

// --- P1 regression: journal=None + journal_path load-or-create ---------------

///|
test "stp_download_journal_none_loads_existing_file" {
  let fs = @src.stp_mem_fs()
  // 预置历史断点 (3 done + 1 failed)
  let old_j = @src.StpBatchJournal::new(
    ["pdb1", "pdb2", "pdb3", "pdb4"],
    run_id="old",
  )
  old_j.mark("pdb1", status="done")
  old_j.mark("pdb2", status="done")
  old_j.mark("pdb3", status="done")
  old_j.mark("pdb4", status="failed", error="boom")
  let _ = old_j.save(fs, "jobs/j.tsv")
  // specs 只含失败项 + 调用方忘记 load → load-or-create 不得覆盖历史
  let specs : Array[@src.StpDownloadSpec] = [
    @src.StpDownloadSpec::{ id: "pdb4", url: "u4", dest: "dl/p4.pdb", },
  ]
  let report = @src.stp_batch_download(
    specs,
    fs~,
    fetch=stp_test_fetch(),
    journal_path="jobs/j.tsv",
    retry_failed=true,
  )
  assert_eq(report.n_done, 1)
  // 历史断点未覆盖: pdb1-3 的 done 记录仍在
  match (fs.read_file)("jobs/j.tsv") {
    Some(text) => {
      assert_true(text.contains("pdb1"))
      assert_true(text.contains("pdb2"))
      assert_true(text.contains("pdb3"))
    }
    None => abort("journal should still exist")
  }
  // 恢复后总 done 数 = 4
  match @src.StpBatchJournal::load(fs, "jobs/j.tsv") {
    Some(j) => assert_eq(j.n_done(), 4)
    None => abort("journal should reload")
  }
}

// --- Minor regressions: mark auto-register / mem_fs boundaries ---------------

///|
test "stp_journal_mark_unknown_id_auto_registers" {
  // specs 含 journal 外的新任务: mark 后增量写入 (此前静默丢弃 → 重复下载)
  let j = @src.StpBatchJournal::new(["a"])
  j.mark("ghost", status="done", result_ref="dl/ghost.pdb")
  let text = j.save_text()
  assert_true(text.contains("ghost"))
  match @src.StpBatchJournal::load_text(text) {
    Some(j2) =>
      match j2.tasks.get("ghost") {
        Some(st) => assert_eq(st.status, "done")
        None => abort("ghost should be registered")
      }
    None => abort("journal should restore")
  }
}

///|
test "stp_mem_fs_boundaries" {
  let fs = @src.stp_mem_fs()
  let _ = (fs.write_file)("structures/sub/inner.pdb", "x")
  let _ = (fs.write_file)("structures/top.pdb", "y")
  // 直接子文件: 嵌套段不返回 (此前 "sub" 被当文件名)
  let names = (fs.list_dir)("structures")
  assert_true(names.contains("top.pdb"))
  assert_true(names.contains("sub") == false)
  // 尾斜杠归一化
  let names2 = (fs.list_dir)("structures/")
  assert_true(names2.contains("top.pdb"))
}
