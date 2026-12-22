///|
/// Tests for application 域补齐（第 41 项）——biotite3_blastn/
/// mafft/muscle/dssp 四工具教学级 stub（对齐 clustal_omega stub 模式）。

// --- blastn（精确子串命中）---------------------------------------------------

///|
test "biotite3_blastn_hits" {
  // query "ACGT" 在 subject 0 位置 2 精确命中
  let r = @src.biotite3_blastn("ACGT", ["s1", "s2"], ["TTACGTAA", "GGGG"])
  assert_eq(r.hits.length(), 1)
  assert_eq(r.hits[0].subject_index, 0)
  assert_eq(r.hits[0].subject_name, "s1")
  assert_eq(r.hits[0].subject_start, 2)
  assert_eq(r.hits[0].length, 4)
  assert_true(r.status == "stub-exact-match")
}

///|
test "biotite3_blastn_no_hits" {
  // 无命中 + query 空 → 空命中
  let r = @src.biotite3_blastn("AAAA", ["s1"], ["TTTT"])
  assert_eq(r.hits.length(), 0)
  let r_empty = @src.biotite3_blastn("", ["s1"], ["ACGTAC"])
  assert_eq(r_empty.hits.length(), 0)
  assert_true(r.status == "stub-exact-match")
}

///|
test "biotite3_blastn_multiple_nonoverlap" {
  // "AT" 在 "ATAT" 两处非重叠命中（位置 0 与 2）
  let r = @src.biotite3_blastn("AT", ["s1"], ["ATAT"])
  assert_eq(r.hits.length(), 2)
  assert_eq(r.hits[0].subject_start, 0)
  assert_eq(r.hits[1].subject_start, 2)
}

// --- mafft/muscle（右补对齐 stub）---------------------------------------------

///|
test "biotite3_mafft_stub" {
  // 右补 '-' 对齐 + status "stub-mafft" 区分
  let r = @src.biotite3_mafft(["ACGT", "AC"], ["s1", "s2"])
  assert_eq(r.aligned_sequences[0], "ACGT")
  assert_eq(r.aligned_sequences[1], "AC--")
  assert_true(r.status == "stub-mafft")
  // Result 复用 ClustalOmegaResult 结构 → to_fasta 直接可用
  let fasta = @src.biotite3_clustal_omega_to_fasta(r)
  assert_true(fasta.contains(">s1\nACGT\n"))
  assert_true(fasta.contains(">s2\nAC--\n"))
}

///|
test "biotite3_muscle_stub" {
  // MUSCLE 同款右补 + status "stub-muscle" 区分
  let r = @src.biotite3_muscle(["ACGT", "AC"], ["s1", "s2"])
  assert_eq(r.aligned_sequences[0], "ACGT")
  assert_eq(r.aligned_sequences[1], "AC--")
  assert_true(r.status == "stub-muscle")
  // 三工具 status 区分（clustal/mafft/muscle）
  let c = @src.biotite3_clustal_omega(["ACGT", "AC"], ["s1", "s2"])
  assert_true(c.status == "stub")
  assert_true(r.status != c.status)
}

// --- dssp（annotate_sse 复用）--------------------------------------------------

///|
test "biotite3_dssp_lines" {
  // PDB fixture（3 CA 原子：ALA/GLY/SER）→ 行数 = 原子数、SSE 码一致
  let array = @src.load_structure(annotate_sse_pdb, format="pdb") catch {
    _ => abort("load pdb")
  }
  let r = @src.biotite3_dssp(array)
  assert_eq(r.lines.length(), 3)
  // 残基序号/残基名透传（fixture：ALA/GLY/SER...）
  assert_eq(r.lines[0].res_name, "ALA")
  assert_eq(r.lines[0].residue_id, 1)
  // SSE 码与 annotate_sse 一致
  let codes = @src.annotate_sse(array)
  for i = 0; i < codes.length(); i = i + 1 {
    assert_eq(r.lines[i].sse_code, codes[i])
  }
  assert_true(r.status == "stub-teaching")
}

///|
test "biotite3_dssp_empty" {
  // 空 AtomArray → 空行 + status 保持
  let array = @src.AtomArray::new()
  let r = @src.biotite3_dssp(array)
  assert_eq(r.lines.length(), 0)
  assert_true(r.status == "stub-teaching")
}
