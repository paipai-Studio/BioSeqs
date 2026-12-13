///|
/// structure_search demo — TM-align 批量叠合 + 折叠类型聚类 + 近邻搜索.
///
/// 场景: 结构库检索. 构造 5 个结构 — 3 个 α 螺旋折叠变体 + 2 个 β 发夹
/// 折叠变体 (各自含低频构象噪声与随机朝向, fixture 生成, 数据不出本机);
/// 演示批量 TM 矩阵 → 折叠聚类 (medoid 表征) → query 近邻检索 top-k 闭环.

///|
fn joined(
  a : Array[@src.QsPoint],
  b : Array[@src.QsPoint],
) -> Array[@src.QsPoint] {
  let out : Array[@src.QsPoint] = []
  for p in a {
    out.push(p)
  }
  for p in b {
    out.push(p)
  }
  out
}

///|
fn pad_left(s : String, width : Int32) -> String {
  let mut out = s
  let mut k = s.length()
  while k < width {
    out = " " + out
    k = k + 1
  }
  out
}

///|
fn first6(idx : Array[Int32]) -> String {
  let mut out = "["
  let n = if idx.length() < 6 { idx.length() } else { 6 }
  let mut i = 0
  while i < n {
    if i > 0 {
      out = out + ", "
    }
    out = out + idx[i].to_string()
    i = i + 1
  }
  out + ", ...]"
}

///|
fn main {
  // 结构库: A 折叠 = α 螺旋变体; B 折叠 = β 发夹变体
  let structs : Array[Array[@src.QsPoint]] = [
    @src.tms_perturbed(@src.tms_sample_helix(30), noise=0.3, seed=1),
    @src.tms_perturbed(@src.tms_sample_helix(30), noise=0.3, seed=2),
    @src.tms_perturbed(@src.tms_sample_helix(30), noise=0.3, seed=3),
    @src.tms_perturbed(@src.tms_sample_beta(30), noise=0.3, seed=4),
    @src.tms_perturbed(@src.tms_sample_beta(30), noise=0.3, seed=5),
  ]
  let names = ["A1_helix", "A2_helix", "A3_helix", "B1_beta", "B2_beta"]
  // query: A 折叠的另一构象变体 (检索应命中 A 簇)
  let query = @src.tms_perturbed(@src.tms_sample_helix(30), noise=0.25, seed=8)
  // 部分同源: 25 螺旋 + 20 β 复合结构 (演示跨长度部分对齐)
  let chimera = @src.tms_perturbed(
    joined(@src.tms_sample_helix(25), @src.tms_sample_beta(20)),
    noise=0.2,
    seed=8,
  )

  println("=== 1. Batch TM-align: symmetric similarity matrix ===")
  let m = @src.tm_similarity_matrix(structs)
  let mut header = "          "
  for nm in names {
    header = header + nm + " "
  }
  println(header)
  let mut i = 0
  for row in m {
    let mut line = names[i] + "  "
    for v in row {
      line = line + pad_left(v.to_string(), 9)
    }
    println(line)
    i = i + 1
  }

  println("\n=== 2. Fold clustering (average-linkage, TM cutoff 0.5) ===")
  let c = @src.tm_fold_clusters(structs, cutoff=0.5)
  println("clusters: \{c.clusters.length()}")
  let mut ci = 0
  for cl in c.clusters {
    let mut members = ""
    let mut k = 0
    while k < cl.members.length() {
      if k > 0 {
        members = members + " "
      }
      members = members + names[cl.members[k]]
      k = k + 1
    }
    println(
      "  cluster \{ci}: rep=\{names[cl.representative]} mean_tm=\{cl.mean_tm} members=[\{members}]",
    )
    ci = ci + 1
  }

  println(
    "\n=== 3. Neighbor search: query (helix variant) vs library, top-3 ===",
  )
  let hits = @src.tm_neighbor_search(query, structs, k=3)
  let mut rank = 0
  for nb in hits {
    println(
      "  #\{rank + 1} \{names[nb.index]}: TM(query)=\{nb.tm} TM_sym=\{nb.tm_sym} rmsd=\{nb.rmsd} n_aligned=\{nb.n_aligned}",
    )
    rank = rank + 1
  }

  println("\n=== 4. Alignment detail of top-1 hit ===")
  let top = hits[0]
  let r = @src.tm_align(query, structs[top.index])
  println(
    "tm_ref=\{r.tm_ref} tm_mob=\{r.tm_mob} rmsd=\{r.rmsd} n_aligned=\{r.n_aligned} iters=\{r.iterations}",
  )
  println(
    "aligned refs (first 6): \{first6(r.ref_map)} / mobs: \{first6(r.mob_map)}",
  )

  println(
    "\n=== 4b. Partial homology: 45-residue helix+beta chimera vs library ===",
  )
  let rp = @src.tm_align(chimera, structs[top.index])
  println(
    "chimera(45) vs \{names[top.index]}(30): n_aligned=\{rp.n_aligned} tm_ref=\{rp.tm_ref} tm_mob=\{rp.tm_mob}",
  )

  println(
    "\n=== 5. AtomArray CA-level pipeline (structure retrieval on PDB-like data) ===",
  )
  let arrs : Array[@src.AtomArray] = []
  for pts in structs {
    let atoms : Array[@src.Atom] = []
    let mut k = 0
    for p in pts {
      atoms.push(
        @src.Atom::new(
          name="CA",
          coord=@src.Vector3::new(p.x, p.y, p.z),
          resname="ALA",
          resseq=k + 1,
          element="C",
        ),
      )
      k = k + 1
    }
    arrs.push(@src.AtomArray::from_atoms(atoms))
  }
  let c2 = @src.AtomArray::tm_fold_clusters(arrs, cutoff=0.5)
  let mut lab_str = "["
  let mut k = 0
  while k < c2.labels.length() {
    if k > 0 {
      lab_str = lab_str + ", "
    }
    lab_str = lab_str + c2.labels[k].to_string()
    k = k + 1
  }
  println(
    "AtomArray clustering: \{c2.clusters.length()} clusters (labels \{lab_str}])",
  )

  println("\n=== 6. SVG rendering (sizes) ===")
  let svg_heat = @src.tm_plot_fold_clusters(c, names~)
  let svg_search = @src.tm_plot_search(hits, query_name="chimera_45")
  let svg_align = @src.tm_plot_alignment(
    r,
    ref_name="chimera_45",
    mob_name=names[top.index],
  )
  println("cluster heatmap SVG : \{svg_heat.length()} bytes")
  println("search bars SVG     : \{svg_search.length()} bytes")
  println("alignment SVG       : \{svg_align.length()} bytes")
}
