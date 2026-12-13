///|
/// flexibility_analysis demo — RMSF / PCA / 自由能景观 (FEL) 轨迹柔性分析.
///
/// 场景: 一个 20 残基"双态开关"蛋白的合成 MD 轨迹 (60 帧) — 前 30 帧
/// 直螺旋构象 (state A), 后 30 帧铰链弯曲构象 (state B), 每帧带独立低频
/// 构象噪声与不同朝向 (fixture 生成, 数据不出本机). 演示:
///   1. 逐帧 Kabsch 对齐 RMSF → 铰链区高柔性段检出;
///   2. RMSF ↔ B-factor 交叉验证 (Pearson/Spearman);
///   3. 轨迹 PCA → 方差比 / cosine content / PC1-PC2 散点;
///   4. FEL: PC1/PC2 集体变量 → 自由能景观 (双盆地) + 极小定位;
///   5. 自定义集体变量 (Rg vs PC1) 的 FEL;
///   6. AtomArray 轨迹管道 (CA 级 RMSF/FEL).

///|
fn helix(n : Int32) -> Array[@src.Vector3] {
  let qs = @src.tms_sample_helix(n)
  let out : Array[@src.Vector3] = []
  for p in qs {
    out.push(@src.Vector3::new(p.x, p.y, p.z))
  }
  out
}

///|
fn bent_helix(n : Int32) -> Array[@src.Vector3] {
  let pts = helix(n)
  let half = (n / 2).to_int()
  let bend = 30.0 * 0.017453292519943295
  let h = pts[half]
  let out : Array[@src.Vector3] = []
  let mut i = 0
  while i < pts.length() {
    if i < half {
      out.push(pts[i])
    } else {
      let dy = pts[i].y - h.y
      let dz = pts[i].z - h.z
      out.push(
        @src.Vector3::new(
          pts[i].x,
          h.y + dy * @math.cos(bend) - dz * @math.sin(bend),
          h.z + dy * @math.sin(bend) + dz * @math.cos(bend),
        ),
      )
    }
    i = i + 1
  }
  out
}

///|
fn noise(
  pts : Array[@src.Vector3],
  amp : Double,
  seed : Int32,
) -> Array[@src.Vector3] {
  let out : Array[@src.Vector3] = []
  let mut i = 0
  while i < pts.length() {
    let t = i.to_double() * 0.35 + seed.to_double() * 0.25
    out.push(
      @src.Vector3::new(
        pts[i].x + amp * @math.sin(t),
        pts[i].y + amp * @math.sin(t * 1.3 + 1.1),
        pts[i].z + amp * @math.sin(t * 0.8 + 2.3),
      ),
    )
    i = i + 1
  }
  out
}

///|
fn ca_frame(pts : Array[@src.Vector3]) -> @src.AtomArray {
  let atoms : Array[@src.Atom] = []
  let mut i = 0
  for p in pts {
    atoms.push(
      @src.Atom::new(
        name="CA",
        coord=p,
        resname="ALA",
        resseq=i + 1,
        element="C",
      ),
    )
    i = i + 1
  }
  @src.AtomArray::from_atoms(atoms)
}

///|
fn main {
  // 双态轨迹: 60 帧, 前 30 直螺旋 / 后 30 弯曲, 每帧独立构象噪声
  let n_frames = 60
  let frames : Array[Array[@src.Vector3]] = []
  let mut f = 0
  while f < n_frames {
    let base = if f < n_frames / 2 { helix(20) } else { bent_helix(20) }
    frames.push(noise(base, 0.12, f))
    f = f + 1
  }

  println("=== 1. Aligned RMSF (per-frame Kabsch fit) ===")
  let rmsf = @src.flx_rmsf_aligned(frames)
  let res_ids : Array[Int32] = []
  let mut i = 0
  while i < 20 {
    res_ids.push(i + 1)
    i = i + 1
  }
  // CA-only 轨迹: 每残基 1 原子, 逐残基 RMSF = 逐原子 RMSF
  let segs = @src.flx_flexible_segments(res_ids, rmsf.rmsf_per_atom)
  println("frames=\{rmsf.n_frames} atoms=\{rmsf.n_atoms}")
  println(
    "frame RMSD: first=\{rmsf.frame_rmsds[0]} last=\{rmsf.frame_rmsds[rmsf.frame_rmsds.length() - 1]}",
  )
  let mut peak = 0.0
  let mut peak_idx = 0
  let mut s = 0.0
  let mut idx = 0
  for v in rmsf.rmsf_per_atom {
    if v > peak {
      peak = v
      peak_idx = idx
    }
    s = s + v
    idx = idx + 1
  }
  println(
    "RMSF: mean=\{s / rmsf.rmsf_per_atom.length().to_double()} peak=\{peak} (atom \{peak_idx + 1})",
  )
  println("flexible segments: \{segs.length()}")
  for seg in segs {
    println(
      "  residues \{seg.start_res}-\{seg.end_res} (len \{seg.length}, peak \{seg.peak_rmsf})",
    )
  }

  println("\n=== 2. RMSF vs B-factor cross-validation ===")
  // 模拟实验 B 因子 = k·RMSF + 噪声 (真实场景从 PDB B 列读取)
  let bfac : Array[Double] = []
  for v in rmsf.rmsf_per_atom {
    bfac.push(v * 20.0 + 8.0 + 2.0 * @math.sin(v * 3.7))
  }
  let (r, rho) = @src.flx_bfactor_correlation(rmsf.rmsf_per_atom, bfac)
  println("Pearson r=\{r}  Spearman rho=\{rho}")

  println("\n=== 3. Trajectory PCA (essential dynamics) ===")
  let pca = @src.flx_pca(frames, n_modes=2)
  let mut k = 0
  for v in pca.eigenvalues {
    println(
      "PC\{k + 1}: eig=\{v} variance=\{pca.variance_explained[k] * 100.0}%",
    )
    k = k + 1
  }
  let proj1 : Array[Double] = []
  for row in pca.projections {
    proj1.push(row[0])
  }
  println("cosine content (PC1): \{@src.flx_cosine_content(proj1)}")
  let mob = pca.mode_mobility(mode=1)
  let mut mob_sum = 0.0
  for m in mob {
    mob_sum = mob_sum + m
  }
  let mut mob_peak = 0.0
  let mut mob_peak_idx = 0
  let mut mi = 0
  for m in mob {
    if m > mob_peak {
      mob_peak = m
      mob_peak_idx = mi
    }
    mi = mi + 1
  }
  println(
    "mode-1 mobility: sum=\{mob_sum} (unit eigvec), peak atom \{mob_peak_idx + 1}",
  )

  println("\n=== 4. Free energy landscape (PC1 vs PC2) ===")
  let cv1 : Array[Double] = []
  let cv2 : Array[Double] = []
  for row in pca.projections {
    cv1.push(row[0])
    cv2.push(if row.length() > 1 { row[1] } else { 0.0 })
  }
  let fel = @src.flx_fel(
    cv1,
    cv2,
    bins=16,
    temperature=300.0,
    energy_unit="kcal/mol",
    smooth=true,
  )
  println("grid=\{fel.n_bins}x\{fel.n_bins} kBT=\{fel.kbt} (kcal/mol @300K)")
  let minima = @src.flx_fel_minima(fel, barrier=2.0)
  // 稀疏直方图的碎片化单格极小按 basin_size 过滤
  let mut n_real = 0
  for min in minima {
    if min.basin_size >= 2 {
      n_real = n_real + 1
    }
  }
  println("local minima: \{minima.length()} (basins >= 2 cells: \{n_real})")
  let mut m = 0
  let mut shown = 0
  for min in minima {
    if min.basin_size >= 2 && shown < 4 {
      println(
        "  #\{m + 1}: CV1=\{min.cv1} CV2=\{min.cv2} F=\{min.energy} kcal/mol, basin=\{min.basin_size} cells",
      )
      shown = shown + 1
    }
    m = m + 1
  }

  println("\n=== 5. Custom CVs: end-to-end distance vs PC1 ===")
  let dist : Array[Double] = []
  for fr in frames {
    let p0 = fr[0]
    let pn = fr[fr.length() - 1]
    let dx = p0.x - pn.x
    let dy = p0.y - pn.y
    let dz = p0.z - pn.z
    dist.push((dx * dx + dy * dy + dz * dz).sqrt())
  }
  let fel2 = @src.flx_fel(dist, cv1, bins=16, energy_unit="kBT")
  let minima2 = @src.flx_fel_minima(fel2, barrier=1.5)
  let mut n_real2 = 0
  for min in minima2 {
    if min.basin_size >= 2 {
      n_real2 = n_real2 + 1
    }
  }
  println(
    "end-to-end FEL: minima=\{minima2.length()} (basins >= 2 cells: \{n_real2})",
  )
  let rg = @src.flx_radius_of_gyration(frames[0])
  println("Rg(state A frame 0) = \{rg} A (helper demo)")

  println("\n=== 6. AtomArray trajectory pipeline (CA-level) ===")
  let aframes : Array[@src.AtomArray] = []
  for fr in frames {
    aframes.push(ca_frame(fr))
  }
  let (rmsf2, res_ids2) = @src.AtomArray::flex_rmsf_traj(aframes)
  println(
    "flex_rmsf_traj: atoms=\{rmsf2.n_atoms} res_ids=\{res_ids2.length()} (first \{res_ids2[0]}, last \{res_ids2[res_ids2.length() - 1]})",
  )
  let fel3 = @src.AtomArray::flex_fel_traj(aframes, bins=20, energy_unit="kBT")
  println(
    "flex_fel_traj: grid=\{fel3.n_bins}x\{fel3.n_bins} minima=\{@src.flx_fel_minima(fel3).length()}",
  )

  println("\n=== 7. SVG rendering (sizes) ===")
  let svg_rmsf = @src.flx_plot_rmsf(res_ids, rmsf.rmsf_per_atom, segments=segs)
  let svg_scatter = @src.flx_plot_pca_scatter(pca)
  let svg_fel = @src.flx_plot_fel(fel, minima~, cv1_name="PC1", cv2_name="PC2")
  println("rmsf curve SVG     : \{svg_rmsf.length()} bytes")
  println("pca scatter SVG    : \{svg_scatter.length()} bytes")
  println("fel landscape SVG  : \{svg_fel.length()} bytes")
}
