/// rdkit_vsa.mbt — VSA 描述符族（第 26 项，RDKit
/// rdMolDescriptors.PEOE_VSA_*/SMR_VSA_*/SlogP_VSA_* 对照）。
///
/// 数学：VSA 描述符 = Σ（原子 ASAᵢ · [原子属性ᵢ ∈ bin_j]）——每 bin 一个
/// 值（落在该属性分箱内的原子表面积之和）。
///
/// 数据栈现成（第 26 项重构暴露）：
///   - 每原子 Gasteiger 电荷：rdkit_gasteiger_charges
///   - 每原子 Labute ASA：mol_atom_labute_asa（mol_descriptors.mbt）
///   - 每原子 Crippen logP 贡献：mol_atom_logp_contribs（键级修正不归属
///     原子，教学级声明）
///   - 每原子 Crippen mr 贡献：mol_atom_mr_contribs（rdkit_refractivity.
///     mbt，键级修正同理）
///
/// 分箱边界为教学级近似（环境离线无 RDKit MolSurf.cpp 源码，非精确
/// RDKit bins）：
///   - PEOE_VSA：Gasteiger 电荷 10 bins，edges [-0.30,-0.20,-0.10,-0.05,
///     0.00,0.05,0.10,0.20,0.30]
///   - SMR_VSA：Crippen mr 10 bins，edges [1.29,1.82,2.24,2.45,2.75,3.05,
///     3.63,4.00,4.69]
///   - SlogP_VSA：Crippen logP 12 bins，edges [-0.40,-0.20,0.00,0.10,
///     0.15,0.20,0.25,0.30,0.40,0.50,0.60]
///   - Ghose_VSA（Ghose-Crippen 原子类型 × ASA）保留缺口声明（110 原子
///     类型表教学级成本不匹配）

///|
/// Assign each value to a bin: index 0 when < edges[0], then edges[i] ≤ v
/// < edges[i+1] → bin i+1, and ≥ last edge → bin n (edges.length()). Edges
/// must be ascending; bins fully cover (-∞, +∞).
pub fn rdkit_vsa_assign_bins(
  values : Array[Double],
  edges : Array[Double],
) -> Array[Int32] {
  let out = Array::make(values.length(), 0)
  for i = 0; i < values.length(); i = i + 1 {
    let mut b = edges.length().to_int()
    for j = 0; j < edges.length(); j = j + 1 {
      if values[i] < edges[j] {
        b = j
        break
      }
    }
    out[i] = b
  }
  out
}

///|
/// Sum per-atom ASA into bins: out[bin_i] += asa[i]. Bins outside
/// [0, n_bins) are dropped (teaching-grade guard).
pub fn rdkit_vsa_accumulate(
  asa : Array[Double],
  bins : Array[Int32],
  n_bins : Int32,
) -> Array[Double] {
  let out = Array::make(n_bins, 0.0)
  for i = 0; i < asa.length() && i < bins.length(); i = i + 1 {
    let b = bins[i]
    if b >= 0 && b < n_bins {
      out[b] = out[b] + asa[i]
    }
  }
  out
}

///|
/// Per-atom ASA for VSA binning, clamped at 0 per atom (physical surface
/// areas are non-negative). Note the teaching-grade labute approximation
/// can yield negative per-atom contributions for H-dense molecules —
/// clamping here differs from the molecule-level clamp in
/// `mol_labute_asa` (which clamps the sum).
fn rdkit_vsa_atom_asa(mol : Molecule) -> Array[Double] {
  let raw = mol_atom_labute_asa(mol)
  let out = Array::make(raw.length(), 0.0)
  for i = 0; i < raw.length(); i = i + 1 {
    out[i] = if raw[i] < 0.0 { 0.0 } else { raw[i] }
  }
  out
}

///|
/// PEOE_VSA fingerprint (10 bins): per-atom Gasteiger charge binned over
/// the teaching-grade edges, weighted by per-atom Labute ASA.
pub fn rdkit_peoe_vsa(mol : Molecule) -> Array[Double] {
  let edges = [
    -0.30, -0.20, -0.10, -0.05, 0.00, 0.05, 0.10, 0.20, 0.30,
  ]
  let charges = rdkit_gasteiger_charges(mol)
  let asa = rdkit_vsa_atom_asa(mol)
  let bins = rdkit_vsa_assign_bins(charges, edges)
  rdkit_vsa_accumulate(asa, bins, 10)
}

///|
/// SMR_VSA fingerprint (10 bins): per-atom Crippen mr contribution binned
/// over the teaching-grade edges, weighted by per-atom Labute ASA.
pub fn rdkit_smr_vsa(mol : Molecule) -> Array[Double] {
  let edges = [
    1.29, 1.82, 2.24, 2.45, 2.75, 3.05, 3.63, 4.00, 4.69,
  ]
  let mrs = mol_atom_mr_contribs(mol)
  let asa = rdkit_vsa_atom_asa(mol)
  let bins = rdkit_vsa_assign_bins(mrs, edges)
  rdkit_vsa_accumulate(asa, bins, 10)
}

///|
/// SlogP_VSA fingerprint (12 bins): per-atom Crippen logP contribution
/// binned over the teaching-grade edges, weighted by per-atom Labute ASA.
pub fn rdkit_slogp_vsa(mol : Molecule) -> Array[Double] {
  let edges = [
    -0.40, -0.20, 0.00, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.60,
  ]
  let logps = mol_atom_logp_contribs(mol)
  let asa = rdkit_vsa_atom_asa(mol)
  let bins = rdkit_vsa_assign_bins(logps, edges)
  rdkit_vsa_accumulate(asa, bins, 12)
}

///|
/// Combined VSA fingerprint (32 dims): PEOE_VSA (10) ++ SMR_VSA (10) ++
/// SlogP_VSA (12), in that order.
pub fn rdkit_vsa_fingerprint(mol : Molecule) -> Array[Double] {
  let peoe = rdkit_peoe_vsa(mol)
  let smr = rdkit_smr_vsa(mol)
  let slogp = rdkit_slogp_vsa(mol)
  let out = Array::make(32, 0.0)
  for i = 0; i < 10; i = i + 1 {
    out[i] = peoe[i]
  }
  for i = 0; i < 10; i = i + 1 {
    out[10 + i] = smr[i]
  }
  for i = 0; i < 12; i = i + 1 {
    out[20 + i] = slogp[i]
  }
  out
}