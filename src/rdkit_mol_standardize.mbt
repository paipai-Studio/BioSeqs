///|
/// RDKit rdMolStandardize 官方标准化工作流对照（第 46 项交付）——
/// Cleanup 流水线〔fragment parent → Normalize → Reionize → Uncharger〕
/// + LargestFragmentChooser + 硝基规范化模板 + rdDeprotect 规则表。
///
/// 教学级诚实声明：
///   - Normalize 仅实现官方模板 #1 硝基规范化（N(=O)=O 中性错误形式 →
///     [N+](=O)[O-]）；官方完整模板集数十条 SMIRKS 未复刻
///   - Reionize/Uncharger 直接调整 formal charge（官方为真实质子增删；
///     本库 Molecule 无显式氢表示，电荷调整为其教学级等价）
///   - 持久电荷保护规则：邻居含正电 N 的 O⁻ 与（季铵或邻居含负 O 的）正电
///     N 不被中和——对齐官方 Uncharger 不中和硝基/季铵的行为
///   - rdDeprotect 为 SMILES 字符串规则表替换（官方为图级 SMIRKS 反应）

///|
/// Molecule 显式构造器（测试/管线用——跨包 pub struct record 不可直接
/// 构造；charges/aromatics 长度不足时以 0/false 补齐容错）。
pub fn rdkit_mol_from_atoms(
  symbols~ : Array[String],
  charges~ : Array[Int32],
  aromatics~ : Array[Bool],
  bonds~ : Array[(Int32, Int32, Int32)],
) -> Molecule {
  let atoms : Array[MolAtom] = []
  for i = 0; i < symbols.length(); i = i + 1 {
    let charge = if i < charges.length() { charges[i] } else { 0 }
    let aromatic = if i < aromatics.length() { aromatics[i] } else { false }
    atoms.push(MolAtom::{ symbol: symbols[i], charge, aromatic, })
  }
  let bs : Array[MolBond] = []
  for b in bonds {
    bs.push(MolBond::{ from: b.0, to: b.1, order: b.2, })
  }
  Molecule::{ atoms, bonds: bs, }
}

// ===========================================================================
// 连通分量拆分（fragment parent 基础）
// ===========================================================================

///|
/// 分子片段拆分——连通分量（BFS），每片段重建独立 Molecule
/// （原子索引重映射；键仅保留片段内连接）。
pub fn rdkit_mol_fragments(mol : Molecule) -> Array[Molecule] {
  let n = mol.num_atoms()
  if n == 0 {
    return []
  }
  let adj = rdkit_desc_adj(mol)
  let comp : Array[Int32] = Array::make(n, -1)
  let mut n_comp = 0
  for s = 0; s < n; s = s + 1 {
    if comp[s] >= 0 {
      continue
    }
    comp[s] = n_comp
    let queue : Array[Int32] = [s]
    let mut head = 0
    while head < queue.length() {
      let u = queue[head]
      head = head + 1
      for v in adj[u] {
        if comp[v] < 0 {
          comp[v] = n_comp
          queue.push(v)
        }
      }
    }
    n_comp = n_comp + 1
  }
  let out : Array[Molecule] = []
  for c = 0; c < n_comp; c = c + 1 {
    let atoms : Array[MolAtom] = []
    let remap : Array[Int32] = Array::make(n, -1)
    let mut cnt = 0
    for i = 0; i < n; i = i + 1 {
      if comp[i] == c {
        remap[i] = cnt
        atoms.push(MolAtom::{
          symbol: mol.atoms[i].symbol,
          charge: mol.atoms[i].charge,
          aromatic: mol.atoms[i].aromatic,
        })
        cnt = cnt + 1
      }
    }
    let bonds : Array[MolBond] = []
    for b in mol.bonds {
      if comp[b.from] == c && comp[b.to] == c {
        bonds.push(MolBond::{
          from: remap[b.from],
          to: remap[b.to],
          order: b.order,
        })
      }
    }
    out.push(Molecule::{ atoms, bonds, })
  }
  out
}

///|
/// LargestFragmentChooser——官方 fragment parent 对照：
/// 选原子数最大的片段；原子数并列时按总原子量大者优先
/// （RDKit LargestFragmentChooser 默认 preferLarger 语义）。
/// 空分子 → None；单片段返回该片段（等价自身）。
pub fn rdkit_largest_fragment(mol : Molecule) -> Molecule? {
  let frags = rdkit_mol_fragments(mol)
  if frags.length() == 0 {
    return None
  }
  let mut best_idx = 0
  let mut best_n = frags[0].num_atoms()
  let mut best_m = 0.0
  for a in frags[0].atoms {
    best_m = best_m + rdkit_atomic_weight(a.symbol)
  }
  for i = 1; i < frags.length(); i = i + 1 {
    let f = frags[i]
    let mut m = 0.0
    for a in f.atoms {
      m = m + rdkit_atomic_weight(a.symbol)
    }
    if f.num_atoms() > best_n || (f.num_atoms() == best_n && m > best_m) {
      best_idx = i
      best_n = f.num_atoms()
      best_m = m
    }
  }
  Some(frags[best_idx])
}

///|
/// 净形式电荷（全原子 charge 求和）。
pub fn rdkit_mol_net_charge(mol : Molecule) -> Int32 {
  let mut s = 0
  for a in mol.atoms {
    s = s + a.charge
  }
  s
}

// ===========================================================================
// 持久电荷判定（硝基/季铵保护，教学级共享规则）
// ===========================================================================

///|
/// 负电 O 是否为硝基形态（邻居含正电 N）——硝基 O⁻ 不被中和。
fn rdkit_std_o_is_nitro(
  adj : Array[Array[Int32]],
  atoms : Array[MolAtom],
  i : Int32,
) -> Bool {
  for j in adj[i] {
    if atoms[j].symbol == "N" && atoms[j].charge > 0 {
      return true
    }
  }
  false
}

///|
/// 正电 N 是否持久电荷（季铵 ≥4 重原子邻居，或邻居含负电 O——硝基 N⁺）
/// ——持久正电 N 不被中和。
fn rdkit_std_n_is_permanent(
  adj : Array[Array[Int32]],
  atoms : Array[MolAtom],
  i : Int32,
) -> Bool {
  if adj[i].length() >= 4 {
    return true
  }
  for j in adj[i] {
    if atoms[j].symbol == "O" && atoms[j].charge < 0 {
      return true
    }
  }
  false
}

///|
/// 原子数组深拷贝（charge 修改前的重建基础——record 字段不可变）。
fn rdkit_std_clone_atoms(atoms : Array[MolAtom]) -> Array[MolAtom] {
  let out : Array[MolAtom] = []
  for a in atoms {
    out.push(MolAtom::{
      symbol: a.symbol,
      charge: a.charge,
      aromatic: a.aromatic,
    })
  }
  out
}

// ===========================================================================
// Reionize——酸碱对电荷中和
// ===========================================================================

///|
/// Reionize——官方 Reionize 对照（教学级 formal charge 等价形式）：
/// 分子中同时存在正电 N 与负电 O 时逐对中和（O charge+1、N charge−1，
/// 质子从酸转移到碱的电荷表示等价）。硝基形态的 O⁻/N⁺（持久电荷）跳过。
/// 净电荷不变（配对中和 ±1 相消）。
pub fn rdkit_mol_reionize(mol : Molecule) -> Molecule {
  let atoms = rdkit_std_clone_atoms(mol.atoms)
  let adj = rdkit_desc_adj(mol)
  let pos_n : Array[Int32] = []
  let neg_o : Array[Int32] = []
  for i = 0; i < atoms.length(); i = i + 1 {
    let a = atoms[i]
    if a.symbol == "N" &&
      a.charge > 0 &&
      !rdkit_std_n_is_permanent(adj, atoms, i) {
      pos_n.push(i)
    }
    if a.symbol == "O" && a.charge < 0 && !rdkit_std_o_is_nitro(adj, atoms, i) {
      neg_o.push(i)
    }
  }
  let mut p = 0
  let mut o = 0
  while p < pos_n.length() && o < neg_o.length() {
    let oi = neg_o[o]
    let ni = pos_n[p]
    let oa = atoms[oi]
    let na = atoms[ni]
    atoms[oi] = MolAtom::{
      symbol: oa.symbol,
      charge: oa.charge + 1,
      aromatic: oa.aromatic,
    }
    atoms[ni] = MolAtom::{
      symbol: na.symbol,
      charge: na.charge - 1,
      aromatic: na.aromatic,
    }
    p = p + 1
    o = o + 1
  }
  Molecule::{ atoms, bonds: mol.bonds, }
}

// ===========================================================================
// Uncharger——净电荷归零
// ===========================================================================

///|
/// Uncharger——官方 Uncharger 对照（教学级 formal charge 等价形式）：
/// 可电离电荷归零——负电 O（羧酸/酚盐/磺酸根酸化）与非持久正电 N
/// （NH₃⁺/NH₂⁺ 去质子）charge → 0；持久电荷保留（季铵 N⁺ 邻居 ≥4、
/// 硝基 [N+](=O)[O-] 形态）。
pub fn rdkit_mol_uncharger(mol : Molecule) -> Molecule {
  let atoms = rdkit_std_clone_atoms(mol.atoms)
  let adj = rdkit_desc_adj(mol)
  for i = 0; i < atoms.length(); i = i + 1 {
    let a = atoms[i]
    let new_charge = if a.symbol == "O" && a.charge < 0 {
      if rdkit_std_o_is_nitro(adj, atoms, i) {
        a.charge
      } else {
        0
      }
    } else if a.symbol == "N" && a.charge > 0 {
      if rdkit_std_n_is_permanent(adj, atoms, i) {
        a.charge
      } else {
        0
      }
    } else {
      a.charge
    }
    atoms[i] = MolAtom::{
      symbol: a.symbol,
      charge: new_charge,
      aromatic: a.aromatic,
    }
  }
  Molecule::{ atoms, bonds: mol.bonds, }
}

// ===========================================================================
// Normalize——硝基规范化模板（官方模板 #1 教学级子集）
// ===========================================================================

///|
/// Normalize——官方模板 #1 硝基规范化（教学级单模板声明）：
/// 中性 N 双键连两个 O（N(=O)=O 错误形式）→ [N+](=O)[O-]：
/// 第一条 N=O 保留双键、第二条改单键且 O charge=−1、N charge=+1。
/// 非硝基分子原样返回（电荷/键级不变）。
pub fn rdkit_normalize_nitro(mol : Molecule) -> Molecule {
  let atoms = rdkit_std_clone_atoms(mol.atoms)
  let bonds : Array[MolBond] = []
  for b in mol.bonds {
    bonds.push(MolBond::{ from: b.from, to: b.to, order: b.order, })
  }
  for i = 0; i < atoms.length(); i = i + 1 {
    let a = atoms[i]
    if a.symbol == "N" && a.charge == 0 {
      // 收集该 N 的 N=O 双键（键索引, O 原子索引）
      let double_o : Array[(Int32, Int32)] = []
      for bi = 0; bi < bonds.length(); bi = bi + 1 {
        let b = bonds[bi]
        if b.order == 2 {
          let other = if b.from == i {
            Some(b.to)
          } else if b.to == i {
            Some(b.from)
          } else {
            None
          }
          match other {
            Some(o) => if atoms[o].symbol == "O" { double_o.push((bi, o)) }
            None => continue
          }
        }
      }
      if double_o.length() == 2 {
        let (bi2, oi2) = double_o[1]
        let b2 = bonds[bi2]
        bonds[bi2] = MolBond::{ from: b2.from, to: b2.to, order: 1, }
        let na = atoms[i]
        atoms[i] = MolAtom::{
          symbol: na.symbol,
          charge: 1,
          aromatic: na.aromatic,
        }
        let oa = atoms[oi2]
        atoms[oi2] = MolAtom::{
          symbol: oa.symbol,
          charge: -1,
          aromatic: oa.aromatic,
        }
      }
    }
  }
  Molecule::{ atoms, bonds, }
}

// ===========================================================================
// Cleanup——总流水线
// ===========================================================================

///|
/// Cleanup——官方 rdMolStandardize.Cleanup 总流水线对照（教学级顺序）：
/// fragment parent（largest fragment）→ Normalize（硝基模板）→
/// Reionize（酸碱对中和）→ Uncharger（可电离电荷归零）。
/// 空分子原样返回。
pub fn rdkit_mol_standardize_cleanup(mol : Molecule) -> Molecule {
  if mol.num_atoms() == 0 {
    return mol
  }
  let step1 = match rdkit_largest_fragment(mol) {
    Some(f) => f
    None => mol
  }
  let step2 = rdkit_normalize_nitro(step1)
  let step3 = rdkit_mol_reionize(step2)
  rdkit_mol_uncharger(step3)
}

// ===========================================================================
// rdDeprotect——SMILES 字符串规则表（教学级子集）
// ===========================================================================

///|
/// 字符串子串全替换（deprotect 规则应用基础）。
fn rdkit_std_replace_all(s : String, old : String, new : String) -> String {
  if old.length() == 0 {
    return s
  }
  let n = s.length()
  let m = old.length()
  let out = StringBuilder()
  let mut i = 0
  while i < n {
    if i + m <= n {
      let mut ok = true
      for j = 0; j < m; j = j + 1 {
        if s.unsafe_get(i + j).to_int() != old.unsafe_get(j).to_int() {
          ok = false
          break
        }
      }
      if ok {
        out.write_string(new)
        i = i + m
        continue
      }
    }
    out.write_char(s.unsafe_get(i).unsafe_to_char())
    i = i + 1
  }
  out.to_string()
}

///|
/// rdDeprotect——保护基脱除规则表对照（教学级 SMILES 字符串子串替换，
/// 官方为图级 SMIRKS 反应表；规则子集声明）：
///   - Boc  C(=O)OC(C)(C)C → 删除（N-Boc 胺暴露）
///   - Trt  C(c1ccccc1)(c1ccccc1)c1ccccc1 → 删除（N-Trt 胺暴露）
///   - Ac   C(=O)CH3 → CH3（N-Ac 酰胺去乙酰化近似——保留羰基碳作甲基）
pub fn rdkit_deprotect_smiles(smiles : String) -> String {
  let rules : Array[(String, String)] = [
    ("C(=O)OC(C)(C)C", ""),
    ("C(c1ccccc1)(c1ccccc1)c1ccccc1", ""),
    ("C(=O)CH3", "CH3"),
  ]
  let mut out = smiles
  for rule in rules {
    out = rdkit_std_replace_all(out, rule.0, rule.1)
  }
  out
}
