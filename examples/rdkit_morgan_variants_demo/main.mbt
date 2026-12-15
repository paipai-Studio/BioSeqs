///|
/// rdkit_morgan_variants demo — Morgan 指纹变体（第 27 项，FCFP/Chiral
/// Morgan 对照）：默认/chiral/features 三变体指纹对比.

///|
fn main {
  println(
    "=== 1. 默认 vs chiral vs features（2-丁醇 CCC(C)O，立体候选） ===",
  )
  let mol = @src.parse_smiles("CCC(C)O")
  let plain = @src.morgan_fingerprint(mol, 1)
  let chiral = @src.morgan_fingerprint(mol, 1, use_chirality=true)
  let feat = @src.morgan_fingerprint(mol, 1, use_features=true)
  let both = @src.morgan_fingerprint(
    mol,
    1,
    use_chirality=true,
    use_features=true,
  )
  println(
    "  hashes: plain=\{plain.length()} chiral=\{chiral.length()} feat=\{feat.length()} both=\{both.length()}",
  )
  println("  chiral differs from plain: \{chiral != plain}")
  println("  feat differs from plain:   \{feat != plain}")
  println("  both differs from feat:    \{both != feat}")

  println(
    "\n=== 2. features 版区分乙醇（O: HBD+HBA）与乙烷（全 Hydrophobic） ===",
  )
  let eth = @src.morgan_fingerprint(
    @src.parse_smiles("CCO"),
    1,
    use_features=true,
  )
  let ethane = @src.morgan_fingerprint(
    @src.parse_smiles("CC"),
    1,
    use_features=true,
  )
  println("  ethanol vs ethane (features): \{eth != ethane}")

  println(
    "\n=== 3. 默认参数零破坏（显式 false 与无参逐位一致） ===",
  )
  let benzene = @src.parse_smiles("c1ccccc1")
  let a = @src.morgan_fingerprint(benzene, 2)
  let b = @src.morgan_fingerprint(
    benzene,
    2,
    use_chirality=false,
    use_features=false,
  )
  println("  identical: \{a == b}, hashes: \{a.length()}")
}
