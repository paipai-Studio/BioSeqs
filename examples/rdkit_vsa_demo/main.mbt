///|
/// rdkit_vsa demo — VSA 描述符族（第 26 项，PEOE_VSA/SMR_VSA/SlogP_VSA
/// 对照）：乙醇/苯的 32 维 VSA 指纹与守恒验证.

///|
/// Join doubles with ", " formatted to 2 decimals.
fn vsa_demo_fmt(v : Double) -> String {
  let scaled = (v * 100.0 + 0.5).to_int().to_double() / 100.0
  "\{scaled}"
}

///|
fn main {
  println(
    "=== 1. VSA 指纹（乙醇 CCO, 32 维 = PEOE 10 + SMR 10 + SlogP 12） ===",
  )
  let ethanol = @src.parse_smiles("CCO")
  let fp1 = @src.rdkit_vsa_fingerprint(ethanol)
  println("  dims: \{fp1.length()}")
  println("  PEOE   (charge×ASA): \{fp1[0]}, \{fp1[1]}, ..., \{fp1[9]}")
  println("  SMR    (mr×ASA):     \{fp1[10]}, \{fp1[11]}, ..., \{fp1[19]}")
  println("  SlogP  (logP×ASA):   \{fp1[20]}, \{fp1[21]}, ..., \{fp1[31]}")

  println(
    "\n=== 2. 总和守恒（VSA bins 总和 = Σ clamped 每原子 ASA ≥0） ===",
  )
  let asa = @src.mol_atom_labute_asa(ethanol)
  let mut asa_sum = 0.0
  for v in asa {
    let c = if v < 0.0 { 0.0 } else { v }
    asa_sum = asa_sum + c
  }
  let mut peoe_sum = 0.0
  for i = 0; i < 10; i = i + 1 {
    peoe_sum = peoe_sum + fp1[i]
  }
  println(
    "  Σ clamped atom ASA = \{vsa_demo_fmt(asa_sum)}, Σ PEOE bins = \{vsa_demo_fmt(peoe_sum)}",
  )
  println(
    "  labute ASA total (molecule-level clamp) = \{vsa_demo_fmt(@src.mol_labute_asa(ethanol))}",
  )

  println("\n=== 3. 苯 vs 乙醇：芳香族 bins 分布差异 ===")
  let benzene = @src.parse_smiles("c1ccccc1")
  let fp2 = @src.rdkit_vsa_fingerprint(benzene)
  let mut b_peoe = 0.0
  for i = 0; i < 10; i = i + 1 {
    b_peoe = b_peoe + fp2[i]
  }
  println("  benzene Σ PEOE bins = \{vsa_demo_fmt(b_peoe)}")
  println(
    "  (teaching-grade labute approx: aromatic C per-atom ASA may clamp to 0)",
  )
}
