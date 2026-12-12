///|
/// AlphaFold / ESMFold predicted-structure integration demo.
///
/// Shows the pieces the native Biotite / Biopython ecosystem is missing:
/// prediction metadata -> model fetch -> pLDDT confidence tiers / official
/// palette -> PAE matrix -> confidence-colored SVG rendering. The HTTP
/// transfer is injected, so everything below runs on canned fixtures.

///|
fn main raise {
  println("=== 1. Resolve a UniProt accession to prediction metadata ===")
  let preds = @src.alphafold_parse_predictions(@src.alphafold_sample_json())
  let pred = preds[0]
  println(
    "\{pred.pdb_id}  \{pred.gene}  residues \{pred.uniprot_start}-\{pred.uniprot_end} (v\{pred.latest_version})",
  )
  println("  pdb = \{pred.pdb_url}")

  println("\n=== 2. Fetch and parse the predicted model (mmCIF) ===")
  let cif = @src.alphafold_fetch_model_cif(
    fetch=fn(_url : String, _post : String?) -> String {
      @src.alphafold_sample_model_cif()
    },
    prediction=pred,
  )
  let model = @src.alphafold_parse_model_cif(cif)
  println("title  : \{model.get_title()}")
  println("atoms  : \{model.get_atom_array().len()}")
  let pae = match model.get_pae() {
    Some(p) => p
    None => abort("mmCIF carries a PAE loop")
  }
  println("PAE    : \{pae.get_n_res()} x \{pae.get_n_res()} matrix")

  println("\n=== 3. pLDDT confidence summary (AFDB tiers & palette) ===")
  let summary = @src.alphafold_plddt_summarize(model.get_plddt())
  println(summary.to_text())
  for i = 0; i < model.get_plddt().length(); i = i + 1 {
    let s = model.get_plddt()[i]
    println(
      "  res \{i + 1}: pLDDT \{s} -> \{@src.alphafold_plddt_confidence(s)} \{@src.alphafold_plddt_color(s)}",
    )
  }

  println("\n=== 4. PAE matrix diagnostics ===")
  let maxes = @src.alphafold_pae_max_per_position(pae)
  for i = 0; i < maxes.length(); i = i + 1 {
    println("  res \{i + 1}: max PAE \{maxes[i]} A")
  }
  println("worst pair error: \{@src.alphafold_pae_max_value(pae)} A")

  println("\n=== 5. ESMFold folding API (injected fetch) ===")
  let pdb = @src.esmfold_fold(
    fetch=fn(_url : String, _post : String?) -> String {
      @src.esmfold_sample_model_pdb()
    },
    sequence="MVLSEGEWQLVLHVWAKVEADVAGHGQDILIRLFKSHPETLEKFDRFKHLK",
  )
  let esm_model = @src.esmfold_parse_model(pdb)
  println("folded \{esm_model.get_atom_array().len()} CA residues")
  println(@src.alphafold_plddt_summarize(esm_model.get_plddt()).to_text())

  println("\n=== 6. Confidence-colored SVG rendering ===")
  let svg_plddt = @src.alphafold_plot_plddt(model)
  let svg_pae = @src.alphafold_plot_pae(pae)
  println("pLDDT projection SVG: \{svg_plddt.length()} bytes")
  println("PAE heatmap SVG     : \{svg_pae.length()} bytes")
}
