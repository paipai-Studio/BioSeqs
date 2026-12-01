///|
/// Tests for the Biotite gap-fill batch (P0-14, P1-20, P1-21, P2-24,
/// P2-25, P2-26, P2-27).

///|
let bf_pdb : String = "ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 12.79           N\n" +
  "ATOM      2  CA  ALA A   1      10.200   6.900  -6.000  1.00 13.00           C\n" +
  "ATOM      3  CA  GLY A   2      12.000   7.000  -5.000  1.00 14.00           C\n" +
  "ATOM      4  CA  GLY A   3      13.000   7.500  -4.000  1.00 14.00           C\n" +
  "ATOM      5  CA  SER A   4      14.000   8.000  -3.000  1.00 14.00           C\n" +
  "END\n"

///|
test "p0_14_mol_roundtrip_and_auto_bonds" {
  let arr = @src.load_structure(bf_pdb, format="pdb") catch {
    _ => abort("load pdb")
  }
  let mol = @src.save_structure(arr, format="mol") catch {
    _ => abort("save mol")
  }
  assert_true(mol.length() > 0)
  assert_true(!mol.contains("$$$$"))
  let back = @src.load_structure(mol, format="mol") catch {
    _ => abort("load mol")
  }
  assert_eq(back.len(), arr.len())
  let pf = @src.PDBFile::from_text(bf_pdb)
  let got = pf.get_structure() catch { _ => abort("get_structure") }
  assert_true(got.bonds.len() > 0)
}

///|
test "p2_26_io_classes_and_shear" {
  let tree = @src.NewickFile::from_text("(A:1,B:2);").get_tree()
  assert_eq(tree.children.length(), 2)
  let arr = @src.load_structure(bf_pdb, format="pdb") catch {
    _ => abort("load")
  }
  let shear = @src.annotate_shear(arr)
  assert_eq(shear.length(), 4)
  let embl = @src.EmblFile::from_text("ID   X\n//\n")
  assert_true(embl.to_text().contains("ID"))
}

///|
test "p1_21_phred_and_search" {
  let phred = @src.Phred::new()
  let enc = phred.encode([0, 10, 40])
  assert_eq(enc, "!+I")
  assert_eq(phred.decode(enc), [0, 10, 40])
  assert_eq(@src.seq_search_naive("ACGTACGT", "ACG").length(), 2)
  assert_eq(@src.seq_regex_search("ACGTACGT", "A.G").length(), 2)
  assert_eq(@src.seq_regex_search("ACGTACGT", "^AC").length(), 1)
  assert_eq(@src.seq_regex_search("ACGTACGT", "[AC]C").length(), 2)
}

///|
test "p2_24_within_and_all_atom_lddt" {
  let arr = @src.load_structure(bf_pdb, format="pdb") catch {
    _ => abort("load")
  }
  let flags = arr.within(arr, 2.0)
  assert_eq(flags.length(), arr.len())
  assert_true(flags[1])
  let (per, global) = @src.lddt_all_atom(arr, arr)
  assert_true(global > 0.999)
  assert_eq(per.length(), arr.len())
}

///|
test "p2_27_plot_structure_svg" {
  let arr = @src.load_structure(bf_pdb, format="pdb") catch {
    _ => abort("load")
  }
  let svg = @src.plot_structure(arr)
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("<circle"))
  let empty = @src.plot_structure(@src.AtomArray::new())
  assert_true(empty.contains("</svg>"))
  assert_true(!empty.contains("<circle"))
}

///|
test "p1_20_alignment_columns_and_matrix_align" {
  let al = @src.alignment([("a", "AC-"), ("b", "AC-")], "DNA", "t")
  assert_eq(al.get_column(2), ["-", "-"])
  assert_eq(
    @src.alignment_recompute_score(
      @src.alignment([("a", "AC"), ("b", "AC")], "DNA", "t"),
    ),
    2.0,
  )
  let matrix = @src.parse_matrix("A B\nA 1 -1\nB -1 1\n").unwrap()
  let m = @src.align_optimal_matrix("AB", "AB", matrix)
  assert_eq(m.score(), 2.0)
}

///|
test "p2_25_annotated_sequence_transforms" {
  let f = @src.biotite3_feature("CDS", @src.biotite3_location(0, 4, 1, 0), [])
  let as1 = @src.biotite3_annotated_sequence(
    "ACGT",
    @src.biotite3_annotation_add(@src.biotite3_annotation(), f),
  )
  let f2 = @src.biotite3_feature("CDS", @src.biotite3_location(1, 3, 1, 0), [])
  let as2 = @src.biotite3_annotated_sequence(
    "TT",
    @src.biotite3_annotation_add(@src.biotite3_annotation(), f2),
  )
  let cat = @src.biotite3_annotated_sequence_concatenate(as1, as2)
  let feats = @src.biotite3_annotated_sequence_get_features(cat, "CDS")
  assert_eq(feats.length(), 2)
  assert_eq(feats[1].loc.first, 5)
  let rev = @src.biotite3_annotated_sequence_reverse(as1)
  let rfeats = @src.biotite3_annotated_sequence_get_features(rev, "CDS")
  assert_eq(rfeats[0].loc.first, 0)
  assert_eq(rfeats[0].loc.last, 4)
}
