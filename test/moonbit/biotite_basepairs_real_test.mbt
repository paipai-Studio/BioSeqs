// biotite_basepairs_real_test.mbt — Biotite R16 盘点锚：R14 basepairs 在
// 官方测试真实结构上的行为级验证。数据 = biotite-dev/biotite@main
// tests/structure/data/base_pairs/{1qxb,1bna}.cif（model 1、auth 字段、核苷
// 酸残基裁剪转 PDB 文本），期望值取自官方 test_basepairs.py（1QXB：12 个
// Watson-Crick 碱基对、全 (WC,WC) 边、全 CIS 糖苷键；1BNA：21 个相邻堆积，
// 去除 [10,11]/[12,13]/[13,14] 三个畸变位）。

///|
fn bpr_load(lines : Array[String]) -> @src.AtomArray {
  let sb = StringBuilder()
  for line in lines {
    sb.write_string(line)
    sb.write_string("\n")
  }
  @src.load_structure(sb.to_string(), format="pdb") catch {
    _ => abort("PDB parse failed")
  }
}

///|
/// Residue numbers (res_id) of the two atoms of each pair.
fn bpr_resid_pairs(
  arr : @src.AtomArray,
  pairs : Array[(Int32, Int32)],
) -> Array[(Int32, Int32)] {
  let starts = arr.get_residue_starts()
  let resid_of = fn(atom_idx : Int32) -> Int32 {
    let mut res = starts[0]
    for s in starts {
      if s <= atom_idx {
        res = s
      } else {
        break
      }
    }
    arr.res_ids[res]
  }
  let result : Array[(Int32, Int32)] = []
  for p in pairs {
    result.push((resid_of(p.0), resid_of(p.1)))
  }
  result
}

///|
/// Official 1QXB behavior anchor (test_base_pairs_forward): the 24-residue
/// DNA duplex yields exactly the 12 Watson-Crick pairs residue 1..12 paired
/// with the flipped 24..13 (all unique, most-hydrogen-bonded pairing kept).
test "biotite_basepairs_real_1qxb_official" {
  let arr = bpr_load(bp_1qxb_pdb_lines)
  let pairs = arr.biotite_base_pairs()
  assert_eq(pairs.length(), 12)
  let res_pairs = bpr_resid_pairs(arr, pairs)
  // official fixture: residue_indices[:12] paired with the flip of the same
  // array — res_id k pairs with res_id 25−k. Compare as an unordered set so
  // the anchor does not depend on the algorithm's pair output order.
  let seen : Map[String, Bool] = Map([])
  for p in res_pairs {
    let (a, b) = p
    let lo = if a < b { a } else { b }
    let hi = if a < b { b } else { a }
    seen["\{lo}-\{hi}"] = true
  }
  assert_eq(seen.length(), 12)
  for k = 1; k <= 12; k = k + 1 {
    assert_true(seen.contains("\{k}-\{25 - k}"))
  }
}

///|
/// Official 1QXB no-hydrogen anchor (test_base_pairs_forward_no_hydrogen):
/// after removing all hydrogens the N/O-pair fallback still finds the same
/// 12 Watson-Crick pairs.
test "biotite_basepairs_real_1qxb_no_h_official" {
  let full = bpr_load(bp_1qxb_pdb_lines)
  let mask : Array[Bool] = []
  for i = 0; i < full.len(); i = i + 1 {
    mask.push(@src.to_uppercase(full.elements[i]) != "H")
  }
  let heavy = full.filter(mask)
  let pairs = heavy.biotite_base_pairs()
  assert_eq(pairs.length(), 12)
  let res_pairs = bpr_resid_pairs(heavy, pairs)
  for k = 0; k < 12; k = k + 1 {
    let (a, b) = res_pairs[k]
    let lo = if a < b { a } else { b }
    let hi = if a < b { b } else { a }
    assert_eq(lo, k + 1)
    assert_eq(hi, 24 - k)
  }
}

///|
/// Official 1QXB Leontis-Westhof edge anchor (base_pairs_edge doctest): all
/// twelve Watson-Crick pairs classify as (WATSON_CRICK, WATSON_CRICK) = (1,1).
test "biotite_basepairs_real_1qxb_edges_official" {
  let arr = bpr_load(bp_1qxb_pdb_lines)
  let pairs = arr.biotite_base_pairs()
  let edges = @src.biotite_base_pairs_edge(arr, pairs)
  assert_eq(edges.length(), 12)
  for e in edges {
    assert_eq(e, (1, 1))
  }
}

///|
/// Official 1QXB glycosidic anchor (base_pairs_glycosidic_bond doctest): all
/// twelve pairs are CIS (=1).
test "biotite_basepairs_real_1qxb_glycosidic_official" {
  let arr = bpr_load(bp_1qxb_pdb_lines)
  let pairs = arr.biotite_base_pairs()
  let orientations = @src.biotite_base_pairs_glycosidic_bond(arr, pairs)
  assert_eq(orientations.length(), 12)
  for o in orientations {
    assert_eq(o, 1)
  }
}

///|
/// Official 1BNA base-stacking anchor (test_base_stacking): the 12bp duplex
/// shows 20 adjacent stackings — res_id pairs [1,2]..[23,24] minus the three
/// helix distortions [10,11], [12,13], [13,14]. (The R16-known 2-pair
/// shortfall traced back to pdb_parse_double_fast dropping the minus sign
/// of blank-prefixed negative coordinate columns — fixed in the same round.)
test "biotite_basepairs_real_1bna_stacking_official" {
  let arr = bpr_load(bp_1bna_pdb_lines)
  let stacking = arr.biotite_base_stacking()
  assert_eq(stacking.length(), 20)
  let excluded : Map[String, Bool] = Map([])
  for key in ["10,11", "12,13", "13,14"] {
    excluded[key] = true
  }
  let res_pairs = bpr_resid_pairs(arr, stacking)
  let seen : Map[String, Bool] = Map([])
  for p in res_pairs {
    let (a, b) = p
    let lo = if a < b { a } else { b }
    let hi = if a < b { b } else { a }
    // adjacent bases only
    assert_eq(hi - lo, 1)
    let key = lo.to_string() + "," + hi.to_string()
    assert_false(excluded.contains(key))
    seen[key] = true
  }
  // all 20 expected adjacent pairs present, the three distortions absent
  for i = 1; i < 24; i = i + 1 {
    let key = i.to_string() + "," + (i + 1).to_string()
    if excluded.contains(key) {
      assert_false(seen.contains(key))
    } else {
      assert_true(seen.contains(key))
    }
  }
}
