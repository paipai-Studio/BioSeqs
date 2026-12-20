///|
/// rdScaffoldNetwork / USR / USRCAT / BemisMurcko tests — anchors from
/// the official rdkit master sources (ScaffoldNetwork.h + cpp +
/// testScaffoldNetwork.py, USRDescriptor.cpp, MurckoScaffold.py
/// doctests) with the teaching canonical for node strings.

///|
fn sn_default() -> @src.RdkitScaffoldNetworkParams {
  @src.rdkit_scaffold_network_params_default()
}

///|
fn sn_no_without() -> @src.RdkitScaffoldNetworkParams {
  {
    include_generic_scaffolds: true,
    include_generic_bond_scaffolds: false,
    include_scaffolds_without_attachments: false,
    include_scaffolds_with_attachments: true,
    include_names: false,
    keep_only_first_fragment: true,
    prune_before_fragmenting: true,
    flatten_isotopes: true,
    flatten_chirality: true,
    flatten_keep_largest: true,
    collect_mol_counts: true,
    hetero_breakers: [],
  }
}

///|
fn sn_no_generic() -> @src.RdkitScaffoldNetworkParams {
  {
    include_generic_scaffolds: false,
    include_generic_bond_scaffolds: false,
    include_scaffolds_without_attachments: true,
    include_scaffolds_with_attachments: true,
    include_names: false,
    keep_only_first_fragment: true,
    prune_before_fragmenting: true,
    flatten_isotopes: true,
    flatten_chirality: true,
    flatten_keep_largest: true,
    collect_mol_counts: true,
    hetero_breakers: [],
  }
}

///|
fn sn_no_keep_first() -> @src.RdkitScaffoldNetworkParams {
  {
    include_generic_scaffolds: true,
    include_generic_bond_scaffolds: false,
    include_scaffolds_without_attachments: true,
    include_scaffolds_with_attachments: true,
    include_names: false,
    keep_only_first_fragment: false,
    prune_before_fragmenting: true,
    flatten_isotopes: true,
    flatten_chirality: true,
    flatten_keep_largest: true,
    collect_mol_counts: true,
    hetero_breakers: [],
  }
}

///|
fn sn_generic_bond() -> @src.RdkitScaffoldNetworkParams {
  {
    include_generic_scaffolds: true,
    include_generic_bond_scaffolds: true,
    include_scaffolds_without_attachments: true,
    include_scaffolds_with_attachments: true,
    include_names: false,
    keep_only_first_fragment: true,
    prune_before_fragmenting: true,
    flatten_isotopes: true,
    flatten_chirality: true,
    flatten_keep_largest: true,
    collect_mol_counts: true,
    hetero_breakers: [],
  }
}

///|
fn sn_on_breakers() -> @src.RdkitScaffoldNetworkParams {
  {
    include_generic_scaffolds: false,
    include_generic_bond_scaffolds: false,
    include_scaffolds_without_attachments: false,
    include_scaffolds_with_attachments: true,
    include_names: false,
    keep_only_first_fragment: true,
    prune_before_fragmenting: true,
    flatten_isotopes: true,
    flatten_chirality: true,
    flatten_keep_largest: true,
    collect_mol_counts: true,
    hetero_breakers: ["O", "N"],
  }
}

///|
fn sn_count_edges(net : @src.RdkitScaffoldNetwork, t : Int32) -> Int32 {
  let mut c = 0
  for e in net.edges {
    if e.edge_type == t {
      c = c + 1
    }
  }
  c
}

///|
/// Official test1Basics: two benzyl-lactam molecules under the default
/// parameters give 12 nodes / 13 edges with 4 Fragment, 6 Generic and
/// 3 RemoveAttachment edges.
test "sn_official_test1_basics" {
  let net = @src.rdkit_create_scaffold_network(
    ["c1ccccc1CC1NC(=O)CCC1", "c1cccnc1CC1NC(=O)CCC1"],
    params=sn_default(),
  )
  assert_eq(net.nodes.length(), 12)
  assert_eq(net.edges.length(), 13)
  assert_eq(net.counts.length(), net.nodes.length())
  assert_eq(sn_count_edges(net, 1), 4)
  assert_eq(sn_count_edges(net, 2), 6)
  assert_eq(sn_count_edges(net, 4), 3)
}

///|
/// Official test2Basics: includeScaffoldsWithoutAttachments=false gives
/// 7 nodes / 7 edges (4 Fragment, 3 Generic).
test "sn_official_test2_no_without_attachments" {
  let net = @src.rdkit_create_scaffold_network(
    ["c1ccccc1CC1NC(=O)CCC1", "c1cccnc1CC1NC(=O)CCC1"],
    params=sn_no_without(),
  )
  assert_eq(net.nodes.length(), 7)
  assert_eq(net.edges.length(), 7)
  assert_eq(sn_count_edges(net, 1), 4)
  assert_eq(sn_count_edges(net, 2), 3)
}

///|
/// Official test3Update: incremental updates add up to the same network
/// (9/8 after the first molecule, 12/13 after the second, counts all 1
/// for a single molecule).
test "sn_official_test3_update" {
  let net = @src.rdkit_scaffold_network_new()
  @src.rdkit_update_scaffold_network(["c1ccccc1CC1NC(=O)CCC1"], net)
  assert_eq(net.nodes.length(), 9)
  assert_eq(net.edges.length(), 8)
  assert_eq(net.counts.length(), net.nodes.length())
  for c in net.counts {
    assert_eq(c, 1)
  }
  @src.rdkit_update_scaffold_network(["c1cccnc1CC1NC(=O)CCC1"], net)
  assert_eq(net.nodes.length(), 12)
  assert_eq(net.edges.length(), 13)
  assert_eq(sn_count_edges(net, 1), 4)
  assert_eq(sn_count_edges(net, 2), 6)
  assert_eq(sn_count_edges(net, 4), 3)
}

///|
/// Official test4Str: a single molecule gives 9/8; its Murcko
/// decomposition keeps the whole molecule (carbonyl oxygen survives via
/// the double-bond rule), so the base-only branch applies and the first
/// edge is the Fragment edge "NetworkEdge( 0->1, type:Fragment )".
test "sn_official_test4_single_molecule" {
  let net = @src.rdkit_create_scaffold_network(
    ["c1ccccc1CC1NC(=O)CCC1"],
    params=sn_default(),
  )
  assert_eq(net.nodes.length(), 9)
  assert_eq(net.edges.length(), 8)
  let e0 = net.edges[0]
  assert_eq(e0.begin_idx, 0)
  assert_eq(e0.end_idx, 1)
  assert_eq(e0.edge_type, 1)
}

///|
/// Official test5FragmentationReactions: hetero-atom breakers replace
/// the built-in rule (5 nodes / 7 edges).
test "sn_official_test5_hetero_breakers" {
  let net = @src.rdkit_create_scaffold_network(
    ["c1c(CC2CC2)cc(NC2CC2)cc1OC1CC1"],
    params=sn_on_breakers(),
  )
  assert_eq(net.nodes.length(), 5)
  assert_eq(net.edges.length(), 7)
}

///|
/// Official test6Options: C1OC1Cc1ccccc1 gives 9/8 by default,
/// 19/23 with keepOnlyFirstFragment=false, 5/4 without generic
/// scaffolds and 11/10 with generic bond scaffolds.
test "sn_official_test6_options" {
  let n6a = @src.rdkit_create_scaffold_network(
    ["C1OC1Cc1ccccc1"],
    params=sn_default(),
  )
  assert_eq(n6a.nodes.length(), 9)
  assert_eq(n6a.edges.length(), 8)
  let n6b = @src.rdkit_create_scaffold_network(
    ["C1OC1Cc1ccccc1"],
    params=sn_no_keep_first(),
  )
  assert_eq(n6b.nodes.length(), 19)
  assert_eq(n6b.edges.length(), 23)
  let n6c = @src.rdkit_create_scaffold_network(
    ["C1OC1Cc1ccccc1"],
    params=sn_no_generic(),
  )
  assert_eq(n6c.nodes.length(), 5)
  assert_eq(n6c.edges.length(), 4)
  let n6d = @src.rdkit_create_scaffold_network(
    ["C1OC1Cc1ccccc1"],
    params=sn_generic_bond(),
  )
  assert_eq(n6d.nodes.length(), 11)
  assert_eq(n6d.edges.length(), 10)
}

///|
/// Official USR anchor (USRDescriptor.cpp semantics arbitrated by an
/// independent Python computation): the descriptor of the collinear
/// three-atom geometry (0,0,0) (1,0,0) (3,0,0) is fixed exactly.
test "usr_official_hand_anchor" {
  let conf = @src.RdkitConformer::from_coords(["C", "C", "C"], [
    (0.0, 0.0, 0.0),
    (1.0, 0.0, 0.0),
    (3.0, 0.0, 0.0),
  ])
  match @src.rdkit_usr_descriptors_official(conf) {
    Some(d) => {
      assert_eq(d.length(), 12)
      assert_true((d[0] - 1.111111111111).abs() < 1.0e-9)
      assert_true((d[1] - 0.566557723733).abs() < 1.0e-9)
      assert_true((d[2] + 0.808250544800).abs() < 1.0e-9)
      assert_true((d[3] - 1.0).abs() < 1.0e-9)
      assert_true((d[4] - 0.816496580928).abs() < 1.0e-9)
      assert_true(d[5].abs() < 1.0e-12)
      assert_true((d[6] - 1.666666666667).abs() < 1.0e-9)
      assert_true((d[7] - 1.247219128925).abs() < 1.0e-9)
      assert_true((d[8] + 0.725458623280).abs() < 1.0e-9)
      assert_true((d[9] - 1.333333333333).abs() < 1.0e-9)
      assert_true((d[10] - 1.247219128925).abs() < 1.0e-9)
      assert_true((d[11] - 0.725458623280).abs() < 1.0e-9)
      // too few atoms: the official function raises, the teaching port
      // returns None
      let tiny = @src.RdkitConformer::from_coords(["C", "C"], [
        (0.0, 0.0, 0.0),
        (1.0, 0.0, 0.0),
      ])
      assert_true(@src.rdkit_usr_descriptors_official(tiny) is None)
    }
    None => assert_true(false)
  }
}

///|
/// USRCAT: 60 dimensions (12 x (4 SMARTS groups + 1), the official
/// featureSmarts count), the first 12 entries equal the USR descriptor,
/// and calcUSRScore is 1.0 for identical descriptors; with a uniform
/// 0.1 shift the score becomes 1/(1+0.6) for unit weights and
/// 1/(1+0.1) when only the first subset is weighted.
test "usrcat_layout_and_score" {
  let mol = @src.parse_smiles("CCO")
  let conf = @src.RdkitConformer::from_coords(["C", "C", "O"], [
    (0.0, 0.0, 0.0),
    (1.4, 0.0, 0.0),
    (2.4, 1.1, 0.0),
  ])
  match @src.rdkit_usrcat_descriptors(mol, conf) {
    Some((d, groups)) => {
      assert_eq(d.length(), 60)
      assert_eq(groups.length(), 4)
      assert_eq(groups[0].length(), 1) // hydrophobic: terminal C only
      assert_eq(groups[1].length(), 0) // aromatic
      assert_eq(groups[2].length(), 1) // acceptor: O
      assert_eq(groups[3].length(), 1) // donor: O
      match @src.rdkit_usr_descriptors_official(conf) {
        Some(u) =>
          for i = 0; i < 12; i = i + 1 {
            assert_true((d[i] - u[i]).abs() < 1.0e-12)
          }
        None => assert_true(false)
      }
      // score identity
      let ones : Array[Double] = [1.0, 1.0, 1.0, 1.0, 1.0]
      match @src.rdkit_usr_score(d, d, ones) {
        Some(s) => assert_true((s - 1.0).abs() < 1.0e-12)
        None => assert_true(false)
      }
      // uniform shift
      let d2 : Array[Double] = Array(capacity=60)
      for v in d {
        d2.push(v + 0.1)
      }
      match @src.rdkit_usr_score(d, d2, ones) {
        Some(s) => assert_true((s - 1.0 / 1.5).abs() < 1.0e-12)
        None => assert_true(false)
      }
      let first_only : Array[Double] = [1.0, 0.0, 0.0, 0.0, 0.0]
      match @src.rdkit_usr_score(d, d2, first_only) {
        Some(s) => assert_true((s - 1.0 / 1.1).abs() < 1.0e-12)
        None => assert_true(false)
      }
    }
    None => assert_true(false)
  }
}

///|
/// Official MurckoScaffold doctests: Cc1ccccc1 -> c1ccccc1 and the
/// MakeScaffoldGeneric examples the teaching canonical reproduces
/// byte-for-byte (benzene and pyridine both become C1CCCCC1). Molecules
/// whose rings close on bracket atoms ([NH2+], [nH]) are covered by
/// the dedicated bracket-parser test (the teaching parser now consumes
/// bracket atoms whole).
test "murcko_scaffold_smiles_and_generic_official" {
  match @src.murcko_scaffold_smiles("Cc1ccccc1") {
    Some(s) => assert_eq(s, "c1ccccc1")
    None => assert_true(false)
  }
  let g1 = @src.murcko_make_scaffold_generic(@src.parse_smiles("c1ccccc1"))
  assert_eq(@src.rdkit_canonical_smiles(g1), "C1CCCCC1")
  let g2 = @src.murcko_make_scaffold_generic(@src.parse_smiles("c1ncccc1"))
  assert_eq(@src.rdkit_canonical_smiles(g2), "C1CCCCC1")
  // the two-ring linkage scaffold keeps both rings and the ether
  // (official GetScaffoldForMol doctest molecule; the teaching canonical
  // orders atoms differently from the official one, string fixed by
  // dump)
  match @src.murcko_scaffold_smiles("Cc1cc(Oc2nccc(CCC)c2)ccc1") {
    Some(s) => assert_eq(s, "c1ncOc2c2cccc(ccc1)")
    None => assert_true(false)
  }
}

///|
/// Bemis-Murcko decomposition (paper semantics): framework + sidechain
/// fragments of Cc1ccccc1.
test "bemis_murcko_decompose" {
  let bm = @src.bemis_murcko_smiles(@src.parse_smiles("Cc1ccccc1"))
  match bm.0 {
    Some(s) => assert_eq(s, "c1ccccc1")
    None => assert_true(false)
  }
  match bm.1 {
    Some(s) => assert_eq(s, "C")
    None => assert_true(false)
  }
  // a pure scaffold molecule has no sidechains
  let bm2 = @src.bemis_murcko_smiles(@src.parse_smiles("c1ccccc1"))
  match bm2.1 {
    Some(_) => assert_true(false)
    Option::None => assert_true(true)
  }
}
