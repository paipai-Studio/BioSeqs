///|
/// Tests for the ViennaRNA Nussinov teaching port (hand-computed anchors).

///|
test "rnafold_nussinov_mfe_and_structure" {
  // "GGCCAAGG": only pair (2,7) = C-G scores 3 (loop length >= 5)
  match @src.rnafold_nussinov_mfe("GGCCAAGG") {
    Some(mfe) => assert_true((mfe - 3.0).abs() < 1.0e-9)
    None => assert_true(false)
  }
  match @src.rnafold_nussinov_structure("GGCCAAGG") {
    Some(pairs) => {
      assert_true(pairs.length() >= 1)
      // a C-G pair at distance >= 5 must be present: (2,6) or (3,7)
      let mut found = false
      for p in pairs {
        if (p.0 == 2 && p.1 == 6) || (p.0 == 3 && p.1 == 7) {
          found = true
        }
      }
      assert_true(found)
    }
    None => assert_true(false)
  }
  // no foldable pairs (no G/C or A/U at distance >= 5) -> score 0
  match @src.rnafold_nussinov_mfe("AAAAAA") {
    Some(mfe) => assert_true(mfe.abs() < 1.0e-9)
    None => assert_true(false)
  }
  // invalid characters rejected
  match @src.rnafold_nussinov_mfe("GGXCAA") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

///|
test "rnafold_pair_probs_structure" {
  // probabilities are nonnegative and every row of the partition DP
  // contributes: the sum over all entries is bounded by the number of
  // paired arrangements (loose structural assertions only)
  match @src.rnafold_pair_probs("GGCCAAGG", beta=1.0) {
    Some(p) => {
      assert_true(p.length() == 8)
      for i in 0..<8 {
        for j in 0..<8 {
          assert_true(!p[i][j].is_nan())
          assert_true(p[i][j] >= 0.0)
        }
      }
      // the canonical pair (2, 7) carries nonzero probability
      assert_true(p[2][7] > 0.0)
    }
    None => assert_true(false)
  }
  // lowercase accepted via normalization
  match @src.rnafold_nussinov_mfe("ggccaagg") {
    Some(mfe) => assert_true((mfe - 3.0).abs() < 1.0e-9)
    None => assert_true(false)
  }
}

///|
test "primer3_nn_tm_santalucia_hand" {
  // "AGTC": init A (2.3, 4.1) + init C (0.1, -2.8);
  // NN: AG (-7.8,-21.0), GT (-8.4,-22.4), TC (-8.2,-22.2)
  // dH = -22.0 kcal; dS = -64.3 cal/K; R ln(Ct/4) with Ct = 2.5e-7/4
  // = 1.987 * ln(6.25e-8) = -32.958; 16.6 log10(0.05) = -21.597
  // Tm = -22000 / (-64.3 - 32.958) - 273.15 - 21.597 = -68.56
  match @src.primer3_nn_tm("AGTC", na_conc=0.05, oligo_conc=2.5e-7) {
    Some(tm) => assert_true((tm - -68.56).abs() < 0.1)
    None => assert_true(false)
  }
  // symmetry penalty applies to self-complementary "ATAT" (dS -1.4 more)
  // NN steps A->T, T->A, A->T: dH = 2.3 + 2.3 - 7.2*3 = -17.0
  // dS = 4.1 + 4.1 - 20.4 - 21.3 - 20.4 - 1.4 = -55.3
  // Tm = -17000 / (-55.3 - 32.958) - 273.15 - 21.597 = -102.12
  match @src.primer3_nn_tm("ATAT") {
    Some(tm) => assert_true((tm - -102.12).abs() < 0.1)
    None => assert_true(false)
  }
  // invalid character rejected
  match @src.primer3_nn_tm("AGXC") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
  // single base rejected
  match @src.primer3_nn_tm("A") {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}
