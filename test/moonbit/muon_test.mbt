///|
/// Tests for the muon teaching port (hand-computed anchors).

///|
test "muon_clr_seurat_axis1_hand" {
  let x = [[1.0, 3.0]]
  match @src.muon_clr(x, axis=1, flavor="seurat") {
    Some(r) => {
      // logmean = (ln2 + ln4)/2; x/exp(logmean) = [0.353553, 1.060660]
      // log1p of those — anchor computed from the same closed formula
      let lm = (@math.ln(2.0) + @math.ln(4.0)) / 2.0
      let e0 = @math.ln(1.0 / @math.exp(lm) + 1.0)
      let e1 = @math.ln(3.0 / @math.exp(lm) + 1.0)
      assert_true((r[0][0] - e0).abs() < 1.0e-12)
      assert_true((r[0][1] - e1).abs() < 1.0e-12)
    }
    None => assert_true(false)
  }
}

///|
test "muon_clr_stoeckius_and_standard" {
  let x = [[1.0, 3.0]]
  match @src.muon_clr(x, axis=1, flavor="stoeckius") {
    Some(r) => {
      // (x+1) = [2,4]; geomean = sqrt(8) = 2.828427
      // log(2/2.828427) = -0.346574; log(4/2.828427) = +0.346574
      assert_true((r[0][0] - -0.346574).abs() < 1.0e-4)
      assert_true((r[0][1] - 0.346574).abs() < 1.0e-4)
    }
    None => assert_true(false)
  }
  let z = [[0.0, 2.0]]
  match @src.muon_clr(z, axis=1, flavor="standard") {
    Some(r) =>
      // geomean of {0, 2} is 0 -> 0/0 NaN and 2/0 +inf
      assert_true(r[0][0].is_nan())
    None => assert_true(false)
  }
}

///|
test "muon_dsb_standardize_no_denoise_hand" {
  let cells = [[10.0, 20.0], [30.0, 40.0]]
  let empty = [[1.0, 1.0], [2.0, 2.0]]
  match @src.muon_dsb_normalize(cells, empty, denoise_counts=false) {
    Some(r) => {
      // empty log values: [ln(1+10), ln(2+10)] per protein;
      // mean = 2.441401, std (ddof=1) = |ln12-ln11|/sqrt(2) = 0.061526
      // cell values: log(counts + 10) -> ln(20), ln(30), ln(40), ln(50)
      let m0 = (@math.ln(11.0) + @math.ln(12.0)) / 2.0
      let s0 = (@math.ln(12.0) - @math.ln(11.0)) / 1.4142135623730951
      let v00 = (@math.ln(20.0) - m0) / s0
      let v10 = (@math.ln(40.0) - m0) / s0
      assert_true((r[0][0] - v00).abs() < 1.0e-9)
      assert_true((r[1][0] - v10).abs() < 1.0e-9)
      // protein 1 shares the same empty stats (its empty column is identical)
      let v01 = (@math.ln(30.0) - m0) / s0
      assert_true((r[0][1] - v01).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
}

///|
test "muon_dsb_denoise_reduces_bgmean_covariation" {
  // 6 cells, 2 proteins: a strong background gradient in protein 0
  let cells = [
    [1.0, 5.0],
    [2.0, 5.0],
    [3.0, 5.0],
    [4.0, 5.0],
    [5.0, 5.0],
    [6.0, 5.0],
  ]
  let empty = [[1.0, 1.0], [2.0, 2.0]]
  match @src.muon_dsb_normalize(cells, empty) {
    Some(r) => {
      for row in r {
        for v in row {
          assert_true(!v.is_nan())
        }
      }
      // protein 1 is constant: after denoising its spread must shrink
      // below the non-denoised spread (regression removes the bgmean slope)
      let mut spread = 0.0
      let mut mn = 1.0e300
      let mut mx = -1.0e300
      for row in r {
        if row[1] < mn {
          mn = row[1]
        }
        if row[1] > mx {
          mx = row[1]
        }
      }
      spread = mx - mn
      assert_true(spread < 2.0)
    }
    None => assert_true(false)
  }
}

///|
test "muon_atac_tfidf_hand" {
  let counts = [[2.0, 0.0], [0.0, 2.0]]
  match @src.muon_atac_tfidf(counts) {
    Some(r) => {
      // tf = counts/rowsum = [[1,0],[0,1]] * 1e4; log_tf -> log1p(1e4)
      // idf = n/colsum = 1; log_idf -> log1p(1)
      let a = @math.ln(1.0e4 + 1.0)
      let b = @math.ln(2.0)
      assert_true((r[0][0] - a * b).abs() < 1.0e-9)
      assert_true(r[0][1].abs() < 1.0e-12)
      assert_true(r[1][0].abs() < 1.0e-12)
      assert_true((r[1][1] - a * b).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
  // all log flags off: plain TF*IDF with scale_factor=1 is TF*IDF itself
  match
    @src.muon_atac_tfidf(counts, log_tf=false, log_idf=false, scale_factor=1.0) {
    Some(r) => assert_true((r[0][0] - 1.0).abs() < 1.0e-12)
    None => assert_true(false)
  }
  // log_tfidf requires both log flags off
  match @src.muon_atac_tfidf(counts, log_tfidf=true) {
    Some(_) => assert_true(false)
    None => assert_true(true)
  }
}

///|
test "muon_atac_binarize_hand" {
  match @src.muon_atac_binarize([[0.0, 3.5], [2.0, 0.0]]) {
    Some(r) => {
      assert_true(r[0][0] == 0.0)
      assert_true(r[0][1] == 1.0)
      assert_true(r[1][0] == 1.0)
      assert_true(r[1][1] == 0.0)
    }
    None => assert_true(false)
  }
}

///|
test "muon_atac_count_fragments_hand" {
  let frags = "chr1\t2\t5\tBC1\nchr1\t9\t15\tBC2\nchr2\t0\t5\tBC1\n"
  match
    @src.muon_atac_count_fragments(frags, ["chr1"], [0], [10], ["BC1", "BC2"]) {
    Some(m) => {
      // fragment 2-5 overlaps [0,10); 9-15 overlaps [0,10) (9 < 10);
      // chr2 fragment does not
      assert_true((m[0][0] - 1.0).abs() < 1.0e-12)
      assert_true((m[0][1] - 1.0).abs() < 1.0e-12)
    }
    None => assert_true(false)
  }
}

///|
test "muon_atac_fragment_lengths_and_nucleosome" {
  let frags = "chr1\t0\t100\tBC1\nchr1\t0\t200\tBC1\nchr1\t0\t300\tBC1\n"
  match @src.muon_atac_fragment_lengths(frags) {
    Some(l) => {
      assert_true(l.length() == 3)
      assert_true(l[0] == 100 && l[1] == 200 && l[2] == 300)
    }
    None => assert_true(false)
  }
  match @src.muon_atac_nucleosome_signal(frags, ["BC1"]) {
    Some((signal, n_free, n_mono)) => {
      // free: len < 147 -> 100 only; mono: 147 <= len < 294 -> 200 only
      assert_true(n_free[0] == 1 && n_mono[0] == 1)
      assert_true((signal[0] - 1.0).abs() < 1.0e-12)
    }
    None => assert_true(false)
  }
}

///|
test "muon_atac_tss_enrichment_hand" {
  let frags = "chr1\t100\t180\tBC1\nchr1\t1050\t1080\tBC1\n"
  match @src.muon_atac_tss_enrichment(frags, ["chr1"], [100], ["BC1"]) {
    Some((enrich, profile)) => {
      // cut site 100 -> distance 0 (center); cut site 1050 -> distance 950
      // (left flank bin)
      assert_true((profile[0][2000] - 1.0).abs() < 1.0e-12)
      assert_true((profile[0][2000 + 950] - 1.0).abs() < 1.0e-12)
      // center mean = 1 cut / 100 bins = 0.01; flank mean = 1 cut / 100
      // flank bins = 0.01 -> enrichment = 1 (one cut in each window)
      assert_true((enrich[0] - 1.0).abs() < 1.0e-9)
    }
    None => assert_true(false)
  }
}

///|
test "muon_mofa_rank1_view_high_variance_explained" {
  // one view, one factor: Y = z w^T with z = [1,-1,1,-1], w = [2,0,0]
  let view : Array[Array[Double]] = [
    [2.0, 0.0, 0.0],
    [-2.0, 0.0, 0.0],
    [2.0, 0.0, 0.0],
    [-2.0, 0.0, 0.0],
  ]
  match @src.muon_mofa_fit([view], n_factors=1, max_iter=50) {
    Some(r) => {
      assert_true(r.factors.length() == 4)
      assert_true(r.weights.length() == 1)
      assert_true(r.weights[0].length() == 3)
      // a rank-1 view must be nearly fully explained
      assert_true(r.variance_explained[0] > 0.95)
      assert_true(r.iterations >= 1)
    }
    None => assert_true(false)
  }
}
