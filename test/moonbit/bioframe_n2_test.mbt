///|
/// Tests for the N2 Bioframe extras: bigWig/bigBed/chromsizes/FASTA bridges,
/// runs, restriction digest, and mapped/gene coverage.

///|
fn n2_interval(chrom : String, start : Int32, end : Int32) -> @src.BedInterval {
  @src.BedInterval::new(chrom, start, end)
}

///|
test "bf_read_chromsizes: parses two-column sizes" {
  let sizes = @src.bf_read_chromsizes("chr1\t1000\nchr2\t500\n")
  assert_eq(sizes.length(), 2)
  assert_eq(sizes[0].name(), "chr1")
  assert_eq(sizes[0].length(), 1000)
  assert_eq(sizes[1].name(), "chr2")
}

///|
test "bf_load_fasta: parses records into name/sequence pairs" {
  let records = @src.bf_load_fasta(">chr1\nACGT\n>chr2\nNNNN\n")
  assert_eq(records.length(), 2)
  assert_eq(records[0].0, "chr1")
  assert_eq(records[0].1, "ACGT")
  assert_eq(records[1].0, "chr2")
  assert_eq(records[1].1, "NNNN")
}

///|
test "bf_read_bigwig: region query bridges to bigWig intervals" {
  let targets = [
    @src.BigBedTarget::create("chr1", 1000) catch {
      _ => abort("bigWig target")
    },
  ]
  let intervals = [
    @src.BigWigInterval::create("chr1", 10, 20, 1.5),
    @src.BigWigInterval::create("chr1", 30, 40, 2.5),
  ]
  let data = @src.bigwig_write(targets, intervals) catch {
    _ => abort("bigWig fixture")
  }
  let out = @src.bf_read_bigwig(data, "chr1", start=0, end_=Some(100)) catch {
    _ => abort("bf_read_bigwig")
  }
  assert_eq(out.length(), 2)
  assert_eq(out[0].start, 10)
  assert_eq(out[0].end, 20)
  assert_true((out[0].value - 1.5).abs() < 0.000001)
  let narrow = @src.bf_read_bigwig(data, "chr1", start=15, end_=Some(35)) catch {
    _ => abort("bf_read_bigwig narrow")
  }
  assert_eq(narrow.length(), 2)
}

///|
test "bf_read_bigbed: region query bridges to bigBed records" {
  let (targets, records) = @src.bigbed_example_data()
  let data = @src.bigbed_write(targets, records) catch {
    _ => abort("bigBed fixture")
  }
  let out = @src.bf_read_bigbed(data, "chr1") catch {
    _ => abort("bf_read_bigbed")
  }
  assert_eq(out.length(), 2)
  assert_eq(out[0].name, "transcript-A")
  assert_eq(out[1].name, "transcript-B")
  let narrow = @src.bf_read_bigbed(data, "chr1", start=300, end=500) catch {
    _ => abort("bf_read_bigbed narrow")
  }
  assert_eq(narrow.length(), 1)
  assert_eq(narrow[0].name, "transcript-B")
}

///|
test "bf_mark_runs: consecutive equal values share a run" {
  let intervals = [
    n2_interval("chr1", 0, 100),
    n2_interval("chr1", 100, 200),
    n2_interval("chr1", 200, 300),
    n2_interval("chr1", 300, 400),
    n2_interval("chr1", 400, 500),
    n2_interval("chr1", 500, 600),
  ]
  let values = ["1", "1", "1", "2", "2", "2"]
  let out = @src.bf_mark_runs(intervals, values)
  assert_eq(out.length(), 6)
  assert_eq(out[0].1, 0)
  assert_eq(out[2].1, 0)
  assert_eq(out[3].1, 1)
  assert_eq(out[5].1, 1)
}

///|
test "bf_mark_runs: reset_counter per chromosome" {
  let intervals = [
    n2_interval("chr1", 0, 100),
    n2_interval("chr1", 100, 200),
    n2_interval("chr2", 0, 100),
    n2_interval("chr2", 100, 200),
  ]
  let values = ["a", "a", "a", "a"]
  let reset = @src.bf_mark_runs(intervals, values, reset_counter=true)
  assert_eq(reset[2].1, 0)
  let kept = @src.bf_mark_runs(intervals, values, reset_counter=false)
  assert_eq(kept[2].1, 1)
}

///|
test "bf_merge_runs: merges intervals sharing a run" {
  let intervals = [
    n2_interval("chr1", 0, 100),
    n2_interval("chr1", 100, 200),
    n2_interval("chr1", 200, 300),
    n2_interval("chr1", 300, 400),
    n2_interval("chr1", 400, 500),
    n2_interval("chr1", 500, 600),
  ]
  let values = ["1", "1", "1", "2", "2", "2"]
  let out = @src.bf_merge_runs(intervals, values)
  assert_eq(out.length(), 2)
  assert_eq(out[0].0.start, 0)
  assert_eq(out[0].0.end, 300)
  assert_eq(out[0].1, "1")
  assert_eq(out[1].0.start, 300)
  assert_eq(out[1].0.end, 600)
  assert_eq(out[1].1, "2")
}

///|
test "bf_digest: EcoRI fragments" {
  let records = [("chr1", "GAATTCAAAAGAATTC")]
  let fragments = @src.bf_digest(records, "EcoRI")
  assert_eq(fragments.length(), 3)
  assert_eq(fragments[0].start, 0)
  assert_eq(fragments[0].end, 1)
  assert_eq(fragments[1].start, 1)
  assert_eq(fragments[1].end, 11)
  assert_eq(fragments[2].start, 11)
  assert_eq(fragments[2].end, 16)
}

///|
test "bf_digest: lowercase sequence and unknown enzyme" {
  let records = [("chr1", "gaattcaaaa")]
  let fragments = @src.bf_digest(records, "EcoRI")
  assert_eq(fragments.length(), 2)
  assert_eq(fragments[0].end, 1)
  assert_eq(fragments[1].start, 1)
  assert_eq(fragments[1].end, 10)
  let unknown = @src.bf_digest(records, "NotAnEnzyme")
  assert_eq(unknown.length(), 0)
}

///|
test "bf_frac_gene_coverage: base-pair coverage fraction" {
  let intervals = [n2_interval("chr1", 0, 10)]
  let genes = [n2_interval("chr1", 0, 3), n2_interval("chr1", 7, 10)]
  let out = @src.bf_frac_gene_coverage(intervals, genes)
  assert_eq(out.length(), 1)
  assert_true((out[0] - 0.6).abs() < 0.000001)
}

///|
test "bf_frac_mapped: ignores N and handles missing chromosome" {
  let records = [("chr1", "ACGTNNNNACGT")]
  let intervals = [
    n2_interval("chr1", 0, 12),
    n2_interval("chr1", 4, 8),
    n2_interval("chr2", 0, 4),
  ]
  let out = @src.bf_frac_mapped(intervals, records)
  assert_eq(out.length(), 3)
  assert_true((out[0] - 0.6666666667).abs() < 0.000001)
  assert_true((out[1] - 0.0).abs() < 0.000001)
  assert_true(out[2] != out[2])
}

// ---- bf_pair_by_distance ----------------------------------------------------

///|
test "bf_pair_by_distance: midpoints open interval pairing" {
  let intervals = [
    n2_interval("chr1", 0, 100),
    n2_interval("chr1", 200, 300),
    n2_interval("chr1", 500, 600),
  ]
  // midpoints 50 / 250 / 550; d(A,B)=200 in (100,300) -> pair,
  // d(B,C)=300 hits the strict upper bound -> excluded.
  match @src.bf_pair_by_distance(intervals, 100, 300) {
    Some(pairs) => {
      assert_eq(pairs.length(), 1)
      assert_eq(pairs[0].left.start, 0)
      assert_eq(pairs[0].right.start, 200)
      assert_eq(pairs[0].index_1, 0)
      assert_eq(pairs[0].index_2, 1)
      assert_eq(pairs[0].intervening, 0)
    }
    None => assert_true(false)
  }
}

///|
test "bf_pair_by_distance: endpoints mode uses inter-interval gap" {
  let intervals = [n2_interval("chr1", 0, 100), n2_interval("chr1", 200, 300)]
  // gap = start_B - end_A = 200 - 100 = 100; strict bounds exclude d=100.
  match @src.bf_pair_by_distance(intervals, 100, 300, relative_to="endpoints") {
    Some(pairs) => assert_eq(pairs.length(), 0)
    None => assert_true(false)
  }
  match @src.bf_pair_by_distance(intervals, 50, 150, relative_to="endpoints") {
    Some(pairs) => {
      assert_eq(pairs.length(), 1)
      assert_eq(pairs[0].left.end, 100)
      assert_eq(pairs[0].right.start, 200)
    }
    None => assert_true(false)
  }
}

///|
test "bf_pair_by_distance: intervening window filters on original index" {
  let intervals = [
    n2_interval("chr1", 0, 100),
    n2_interval("chr1", 200, 300),
    n2_interval("chr1", 400, 500),
    n2_interval("chr1", 600, 700),
  ]
  // midpoints 50/250/450/650; with max_sep=400: d(0,2)=400 and d(1,3)=400
  // both strict-fail the upper bound; with max_sep=500 both pair with
  // intervening = |index_1 - index_2| - 1 = 1 on the original order.
  match @src.bf_pair_by_distance(intervals, 50, 400, min_intervening=1) {
    Some(pairs) => assert_eq(pairs.length(), 0)
    None => assert_true(false)
  }
  match @src.bf_pair_by_distance(intervals, 50, 500, min_intervening=1) {
    Some(pairs) => {
      assert_eq(pairs.length(), 2)
      assert_eq(pairs[0].index_1, 0)
      assert_eq(pairs[0].index_2, 2)
      assert_eq(pairs[0].intervening, 1)
      assert_eq(pairs[1].index_1, 1)
      assert_eq(pairs[1].index_2, 3)
    }
    None => assert_true(false)
  }
}

///|
test "bf_pair_by_distance: cross-chromosome pairs are excluded" {
  let intervals = [n2_interval("chr1", 0, 100), n2_interval("chr2", 200, 300)]
  match @src.bf_pair_by_distance(intervals, 10, 1000) {
    Some(pairs) => assert_eq(pairs.length(), 0)
    None => assert_true(false)
  }
}

///|
test "bf_pair_by_distance: keep_order sorts by original index pair" {
  let intervals = [
    n2_interval("chr1", 200, 300),
    n2_interval("chr1", 400, 500),
    n2_interval("chr1", 0, 100),
  ]
  // sorted: (0,100) orig-idx 2, (200,300) orig-idx 0, (400,500) orig-idx 1;
  // midpoints 50/250/450; pairs (2,0) d=200 and (0,1) d=200; the default
  // enumeration emits (2,0) first, keep_order re-sorts to (0,1) then (2,0).
  match @src.bf_pair_by_distance(intervals, 50, 300) {
    Some(pairs) => {
      assert_eq(pairs.length(), 2)
      assert_eq(pairs[0].index_1, 2)
      assert_eq(pairs[0].index_2, 0)
      assert_eq(pairs[1].index_1, 0)
      assert_eq(pairs[1].index_2, 1)
    }
    None => assert_true(false)
  }
  match @src.bf_pair_by_distance(intervals, 50, 300, keep_order=true) {
    Some(pairs) => {
      assert_eq(pairs.length(), 2)
      assert_eq(pairs[0].index_1, 0)
      assert_eq(pairs[0].index_2, 1)
      assert_eq(pairs[1].index_1, 2)
      assert_eq(pairs[1].index_2, 0)
    }
    None => assert_true(false)
  }
}

///|
test "bf_pair_by_distance: parameter validation returns None" {
  let intervals = [n2_interval("chr1", 0, 100)]
  let none_cases = [
    @src.bf_pair_by_distance(intervals, 200, 200),
    @src.bf_pair_by_distance(intervals, 300, 200),
    @src.bf_pair_by_distance(intervals, -5, 200),
    @src.bf_pair_by_distance(intervals, 10, 200, relative_to="foo"),
    @src.bf_pair_by_distance(intervals, 10, 200, min_intervening=-1),
    @src.bf_pair_by_distance(
      intervals,
      10,
      200,
      min_intervening=2,
      max_intervening=1,
    ),
  ]
  for case in none_cases {
    match case {
      Some(_) => assert_true(false)
      None => assert_true(true)
    }
  }
}
