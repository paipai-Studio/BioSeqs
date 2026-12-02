///|
/// Tests for UCSC gaps and multi-provider chromsizes URL helpers.

///|
test "bf_ucsc_gaps_url: points at database/gap.txt.gz" {
  let url = @src.bf_ucsc_gaps_url("hg38")
  assert_true(url.contains("/hg38/database/gap.txt.gz"))
}

///|
test "bf_fetch_gaps_from_ucsc: parses gap table rows" {
  let body = "585\tchr1\t0\t100\t0\tN\t100\tcontig\tno\n586\tchr1\t200\t250\t0\tN\t50\tcontig\tno\n"
  let gaps = @src.bf_fetch_gaps_from_ucsc(
    "hg38",
    fetch_url=Some(fn(_url) { Some(body) }),
  )
  assert_eq(gaps.length(), 2)
  assert_eq(gaps[0].0, "chr1")
  assert_eq(gaps[0].1, 0)
  assert_eq(gaps[0].2, 100)
  assert_eq(gaps[1].1, 200)
  assert_eq(gaps[1].2, 250)
}

///|
test "bf_fetch_gaps_from_ucsc: header row and missing callback" {
  let body = "#bin\tchrom\tchromStart\tchromEnd\n0\tchr1\t10\t20\n"
  let gaps = @src.bf_fetch_gaps_from_ucsc(
    "hg38",
    fetch_url=Some(fn(_url) { Some(body) }),
  )
  assert_eq(gaps.length(), 1)
  assert_eq(gaps[0].1, 10)
  let none = @src.bf_fetch_gaps_from_ucsc("hg38", use_builtin_gaps=false)
  assert_eq(none.length(), 0)
}

///|
test "provider URLs: NCBI and Ensembl" {
  let ncbi = @src.bf_ncbi_chromsizes_url("GCF_000001405.40")
  assert_true(ncbi.contains("GCF_000001405.40"))
  assert_true(ncbi.contains("sequence_reports"))
  let ens = @src.bf_ensembl_chromsizes_url("homo_sapiens")
  assert_true(ens.contains("homo_sapiens"))
  assert_true(ens.contains("rest.ensembl.org"))
}

///|
test "bf_fetch_chromsizes_from_url: TSV provider" {
  let body = "chr1\t100\nchr2\t200\n"
  let sizes = @src.bf_fetch_chromsizes_from_url(
    "https://example.test/chrom.sizes",
    fetch_url=Some(fn(_url) { Some(body) }),
  )
  assert_eq(sizes.length(), 2)
  assert_eq(sizes[0].0, "chr1")
  assert_eq(sizes[0].1, 100)
  assert_eq(sizes[1].1, 200)
}

///|
test "bf_fetch_chromsizes_with_parser: custom provider parser" {
  let sizes = @src.bf_fetch_chromsizes_with_parser(
    "https://example.test/reports",
    fn(_url) { Some("custom") },
    fn(body) {
      let _ = body
      [("chr1", 50)]
    },
  )
  assert_eq(sizes.length(), 1)
  assert_eq(sizes[0].0, "chr1")
  assert_eq(sizes[0].1, 50)
}

///|
test "bf_fetch_gaps_from_ucsc: centromere fallback" {
  let hg19 = @src.bf_fetch_gaps_from_ucsc("hg19")
  assert_true(hg19.length() > 0)
  let strict = @src.bf_fetch_gaps_from_ucsc(
    "hg19",
    fallback_to_centromeres=false,
    use_builtin_gaps=false,
  )
  assert_eq(strict.length(), 0)
}

///|
test "bf_fetch_gaps_from_ucsc: gap_text wins over remote and builtin" {
  let body = "0\tchr1\t5\t15\t0\tN\t10\tcontig\tno\n"
  let gaps = @src.bf_fetch_gaps_from_ucsc(
    "hg19",
    fetch_url=Some(fn(_url) { Some("0\tchr2\t0\t1\t0\tN\t1\tcontig\tno\n") }),
    gap_text=body,
  )
  assert_eq(gaps.length(), 1)
  assert_eq(gaps[0].0, "chr1")
  assert_eq(gaps[0].1, 5)
  assert_eq(gaps[0].2, 15)
}

///|
test "bf_assembly_gaps: centromere plus telomere caps" {
  let gaps = @src.bf_assembly_gaps("hg19")
  assert_true(gaps.length() > 24)
  let mut has_start_cap = false
  let mut has_end_cap = false
  for g in gaps {
    if g.0 == "chr1" && g.1 == 0 && g.2 == 10000 {
      has_start_cap = true
    }
    if g.0 == "chr1" && g.2 == 249250621 {
      has_end_cap = true
    }
  }
  assert_true(has_start_cap)
  assert_true(has_end_cap)
}

///|
test "bf_parse_gaps_tsv: public parser skips header" {
  let body = "#bin\tchrom\tchromStart\tchromEnd\n0\tchr1\t10\t20\n"
  let gaps = @src.bf_parse_gaps_tsv(body)
  assert_eq(gaps.length(), 1)
  assert_eq(gaps[0].0, "chr1")
  assert_eq(gaps[0].1, 10)
}

///|
test "bf_ncbi_sequence_reports_chromsizes: JSON parsing" {
  let json = "{\"reports\":[{\"accession\":\"NC_000001.11\",\"seq_length\":248956422},{\"accession\":\"NC_000002.12\",\"seq_length\":242193529}]}"
  let sizes = @src.bf_ncbi_sequence_reports_chromsizes(json)
  assert_eq(sizes.length(), 2)
  assert_eq(sizes[0].0, "NC_000001.11")
  assert_eq(sizes[0].1, 248956422)
  let fetched = @src.bf_fetch_chromsizes_from_ncbi(
    "GCF_000001405.40",
    fetch_url=Some(fn(_url) { Some(json) }),
  )
  assert_eq(fetched.length(), 2)
}

///|
test "bf_ensembl_assembly_chromsizes: chromosome-level regions only" {
  let json = "{\"top_level_region\":[{\"name\":\"1\",\"length\":248956422,\"coord_system\":\"chromosome\"},{\"name\":\"scaffold\",\"length\":1000,\"coord_system\":\"scaffold\"}]}"
  let sizes = @src.bf_ensembl_assembly_chromsizes(json)
  assert_eq(sizes.length(), 1)
  assert_eq(sizes[0].0, "1")
  assert_eq(sizes[0].1, 248956422)
  let fetched = @src.bf_fetch_chromsizes_from_ensembl(
    "homo_sapiens",
    fetch_url=Some(fn(_url) { Some(json) }),
  )
  assert_eq(fetched.length(), 1)
}
