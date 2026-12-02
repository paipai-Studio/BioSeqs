///|
/// Tests for the P2-35 sequence.db offline index.

///|
fn seq_db_refseq_accepts(accession : String) -> Bool {
  let db = @src.SequenceDatabase::new()
  let _ = db.add(accession, "ACGT") catch { _ => return false }
  true
}

///|
test "p2_35_refseq_index_and_url" {
  let db = @src.SequenceDatabase::new()
  assert_eq(db.source_name(), "RefSeq")
  db.add("nc_000002", "GGGG") catch {
    _ => abort("add")
  }
  db.add("NC_000001", "ACGT") catch {
    _ => abort("add")
  }
  assert_eq(db.len(), 2)
  assert_eq(db.accessions(), ["NC_000001", "NC_000002"])
  assert_true(db.has("NC_000001"))
  assert_false(db.has("NC_999999"))
  let sequence = db.get_sequence("NC_000001") catch { _ => "" }
  assert_eq(sequence, "ACGT")
  let missing = db.get("NC_999999") catch { _ => Some("") }
  assert_true(missing is None)
  let url = db.url_for("NC_000001") catch { _ => "" }
  assert_true(url.contains("db=nuccore"))
  assert_true(url.contains("NC_000001"))
  assert_eq(db.search("0000"), ["NC_000001", "NC_000002"])
  assert_eq(db.search("NC_000002"), ["NC_000002"])
}

///|
test "p2_35_ensembl_and_genbank_urls" {
  let ensembl = @src.SequenceDatabase::new(
    source=@src.sequence_db_source_ensembl(),
    organism="human",
  )
  assert_eq(ensembl.source_name(), "Ensembl")
  assert_eq(ensembl.organism(), "human")
  ensembl.add("ENSG000001", "ACGT") catch {
    _ => abort("ensembl add")
  }
  let ensembl_url = ensembl.url_for("ENSG000001") catch { _ => "" }
  assert_true(ensembl_url.contains("rest.ensembl.org"))
  let genbank = @src.SequenceDatabase::new(
    source=@src.sequence_db_source_genbank(),
  )
  assert_eq(genbank.source_name(), "GenBank")
  genbank.add("U49845", "ACGT") catch {
    _ => abort("genbank add")
  }
  let genbank_url = genbank.url_for("U49845") catch { _ => "" }
  assert_true(genbank_url.contains("rettype=gb"))
}

///|
test "p2_35_accession_validation" {
  assert_true(seq_db_refseq_accepts("NC_000001"))
  assert_false(seq_db_refseq_accepts(""))
  assert_false(seq_db_refseq_accepts("ABCDEF"))
  let ensembl = @src.SequenceDatabase::new(
    source=@src.sequence_db_source_ensembl(),
  )
  let mut rejected = false
  let _ = ensembl.add("NC_000001", "ACGT") catch { _ => rejected = true }
  assert_true(rejected)
  let genbank = @src.SequenceDatabase::new(
    source=@src.sequence_db_source_genbank(),
  )
  let mut short_rejected = false
  let _ = genbank.add("A12", "ACGT") catch { _ => short_rejected = true }
  assert_true(short_rejected)
}
