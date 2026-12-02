// ============================================================================
// biotite_sequence_db — Biotite `sequence.db` subset.
//
// Biotite's sequence.db classes (RefSeq / Ensembl / GenBank) download
// sequences from remote services. MoonBit lacks process/file-system APIs and
// this repository has no HTTP client, so this module provides the offline
// half: accession normalisation, official fetch-URL construction and an
// in-memory accession -> sequence index. Remote fetching is not performed.
// ============================================================================

///|
/// Source database for a `SequenceDatabase`.
pub enum SequenceDbSource {
  RefSeq
  Ensembl
  GenBank
}

///|
pub fn sequence_db_source_refseq() -> SequenceDbSource {
  SequenceDbSource::RefSeq
}

///|
pub fn sequence_db_source_ensembl() -> SequenceDbSource {
  SequenceDbSource::Ensembl
}

///|
pub fn sequence_db_source_genbank() -> SequenceDbSource {
  SequenceDbSource::GenBank
}

///|
/// Error raised by sequence database operations.
pub suberror SequenceDbError {
  SequenceDbError(String)
}

///|
/// An in-memory sequence database tied to one remote source.
pub struct SequenceDatabase {
  source : SequenceDbSource
  organism : String
  entries : Map[String, String]
  mut next_index : Int32
}

///|
pub fn SequenceDatabase::new(
  source~ : SequenceDbSource = SequenceDbSource::RefSeq,
  organism~ : String = "",
) -> SequenceDatabase {
  SequenceDatabase::{ source, organism, entries: Map([]), next_index: 0, }
}

///|
pub fn SequenceDatabase::source(self : SequenceDatabase) -> SequenceDbSource {
  self.source
}

///|
pub fn SequenceDatabase::source_name(self : SequenceDatabase) -> String {
  match self.source {
    RefSeq => "RefSeq"
    Ensembl => "Ensembl"
    GenBank => "GenBank"
  }
}

///|
pub fn SequenceDatabase::organism(self : SequenceDatabase) -> String {
  self.organism
}

///|
pub fn SequenceDatabase::len(self : SequenceDatabase) -> Int32 {
  self.entries.length()
}

///|
/// Normalise and validate an accession for this source.
pub fn SequenceDatabase::normalize_accession(
  self : SequenceDatabase,
  accession : String,
) -> String raise SequenceDbError {
  let value = typing_upper_string(accession.trim().to_owned())
  if value.length() == 0 {
    raise SequenceDbError("accession must not be empty")
  }
  let valid = match self.source {
    RefSeq => value.contains("_") && value.length() >= 6
    Ensembl => value.length() >= 8 && value.has_prefix("ENS")
    GenBank => value.length() >= 5 && value.unsafe_get(0).to_int() >= 65
  }
  if !valid {
    raise SequenceDbError(
      "invalid " + self.source_name() + " accession '" + value + "'",
    )
  }
  value
}

///|
/// Official fetch URL for an accession (no network request is performed).
pub fn SequenceDatabase::url_for(
  self : SequenceDatabase,
  accession : String,
) -> String raise SequenceDbError {
  let normalized = self.normalize_accession(accession)
  match self.source {
    RefSeq =>
      "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi" +
      "?db=nuccore&id=" +
      normalized +
      "&rettype=fasta&retmode=text"
    GenBank =>
      "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi" +
      "?db=nuccore&id=" +
      normalized +
      "&rettype=gb&retmode=text"
    Ensembl =>
      "https://rest.ensembl.org/sequence/id/" +
      normalized +
      "?content-type=text/x-fasta"
  }
}

///|
/// Register a sequence under an accession in the in-memory index.
pub fn SequenceDatabase::add(
  self : SequenceDatabase,
  accession : String,
  sequence : String,
) -> Unit raise SequenceDbError {
  let normalized = self.normalize_accession(accession)
  if sequence.length() == 0 {
    raise SequenceDbError("sequence for '" + normalized + "' is empty")
  }
  self.entries[normalized] = sequence
  self.next_index = self.next_index + 1
}

///|
pub fn SequenceDatabase::has(
  self : SequenceDatabase,
  accession : String,
) -> Bool raise SequenceDbError {
  let normalized = self.normalize_accession(accession)
  self.entries.contains(normalized)
}

///|
pub fn SequenceDatabase::get(
  self : SequenceDatabase,
  accession : String,
) -> String? raise SequenceDbError {
  let normalized = self.normalize_accession(accession)
  self.entries.get(normalized)
}

///|
pub fn SequenceDatabase::get_sequence(
  self : SequenceDatabase,
  accession : String,
) -> String raise SequenceDbError {
  let normalized = self.normalize_accession(accession)
  match self.entries.get(normalized) {
    Some(sequence) => sequence
    None =>
      raise SequenceDbError(
        "'" + normalized + "' is not present in the in-memory index",
      )
  }
}

///|
/// All indexed accessions, sorted for deterministic output.
pub fn SequenceDatabase::accessions(self : SequenceDatabase) -> Array[String] {
  let result : Array[String] = []
  for key in self.entries.keys() {
    result.push(key)
  }
  for i = 1; i < result.length(); i = i + 1 {
    let current = result[i]
    let mut j = i - 1
    while j >= 0 && result[j] > current {
      result[j + 1] = result[j]
      j = j - 1
    }
    result[j + 1] = current
  }
  result
}

///|
/// Accessions containing `query` (case-insensitive substring match).
pub fn SequenceDatabase::search(
  self : SequenceDatabase,
  query : String,
) -> Array[String] {
  let needle = typing_upper_string(query.trim().to_owned())
  let result : Array[String] = []
  for key in self.entries.keys() {
    if needle.length() == 0 || typing_upper_string(key).contains(needle) {
      result.push(key)
    }
  }
  for i = 1; i < result.length(); i = i + 1 {
    let current = result[i]
    let mut j = i - 1
    while j >= 0 && result[j] > current {
      result[j + 1] = result[j]
      j = j - 1
    }
    result[j + 1] = current
  }
  result
}
