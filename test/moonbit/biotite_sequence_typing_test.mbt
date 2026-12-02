///|
/// Tests for the P2-33 sequence.typing subset.

///|
fn typing_accepts_protein(s : String) -> Bool {
  let _ = @src.ProteinSequence::new(s) catch { _ => return false }
  true
}

///|
fn typing_accepts_nucleotide(s : String, is_rna : Bool) -> Bool {
  let _ = @src.NucleotideSequence::new(s, is_rna~) catch { _ => return false }
  true
}

///|
test "p2_33_amino_acid_roundtrip" {
  let letters = "ARNDCQEGHILKMFPSTWYVUOBZX*"
  for i = 0; i < letters.length(); i = i + 1 {
    let c = letters.unsafe_get(i).unsafe_to_char()
    let aa = @src.AminoAcid::from_char(c).unwrap()
    assert_eq(aa.to_char(), c)
    assert_eq(aa.to_one_letter().length(), 1)
  }
  assert_true(@src.AminoAcid::from_char('1') is None)
}

///|
test "p2_33_amino_acid_three_letter" {
  assert_eq(@src.AminoAcid::from_three_letter("ala").unwrap().to_char(), 'A')
  assert_eq(@src.AminoAcid::from_three_letter("GLY").unwrap().to_char(), 'G')
  assert_eq(
    @src.AminoAcid::from_three_letter("Trp").unwrap().to_three_letter(),
    "Trp",
  )
  assert_true(@src.AminoAcid::from_three_letter("QQQ") is None)
  let alphabet = @src.amino_acid_alphabet()
  assert_eq(alphabet.get_name(), "AminoAcid")
  assert_eq(alphabet.get_letters().length(), 26)
  assert_true(alphabet.is_valid("A"))
}

///|
test "p2_33_nucleotide_roundtrip" {
  let letters = "ACGTUN"
  for i = 0; i < letters.length(); i = i + 1 {
    let c = letters.unsafe_get(i).unsafe_to_char()
    assert_eq(@src.Nucleotide::from_char(c).unwrap().to_char(), c)
  }
  assert_true(@src.Nucleotide::from_char('X') is None)
  assert_eq(@src.nucleotide_alphabet().get_name(), "NucleotideDNA")
  assert_eq(@src.nucleotide_alphabet(is_rna=true).get_name(), "NucleotideRNA")
}

///|
test "p2_33_protein_sequence_validation" {
  let protein = @src.ProteinSequence::new("ACDEFGHIKLMNPQRSTVWY") catch {
    _ => abort("valid protein rejected")
  }
  assert_eq(protein.len(), 20)
  assert_eq(protein.get_alphabet().get_name(), "AminoAcid")
  assert_eq(protein.unknown_amino_acids(), [])
  let ambiguous = @src.ProteinSequence::new("AXBZB") catch {
    _ => abort("ambiguous protein rejected")
  }
  assert_eq(ambiguous.unknown_amino_acids(), ["X", "B", "Z"])
  assert_false(typing_accepts_protein("ACD1"))
  assert_false(typing_accepts_protein("AC D"))
  assert_true(typing_accepts_protein("ACD-"))
}

///|
test "p2_33_nucleotide_sequence_operations" {
  let dna = @src.NucleotideSequence::new("ATGC") catch {
    _ => abort("valid DNA rejected")
  }
  assert_false(dna.is_rna())
  assert_eq(dna.get_alphabet().get_name(), "NucleotideDNA")
  let rna = dna.transcribe()
  assert_true(rna.is_rna())
  assert_eq(rna.to_string(), "AUGC")
  assert_eq(dna.reverse_complement().to_string(), "GCAT")
  assert_eq(rna.reverse_complement().to_string(), "GCAU")
  let protein = dna.translate() catch { _ => abort("translate DNA") }
  assert_eq(protein.len(), 1)
  assert_eq(protein.to_string(), "M")
  let rna_protein = @src.NucleotideSequence::new("AUGC", is_rna=true) catch {
    _ => abort("valid RNA rejected")
  }
  assert_eq(rna_protein.translate().to_string(), "M")
  assert_eq(dna.gc_content(), 0.5)
  assert_false(typing_accepts_nucleotide("AZ", false))
  assert_true(typing_accepts_nucleotide("ACGTRYSWKMBDHVN", false))
}
