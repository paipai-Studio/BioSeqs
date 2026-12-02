// ============================================================================
// biotite_sequence_typing — Biotite `sequence.typing` subset.
//
// Provides the AminoAcid / Nucleotide enums with one- and three-letter codecs,
// the corresponding alphabets, and typed ProteinSequence / NucleotideSequence
// wrappers around the existing `Seq` implementation.
//
// Limitations:
//   - The full Biotite LetterAlphabet / Polymer / AlignedSequence generic
//     hierarchy is not reproduced.
//   - Ambiguous codes (B, Z, X, J, O, U, IUPAC nucleotide codes) are accepted
//     by the sequence wrappers but not encoded as dedicated enum variants,
//     except Asx/Glx/Xaa/Stop for amino acids.
// ============================================================================

///|
/// Error raised by sequence typing operations.
pub suberror SequenceTypingError {
  SequenceTypingError(String)
}

///|
/// The 20 standard amino acids plus the common ambiguous/special codes.
pub enum AminoAcid {
  Alanine
  Arginine
  Asparagine
  AsparticAcid
  Cysteine
  Glutamine
  GlutamicAcid
  Glycine
  Histidine
  Isoleucine
  Leucine
  Lysine
  Methionine
  Phenylalanine
  Proline
  Serine
  Threonine
  Tryptophan
  Tyrosine
  Valine
  Selenocysteine
  Pyrrolysine
  AsparticAcidOrAsparagine
  GlutamicAcidOrGlutamine
  Unknown
  Stop
}

///|
/// The unambiguous nucleotides plus the unknown code.
pub enum Nucleotide {
  A
  C
  G
  T
  U
  N
}

///|
fn typing_upper_char(c : Char) -> Char {
  let n = c.to_int()
  if n >= 97 && n <= 122 {
    (n - 32).to_uint16().unsafe_to_char()
  } else {
    c
  }
}

///|
fn typing_upper_string(s : String) -> String {
  let buf = StringBuilder()
  for i = 0; i < s.length(); i = i + 1 {
    buf.write_char(typing_upper_char(s.unsafe_get(i).unsafe_to_char()))
  }
  buf.to_string()
}

///|
pub fn AminoAcid::to_char(self : AminoAcid) -> Char {
  match self {
    Alanine => 'A'
    Arginine => 'R'
    Asparagine => 'N'
    AsparticAcid => 'D'
    Cysteine => 'C'
    Glutamine => 'Q'
    GlutamicAcid => 'E'
    Glycine => 'G'
    Histidine => 'H'
    Isoleucine => 'I'
    Leucine => 'L'
    Lysine => 'K'
    Methionine => 'M'
    Phenylalanine => 'F'
    Proline => 'P'
    Serine => 'S'
    Threonine => 'T'
    Tryptophan => 'W'
    Tyrosine => 'Y'
    Valine => 'V'
    Selenocysteine => 'U'
    Pyrrolysine => 'O'
    AsparticAcidOrAsparagine => 'B'
    GlutamicAcidOrGlutamine => 'Z'
    Unknown => 'X'
    Stop => '*'
  }
}

///|
pub fn AminoAcid::to_one_letter(self : AminoAcid) -> String {
  self.to_char().to_string()
}

///|
pub fn AminoAcid::to_three_letter(self : AminoAcid) -> String {
  match self {
    Alanine => "Ala"
    Arginine => "Arg"
    Asparagine => "Asn"
    AsparticAcid => "Asp"
    Cysteine => "Cys"
    Glutamine => "Gln"
    GlutamicAcid => "Glu"
    Glycine => "Gly"
    Histidine => "His"
    Isoleucine => "Ile"
    Leucine => "Leu"
    Lysine => "Lys"
    Methionine => "Met"
    Phenylalanine => "Phe"
    Proline => "Pro"
    Serine => "Ser"
    Threonine => "Thr"
    Tryptophan => "Trp"
    Tyrosine => "Tyr"
    Valine => "Val"
    Selenocysteine => "Sec"
    Pyrrolysine => "Pyl"
    AsparticAcidOrAsparagine => "Asx"
    GlutamicAcidOrGlutamine => "Glx"
    Unknown => "Xaa"
    Stop => "Ter"
  }
}

///|
pub fn AminoAcid::from_char(c : Char) -> AminoAcid? {
  match typing_upper_char(c) {
    'A' => Some(Alanine)
    'R' => Some(Arginine)
    'N' => Some(Asparagine)
    'D' => Some(AsparticAcid)
    'C' => Some(Cysteine)
    'Q' => Some(Glutamine)
    'E' => Some(GlutamicAcid)
    'G' => Some(Glycine)
    'H' => Some(Histidine)
    'I' => Some(Isoleucine)
    'L' => Some(Leucine)
    'K' => Some(Lysine)
    'M' => Some(Methionine)
    'F' => Some(Phenylalanine)
    'P' => Some(Proline)
    'S' => Some(Serine)
    'T' => Some(Threonine)
    'W' => Some(Tryptophan)
    'Y' => Some(Tyrosine)
    'V' => Some(Valine)
    'U' => Some(Selenocysteine)
    'O' => Some(Pyrrolysine)
    'B' => Some(AsparticAcidOrAsparagine)
    'Z' => Some(GlutamicAcidOrGlutamine)
    'X' => Some(Unknown)
    '*' => Some(Stop)
    _ => None
  }
}

///|
pub fn AminoAcid::from_three_letter(code : String) -> AminoAcid? {
  match typing_upper_string(code) {
    "ALA" => Some(Alanine)
    "ARG" => Some(Arginine)
    "ASN" => Some(Asparagine)
    "ASP" => Some(AsparticAcid)
    "CYS" => Some(Cysteine)
    "GLN" => Some(Glutamine)
    "GLU" => Some(GlutamicAcid)
    "GLY" => Some(Glycine)
    "HIS" => Some(Histidine)
    "ILE" => Some(Isoleucine)
    "LEU" => Some(Leucine)
    "LYS" => Some(Lysine)
    "MET" => Some(Methionine)
    "PHE" => Some(Phenylalanine)
    "PRO" => Some(Proline)
    "SER" => Some(Serine)
    "THR" => Some(Threonine)
    "TRP" => Some(Tryptophan)
    "TYR" => Some(Tyrosine)
    "VAL" => Some(Valine)
    "SEC" => Some(Selenocysteine)
    "PYL" => Some(Pyrrolysine)
    "ASX" => Some(AsparticAcidOrAsparagine)
    "GLX" => Some(GlutamicAcidOrGlutamine)
    "XAA" => Some(Unknown)
    "TER" => Some(Stop)
    _ => None
  }
}

///|
pub fn Nucleotide::to_char(self : Nucleotide) -> Char {
  match self {
    A => 'A'
    C => 'C'
    G => 'G'
    T => 'T'
    U => 'U'
    N => 'N'
  }
}

///|
pub fn Nucleotide::from_char(c : Char) -> Nucleotide? {
  match typing_upper_char(c) {
    'A' => Some(A)
    'C' => Some(C)
    'G' => Some(G)
    'T' => Some(T)
    'U' => Some(U)
    'N' => Some(N)
    _ => None
  }
}

///|
pub fn amino_acid_alphabet() -> Alphabet {
  Alphabet::new(
    "AminoAcid",
    [
      "A", "R", "N", "D", "C", "Q", "E", "G", "H", "I", "L", "K", "M", "F", "P",
      "S", "T", "W", "Y", "V", "U", "O", "B", "Z", "X", "*",
    ],
    false,
  )
}

///|
pub fn nucleotide_alphabet(is_rna~ : Bool = false) -> Alphabet {
  let letters = if is_rna {
    ["A", "C", "G", "U", "N"]
  } else {
    ["A", "C", "G", "T", "N"]
  }
  Alphabet::new(
    if is_rna {
      "NucleotideRNA"
    } else {
      "NucleotideDNA"
    },
    letters,
    false,
  )
}

///|
fn typing_is_protein_code(c : Char) -> Bool {
  let n = typing_upper_char(c).to_int()
  (n >= 65 && n <= 90) || n == 42 || n == 45 || n == 46 || n == 126
}

///|
fn typing_is_nucleotide_code(c : Char) -> Bool {
  match typing_upper_char(c) {
    'A'
    | 'C'
    | 'G'
    | 'T'
    | 'U'
    | 'N'
    | 'R'
    | 'Y'
    | 'S'
    | 'W'
    | 'K'
    | 'M'
    | 'B'
    | 'D'
    | 'H'
    | 'V'
    | '-'
    | '.' => true
    _ => false
  }
}

///|
/// A protein sequence with amino-acid alphabet validation.
pub struct ProteinSequence {
  sequence : Seq
}

///|
pub fn ProteinSequence::new(
  sequence : String,
) -> ProteinSequence raise SequenceTypingError {
  for i = 0; i < sequence.length(); i = i + 1 {
    if !typing_is_protein_code(sequence.unsafe_get(i).unsafe_to_char()) {
      raise SequenceTypingError(
        "invalid amino acid code at position " + i.to_string(),
      )
    }
  }
  ProteinSequence::{ sequence: Seq::new(sequence), }
}

///|
pub fn ProteinSequence::get_sequence(self : ProteinSequence) -> Seq {
  self.sequence
}

///|
pub fn ProteinSequence::len(self : ProteinSequence) -> Int32 {
  self.sequence.length()
}

///|
pub fn ProteinSequence::to_string(self : ProteinSequence) -> String {
  self.sequence.to_string()
}

///|
pub fn ProteinSequence::get_alphabet(_self : ProteinSequence) -> Alphabet {
  amino_acid_alphabet()
}

///|
/// Ambiguous amino acid codes present in the sequence (X, B, Z, J, O, U).
pub fn ProteinSequence::unknown_amino_acids(
  self : ProteinSequence,
) -> Array[String] {
  let data = self.sequence.to_string()
  let seen : Array[String] = []
  for i = 0; i < data.length(); i = i + 1 {
    let c = typing_upper_char(data.unsafe_get(i).unsafe_to_char())
    let known = match c {
      'X' | 'B' | 'Z' | 'J' | 'O' | 'U' => true
      _ => false
    }
    if known {
      let symbol = c.to_string()
      let mut present = false
      for existing in seen {
        if existing == symbol {
          present = true
        }
      }
      if !present {
        seen.push(symbol)
      }
    }
  }
  seen
}

///|
/// A nucleotide sequence (DNA or RNA) with IUPAC alphabet validation.
pub struct NucleotideSequence {
  sequence : Seq
  is_rna : Bool
}

///|
pub fn NucleotideSequence::new(
  sequence : String,
  is_rna~ : Bool = false,
) -> NucleotideSequence raise SequenceTypingError {
  for i = 0; i < sequence.length(); i = i + 1 {
    if !typing_is_nucleotide_code(sequence.unsafe_get(i).unsafe_to_char()) {
      raise SequenceTypingError(
        "invalid nucleotide code at position " + i.to_string(),
      )
    }
  }
  NucleotideSequence::{ sequence: Seq::new(sequence), is_rna, }
}

///|
pub fn NucleotideSequence::get_sequence(self : NucleotideSequence) -> Seq {
  self.sequence
}

///|
pub fn NucleotideSequence::len(self : NucleotideSequence) -> Int32 {
  self.sequence.length()
}

///|
pub fn NucleotideSequence::is_rna(self : NucleotideSequence) -> Bool {
  self.is_rna
}

///|
pub fn NucleotideSequence::to_string(self : NucleotideSequence) -> String {
  self.sequence.to_string()
}

///|
pub fn NucleotideSequence::get_alphabet(self : NucleotideSequence) -> Alphabet {
  nucleotide_alphabet(is_rna=self.is_rna)
}

///|
pub fn NucleotideSequence::gc_content(self : NucleotideSequence) -> Double {
  self.sequence.gc_content()
}

///|
/// Convert DNA to RNA (T -> U); RNA sequences are returned unchanged.
pub fn NucleotideSequence::transcribe(
  self : NucleotideSequence,
) -> NucleotideSequence {
  if self.is_rna {
    NucleotideSequence::{ sequence: self.sequence, is_rna: true, }
  } else {
    NucleotideSequence::{ sequence: self.sequence.transcribe(), is_rna: true, }
  }
}

///|
pub fn NucleotideSequence::reverse_complement(
  self : NucleotideSequence,
) -> NucleotideSequence {
  let reversed = if self.is_rna {
    self.sequence.reverse_complement_rna()
  } else {
    self.sequence.reverse_complement()
  }
  NucleotideSequence::{ sequence: reversed, is_rna: self.is_rna, }
}

///|
/// Translate to a protein sequence. RNA is back-transcribed to DNA first.
pub fn NucleotideSequence::translate(
  self : NucleotideSequence,
) -> ProteinSequence raise SequenceTypingError {
  let dna = if self.is_rna {
    self.sequence.back_transcribe()
  } else {
    self.sequence
  }
  let protein = dna.translate() catch {
    SeqError(message) => raise SequenceTypingError(message)
  }
  ProteinSequence::{ sequence: protein, }
}
