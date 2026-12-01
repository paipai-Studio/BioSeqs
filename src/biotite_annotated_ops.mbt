// ============================================================================
// biotite_annotated_ops — annotation-aware transforms for
// `Biotite3AnnotatedSequence` (concatenate / reverse / complement /
// transcribe / translate) with Feature position mapping.
//
// Position mapping is 0-based half-open like the rest of the Biotite3 layer.
// ============================================================================

///|
fn annotated_ops_shift_feature(
  f : Biotite3Feature,
  offset : Int32,
) -> Biotite3Feature {
  biotite3_feature(
    f.key,
    biotite3_location(
      f.loc.first + offset,
      f.loc.last + offset,
      f.loc.strand,
      f.loc.defect,
    ),
    f.quals,
  )
}

///|
pub fn biotite3_annotated_sequence_concatenate(
  left : Biotite3AnnotatedSequence,
  right : Biotite3AnnotatedSequence,
) -> Biotite3AnnotatedSequence {
  let features : Array[Biotite3Feature] = []
  for f in left.annotation.features {
    features.push(f)
  }
  let offset = left.sequence.length()
  for f in right.annotation.features {
    features.push(annotated_ops_shift_feature(f, offset))
  }
  biotite3_annotated_sequence(left.sequence + right.sequence, Biotite3Annotation::{
    features,
  })
}

///|
fn annotated_ops_reverse_map(
  f : Biotite3Feature,
  len : Int32,
) -> Biotite3Feature {
  let new_first = len - f.loc.last
  let new_last = len - f.loc.first
  let new_strand = if f.loc.strand == 1 {
    -1
  } else if f.loc.strand == -1 {
    1
  } else {
    0
  }
  biotite3_feature(
    f.key,
    biotite3_location(new_first, new_last, new_strand, f.loc.defect),
    f.quals,
  )
}

///|
fn annotated_ops_reverse_str(s : String) -> String {
  let sb = StringBuilder()
  let mut i = s.length() - 1
  while i >= 0 {
    sb.write_char(s.unsafe_get(i).unsafe_to_char())
    i = i - 1
  }
  sb.to_string()
}

///|
pub fn biotite3_annotated_sequence_reverse(
  seq : Biotite3AnnotatedSequence,
) -> Biotite3AnnotatedSequence {
  let features : Array[Biotite3Feature] = []
  for f in seq.annotation.features {
    features.push(annotated_ops_reverse_map(f, seq.sequence.length()))
  }
  biotite3_annotated_sequence(annotated_ops_reverse_str(seq.sequence), Biotite3Annotation::{
    features,
  })
}

///|
fn annotated_ops_complement_str(s : String) -> String {
  let sb = StringBuilder()
  for i = 0; i < s.length(); i = i + 1 {
    let c = s.unsafe_get(i).to_int()
    if c == 'A'.to_int() {
      sb.write_char('T')
    } else if c == 'T'.to_int() {
      sb.write_char('A')
    } else if c == 'C'.to_int() {
      sb.write_char('G')
    } else if c == 'G'.to_int() {
      sb.write_char('C')
    } else {
      sb.write_char(c.to_uint16().unsafe_to_char())
    }
  }
  sb.to_string()
}

///|
pub fn biotite3_annotated_sequence_complement(
  seq : Biotite3AnnotatedSequence,
) -> Biotite3AnnotatedSequence {
  biotite3_annotated_sequence(
    annotated_ops_complement_str(seq.sequence),
    seq.annotation,
  )
}

///|
pub fn biotite3_annotated_sequence_transcribe(
  seq : Biotite3AnnotatedSequence,
) -> Biotite3AnnotatedSequence {
  let sb = StringBuilder()
  for i = 0; i < seq.sequence.length(); i = i + 1 {
    let c = seq.sequence.unsafe_get(i).to_int()
    if c == 'T'.to_int() {
      sb.write_char('U')
    } else {
      sb.write_char(c.to_uint16().unsafe_to_char())
    }
  }
  biotite3_annotated_sequence(sb.to_string(), seq.annotation)
}

///|
fn annotated_ops_translate_str(s : String) -> String {
  let sb = StringBuilder()
  let mut i = 0
  while i + 3 <= s.length() {
    let codon = s[i:i + 3].to_owned()
    let aa = codon_lookup(codon)
    sb.write_string(aa)
    i = i + 3
  }
  sb.to_string()
}

///|
pub fn biotite3_annotated_sequence_translate(
  seq : Biotite3AnnotatedSequence,
) -> Biotite3AnnotatedSequence {
  let features : Array[Biotite3Feature] = []
  for f in seq.annotation.features {
    features.push(
      biotite3_feature(
        f.key,
        biotite3_location(
          f.loc.first / 3,
          (f.loc.last + 2) / 3,
          f.loc.strand,
          f.loc.defect,
        ),
        f.quals,
      ),
    )
  }
  biotite3_annotated_sequence(annotated_ops_translate_str(seq.sequence), Biotite3Annotation::{
    features,
  })
}
