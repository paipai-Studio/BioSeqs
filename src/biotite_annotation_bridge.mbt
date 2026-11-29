///|
/// Annotation bridges for GFF3 and GenBank.
///
/// Biotite's `GenBankFile.get_annotation()` and `GFFFile.get_annotation()`
/// convert format records into `Annotation` / `AnnotatedSequence` objects.
/// These functions provide the same bridge on top of BioSeqs' existing
/// parsers.

///|
/// Public accessor for an annotation's feature list.
pub fn biotite3_annotation_features(
  annot : Biotite3Annotation,
) -> Array[Biotite3Feature] {
  annot.features
}

///|
/// Number of features in an annotation.
pub fn biotite3_annotation_count(annot : Biotite3Annotation) -> Int32 {
  annot.features.length()
}

///|
/// Feature key, e.g. `gene` or `CDS`.
pub fn biotite3_feature_key(feature : Biotite3Feature) -> String {
  feature.key
}

///|
/// Feature qualifiers as (key, value) pairs.
pub fn biotite3_feature_quals(
  feature : Biotite3Feature,
) -> Array[(String, String)] {
  feature.quals
}

///|
/// Feature location.
pub fn biotite3_feature_location(feature : Biotite3Feature) -> Biotite3Location {
  feature.loc
}

///|
/// Location start (0-based inclusive).
pub fn biotite3_location_first(loc : Biotite3Location) -> Int32 {
  loc.first
}

///|
/// Location end (0-based inclusive).
pub fn biotite3_location_last(loc : Biotite3Location) -> Int32 {
  loc.last
}

///|
/// Location strand: 1 forward, -1 reverse, 0 unknown.
pub fn biotite3_location_strand(loc : Biotite3Location) -> Int32 {
  loc.strand
}

///|
/// Convert a GFF3 record into an annotation.
pub fn gff_get_annotation(record : GFFRecord) -> Biotite3Annotation {
  let mut annot = biotite3_annotation()
  for feature in record.features {
    let strand = if feature.strand == "+" {
      1
    } else if feature.strand == "-" {
      -1
    } else {
      0
    }
    let loc = biotite3_location(feature.start - 1, feature.end - 1, strand, 0)
    let quals : Array[(String, String)] = Array(
      capacity=feature.attributes.length() + 3,
    )
    for key, value in feature.attributes {
      quals.push((key, value))
    }
    quals.push(("source", feature.source))
    quals.push(("seqid", feature.seqid))
    match feature.score {
      Some(score) => quals.push(("score", score.to_string()))
      None => ()
    }
    match feature.phase {
      Some(phase) => quals.push(("phase", phase.to_string()))
      None => ()
    }
    annot = biotite3_annotation_add(
      annot,
      biotite3_feature(feature.feature_type, loc, quals),
    )
  }
  annot
}

///|
/// Parse GFF3 text and convert it into an annotation.
pub fn gff_parse_annotation(content : String) -> Biotite3Annotation {
  gff_get_annotation(bio_parse_gff(content))
}

///|
/// Parse GFF3 text and attach its annotation to an embedded sequence.
/// Returns `None` when the GFF has no `##FASTA` sequence block.
pub fn gff_get_annotated_sequence(
  content : String,
  seqid~ : String = "",
) -> Biotite3AnnotatedSequence? {
  let record = bio_parse_gff(content)
  let annotation = gff_get_annotation(record)
  let target = if seqid.length() > 0 {
    Some(seqid)
  } else {
    let mut first : String? = None
    for id, _seq in record.sequences {
      first = Some(id)
      break
    }
    first
  }
  match target {
    Some(id) =>
      match record.sequences.get(id) {
        Some(seq) => Some(biotite3_annotated_sequence(seq, annotation))
        None => None
      }
    None => None
  }
}

///|
/// Parse the first integer in a GenBank location string.
fn genbank_location_int(text : String, start : Int32) -> (Int32, Int32) {
  let mut i = start
  while i < text.length() {
    let c = text.get_char(i).unwrap()
    if c.to_int() >= 48 && c.to_int() <= 57 {
      let mut value = 0
      while i < text.length() {
        let d = text.get_char(i).unwrap()
        if d.to_int() < 48 || d.to_int() > 57 {
          break
        }
        value = value * 10 + (d.to_int() - 48)
        i = i + 1
      }
      return (value, i)
    }
    i = i + 1
  }
  (0, text.length())
}

///|
/// Convert a GenBank location string into a location object.
///
/// Compound locations (`join`, `order`) are represented by their bounding
/// interval; the raw location text is retained as a qualifier by the caller.
pub fn genbank_parse_location(text : String) -> Biotite3Location {
  let strand = if text.contains("complement") { -1 } else { 1 }
  let (first1, pos) = genbank_location_int(text, 0)
  let mut last1 = first1
  if first1 > 0 &&
    pos + 1 < text.length() &&
    text.get_char(pos) == Some('.') &&
    text.get_char(pos + 1) == Some('.') {
    let (parsed_last, _p) = genbank_location_int(text, pos + 2)
    if parsed_last > 0 {
      last1 = parsed_last
    }
  }
  if first1 <= 0 {
    return biotite3_location(0, 0, strand, 0)
  }
  let defect = if text.contains("<") || text.contains(">") { 1 } else { 0 }
  biotite3_location(first1 - 1, last1 - 1, strand, defect)
}

///|
/// Internal parsed feature before conversion to Annotation.
priv struct GenbankFeatureDraft {
  key : String
  location : String
  quals : Array[(String, String)]
}

///|
/// Parse the FEATURES section of GenBank text.
fn genbank_feature_drafts(content : String) -> Array[GenbankFeatureDraft] {
  let result : Array[GenbankFeatureDraft] = Array(capacity=0)
  let lines = content.split("\n").to_array()
  let mut in_features = false
  let mut current_key = ""
  let mut current_loc = ""
  let mut current_quals : Array[(String, String)] = Array(capacity=0)
  let mut current_qual_key = ""
  let mut current_qual_value = ""
  let mut has_qual = false

  for raw_line in lines {
    let line = raw_line.trim_end()
    if !in_features {
      if line.length() >= 8 && line[0:8] == "FEATURES" {
        in_features = true
      }
      continue
    }
    if line.length() >= 6 && line[0:6] == "ORIGIN" {
      break
    }
    if line.length() >= 2 && line[0:2] == "//" {
      break
    }
    let key = if line.length() >= 21 {
      line[5:21].trim().to_owned()
    } else if line.length() > 5 {
      line[5:].trim().to_owned()
    } else {
      ""
    }
    if key.length() > 0 {
      if current_key.length() > 0 {
        if has_qual {
          current_quals.push((current_qual_key, current_qual_value))
        }
        result.push(GenbankFeatureDraft::{
          key: current_key,
          location: current_loc,
          quals: current_quals,
        })
      }
      current_key = key
      current_loc = if line.length() > 21 {
        line[21:].trim().to_owned()
      } else {
        ""
      }
      current_quals = Array(capacity=0)
      current_qual_key = ""
      current_qual_value = ""
      has_qual = false
      continue
    }
    if current_key.length() == 0 {
      continue
    }
    let rest = if line.length() > 21 { line[21:].trim().to_owned() } else { "" }
    if rest.length() == 0 {
      continue
    }
    if rest.has_prefix("/") {
      if has_qual {
        current_quals.push((current_qual_key, current_qual_value))
      }
      let body = rest[1:].to_owned()
      match body.find("=") {
        Some(pos) => {
          current_qual_key = body[0:pos].trim().to_owned()
          let mut value = body[pos + 1:].trim().to_owned()
          if value.length() >= 2 &&
            value.has_prefix("\"") &&
            value.has_suffix("\"") {
            value = value[1:value.length() - 1].to_owned()
          }
          current_qual_value = value
        }
        None => {
          current_qual_key = body.trim().to_owned()
          current_qual_value = ""
        }
      }
      has_qual = true
    } else if has_qual {
      current_qual_value = current_qual_value + " " + rest
    } else {
      current_loc = current_loc + rest
    }
  }
  if current_key.length() > 0 {
    if has_qual {
      current_quals.push((current_qual_key, current_qual_value))
    }
    result.push(GenbankFeatureDraft::{
      key: current_key,
      location: current_loc,
      quals: current_quals,
    })
  }
  result
}

///|
/// Parse the FEATURES section of GenBank text into an annotation.
pub fn genbank_get_annotation(content : String) -> Biotite3Annotation {
  let mut annot = biotite3_annotation()
  for draft in genbank_feature_drafts(content) {
    let loc = genbank_parse_location(draft.location)
    let quals : Array[(String, String)] = Array(
      capacity=draft.quals.length() + 1,
    )
    for qual in draft.quals {
      quals.push(qual)
    }
    quals.push(("location", draft.location))
    annot = biotite3_annotation_add(
      annot,
      biotite3_feature(draft.key, loc, quals),
    )
  }
  annot
}

///|
/// Parse GenBank text and attach its FEATURES annotation to the first record.
pub fn genbank_get_annotated_sequence(
  content : String,
) -> Biotite3AnnotatedSequence? {
  let records = parse_genbank(content)
  if records.length() == 0 {
    return None
  }
  let record = records[0]
  Some(
    biotite3_annotated_sequence(
      record.seq.to_string(),
      genbank_get_annotation(content),
    ),
  )
}
