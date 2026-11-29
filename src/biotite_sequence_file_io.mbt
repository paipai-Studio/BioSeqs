///|
pub struct FastqFile {
  records : Array[SeqRecord]
}

///|
pub fn FastqFile::from_text(content : String) -> FastqFile raise SeqIOError {
  { records: parse_fastq(content), }
}

///|
pub fn FastqFile::from_records(records : Array[SeqRecord]) -> FastqFile {
  { records, }
}

///|
pub fn FastqFile::len(self : FastqFile) -> Int32 {
  self.records.length()
}

///|
pub fn FastqFile::keys(self : FastqFile) -> Array[String] {
  let result : Array[String] = Array(capacity=self.records.length())
  for record in self.records {
    result.push(record.id)
  }
  result
}

///|
pub fn FastqFile::get_record(self : FastqFile, key : String) -> SeqRecord? {
  for record in self.records {
    if record.id == key {
      return Some(record)
    }
  }
  None
}

///|
pub fn FastqFile::get_sequence(self : FastqFile, key : String) -> String? {
  match self.get_record(key) {
    Some(record) => Some(record.seq.to_string())
    None => None
  }
}

///|
pub fn FastqFile::get_quality(self : FastqFile, key : String) -> Array[Int32]? {
  match self.get_record(key) {
    Some(record) => record.phred_quality()
    None => None
  }
}

///|
pub fn FastqFile::get_sequences(self : FastqFile) -> Array[(String, String)] {
  let result : Array[(String, String)] = Array(capacity=self.records.length())
  for record in self.records {
    result.push((record.id, record.seq.to_string()))
  }
  result
}

///|
pub fn FastqFile::set_sequence(
  self : FastqFile,
  key : String,
  sequence : String,
  quality~ : Array[Int32]? = None,
) -> Unit raise SeqIOError {
  let quals = match quality {
    Some(values) => values
    None => {
      let zeros : Array[Int32] = Array(capacity=sequence.length())
      for _i = 0; _i < sequence.length(); _i = _i + 1 {
        zeros.push(0)
      }
      zeros
    }
  }
  if quals.length() != sequence.length() {
    raise SeqIOError("FASTQ sequence and quality lengths differ")
  }
  for i = 0; i < self.records.length(); i = i + 1 {
    if self.records[i].id == key {
      self.records[i] = SeqRecord::{
        seq: Seq::new(sequence),
        id: key,
        name: self.records[i].name,
        description: self.records[i].description,
        letter_annotations: Map([("phred_quality", quals)], capacity=1),
        annotations: self.records[i].annotations,
        features: self.records[i].features,
      }
      return
    }
  }
  self.records.push(SeqRecord::{
    seq: Seq::new(sequence),
    id: key,
    name: key,
    description: key,
    letter_annotations: Map([("phred_quality", quals)], capacity=1),
    annotations: Map([], capacity=0),
    features: [],
  })
}

///|
pub fn FastqFile::set_sequences(
  self : FastqFile,
  sequences : Array[(String, String)],
  qualities~ : Array[Array[Int32]]? = None,
) -> Unit raise SeqIOError {
  let records : Array[SeqRecord] = Array(capacity=sequences.length())
  for i = 0; i < sequences.length(); i = i + 1 {
    let (key, sequence) = sequences[i]
    let quals = match qualities {
      Some(values) =>
        if i < values.length() {
          values[i]
        } else {
          raise SeqIOError(
            "FASTQ qualities and sequences have different lengths",
          )
        }
      None => {
        let zeros : Array[Int32] = Array(capacity=sequence.length())
        for _j = 0; _j < sequence.length(); _j = _j + 1 {
          zeros.push(0)
        }
        zeros
      }
    }
    if quals.length() != sequence.length() {
      raise SeqIOError("FASTQ sequence and quality lengths differ")
    }
    records.push(SeqRecord::{
      seq: Seq::new(sequence),
      id: key,
      name: key,
      description: key,
      letter_annotations: Map([("phred_quality", quals)], capacity=1),
      annotations: Map([], capacity=0),
      features: [],
    })
  }
  self.records.clear()
  for record in records {
    self.records.push(record)
  }
}

///|
pub fn FastqFile::to_text(self : FastqFile) -> String raise SeqIOError {
  write_fastq(self.records)
}

///|
pub struct GenBankLocus {
  name : String
  length : Int32
  molecule_type : String
  topology : String
  division : String
  date : String
}

///|
pub fn GenBankLocus::new(
  name : String,
  length : Int32,
  molecule_type : String,
  topology : String,
  division : String,
  date : String,
) -> GenBankLocus {
  { name, length, molecule_type, topology, division, date, }
}

///|
pub fn GenBankLocus::name(self : GenBankLocus) -> String {
  self.name
}

///|
pub fn GenBankLocus::length(self : GenBankLocus) -> Int32 {
  self.length
}

///|
pub fn GenBankLocus::molecule_type(self : GenBankLocus) -> String {
  self.molecule_type
}

///|
pub fn GenBankLocus::topology(self : GenBankLocus) -> String {
  self.topology
}

///|
pub fn GenBankLocus::division(self : GenBankLocus) -> String {
  self.division
}

///|
pub fn GenBankLocus::date(self : GenBankLocus) -> String {
  self.date
}

///|
fn biotite_genbank_tokens(line : StringView) -> Array[String] {
  let result : Array[String] = Array(capacity=0)
  for part in line.split(" ") {
    let token = part.trim()
    if token.length() > 0 {
      result.push(token.to_owned())
    }
  }
  result
}

///|
fn biotite_genbank_locus_parse(text : String) -> GenBankLocus? {
  for line in text.split("\n").to_array() {
    if line.has_prefix("LOCUS") {
      let tokens = biotite_genbank_tokens(line)
      if tokens.length() >= 2 {
        let name = tokens[1]
        let length = if tokens.length() >= 3 { parse_int(tokens[2]) } else { 0 }
        return Some(
          GenBankLocus::new(
            name,
            length,
            if tokens.length() >= 5 {
              tokens[4]
            } else {
              ""
            },
            if tokens.length() >= 6 {
              tokens[5]
            } else {
              ""
            },
            if tokens.length() >= 7 {
              tokens[6]
            } else {
              ""
            },
            if tokens.length() >= 8 {
              tokens[7]
            } else {
              ""
            },
          ),
        )
      }
    }
  }
  None
}

///|
fn biotite_genbank_field(text : String, key : String) -> String? {
  let lines = text.split("\n").to_array()
  for i = 0; i < lines.length(); i = i + 1 {
    let line = lines[i]
    if line.has_prefix(key) {
      let mut value = line[key.length():].trim().to_owned()
      let mut j = i + 1
      while j < lines.length() {
        let next = lines[j]
        if next.length() == 0 || next.unsafe_get(0) != ' '.to_int().to_uint16() {
          break
        }
        value = value + " " + next.trim().to_owned()
        j = j + 1
      }
      return Some(value.trim().to_owned())
    }
  }
  None
}

///|
fn biotite_genbank_gi(text : String) -> String? {
  match biotite_genbank_field(text, "VERSION") {
    Some(version) =>
      match version.find("GI:") {
        Some(pos) => {
          let tail = version[pos + 3:]
          let mut end = 0
          while end < tail.length() {
            let c = tail.unsafe_get(end).unsafe_to_char()
            if c.to_int() < 48 || c.to_int() > 57 {
              break
            }
            end = end + 1
          }
          if end > 0 {
            Some(tail[0:end].to_owned())
          } else {
            None
          }
        }
        None => None
      }
    None => None
  }
}

///|
pub struct GenBankFile {
  mut text : String
  records : Array[SeqRecord]
}

///|
pub type MultiFile = GenBankFile

///|
pub fn GenBankFile::from_text(content : String) -> GenBankFile {
  { text: content, records: parse_genbank(content), }
}

///|
pub fn GenBankFile::len(self : GenBankFile) -> Int32 {
  self.records.length()
}

///|
pub fn GenBankFile::records(self : GenBankFile) -> Array[SeqRecord] {
  self.records
}

///|
pub struct GenBankRecord {
  id : String
  name : String
  description : String
  sequence : String
}

///|
pub fn GenBankRecord::id(self : GenBankRecord) -> String {
  self.id
}

///|
pub fn GenBankRecord::name(self : GenBankRecord) -> String {
  self.name
}

///|
pub fn GenBankRecord::description(self : GenBankRecord) -> String {
  self.description
}

///|
pub fn GenBankRecord::sequence(self : GenBankRecord) -> String {
  self.sequence
}

///|
pub fn GenBankFile::get_record(
  self : GenBankFile,
  header~ : String = "",
) -> GenBankRecord? {
  let index = biotite_genbank_index(self, header)
  if index < 0 || index >= self.records.length() {
    return None
  }
  let record = self.records[index]
  Some({
    id: record.id,
    name: record.name,
    description: record.description,
    sequence: record.seq.to_string(),
  })
}

///|
fn biotite_genbank_index(file : GenBankFile, header : String) -> Int32 {
  if header.length() == 0 {
    return 0
  }
  for i = 0; i < file.records.length(); i = i + 1 {
    let record = file.records[i]
    if record.id == header ||
      record.name == header ||
      record.description == header {
      return i
    }
  }
  -1
}

///|
pub fn GenBankFile::get_sequence(
  self : GenBankFile,
  header~ : String = "",
) -> String? {
  let index = biotite_genbank_index(self, header)
  if index < 0 || index >= self.records.length() {
    return None
  }
  Some(self.records[index].seq.to_string())
}

///|
pub fn GenBankFile::get_locus(
  self : GenBankFile,
  header~ : String = "",
) -> GenBankLocus? {
  let index = biotite_genbank_index(self, header)
  if index < 0 {
    return None
  }
  biotite_genbank_locus_parse(self.text)
}

///|
pub fn GenBankFile::get_accession(self : GenBankFile) -> String? {
  biotite_genbank_field(self.text, "ACCESSION")
}

///|
pub fn GenBankFile::get_version(self : GenBankFile) -> String? {
  match biotite_genbank_field(self.text, "VERSION") {
    Some(version) =>
      match version.find(" ") {
        Some(pos) => Some(version[0:pos].to_owned())
        None => Some(version)
      }
    None => None
  }
}

///|
pub fn GenBankFile::get_definition(self : GenBankFile) -> String? {
  biotite_genbank_field(self.text, "DEFINITION")
}

///|
pub fn GenBankFile::get_source(self : GenBankFile) -> String? {
  biotite_genbank_field(self.text, "SOURCE")
}

///|
pub fn GenBankFile::get_db_link(self : GenBankFile) -> String? {
  biotite_genbank_field(self.text, "DBLINK")
}

///|
pub fn GenBankFile::get_gi(self : GenBankFile) -> String? {
  biotite_genbank_gi(self.text)
}

///|
pub fn GenBankFile::get_annotation(self : GenBankFile) -> Biotite3Annotation {
  genbank_get_annotation(self.text)
}

///|
pub fn GenBankFile::get_annotated_sequence(
  self : GenBankFile,
) -> Biotite3AnnotatedSequence? {
  genbank_get_annotated_sequence(self.text)
}

///|
fn biotite_genbank_origin_block(sequence : String) -> String {
  let sb = StringBuilder()
  sb.write_string("ORIGIN\n")
  let mut start = 0
  while start < sequence.length() {
    sb.write_string(pad_left((start + 1).to_string(), 9, ' '))
    let line_end = if start + 60 < sequence.length() {
      start + 60
    } else {
      sequence.length()
    }
    let mut pos = start
    while pos < line_end {
      sb.write_char(' ')
      let group_end = if pos + 10 < line_end { pos + 10 } else { line_end }
      for i = pos; i < group_end; i = i + 1 {
        sb.write_char(
          biotite_a3m_to_lower(sequence.unsafe_get(i).unsafe_to_char()),
        )
      }
      pos = group_end
    }
    sb.write_char('\n')
    start = line_end
  }
  sb.to_string()
}

///|
fn biotite_genbank_replace_origin(text : String, sequence : String) -> String {
  let lines = text.split("\n").to_array()
  let mut origin = -1
  let mut terminator = lines.length()
  for i = 0; i < lines.length(); i = i + 1 {
    if lines[i].has_prefix("ORIGIN") {
      origin = i
    } else if origin >= 0 && lines[i].has_prefix("//") {
      terminator = i
      break
    }
  }
  let sb = StringBuilder()
  if origin < 0 {
    sb.write_string(text)
    if !text.has_suffix("\n") {
      sb.write_char('\n')
    }
    sb.write_string(biotite_genbank_origin_block(sequence))
    sb.write_string("//\n")
    return sb.to_string()
  }
  for i = 0; i < origin; i = i + 1 {
    sb.write_string(lines[i].to_owned())
    sb.write_char('\n')
  }
  sb.write_string(biotite_genbank_origin_block(sequence))
  for i = terminator; i < lines.length(); i = i + 1 {
    if lines[i].length() > 0 {
      sb.write_string(lines[i].to_owned())
      sb.write_char('\n')
    }
  }
  sb.to_string()
}

///|
fn biotite_genbank_location(feature : Biotite3Feature) -> String {
  let start = if feature.loc.first < 0 { 0 } else { feature.loc.first + 1 }
  let stop = if feature.loc.last < feature.loc.first {
    start
  } else {
    feature.loc.last + 1
  }
  let location = if start == stop {
    start.to_string()
  } else {
    start.to_string() + ".." + stop.to_string()
  }
  if feature.loc.strand < 0 {
    "complement(" + location + ")"
  } else {
    location
  }
}

///|
fn biotite_genbank_features_text(annotation : Biotite3Annotation) -> String {
  let sb = StringBuilder()
  sb.write_string("FEATURES             Location/Qualifiers\n")
  for feature in annotation.features {
    sb.write_string("     ")
    sb.write_string(pad_right(feature.key, 16, ' '))
    sb.write_string(biotite_genbank_location(feature))
    sb.write_char('\n')
    for qualifier in feature.quals {
      let (key, value) = qualifier
      if key != "seqid" && key != "location" {
        sb.write_string("                     /")
        sb.write_string(key)
        if value.length() > 0 {
          sb.write_string("=\"")
          sb.write_string(value)
          sb.write_string("\"")
        }
        sb.write_char('\n')
      }
    }
  }
  sb.to_string()
}

///|
fn biotite_genbank_replace_features(
  text : String,
  annotation : Biotite3Annotation,
) -> String {
  let lines = text.split("\n").to_array()
  let mut features = -1
  let mut origin = lines.length()
  for i = 0; i < lines.length(); i = i + 1 {
    if lines[i].has_prefix("FEATURES") {
      features = i
    } else if features >= 0 && lines[i].has_prefix("ORIGIN") {
      origin = i
      break
    }
  }
  let sb = StringBuilder()
  if features < 0 {
    let mut inserted = false
    for i = 0; i < lines.length(); i = i + 1 {
      if !inserted && lines[i].has_prefix("ORIGIN") {
        sb.write_string(biotite_genbank_features_text(annotation))
        inserted = true
      }
      sb.write_string(lines[i].to_owned())
      sb.write_char('\n')
    }
    return sb.to_string()
  }
  for i = 0; i < features; i = i + 1 {
    sb.write_string(lines[i].to_owned())
    sb.write_char('\n')
  }
  sb.write_string(biotite_genbank_features_text(annotation))
  for i = origin; i < lines.length(); i = i + 1 {
    if lines[i].length() > 0 {
      sb.write_string(lines[i].to_owned())
      sb.write_char('\n')
    }
  }
  sb.to_string()
}

///|
pub fn GenBankFile::set_annotation(
  self : GenBankFile,
  annotation : Biotite3Annotation,
) -> Unit {
  self.text = biotite_genbank_replace_features(self.text, annotation)
}

///|
pub fn GenBankFile::set_sequence(
  self : GenBankFile,
  sequence : String,
  header~ : String = "",
) -> Unit {
  let index = biotite_genbank_index(self, header)
  if index < 0 || index >= self.records.length() {
    return
  }
  let record = self.records[index]
  self.records[index] = SeqRecord::{
    seq: Seq::new(sequence),
    id: record.id,
    name: record.name,
    description: record.description,
    letter_annotations: record.letter_annotations,
    annotations: record.annotations,
    features: record.features,
  }
  self.text = biotite_genbank_replace_origin(self.text, sequence)
}

///|
pub fn GenBankFile::to_text(self : GenBankFile) -> String {
  self.text
}

///|
pub struct GFFFile {
  mut record : GFFRecord
}

///|
pub fn GFFFile::from_text(content : String) -> GFFFile {
  { record: bio_parse_gff(content), }
}

///|
pub fn GFFFile::record(self : GFFFile) -> GFFRecord {
  self.record
}

///|
pub fn GFFFile::get_annotation(self : GFFFile) -> Biotite3Annotation {
  gff_get_annotation(self.record)
}

///|
pub fn GFFFile::get_annotated_sequence(
  self : GFFFile,
  seqid~ : String = "",
) -> Biotite3AnnotatedSequence? {
  gff_get_annotated_sequence(self.to_text(), seqid~)
}

///|
pub fn GFFFile::get_sequence(self : GFFFile, seqid : String) -> String? {
  self.record.get_sequence(seqid)
}

///|
pub fn GFFFile::set_annotation(
  self : GFFFile,
  annotation : Biotite3Annotation,
) -> Unit {
  let mut record = GFFRecord::new().set_version(self.record.version)
  for feature in annotation.features {
    let mut seqid = "seq1"
    let mut source = "biotite"
    let mut score : Double? = None
    let mut phase : Int32? = None
    let attrs : Array[(String, String)] = Array(capacity=feature.quals.length())
    for qual in feature.quals {
      let (key, value) = qual
      if key == "seqid" {
        seqid = value
      } else if key == "source" {
        source = value
      } else if key == "score" {
        score = Some(@string.parse_double(value) catch { _ => 0.0 })
      } else if key == "phase" {
        phase = Some(parse_int(value))
      } else if key != "location" {
        attrs.push((key, value))
      }
    }
    let start = if feature.loc.first < 0 { 1 } else { feature.loc.first + 1 }
    let end = if feature.loc.last < feature.loc.first {
      start
    } else {
      feature.loc.last + 1
    }
    let strand = if feature.loc.strand < 0 {
      "-"
    } else if feature.loc.strand > 0 {
      "+"
    } else {
      "."
    }
    let mut gff_feature = GFFFeature::new(
      seqid,
      source,
      feature.key,
      start,
      end,
      strand,
    )
    match score {
      Some(value) => gff_feature = gff_feature.set_score(value)
      None => ()
    }
    match phase {
      Some(value) => gff_feature = gff_feature.set_phase(value)
      None => ()
    }
    for attr in attrs {
      let (key, value) = attr
      gff_feature = gff_feature.add_attribute(key, value)
    }
    record = record.add_feature(gff_feature)
  }
  self.record = record
}

///|
pub fn GFFFile::to_text(self : GFFFile) -> String {
  let sb = StringBuilder()
  sb.write_string(self.record.to_gff())
  if self.record.sequences.length() > 0 {
    sb.write_string("##FASTA\n")
    for seqid, sequence in self.record.sequences {
      sb.write_char('>')
      sb.write_string(seqid)
      sb.write_char('\n')
      sb.write_string(sequence)
      sb.write_char('\n')
    }
  }
  sb.to_string()
}

///|
pub struct ClustalFile {
  mut alignment : AlignClustalAlignment
}

///|
pub fn ClustalFile::from_text(
  content : String,
) -> ClustalFile raise AlignClustalError {
  { alignment: align_clustal_parse(content), }
}

///|
pub fn ClustalFile::get_clustal_alignment(
  self : ClustalFile,
) -> AlignClustalAlignment {
  self.alignment
}

///|
pub fn ClustalFile::get_alignment(self : ClustalFile) -> Alignment {
  let sequences : Array[(String, String)] = Array(
    capacity=self.alignment.sequences.length(),
  )
  for row in self.alignment.sequences {
    sequences.push((row.id, row.aligned_sequence))
  }
  alignment(sequences, "DNA", "Clustal alignment")
}

///|
pub fn ClustalFile::set_alignment(
  self : ClustalFile,
  align : Alignment,
) -> Unit raise AlignClustalError {
  let ids : Array[String] = Array(capacity=align.sequences.length())
  let aligned : Array[String] = Array(capacity=align.sequences.length())
  for entry in align.sequences {
    let (id, sequence) = entry
    ids.push(id)
    aligned.push(sequence)
  }
  self.alignment = align_clustal_from_aligned(ids, aligned)
}

///|
pub fn ClustalFile::num_sequences(self : ClustalFile) -> Int32 {
  self.alignment.num_sequences()
}

///|
pub fn ClustalFile::to_text(
  self : ClustalFile,
) -> String raise AlignClustalError {
  align_clustal_write(self.alignment)
}

///|
pub fn GenBankFile::get_raw_sequence(self : GenBankFile) -> String {
  let lines = self.text.split("\n").to_array()
  let sb = StringBuilder()
  let mut in_origin = false
  for line in lines {
    if line.has_prefix("ORIGIN") {
      in_origin = true
    } else if in_origin && line.has_prefix("//") {
      break
    } else if in_origin {
      for i = 0; i < line.length(); i = i + 1 {
        let c = line.unsafe_get(i).unsafe_to_char()
        if (c.to_int() >= 65 && c.to_int() <= 90) ||
          (c.to_int() >= 97 && c.to_int() <= 122) {
          sb.write_char(c)
        }
      }
    }
  }
  sb.to_string()
}

///|
pub fn GenBankFile::set_locus(self : GenBankFile, locus : GenBankLocus) -> Unit {
  let lines = self.text.split("\n").to_array()
  let sb = StringBuilder()
  let mut replaced = false
  for line in lines {
    if !replaced && line.has_prefix("LOCUS") {
      sb.write_string("LOCUS       ")
      sb.write_string(pad_right(locus.name, 16, ' '))
      sb.write_string(pad_left(locus.length.to_string(), 11, ' '))
      sb.write_string(" bp ")
      sb.write_string(locus.molecule_type)
      sb.write_char(' ')
      sb.write_string(locus.topology)
      sb.write_char(' ')
      sb.write_string(locus.division)
      sb.write_char(' ')
      sb.write_string(locus.date)
      sb.write_char('\n')
      replaced = true
    } else {
      sb.write_string(line.to_owned())
      sb.write_char('\n')
    }
  }
  self.text = sb.to_string()
}

///|
pub fn GenBankFile::set_annotated_sequence(
  self : GenBankFile,
  annotated : Biotite3AnnotatedSequence,
) -> Unit {
  self.set_sequence(annotated.sequence)
  self.set_annotation(annotated.annotation)
}
