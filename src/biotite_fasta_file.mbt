///|
pub suberror BiotiteSequenceIOError {
  BiotiteSequenceIOError(String)
}

///|
pub struct A3MAlignment {
  query_id : String
  target_id : String
  query : String
  target : String
}

///|
pub fn A3MAlignment::new(
  query_id : String,
  target_id : String,
  query : String,
  target : String,
) -> A3MAlignment {
  { query_id, target_id, query, target, }
}

///|
pub fn A3MAlignment::query_id(self : A3MAlignment) -> String {
  self.query_id
}

///|
pub fn A3MAlignment::target_id(self : A3MAlignment) -> String {
  self.target_id
}

///|
pub fn A3MAlignment::query(self : A3MAlignment) -> String {
  self.query
}

///|
pub fn A3MAlignment::target(self : A3MAlignment) -> String {
  self.target
}

///|
pub fn A3MAlignment::identity(self : A3MAlignment) -> Double {
  let n = if self.query.length() < self.target.length() {
    self.query.length()
  } else {
    self.target.length()
  }
  let mut matches = 0
  let mut columns = 0
  for i = 0; i < n; i = i + 1 {
    let q = self.query.unsafe_get(i).unsafe_to_char()
    let t = self.target.unsafe_get(i).unsafe_to_char()
    if q == '-' && t == '-' {
      continue
    }
    columns = columns + 1
    if q == t {
      matches = matches + 1
    }
  }
  if columns == 0 {
    0.0
  } else {
    matches.to_double() / columns.to_double()
  }
}

///|
fn biotite_a3m_is_lower(c : Char) -> Bool {
  let n = c.to_int()
  n >= 97 && n <= 122
}

///|
fn biotite_a3m_to_upper(c : Char) -> Char {
  let n = c.to_int()
  if n >= 97 && n <= 122 {
    (n - 32).to_uint16().unsafe_to_char()
  } else {
    c
  }
}

///|
fn biotite_a3m_to_lower(c : Char) -> Char {
  let n = c.to_int()
  if n >= 65 && n <= 90 {
    (n + 32).to_uint16().unsafe_to_char()
  } else {
    c
  }
}

///|
fn biotite_a3m_has_lower(text : String) -> Bool {
  for i = 0; i < text.length(); i = i + 1 {
    if biotite_a3m_is_lower(text.unsafe_get(i).unsafe_to_char()) {
      return true
    }
  }
  false
}

///|
fn biotite_a3m_pair(
  query : String,
  target : String,
) -> (String, String) raise BiotiteSequenceIOError {
  let query_out = StringBuilder()
  let target_out = StringBuilder()
  let qn = query.length()
  let mut qi = 0
  for ti = 0; ti < target.length(); ti = ti + 1 {
    let c = target.unsafe_get(ti).unsafe_to_char()
    if biotite_a3m_is_lower(c) {
      query_out.write_char('-')
      target_out.write_char(biotite_a3m_to_upper(c))
    } else if c == '-' || c == '.' {
      if qi >= qn {
        raise BiotiteSequenceIOError(
          "A3M target contains more deletion states than query positions",
        )
      }
      query_out.write_char(query.unsafe_get(qi).unsafe_to_char())
      target_out.write_char('-')
      qi = qi + 1
    } else {
      if qi >= qn {
        raise BiotiteSequenceIOError(
          "A3M target contains more match states than query positions",
        )
      }
      query_out.write_char(query.unsafe_get(qi).unsafe_to_char())
      target_out.write_char(c)
      qi = qi + 1
    }
  }
  while qi < qn {
    query_out.write_char(query.unsafe_get(qi).unsafe_to_char())
    target_out.write_char('-')
    qi = qi + 1
  }
  (query_out.to_string(), target_out.to_string())
}

///|
pub fn FastaFile::from_a3m_text(text : String) -> FastaFile {
  FastaFile::from_text(text)
}

///|
pub fn FastaFile::get_sequence(self : FastaFile, key : String) -> String? {
  match self.get_contig(key) {
    Some(c) => Some(c.seq)
    None => None
  }
}

///|
pub fn FastaFile::get_sequences(self : FastaFile) -> Array[(String, String)] {
  let result : Array[(String, String)] = Array(capacity=self.contigs.length())
  for c in self.contigs {
    result.push((c.name, c.seq))
  }
  result
}

///|
pub fn FastaFile::set_sequence(
  self : FastaFile,
  key : String,
  sequence : String,
) -> Unit {
  for i = 0; i < self.contigs.length(); i = i + 1 {
    if self.contigs[i].name == key {
      self.contigs[i] = FastaContig::{
        name: key,
        description: self.contigs[i].description,
        seq: sequence,
        length: sequence.length(),
      }
      return
    }
  }
  self.contigs.push(FastaContig::{
    name: key,
    description: key,
    seq: sequence,
    length: sequence.length(),
  })
}

///|
pub fn FastaFile::set_sequences(
  self : FastaFile,
  sequences : Array[(String, String)],
) -> Unit {
  self.contigs.clear()
  for entry in sequences {
    let (key, sequence) = entry
    self.contigs.push(FastaContig::{
      name: key,
      description: key,
      seq: sequence,
      length: sequence.length(),
    })
  }
}

///|
pub fn FastaFile::get_alignment(
  self : FastaFile,
) -> Alignment raise BiotiteSequenceIOError {
  let sequences : Array[(String, String)] = Array(
    capacity=self.contigs.length(),
  )
  let mut width = -1
  for c in self.contigs {
    if width < 0 {
      width = c.seq.length()
    } else if c.seq.length() != width {
      raise BiotiteSequenceIOError(
        "FASTA records are not aligned: unequal sequence lengths",
      )
    }
    sequences.push((c.name, c.seq))
  }
  alignment(sequences, "DNA", "FASTA alignment")
}

///|
pub fn FastaFile::set_alignment(self : FastaFile, align : Alignment) -> Unit {
  self.contigs.clear()
  for entry in align.sequences {
    let (key, sequence) = entry
    self.contigs.push(FastaContig::{
      name: key,
      description: key,
      seq: sequence,
      length: sequence.length(),
    })
  }
}

///|
pub fn FastaFile::to_text(self : FastaFile) -> String {
  let sb = StringBuilder()
  for c in self.contigs {
    sb.write_char('>')
    sb.write_string(
      if c.description.length() > 0 {
        c.description
      } else {
        c.name
      },
    )
    sb.write_char('\n')
    sb.write_string(c.seq)
    sb.write_char('\n')
  }
  sb.to_string()
}

///|
pub fn FastaFile::get_a3m_alignments(
  self : FastaFile,
) -> Array[A3MAlignment] raise BiotiteSequenceIOError {
  let result : Array[A3MAlignment] = Array(capacity=0)
  if self.contigs.length() == 0 {
    return result
  }
  let query = self.contigs[0]
  if biotite_a3m_has_lower(query.seq) || query.seq.contains("-") {
    raise BiotiteSequenceIOError(
      "A3M query sequence must not contain insertions or deletions",
    )
  }
  for i = 1; i < self.contigs.length(); i = i + 1 {
    let target = self.contigs[i]
    let (aligned_query, aligned_target) = biotite_a3m_pair(
      query.seq,
      target.seq,
    )
    result.push(
      A3MAlignment::new(query.name, target.name, aligned_query, aligned_target),
    )
  }
  result
}

///|
pub fn FastaFile::set_a3m_alignments(
  self : FastaFile,
  alignments : Array[A3MAlignment],
) -> Unit raise BiotiteSequenceIOError {
  if alignments.length() == 0 {
    self.contigs.clear()
    return
  }
  let first = alignments[0]
  let query_sb = StringBuilder()
  for i = 0; i < first.query.length(); i = i + 1 {
    let c = first.query.unsafe_get(i).unsafe_to_char()
    if c != '-' && c != '.' {
      query_sb.write_char(biotite_a3m_to_upper(c))
    }
  }
  let query = query_sb.to_string()
  self.contigs.clear()
  self.contigs.push(FastaContig::{
    name: first.query_id,
    description: first.query_id,
    seq: query,
    length: query.length(),
  })
  for aln in alignments {
    if aln.query.length() != aln.target.length() {
      raise BiotiteSequenceIOError(
        "A3M alignment query and target must have equal lengths",
      )
    }
    let target_sb = StringBuilder()
    for i = 0; i < aln.query.length(); i = i + 1 {
      let q = aln.query.unsafe_get(i).unsafe_to_char()
      let t = aln.target.unsafe_get(i).unsafe_to_char()
      if q == '-' || q == '.' {
        if t != '-' && t != '.' {
          target_sb.write_char(biotite_a3m_to_lower(t))
        }
      } else if t != '-' && t != '.' {
        target_sb.write_char(biotite_a3m_to_upper(t))
      }
    }
    let target = target_sb.to_string()
    self.contigs.push(FastaContig::{
      name: aln.target_id,
      description: aln.target_id,
      seq: target,
      length: target.length(),
    })
  }
}
