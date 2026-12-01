// ============================================================================
// sequence_search_ext — `sequence.search` (naive + simple regex) and a
// `Phred` quality codec (Biotite `sequence.typing` subset).
//
// Regex support: literal characters, `.`, `*`, `^`/`$` anchors and character
// classes `[...]` (including `^` negation and `a-z` ranges).
// ============================================================================

///|
pub struct Phred {
  offset : Int32
}

///|
pub fn Phred::new(offset~ : Int32 = 33) -> Phred {
  { offset, }
}

///|
pub fn Phred::encode(self : Phred, quals : Array[Int32]) -> String {
  let sb = StringBuilder()
  for q in quals {
    sb.write_char((q + self.offset).to_uint16().unsafe_to_char())
  }
  sb.to_string()
}

///|
pub fn Phred::decode(self : Phred, text : String) -> Array[Int32] {
  let out : Array[Int32] = Array(capacity=text.length())
  for i = 0; i < text.length(); i = i + 1 {
    out.push(text.unsafe_get(i).to_int() - self.offset)
  }
  out
}

///|
/// All 0-based start positions of `needle` in `haystack` (overlapping allowed).
pub fn seq_search_naive(haystack : String, needle : String) -> Array[Int32] {
  let out : Array[Int32] = []
  if needle.length() == 0 || needle.length() > haystack.length() {
    return out
  }
  let mut i = 0
  while i + needle.length() <= haystack.length() {
    if haystack[i:i + needle.length()] == needle {
      out.push(i)
    }
    i = i + 1
  }
  out
}

///|
fn regex_class_match(atom : String, c : Int32) -> Bool {
  let inner = atom[1:atom.length() - 1].to_owned()
  let negate = inner.has_prefix("^")
  let body = if negate { inner[1:inner.length()].to_owned() } else { inner }
  let mut hit = false
  let mut i = 0
  while i < body.length() {
    if i + 2 < body.length() && body.unsafe_get(i + 1).to_int() == '-'.to_int() {
      let lo = body.unsafe_get(i).to_int()
      let hi = body.unsafe_get(i + 2).to_int()
      if c >= lo && c <= hi {
        hit = true
      }
      i = i + 3
    } else {
      if body.unsafe_get(i).to_int() == c {
        hit = true
      }
      i = i + 1
    }
  }
  if negate {
    !hit
  } else {
    hit
  }
}

///|
fn regex_atom_match(seq : String, pos : Int32, atom : String) -> Bool {
  if atom == "." {
    return true
  }
  if atom.length() >= 2 && atom.has_prefix("[") && atom.has_suffix("]") {
    return regex_class_match(atom, seq.unsafe_get(pos).to_int())
  }
  atom.unsafe_get(0).to_int() == seq.unsafe_get(pos).to_int()
}

///|
fn regex_parse(pattern : String) -> (Array[(String, Bool)], Bool, Bool) {
  let tokens : Array[(String, Bool)] = []
  let anchored_start = pattern.has_prefix("^")
  let mut i = if anchored_start { 1 } else { 0 }
  let anchored_end = pattern.has_suffix("$")
  let end = if anchored_end { pattern.length() - 1 } else { pattern.length() }
  while i < end {
    let atom = if pattern.unsafe_get(i).to_int() == '['.to_int() {
      let mut j = i + 1
      while j < end && pattern.unsafe_get(j).to_int() != ']'.to_int() {
        j = j + 1
      }
      let a = pattern[i:if j < end { j + 1 } else { end }].to_owned()
      i = if j < end { j + 1 } else { end }
      a
    } else {
      let a = pattern[i:i + 1].to_owned()
      i = i + 1
      a
    }
    let star = i < end && pattern.unsafe_get(i).to_int() == '*'.to_int()
    if star {
      i = i + 1
    }
    tokens.push((atom, star))
  }
  (tokens, anchored_start, anchored_end)
}

///|
fn regex_match_at(
  seq : String,
  si : Int32,
  tokens : Array[(String, Bool)],
  ti : Int32,
  anchored_end : Bool,
) -> Bool {
  if ti >= tokens.length() {
    return if anchored_end { si == seq.length() } else { true }
  }
  let (atom, star) = tokens[ti]
  if star {
    let mut k = si
    while true {
      if regex_match_at(seq, k, tokens, ti + 1, anchored_end) {
        return true
      }
      if k < seq.length() && regex_atom_match(seq, k, atom) {
        k = k + 1
      } else {
        break
      }
    }
    false
  } else if si < seq.length() && regex_atom_match(seq, si, atom) {
    regex_match_at(seq, si + 1, tokens, ti + 1, anchored_end)
  } else {
    false
  }
}

///|
/// All 0-based start positions matching the simple regex `pattern`.
pub fn seq_regex_search(seq : String, pattern : String) -> Array[Int32] {
  let (tokens, anchored_start, anchored_end) = regex_parse(pattern)
  let out : Array[Int32] = []
  let mut start = 0
  while start <= seq.length() {
    if anchored_start && start != 0 {
      break
    }
    if regex_match_at(seq, start, tokens, 0, anchored_end) {
      out.push(start)
    }
    start = start + 1
  }
  out
}
