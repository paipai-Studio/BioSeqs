///|
fn biotite_newick_skip(text : String, index : Int32) -> Int32 {
  let mut i = index
  while i < text.length() {
    let c = text.unsafe_get(i).unsafe_to_char()
    if c == ' ' || c == '\n' || c == '\r' || c == '\t' {
      i = i + 1
    } else {
      break
    }
  }
  i
}

///|
fn biotite_newick_token(text : String, index : Int32) -> (String, Int32) {
  let mut i = index
  let start = i
  while i < text.length() {
    let c = text.unsafe_get(i).unsafe_to_char()
    if c == ':' || c == ',' || c == ')' || c == ';' || c == '(' {
      break
    }
    i = i + 1
  }
  (text[start:i].trim().to_owned(), i)
}

///|
fn biotite_newick_length(text : String, index : Int32) -> (Double?, Int32) {
  let i = biotite_newick_skip(text, index)
  if i >= text.length() || text.unsafe_get(i).unsafe_to_char() != ':' {
    return (None, index)
  }
  let start = i + 1
  let mut end = start
  while end < text.length() {
    let c = text.unsafe_get(end).unsafe_to_char()
    if c == ',' || c == ')' || c == ';' {
      break
    }
    end = end + 1
  }
  (parse_double(text[start:end].trim().to_owned()), end)
}

///|
fn biotite_newick_clade(text : String, index : Int32) -> (Clade, Int32) {
  let mut i = biotite_newick_skip(text, index)
  if i < text.length() && text.unsafe_get(i).unsafe_to_char() == '(' {
    i = i + 1
    let children : Array[Clade] = []
    while i < text.length() {
      let (child, next) = biotite_newick_clade(text, i)
      children.push(child)
      i = biotite_newick_skip(text, next)
      if i < text.length() && text.unsafe_get(i).unsafe_to_char() == ',' {
        i = i + 1
      } else {
        break
      }
    }
    i = biotite_newick_skip(text, i)
    if i < text.length() && text.unsafe_get(i).unsafe_to_char() == ')' {
      i = i + 1
    }
    let (name, name_end) = biotite_newick_token(
      text,
      biotite_newick_skip(text, i),
    )
    let (branch_length, length_end) = biotite_newick_length(text, name_end)
    (
      Clade::new(
        branch_length~,
        name=if name.length() > 0 { Some(name) } else { None },
        clades=children,
      ),
      length_end,
    )
  } else {
    let (name, name_end) = biotite_newick_token(text, i)
    let (branch_length, length_end) = biotite_newick_length(text, name_end)
    (
      Clade::new(
        branch_length~,
        name=if name.length() > 0 { Some(name) } else { None },
      ),
      length_end,
    )
  }
}

///|
pub fn from_newick(newick : String) -> Tree? {
  let text = newick.trim().to_owned()
  if text.length() == 0 {
    return None
  }
  let (root, _) = biotite_newick_clade(text, 0)
  Some(Tree::new(root))
}

///|
pub fn Tree::to_newick(self : Tree, lengths~ : Bool = true) -> String {
  self.root.to_newick(lengths~) + ";"
}

///|
pub fn Tree::get_leaf_distances(self : Tree) -> Array[(String, String, Double)] {
  let leaves = self.get_terminals()
  let result : Array[(String, String, Double)] = []
  for i = 0; i < leaves.length(); i = i + 1 {
    let first = leaves[i].name.unwrap_or("")
    for j = i + 1; j < leaves.length(); j = j + 1 {
      let second = leaves[j].name.unwrap_or("")
      match self.distance(first, second) {
        Some(value) => result.push((first, second, value))
        None => ()
      }
    }
  }
  result
}

///|
fn biotite_binary_clade(clade : Clade) -> Clade {
  let children : Array[Clade] = Array(capacity=clade.clades.length())
  for child in clade.clades {
    children.push(biotite_binary_clade(child))
  }
  if children.length() <= 2 {
    Clade::new(
      branch_length=clade.branch_length,
      name=clade.name,
      confidence=clade.confidence,
      clades=children,
    )
  } else {
    let mut grouped = children[0]
    for i = 1; i + 1 < children.length(); i = i + 1 {
      grouped = Clade::new(branch_length=Some(0.0), clades=[
        grouped,
        children[i],
      ])
    }
    Clade::new(
      branch_length=clade.branch_length,
      name=clade.name,
      confidence=clade.confidence,
      clades=[grouped, children[children.length() - 1]],
    )
  }
}

///|
pub fn Tree::as_binary(self : Tree) -> Tree {
  Tree::new(
    biotite_binary_clade(self.root),
    rooted=self.rooted,
    name=self.name,
    weight=self.weight,
  )
}
