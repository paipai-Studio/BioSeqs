///|
/// Biotite-style sequence graph (SGraph).
/// Nodes are symbols from an alphabet; edges encode allowed transitions or
/// neighbourhood relations between symbols.
pub struct BiotiteSGraph {
  nodes : Array[String]
  adjacency : Map[String, Array[String]]
  weights : Map[String, Double]
}

///|
pub fn BiotiteSGraph::new(alphabet : Array[String]) -> BiotiteSGraph {
  let nodes : Array[String] = []
  for symbol in alphabet {
    if !nodes.contains(symbol) {
      nodes.push(symbol)
    }
  }
  { nodes, adjacency: Map([]), weights: Map([]), }
}

///|
fn BiotiteSGraph::ensure_node(self : BiotiteSGraph, node : String) -> Unit {
  if !self.nodes.contains(node) {
    self.nodes.push(node)
  }
  match self.adjacency.get(node) {
    Some(_) => ()
    None => self.adjacency[node] = []
  }
}

///|
pub fn BiotiteSGraph::add_edge(
  self : BiotiteSGraph,
  from : String,
  to : String,
) -> Unit {
  self.ensure_node(from)
  self.ensure_node(to)
  let targets = self.adjacency[from]
  if !targets.contains(to) {
    targets.push(to)
  }
}

///|
pub fn BiotiteSGraph::add_edge_undirected(
  self : BiotiteSGraph,
  first : String,
  second : String,
) -> Unit {
  self.add_edge(first, second)
  self.add_edge(second, first)
}

///|
pub fn BiotiteSGraph::has_node(self : BiotiteSGraph, node : String) -> Bool {
  self.nodes.contains(node)
}

///|
pub fn BiotiteSGraph::node_count(self : BiotiteSGraph) -> Int32 {
  self.nodes.length()
}

///|
pub fn BiotiteSGraph::neighbors(
  self : BiotiteSGraph,
  node : String,
) -> Array[String] {
  match self.adjacency.get(node) {
    Some(targets) => targets.copy()
    None => []
  }
}

///|
pub fn BiotiteSGraph::edge_count(self : BiotiteSGraph) -> Int32 {
  let mut total = 0
  for node in self.nodes {
    total = total + self.neighbors(node).length()
  }
  total
}

///|
pub fn BiotiteSGraph::from_sequence(
  sequence : String,
  directed~ : Bool = true,
) -> BiotiteSGraph {
  let graph = BiotiteSGraph::new([])
  for i = 0; i + 1 < sequence.length(); i = i + 1 {
    let first = sequence[i:i + 1].to_owned()
    let second = sequence[i + 1:i + 2].to_owned()
    if directed {
      graph.add_edge(first, second)
    } else {
      graph.add_edge_undirected(first, second)
    }
  }
  graph
}

///|
pub fn BiotiteSGraph::shortest_path(
  self : BiotiteSGraph,
  start : String,
  end : String,
) -> Array[String] {
  if start == end {
    return [start]
  }
  if !self.has_node(start) || !self.has_node(end) {
    return []
  }
  let previous : Map[String, String] = Map([])
  let visited : Map[String, Bool] = Map([])
  let queue : Array[String] = [start]
  visited[start] = true
  let mut head = 0
  let mut found = false
  while head < queue.length() {
    let node = queue[head]
    head = head + 1
    if node == end {
      found = true
      break
    }
    for next in self.neighbors(node) {
      if !visited.contains(next) {
        visited[next] = true
        previous[next] = node
        queue.push(next)
      }
    }
  }
  if !found {
    return []
  }
  let path : Array[String] = []
  let mut cursor = end
  while cursor != start {
    path.push(cursor)
    match previous.get(cursor) {
      Some(value) => cursor = value
      None => return []
    }
  }
  path.push(start)
  let reversed : Array[String] = Array(capacity=path.length())
  for i = path.length() - 1; i >= 0; i = i - 1 {
    reversed.push(path[i])
  }
  reversed
}

///|
pub fn BiotiteSGraph::topological_sort(self : BiotiteSGraph) -> Array[String]? {
  let indegree : Map[String, Int32] = Map([])
  for node in self.nodes {
    indegree[node] = 0
  }
  for node in self.nodes {
    for next in self.neighbors(node) {
      indegree[next] = indegree.get(next).unwrap_or(0) + 1
    }
  }
  let queue : Array[String] = []
  for node in self.nodes {
    if indegree.get(node).unwrap_or(0) == 0 {
      queue.push(node)
    }
  }
  let sorted : Array[String] = []
  let mut head = 0
  while head < queue.length() {
    let node = queue[head]
    head = head + 1
    sorted.push(node)
    for next in self.neighbors(node) {
      let value = indegree.get(next).unwrap_or(0) - 1
      indegree[next] = value
      if value == 0 {
        queue.push(next)
      }
    }
  }
  if sorted.length() != self.nodes.length() {
    None
  } else {
    Some(sorted)
  }
}

///|
pub fn BiotiteSGraph::connected_components(
  self : BiotiteSGraph,
) -> Array[Array[String]] {
  let visited : Map[String, Bool] = Map([])
  let components : Array[Array[String]] = []
  for start in self.nodes {
    if visited.contains(start) {
      continue
    }
    let component : Array[String] = []
    let queue : Array[String] = [start]
    visited[start] = true
    let mut head = 0
    while head < queue.length() {
      let node = queue[head]
      head = head + 1
      component.push(node)
      for next in self.neighbors(node) {
        if !visited.contains(next) {
          visited[next] = true
          queue.push(next)
        }
      }
      for other in self.nodes {
        if !visited.contains(other) && self.neighbors(other).contains(node) {
          visited[other] = true
          queue.push(other)
        }
      }
    }
    components.push(component)
  }
  components
}

///|
pub fn BiotiteSGraph::get_distance(
  self : BiotiteSGraph,
  start : String,
  end : String,
) -> Int32 {
  let path = self.shortest_path(start, end)
  if path.length() == 0 {
    -1
  } else {
    path.length() - 1
  }
}

///|
pub fn BiotiteSGraph::color_by_components(
  self : BiotiteSGraph,
) -> Map[String, Int32] {
  let colors : Map[String, Int32] = Map([])
  let components = self.connected_components()
  for i = 0; i < components.length(); i = i + 1 {
    for node in components[i] {
      colors[node] = i
    }
  }
  colors
}

///|
pub fn BiotiteSGraph::from_alignment(aligned : Array[String]) -> BiotiteSGraph {
  let graph = BiotiteSGraph::new([])
  if aligned.length() == 0 {
    return graph
  }
  let columns = aligned[0].length()
  for c = 0; c < columns; c = c + 1 {
    let symbols : Array[String] = []
    for row in aligned {
      if c < row.length() {
        let symbol = row[c:c + 1].to_owned()
        if symbol != "-" && !symbols.contains(symbol) {
          symbols.push(symbol)
        }
      }
    }
    for i = 0; i < symbols.length(); i = i + 1 {
      for j = i + 1; j < symbols.length(); j = j + 1 {
        graph.add_edge_undirected(symbols[i], symbols[j])
      }
    }
  }
  graph
}

///|
pub fn BiotiteSGraph::add_edge_weighted(
  self : BiotiteSGraph,
  from : String,
  to : String,
  weight : Double,
) -> Unit {
  self.add_edge(from, to)
  self.weights[from + ">" + to] = weight
}

///|
pub fn BiotiteSGraph::edge_weight(
  self : BiotiteSGraph,
  from : String,
  to : String,
) -> Double? {
  self.weights.get(from + ">" + to)
}

///|
pub fn BiotiteSGraph::from_score_matrix(
  alphabet : Array[String],
  scores : Array[Array[Double]],
  threshold~ : Double = 0.0,
) -> BiotiteSGraph {
  let graph = BiotiteSGraph::new(alphabet)
  for i = 0; i < alphabet.length(); i = i + 1 {
    for j = i + 1; j < alphabet.length(); j = j + 1 {
      let score = if i < scores.length() && j < scores[i].length() {
        scores[i][j]
      } else {
        0.0
      }
      if score >= threshold {
        graph.add_edge_weighted(alphabet[i], alphabet[j], score)
        graph.add_edge_weighted(alphabet[j], alphabet[i], score)
      }
    }
  }
  graph
}

///|
pub fn BiotiteSGraph::to_ascii(self : BiotiteSGraph) -> String {
  let sb = StringBuilder()
  for node in self.nodes {
    for next in self.neighbors(node) {
      sb.write_string(node + " -> " + next)
      match self.edge_weight(node, next) {
        Some(weight) => sb.write_string(" (" + weight.to_string() + ")")
        None => ()
      }
      sb.write_string("\n")
    }
  }
  sb.to_string()
}
