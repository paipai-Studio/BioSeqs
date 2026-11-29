///|
pub fn AtomAnnotationValue::dtype(self : AtomAnnotationValue) -> String {
  match self {
    AnnotationBool(_) => "bool"
    AnnotationInt(_) => "int"
    AnnotationFloat(_) => "float"
    AnnotationString(_) => "str"
    AnnotationChar(_) => "char"
  }
}

///|
pub fn AtomAnnotationValue::to_bool(self : AtomAnnotationValue) -> Bool? {
  match self {
    AnnotationBool(value) => Some(value)
    _ => None
  }
}

///|
pub fn AtomAnnotationValue::to_int(self : AtomAnnotationValue) -> Int32? {
  match self {
    AnnotationInt(value) => Some(value)
    _ => None
  }
}

///|
pub fn AtomAnnotationValue::to_float(self : AtomAnnotationValue) -> Double? {
  match self {
    AnnotationFloat(value) => Some(value)
    _ => None
  }
}

///|
pub fn AtomAnnotationValue::to_string_value(
  self : AtomAnnotationValue,
) -> String? {
  match self {
    AnnotationString(value) => Some(value)
    _ => None
  }
}

///|
pub fn AtomAnnotationValue::to_char(self : AtomAnnotationValue) -> Char? {
  match self {
    AnnotationChar(value) => Some(value)
    _ => None
  }
}

///|
fn aa_copy_annotations(
  annotations : Map[String, Array[AtomAnnotationValue]],
) -> Map[String, Array[AtomAnnotationValue]] {
  let result : Map[String, Array[AtomAnnotationValue]] = Map([])
  for category, values in annotations {
    let copied : Array[AtomAnnotationValue] = Array(capacity=values.length())
    for value in values {
      copied.push(value)
    }
    result[category] = copied
  }
  result
}

///|
fn aa_annotation_equals(
  first : Array[AtomAnnotationValue],
  second : Array[AtomAnnotationValue],
) -> Bool {
  if first.length() != second.length() {
    return false
  }
  for i = 0; i < first.length(); i = i + 1 {
    let equal = match (first[i], second[i]) {
      (AnnotationBool(a), AnnotationBool(b)) => a == b
      (AnnotationInt(a), AnnotationInt(b)) => a == b
      (AnnotationFloat(a), AnnotationFloat(b)) => a == b
      (AnnotationString(a), AnnotationString(b)) => a == b
      (AnnotationChar(a), AnnotationChar(b)) => a == b
      _ => false
    }
    if !equal {
      return false
    }
  }
  true
}

///|
fn aa_bondlist_equals(first : BondList, second : BondList) -> Bool {
  if first.n_atoms != second.n_atoms || first.len() != second.len() {
    return false
  }
  let a = first.get_bonds()
  let b = second.get_bonds()
  for i = 0; i < a.length(); i = i + 1 {
    if a[i].atom1 != b[i].atom1 ||
      a[i].atom2 != b[i].atom2 ||
      a[i].bond_type.to_string() != b[i].bond_type.to_string() {
      return false
    }
  }
  true
}

///|
fn aa_box_equals(first : BiotiteBox?, second : BiotiteBox?) -> Bool {
  match (first, second) {
    (None, None) => true
    (Some(a), Some(b)) =>
      if a.vectors.length() != b.vectors.length() {
        false
      } else {
        let mut equal = true
        for i = 0; i < a.vectors.length(); i = i + 1 {
          if a.vectors[i] != b.vectors[i] {
            equal = false
            break
          }
        }
        equal
      }
    _ => false
  }
}

///|
pub fn AtomArray::get_annotation(
  self : AtomArray,
  category : String,
) -> Array[AtomAnnotationValue]? {
  self.annotations.get(category)
}

///|
pub fn AtomArray::get_annotation_categories(self : AtomArray) -> Array[String] {
  self.annotations.keys().collect()
}

///|
pub fn AtomArray::add_annotation(
  self : AtomArray,
  category : String,
  values : Array[AtomAnnotationValue],
) -> Unit {
  self.annotations[category] = values
}

///|
pub fn AtomArray::set_annotation(
  self : AtomArray,
  category : String,
  values : Array[AtomAnnotationValue],
) -> Unit {
  self.annotations[category] = values
}

///|
pub fn AtomArray::del_annotation(self : AtomArray, category : String) -> Unit {
  ignore(self.annotations.remove(category))
}

///|
pub fn AtomArray::get_annotation_bool(
  self : AtomArray,
  category : String,
) -> Array[Bool]? {
  match self.annotations.get(category) {
    Some(values) => {
      let result : Array[Bool] = Array(capacity=values.length())
      for value in values {
        match value {
          AnnotationBool(item) => result.push(item)
          _ => return None
        }
      }
      Some(result)
    }
    None => None
  }
}

///|
pub fn AtomArray::get_annotation_int(
  self : AtomArray,
  category : String,
) -> Array[Int32]? {
  match self.annotations.get(category) {
    Some(values) => {
      let result : Array[Int32] = Array(capacity=values.length())
      for value in values {
        match value {
          AnnotationInt(item) => result.push(item)
          _ => return None
        }
      }
      Some(result)
    }
    None => None
  }
}

///|
pub fn AtomArray::get_annotation_float(
  self : AtomArray,
  category : String,
) -> Array[Double]? {
  match self.annotations.get(category) {
    Some(values) => {
      let result : Array[Double] = Array(capacity=values.length())
      for value in values {
        match value {
          AnnotationFloat(item) => result.push(item)
          _ => return None
        }
      }
      Some(result)
    }
    None => None
  }
}

///|
pub fn AtomArray::get_annotation_str(
  self : AtomArray,
  category : String,
) -> Array[String]? {
  match self.annotations.get(category) {
    Some(values) => {
      let result : Array[String] = Array(capacity=values.length())
      for value in values {
        match value {
          AnnotationString(item) => result.push(item)
          _ => return None
        }
      }
      Some(result)
    }
    None => None
  }
}

///|
pub fn AtomArray::get_annotation_char(
  self : AtomArray,
  category : String,
) -> Array[Char]? {
  match self.annotations.get(category) {
    Some(values) => {
      let result : Array[Char] = Array(capacity=values.length())
      for value in values {
        match value {
          AnnotationChar(item) => result.push(item)
          _ => return None
        }
      }
      Some(result)
    }
    None => None
  }
}

///|
pub fn AtomArray::set_annotation_bool(
  self : AtomArray,
  category : String,
  values : Array[Bool],
) -> Unit {
  let converted : Array[AtomAnnotationValue] = Array(capacity=values.length())
  for value in values {
    converted.push(AnnotationBool(value))
  }
  self.annotations[category] = converted
}

///|
pub fn AtomArray::set_annotation_int(
  self : AtomArray,
  category : String,
  values : Array[Int32],
) -> Unit {
  let converted : Array[AtomAnnotationValue] = Array(capacity=values.length())
  for value in values {
    converted.push(AnnotationInt(value))
  }
  self.annotations[category] = converted
}

///|
pub fn AtomArray::set_annotation_float(
  self : AtomArray,
  category : String,
  values : Array[Double],
) -> Unit {
  let converted : Array[AtomAnnotationValue] = Array(capacity=values.length())
  for value in values {
    converted.push(AnnotationFloat(value))
  }
  self.annotations[category] = converted
}

///|
pub fn AtomArray::set_annotation_str(
  self : AtomArray,
  category : String,
  values : Array[String],
) -> Unit {
  let converted : Array[AtomAnnotationValue] = Array(capacity=values.length())
  for value in values {
    converted.push(AnnotationString(value))
  }
  self.annotations[category] = converted
}

///|
pub fn AtomArray::set_annotation_char(
  self : AtomArray,
  category : String,
  values : Array[Char],
) -> Unit {
  let converted : Array[AtomAnnotationValue] = Array(capacity=values.length())
  for value in values {
    converted.push(AnnotationChar(value))
  }
  self.annotations[category] = converted
}

///|
pub fn AtomArray::get_bonds(self : AtomArray) -> BondList {
  self.bonds
}

///|
pub fn AtomArray::set_bonds(self : AtomArray, bonds : BondList) -> Unit {
  self.bonds = bonds
}

///|
pub fn AtomArray::get_box(self : AtomArray) -> BiotiteBox? {
  self.box
}

///|
pub fn AtomArray::set_box(self : AtomArray, box : BiotiteBox?) -> Unit {
  self.box = box
}

///|
pub fn AtomArray::copy(self : AtomArray) -> AtomArray {
  let coords : Array[Vector3] = Array(capacity=self.len())
  for coord in self.coords {
    coords.push(coord)
  }
  let names : Array[String] = Array(capacity=self.len())
  for value in self.names {
    names.push(value)
  }
  let res_names : Array[String] = Array(capacity=self.len())
  for value in self.res_names {
    res_names.push(value)
  }
  let chain_ids : Array[Char] = Array(capacity=self.len())
  for value in self.chain_ids {
    chain_ids.push(value)
  }
  let res_ids : Array[Int32] = Array(capacity=self.len())
  for value in self.res_ids {
    res_ids.push(value)
  }
  let elements : Array[String] = Array(capacity=self.len())
  for value in self.elements {
    elements.push(value)
  }
  let b_factors : Array[Double] = Array(capacity=self.len())
  for value in self.b_factors {
    b_factors.push(value)
  }
  let occupancies : Array[Double] = Array(capacity=self.len())
  for value in self.occupancies {
    occupancies.push(value)
  }
  let altlocs : Array[Char] = Array(capacity=self.len())
  for value in self.altlocs {
    altlocs.push(value)
  }
  AtomArray::{
    coords,
    names,
    res_names,
    chain_ids,
    res_ids,
    elements,
    b_factors,
    occupancies,
    altlocs,
    annotations: aa_copy_annotations(self.annotations),
    bonds: self.bonds,
    box: self.box,
  }
}

///|
pub fn AtomArray::equal(self : AtomArray, other : AtomArray) -> Bool {
  if self.len() != other.len() {
    return false
  }
  for i = 0; i < self.len(); i = i + 1 {
    if self.coords[i].x != other.coords[i].x ||
      self.coords[i].y != other.coords[i].y ||
      self.coords[i].z != other.coords[i].z ||
      self.names[i] != other.names[i] ||
      self.res_names[i] != other.res_names[i] ||
      self.chain_ids[i] != other.chain_ids[i] ||
      self.res_ids[i] != other.res_ids[i] ||
      self.elements[i] != other.elements[i] ||
      self.b_factors[i] != other.b_factors[i] ||
      self.occupancies[i] != other.occupancies[i] ||
      self.altlocs[i] != other.altlocs[i] {
      return false
    }
  }
  if !aa_bondlist_equals(self.bonds, other.bonds) ||
    !aa_box_equals(self.box, other.box) {
    return false
  }
  let categories = self.get_annotation_categories()
  let other_categories = other.get_annotation_categories()
  if categories.length() != other_categories.length() {
    return false
  }
  for category in categories {
    match (self.annotations.get(category), other.annotations.get(category)) {
      (Some(first), Some(second)) =>
        if !aa_annotation_equals(first, second) {
          return false
        }
      _ => return false
    }
  }
  true
}

///|
pub fn AtomArray::slice(
  self : AtomArray,
  start : Int32,
  stop : Int32,
) -> AtomArray {
  let n = self.len()
  let s = if start < 0 { 0 } else if start > n { n } else { start }
  let e = if stop < s { s } else if stop > n { n } else { stop }
  let mask : Array[Bool] = Array(capacity=n)
  for i = 0; i < n; i = i + 1 {
    mask.push(i >= s && i < e)
  }
  self.filter(mask)
}

///|
pub fn AtomArray::repeat(self : AtomArray, times : Int32) -> AtomArray {
  if times <= 0 {
    return AtomArray::new()
  }
  let mut result = self.copy()
  for _i = 1; _i < times; _i = _i + 1 {
    result = result.concatenate(self)
  }
  result
}

///|
pub fn AtomArray::tile(self : AtomArray, times : Int32) -> AtomArray {
  self.repeat(times)
}

///|
pub fn AtomArray::stack(self : AtomArray) -> AtomArrayStack {
  AtomArrayStack::from_atom_array(self)
}

///|
pub fn AtomArrayStack::get_annotation(
  self : AtomArrayStack,
  category : String,
) -> Array[AtomAnnotationValue]? {
  self.annotations.get(category)
}

///|
pub fn AtomArrayStack::get_bonds(self : AtomArrayStack) -> BondList {
  self.bonds
}

///|
pub fn AtomArrayStack::set_bonds(
  self : AtomArrayStack,
  bonds : BondList,
) -> Unit {
  self.bonds = bonds
}

///|
pub fn AtomArrayStack::get_box(self : AtomArrayStack) -> BiotiteBox? {
  self.box
}

///|
pub fn AtomArrayStack::set_box(
  self : AtomArrayStack,
  box : BiotiteBox?,
) -> Unit {
  self.box = box
}

///|
pub fn AtomArrayStack::slice_models(
  self : AtomArrayStack,
  start : Int32,
  stop : Int32,
) -> AtomArrayStack {
  let n = self.n_models()
  let s = if start < 0 { 0 } else if start > n { n } else { start }
  let e = if stop < s { s } else if stop > n { n } else { stop }
  let coords : Array[Array[Vector3]] = Array(capacity=e - s)
  for i = s; i < e; i = i + 1 {
    coords.push(self.coords_stack[i])
  }
  AtomArrayStack::{
    coords_stack: coords,
    names: self.names,
    res_names: self.res_names,
    chain_ids: self.chain_ids,
    res_ids: self.res_ids,
    elements: self.elements,
    b_factors: self.b_factors,
    occupancies: self.occupancies,
    altlocs: self.altlocs,
    annotations: self.annotations,
    bonds: self.bonds,
    box: self.box,
  }
}

///|
pub fn AtomArrayStack::copy(self : AtomArrayStack) -> AtomArrayStack {
  AtomArrayStack::{
    coords_stack: self.coords_stack,
    names: self.names,
    res_names: self.res_names,
    chain_ids: self.chain_ids,
    res_ids: self.res_ids,
    elements: self.elements,
    b_factors: self.b_factors,
    occupancies: self.occupancies,
    altlocs: self.altlocs,
    annotations: aa_copy_annotations(self.annotations),
    bonds: self.bonds,
    box: self.box,
  }
}

///|
pub fn AtomArrayStack::equal(
  self : AtomArrayStack,
  other : AtomArrayStack,
) -> Bool {
  if self.n_models() != other.n_models() || self.len() != other.len() {
    return false
  }
  for m = 0; m < self.n_models(); m = m + 1 {
    for i = 0; i < self.len(); i = i + 1 {
      if self.coords_stack[m][i].x != other.coords_stack[m][i].x ||
        self.coords_stack[m][i].y != other.coords_stack[m][i].y ||
        self.coords_stack[m][i].z != other.coords_stack[m][i].z {
        return false
      }
    }
  }
  if !aa_bondlist_equals(self.bonds, other.bonds) ||
    !aa_box_equals(self.box, other.box) {
    return false
  }
  let categories = self.annotations.keys().collect()
  if categories.length() != other.annotations.keys().count() {
    return false
  }
  for category in categories {
    match (self.annotations.get(category), other.annotations.get(category)) {
      (Some(first), Some(second)) =>
        if !aa_annotation_equals(first, second) {
          return false
        }
      _ => return false
    }
  }
  true
}
