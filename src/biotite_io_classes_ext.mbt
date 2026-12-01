// ============================================================================
// biotite_io_classes_ext — thin `EmblFile` / `NewickFile` classes and
// `annotate_shear`.
//
// EmblFile/NewickFile wrap the existing parse functions in a file-like object
// (Biotite style). `annotate_shear` returns an approximate per-residue shear
// based on consecutive Cα bond angles (documented as an approximation).
// ============================================================================

///|
pub struct EmblFile {
  text : String
}

///|
pub fn EmblFile::from_text(content : String) -> EmblFile {
  { text: content, }
}

///|
pub fn EmblFile::to_text(self : EmblFile) -> String {
  self.text
}

///|
pub fn EmblFile::get_sequences(self : EmblFile) -> Array[SeqRecord] {
  parse_embl(self.text)
}

///|
pub struct NewickFile {
  text : String
}

///|
pub fn NewickFile::from_text(content : String) -> NewickFile {
  { text: content, }
}

///|
pub fn NewickFile::to_text(self : NewickFile) -> String {
  self.text
}

///|
pub fn NewickFile::get_tree(self : NewickFile) -> TreeNode {
  parse_newick(self.text)
}

///|
/// Approximate per-residue shear: the dihedral angle of four consecutive Cα
/// atoms. Returns one value per Cα (0 for the first/last residues).
pub fn annotate_shear(array : AtomArray) -> Array[Double] {
  let ca : Array[Vector3] = []
  for i = 0; i < array.len(); i = i + 1 {
    if array.names[i] == "CA" {
      ca.push(array.coords[i])
    }
  }
  let n = ca.length()
  let result : Array[Double] = Array::make(n, 0.0)
  for i = 1; i + 2 < n; i = i + 1 {
    result[i] = vector_dihedral_angle_degrees(
      ca[i - 1],
      ca[i],
      ca[i + 1],
      ca[i + 2],
    )
  }
  result
}
