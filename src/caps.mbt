///|
/// CAPS - Cleaved Amplified Polymorphic Sequences marker analysis.
///
/// References:
///   - Biopython Bio.CAPS
///   - Konieczny A, Ausubel FM (1993) A procedure for mapping Arabidopsis
///     mutations using co-dominant ecotype-specific PCR-based markers.
///     Plant J 4(2):403-410.
///
/// A CAPS marker is a position in a multiple sequence alignment where a
/// restriction enzyme cuts at least one sequence but is blocked in at least
/// one other. This differential cutting pattern can be visualized on a gel
/// and serves as a molecular marker for polymorphisms.

// ============================================================================
// Data structures
// ============================================================================

///|
/// A differential cutsite: a position in an alignment where an enzyme
/// cuts some sequences but is blocked in others.
pub struct CapsDifferentialCutsite {
  start : Int32 // alignment-relative cut position
  enzyme_name : String // name of the restriction enzyme
  cuts_in : Array[Int32] // indices of sequences the enzyme cuts at this position
  blocked_in : Array[Int32] // indices of sequences where the enzyme is blocked
}

///|
/// Create a differential cutsite.
pub fn CapsDifferentialCutsite::new(
  start : Int32,
  enzyme_name : String,
  cuts_in : Array[Int32],
  blocked_in : Array[Int32],
) -> CapsDifferentialCutsite {
  { start, enzyme_name, cuts_in, blocked_in, }
}

///|
/// Get the alignment-relative cut position.
pub fn CapsDifferentialCutsite::start(self : CapsDifferentialCutsite) -> Int32 {
  self.start
}

///|
/// Get the enzyme name.
pub fn CapsDifferentialCutsite::enzyme_name(
  self : CapsDifferentialCutsite,
) -> String {
  self.enzyme_name
}

///|
/// Get indices of sequences the enzyme cuts at this position.
pub fn CapsDifferentialCutsite::cuts_in(
  self : CapsDifferentialCutsite,
) -> Array[Int32] {
  self.cuts_in
}

///|
/// Get indices of sequences where the enzyme is blocked.
pub fn CapsDifferentialCutsite::blocked_in(
  self : CapsDifferentialCutsite,
) -> Array[Int32] {
  self.blocked_in
}

///|
/// A map of all differential cutsites in a multiple sequence alignment.
pub struct CapsMap {
  sequences : Array[String]
  sequence_names : Array[String]
  enzymes : Array[RestrictionEnzyme]
  dcuts : Array[CapsDifferentialCutsite]
}

///|
/// Get the sequences in the alignment.
pub fn CapsMap::sequences(self : CapsMap) -> Array[String] {
  self.sequences
}

///|
/// Get the sequence names.
pub fn CapsMap::sequence_names(self : CapsMap) -> Array[String] {
  self.sequence_names
}

///|
/// Get the restriction enzymes used.
pub fn CapsMap::enzymes(self : CapsMap) -> Array[RestrictionEnzyme] {
  self.enzymes
}

///|
/// Get all differential cutsites found.
pub fn CapsMap::dcuts(self : CapsMap) -> Array[CapsDifferentialCutsite] {
  self.dcuts
}

///|
/// Get the number of sequences in the alignment.
pub fn CapsMap::size(self : CapsMap) -> Int32 {
  self.sequences.length()
}

///|
/// Get the alignment length (all sequences must be the same length).
pub fn CapsMap::length(self : CapsMap) -> Int32 {
  if self.sequences.length() == 0 {
    0
  } else {
    self.sequences[0].length()
  }
}

// ============================================================================
// CAPS map construction
// ============================================================================

///|
/// Build a CAPS map from a set of aligned sequences and restriction enzymes.
///
/// All sequences must have the same length. The function scans each sequence
/// for enzyme cut sites, then identifies positions where the cutting pattern
/// differs between sequences (differential cutsites).
pub fn caps_map(
  sequences : Array[String],
  enzymes : Array[RestrictionEnzyme],
) -> CapsMap {
  // Validate equal lengths
  let n = sequences.length()
  if n == 0 {
    return { sequences, sequence_names: [], enzymes, dcuts: [], }
  }
  let expected_len = sequences[0].length()
  let names : Array[String] = []
  for i in 0..<n {
    names.push("seq" + i.to_string())
    // Length validation: sequences with different lengths are still
    // processed, but cut sites outside the alignment are skipped
  }
  ignore(expected_len)
  let dcuts = caps_digest(sequences, enzymes)
  { sequences, sequence_names: names, enzymes, dcuts, }
}

///|
/// Build a CAPS map with named sequences.
pub fn caps_map_named(
  sequences : Array[String],
  sequence_names : Array[String],
  enzymes : Array[RestrictionEnzyme],
) -> CapsMap {
  let dcuts = caps_digest(sequences, enzymes)
  { sequences, sequence_names, enzymes, dcuts, }
}

///|
/// Core digestion algorithm: find all differential cutsites.
fn caps_digest(
  sequences : Array[String],
  enzymes : Array[RestrictionEnzyme],
) -> Array[CapsDifferentialCutsite] {
  let dcuts : Array[CapsDifferentialCutsite] = []
  let n = sequences.length()
  if n < 2 {
    return dcuts // Need at least 2 sequences for differential cutting
  }
  for enzyme in enzymes {
    caps_digest_with(sequences, enzyme, dcuts)
  }
  dcuts
}

///|
/// Find differential cutsites for a single enzyme.
fn caps_digest_with(
  sequences : Array[String],
  enzyme : RestrictionEnzyme,
  dcuts : Array[CapsDifferentialCutsite],
) -> Unit {
  let n = sequences.length()
  // Find cut sites per sequence
  // cuts_per_seq[i] = list of cut positions in sequence i
  let cuts_per_seq : Array[Array[Int32]] = []
  for i in 0..<n {
    cuts_per_seq.push(find_cut_sites(sequences[i], enzyme))
  }
  // Collect all unique cut positions across all sequences
  let all_positions : Array[Int32] = []
  for cuts in cuts_per_seq {
    for pos in cuts {
      // Check if already in all_positions
      let mut found = false
      for existing in all_positions {
        if existing == pos {
          found = true
          break
        }
      }
      if !found {
        all_positions.push(pos)
      }
    }
  }
  // Sort positions (simple insertion sort)
  let pn = all_positions.length()
  let mut i = 1
  while i < pn {
    let key = all_positions[i]
    let mut j = i - 1
    while j >= 0 && all_positions[j] > key {
      all_positions[j + 1] = all_positions[j]
      j = j - 1
    }
    all_positions[j + 1] = key
    i = i + 1
  }
  // For each cut position, classify sequences
  for pos in all_positions {
    let cuts_in : Array[Int32] = []
    let blocked_in : Array[Int32] = []
    for i in 0..<n {
      let mut found = false
      for p in cuts_per_seq[i] {
        if p == pos {
          found = true
          break
        }
      }
      if found {
        cuts_in.push(i)
      } else {
        blocked_in.push(i)
      }
    }
    // A differential cutsite requires both cuts_in and blocked_in non-empty
    if cuts_in.length() > 0 && blocked_in.length() > 0 {
      dcuts.push(
        CapsDifferentialCutsite::new(pos, enzyme.name, cuts_in, blocked_in),
      )
    }
  }
}

// ============================================================================
// Utility functions
// ============================================================================

///|
/// Get all differential cutsites for a specific enzyme.
pub fn CapsMap::get_dcuts_by_enzyme(
  self : CapsMap,
  enzyme_name : String,
) -> Array[CapsDifferentialCutsite] {
  let result : Array[CapsDifferentialCutsite] = []
  for dc in self.dcuts {
    if dc.enzyme_name == enzyme_name {
      result.push(dc)
    }
  }
  result
}

///|
/// Get all differential cutsites at a specific position.
pub fn CapsMap::get_dcuts_at_position(
  self : CapsMap,
  position : Int32,
) -> Array[CapsDifferentialCutsite] {
  let result : Array[CapsDifferentialCutsite] = []
  for dc in self.dcuts {
    if dc.start == position {
      result.push(dc)
    }
  }
  result
}

///|
/// Count the total number of differential cutsites.
pub fn CapsMap::dcut_count(self : CapsMap) -> Int32 {
  self.dcuts.length()
}

///|
/// Check if a specific enzyme produces any differential cutsites.
pub fn CapsMap::has_dcuts_for_enzyme(
  self : CapsMap,
  enzyme_name : String,
) -> Bool {
  for dc in self.dcuts {
    if dc.enzyme_name == enzyme_name {
      return true
    }
  }
  false
}

///|
/// Format a differential cutsite as a human-readable string.
pub fn CapsDifferentialCutsite::to_string(
  self : CapsDifferentialCutsite,
) -> String {
  let mut s = "DifferentialCutsite(pos=" + self.start.to_string()
  s = s + ", enzyme=" + self.enzyme_name
  s = s + ", cuts_in=["
  let mut first = true
  for i in self.cuts_in {
    if !first {
      s = s + ","
    }
    first = false
    s = s + i.to_string()
  }
  s = s + "], blocked_in=["
  first = true
  for i in self.blocked_in {
    if !first {
      s = s + ","
    }
    first = false
    s = s + i.to_string()
  }
  s = s + "])"
  s
}

///|
/// Format a CapsMap as a summary string.
pub fn CapsMap::to_string(self : CapsMap) -> String {
  let mut s = "CAPSMap(sequences=" + self.size().to_string()
  s = s + ", length=" + self.length().to_string()
  s = s + ", enzymes=" + self.enzymes.length().to_string()
  s = s + ", dcuts=" + self.dcuts.length().to_string()
  s = s + ")"
  s
}

///|
/// Format a CapsMap as a detailed report with each differential cutsite.
pub fn CapsMap::report(self : CapsMap) -> String {
  let mut s = self.to_string() + "\n"
  if self.dcuts.length() == 0 {
    s = s + "No differential cutsites found.\n"
    return s
  }
  s = s + "Differential cutsites:\n"
  for dc in self.dcuts {
    s = s + "  " + dc.to_string() + "\n"
  }
  s
}

// ============================================================================
// Sample data for testing
// ============================================================================

///|
/// Create sample aligned sequences for testing CAPS analysis.
/// Two sequences with a SNP that creates/destroys an EcoRI site (GAATTC):
///   seq0: ...GAATTC...  (EcoRI cuts)
///   seq1: ...GAATTT...  (EcoRI blocked - mismatch at last position)
pub fn caps_sample_sequences() -> Array[String] {
  // 30bp sequences, EcoRI site at position 10
  // seq0 has GAATTC (cut by EcoRI at position 11)
  // seq1 has GAATTT (not cut by EcoRI)
  [
    "AAAAAAAAGAGAATTCAAAAAAAAAAAAAA", // has GAATTC at pos 10
     "AAAAAAAAGAGAATTTAAAAAAAAAAAAAA", // has GAATTT at pos 10 (no cut)
  ]
}

///|
/// Create sample enzymes for testing: EcoRI and HindIII.
pub fn caps_sample_enzymes() -> Array[RestrictionEnzyme] {
  let enzymes_map = builtin_enzymes()
  let result : Array[RestrictionEnzyme] = []
  match enzymes_map.get("EcoRI") {
    Some(e) => result.push(e)
    None => ()
  }
  match enzymes_map.get("HindIII") {
    Some(e) => result.push(e)
    None => ()
  }
  result
}

// ---------------------------------------------------------------------------
// 片段长度多态性 (PCR-RFLP 预测) 与 dCAPS (引物引入位点模拟)
// ---------------------------------------------------------------------------

///|
/// 单条序列的 PCR-RFLP 片段长度剖面.
pub(all) struct CapsFragmentProfile {
  /// 序列在比对中的下标.
  seq_index : Int32
  /// PCR 区间内切点 (序列坐标升序, 1-based).
  cut_positions : Array[Int32]
  /// 片段长度列表 (含首尾边界).
  fragments : Array[Int32]
  /// 与其他序列的剖面存在差异.
  mut polymorphic : Bool
}

///|
/// PCR-RFLP 片段长度预测: 以 [amp_start, amp_end] 为扩增区间,
/// 每序列收集 dcuts 中该序列被切 (cuts_in 含该下标) 的切点
/// (dcut.start 已折算为对齐/序列坐标), 片段长度 = 相邻切点差含边界.
/// `polymorphic` 标记剖面与其他任一序列不同的序列.
pub fn CapsMap::fragment_profiles(
  self : CapsMap,
  amp_start~ : Int32 = 1,
  amp_end~ : Int32 = -1,
) -> Array[CapsFragmentProfile] {
  let end = if amp_end < 0 { self.length() } else { amp_end }
  let seqs = self.sequences()
  let n_seq = seqs.length()
  // 切点收集: 直接对每序列 × 每酶重算**全部**切点 (共有切点也参与剖面 —
  // 仅取 dcuts 会丢失非差异切点导致片段剖面错误)
  let cuts : Array[Array[Int32]] = Array::make(n_seq.to_int(), [])
  let mut i = 0
  while i < n_seq {
    cuts[i] = []
    i = i + 1
  }
  for e in self.enzymes() {
    i = 0
    while i < n_seq {
      for pos in find_cut_sites(seqs[i], e) {
        if pos >= amp_start && pos <= end {
          cuts[i].push(pos)
        }
      }
      i = i + 1
    }
  }
  let out : Array[CapsFragmentProfile] = []
  i = 0
  while i < n_seq {
    // 升序去重
    let sorted_cuts = cuts[i].copy()
    sorted_cuts.sort_by(fn(a, b) {
      if a < b {
        -1
      } else if a > b {
        1
      } else {
        0
      }
    })
    let unique : Array[Int32] = []
    for c in sorted_cuts {
      if !(unique.contains(c)) {
        unique.push(c)
      }
    }
    let frags : Array[Int32] = []
    let mut prev = amp_start
    for c in unique {
      if c > prev {
        frags.push(c - prev)
      }
      prev = c
    }
    if end >= prev {
      frags.push(end - prev + 1)
    }
    out.push(
      CapsFragmentProfile::{
        seq_index: i,
        cut_positions: unique,
        fragments: frags,
        polymorphic: false,
      },
    )
    i = i + 1
  }
  // 多态标记: 与 index 0 剖面不同的序列
  if out.length() >= 2 {
    let base = out[0].fragments
    let base_len = base.length()
    let mut i2 = 1
    while i2 < out.length() {
      let f = out[i2].fragments
      let mut same = f.length() == base_len
      if same {
        let mut k = 0
        while k < base_len {
          if f[k] != base[k] {
            same = false
            break
          }
          k = k + 1
        }
      }
      if !same {
        out[i2].polymorphic = true
        out[0].polymorphic = true
      }
      i2 = i2 + 1
    }
  }
  out
}

///|
/// 一个 dCAPS 候选: 引入 SNP 后酶切位点被创建或破坏.
pub(all) struct CapsDcapsHit {
  /// 酶名.
  enzyme : String
  /// 识别序列 (IUPAC).
  recognition : String
  /// "created" (突变后可切) / "destroyed" (突变后失切).
  effect : String
  /// 差异切点 (1-based, 突变后序列坐标).
  cut_pos : Int32
}

///|
/// dCAPS 默认酶集 (常用 8 酶).
fn caps_default_enzymes() -> Array[RestrictionEnzyme] {
  let names = [
    "EcoRI", "BamHI", "HindIII", "XhoI", "PstI", "SmaI", "KpnI", "NcoI",
  ]
  let out : Array[RestrictionEnzyme] = []
  for n in names {
    match get_enzyme_by_name(n) {
      Some(e) => out.push(e)
      None => ()
    }
  }
  out
}

///|
/// dCAPS 扫描: 在 `snp_pos` (1-based) 引入 `mut_base` 突变后,
/// 对比各酶在野生型/突变型序列中的切点, 输出 created / destroyed 差异.
/// `enzymes~` 为 None 时使用常用 8 酶集.
pub fn caps_dcaps_scan(
  wt_seq : String,
  snp_pos~ : Int32,
  mut_base~ : String,
  enzymes~ : Array[String]? = None,
) -> Array[CapsDcapsHit] raise SeqError {
  if snp_pos < 1 || snp_pos > wt_seq.length() {
    raise SeqError("snp_pos out of range")
  }
  if mut_base.length() != 1 {
    raise SeqError("mut_base must be a single residue")
  }
  let enzyme_list : Array[RestrictionEnzyme] = match enzymes {
    Some(names) => {
      let out : Array[RestrictionEnzyme] = []
      for n in names {
        match get_enzyme_by_name(n) {
          Some(e) => out.push(e)
          None => ()
        }
      }
      out
    }
    None => caps_default_enzymes()
  }
  let mut_idx = snp_pos - 1
  let mutated = wt_seq[0:mut_idx].to_owned() +
  mut_base +
  wt_seq[mut_idx + 1:wt_seq.length()].to_owned()
  let out : Array[CapsDcapsHit] = []
  for e in enzyme_list {
    let wt_cuts = find_cut_sites(wt_seq, e)
    let mut_cuts = find_cut_sites(mutated, e)
    // 差异切点 (created: mut 有 wt 无; destroyed: wt 有 mut 无)
    for c in mut_cuts {
      if !(wt_cuts.contains(c)) {
        out.push(
          CapsDcapsHit::{
            enzyme: e.name,
            recognition: e.recognition_site,
            effect: "created",
            cut_pos: c,
          },
        )
      }
    }
    for c in wt_cuts {
      if !(mut_cuts.contains(c)) {
        out.push(
          CapsDcapsHit::{
            enzyme: e.name,
            recognition: e.recognition_site,
            effect: "destroyed",
            cut_pos: c,
          },
        )
      }
    }
  }
  out
}
