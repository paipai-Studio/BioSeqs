// ============================================================================
// pysam_csq — in-memory `bcftools csq` (consequence annotation).
//
// Given a reference FASTA, a GFF3 annotation with CDS features and a VCF, the
// sample's variants are applied to the CDS of overlapping transcripts and the
// reference / mutated proteins are compared to derive consequence calls and
// protein changes. Results are written into a BCSQ INFO field and the
// annotated VCF text is returned.
//
// Two annotation paths coexist:
//  - unphased heterozygous genotypes (`0/1`) are evaluated one variant at a
//    time and produce the 4-part BCSQ `cons|gene|tx|p.<change>` (legacy);
//  - phased genotypes (containing `|`) or `-p a` group the sample's variants
//    by haplotype and evaluate them jointly, producing the 7-part bcftools
//    BCSQ `cons|gene|tx|protein_coding|strand|<change>|<variants>` with
//    `@POS` back-references on the grouped records.
//
// Simplifications (documented in README): GFF `phase` offsets are ignored,
// the biotype column is fixed to `protein_coding`, and variants overlapping
// on the same haplotype are skipped rather than merged.
// ============================================================================

///|
priv struct CsqModel {
  gene : String
  id : String
  chrom : String
  strand : String
  cds_seq : String
  gen_to_cds : Map[Int32, Int32]
  ref_prot : String
  ref_stopped : Bool
}

///|
priv struct CsqItem {
  rec_idx : Int32
  allele : Int32
}

///|
fn csq_complement_char(c : Int32) -> Char {
  if c == 65 {
    'T'
  } else if c == 84 {
    'A'
  } else if c == 67 {
    'G'
  } else if c == 71 {
    'C'
  } else if c == 97 {
    't'
  } else if c == 116 {
    'a'
  } else if c == 99 {
    'g'
  } else if c == 103 {
    'c'
  } else {
    'N'
  }
}

///|
fn csq_revcomp(s : String) -> String {
  let sb = StringBuilder()
  let mut i = s.length() - 1
  while i >= 0 {
    sb.write_char(csq_complement_char(s.unsafe_get(i).to_int()))
    i = i - 1
  }
  sb.to_string()
}

///|
/// Translate a CDS until a stop codon or the end of the sequence. Returns the
/// amino-acid string (stop excluded) and whether a stop codon was reached.
fn csq_translate_full(cds : String) -> (String, Bool) {
  let sb = StringBuilder()
  let mut i = 0
  while i + 3 <= cds.length() {
    let codon = cds[i:i + 3].to_owned()
    let aa = codon_lookup(codon)
    if aa == "*" {
      return (sb.to_string(), true)
    }
    sb.write_string(aa)
    i = i + 3
  }
  (sb.to_string(), false)
}

///|
fn csq_protein_change(
  ref_prot : String,
  alt_prot : String,
  ref_stopped : Bool,
  alt_stopped : Bool,
) -> (String, String) {
  if ref_prot == alt_prot && ref_stopped == alt_stopped {
    return ("synonymous_variant", "")
  }
  if alt_stopped &&
    alt_prot.length() < ref_prot.length() &&
    ref_prot.has_prefix(alt_prot) {
    let pos = alt_prot.length() + 1
    let ref_aa = ref_prot[alt_prot.length():alt_prot.length() + 1].to_owned()
    return ("stop_gained", "p." + ref_aa + pos.to_string() + "*")
  }
  if ref_stopped && !alt_stopped {
    let pos = ref_prot.length() + 1
    return ("stop_lost", "p.*" + pos.to_string() + "Q")
  }
  let n = if ref_prot.length() < alt_prot.length() {
    ref_prot.length()
  } else {
    alt_prot.length()
  }
  let mut i = 0
  while i < n && ref_prot.unsafe_get(i) == alt_prot.unsafe_get(i) {
    i = i + 1
  }
  let r = if i < ref_prot.length() { ref_prot[i:i + 1].to_owned() } else { "*" }
  let a = if i < alt_prot.length() { alt_prot[i:i + 1].to_owned() } else { "*" }
  ("missense_variant", "p." + r + (i + 1).to_string() + a)
}

///|
fn csq_sort_features(
  feats : Array[GFFFeature],
  strand : String,
) -> Array[GFFFeature] {
  let out = feats.copy()
  let n = out.length()
  for i = 1; i < n; i = i + 1 {
    let v = out[i]
    let mut j = i
    if strand == "-" {
      while j > 0 && out[j - 1].start < v.start {
        out[j] = out[j - 1]
        j = j - 1
      }
    } else {
      while j > 0 && out[j - 1].start > v.start {
        out[j] = out[j - 1]
        j = j - 1
      }
    }
    out[j] = v
  }
  out
}

///|
/// Resolve the gene name for a transcript: the CDS's own `gene` attribute
/// wins, then the parent mRNA's `gene`/`Name`, then the gene feature's
/// `Name`, falling back to the transcript id.
fn csq_gene_name(gff : GFFRecord, cds_f : GFFFeature, tx : String) -> String {
  match cds_f.attributes.get("gene") {
    Some(g) => return g
    None => ()
  }
  for f in gff.features {
    match f.attributes.get("ID") {
      Some(id) =>
        if id == tx {
          match f.attributes.get("gene") {
            Some(g) => return g
            None => ()
          }
          // Prefer the parent gene feature's Name over the mRNA's own Name.
          match f.attributes.get("Parent") {
            Some(gid) =>
              for g in gff.features {
                match g.attributes.get("ID") {
                  Some(gid2) =>
                    if gid2 == gid {
                      match g.attributes.get("Name") {
                        Some(n) => return n
                        None => ()
                      }
                    }
                  None => ()
                }
              }
            None => ()
          }
          match f.attributes.get("Name") {
            Some(n) => return n
            None => ()
          }
        }
      None => ()
    }
  }
  tx
}

///|
fn csq_build_models(
  gff : GFFRecord,
  refs : Map[String, String],
) -> Array[CsqModel] {
  let groups : Map[String, Array[GFFFeature]] = Map([])
  let order : Array[String] = []
  for f in gff.features {
    if f.feature_type != "CDS" {
      continue
    }
    let tx = match f.attributes.get("Parent") {
      Some(p) => p
      None =>
        match f.attributes.get("ID") {
          Some(i) => i
          None => continue
        }
    }
    let key = f.seqid + "|" + tx
    match groups.get(key) {
      Some(arr) => arr.push(f)
      None => {
        groups.set(key, [f])
        order.push(key)
      }
    }
  }
  let models : Array[CsqModel] = []
  for key in order {
    let feats = groups.get(key).unwrap()
    let f0 = feats[0]
    let seq = match refs.get(f0.seqid) {
      Some(s) => s
      None => continue
    }
    let tx = match f0.attributes.get("Parent") {
      Some(p) => p
      None =>
        match f0.attributes.get("ID") {
          Some(i) => i
          None => ""
        }
    }
    let gene = csq_gene_name(gff, f0, tx)
    let sorted = csq_sort_features(feats, f0.strand)
    let cds_sb = StringBuilder()
    let mut cds_len = 0
    let gen_to_cds : Map[Int32, Int32] = Map([])
    for f in sorted {
      if f.strand == "-" {
        let mut g = f.end
        while g >= f.start {
          if g - 1 >= 0 && g - 1 < seq.length() {
            cds_sb.write_char(
              csq_complement_char(seq.unsafe_get(g - 1).to_int()),
            )
            gen_to_cds.set(g - 1, cds_len)
            cds_len = cds_len + 1
          }
          g = g - 1
        }
      } else {
        let mut g = f.start
        while g <= f.end {
          if g - 1 >= 0 && g - 1 < seq.length() {
            cds_sb.write_char(seq.unsafe_get(g - 1).unsafe_to_char())
            gen_to_cds.set(g - 1, cds_len)
            cds_len = cds_len + 1
          }
          g = g + 1
        }
      }
    }
    let cds_seq = cds_sb.to_string()
    let (ref_prot, ref_stopped) = csq_translate_full(cds_seq)
    models.push(CsqModel::{
      gene,
      id: tx,
      chrom: f0.seqid,
      strand: f0.strand,
      cds_seq,
      gen_to_cds,
      ref_prot,
      ref_stopped,
    })
  }
  models
}

///|
fn csq_variant_effect(
  model : CsqModel,
  rec : VcfRecord,
  allele : Int32,
) -> (String, String)? {
  if allele <= 0 || allele > rec.alt.length() {
    return None
  }
  let alt = rec.alt[allele - 1]
  if alt == "*" || alt.has_prefix("<") {
    return None
  }
  let gpos = rec.pos - 1
  let ref_len = rec.ref_seq.length()
  let idx = match model.gen_to_cds.get(gpos) {
    Some(v) => v
    None => return None
  }
  let start = if model.strand == "-" { idx - (ref_len - 1) } else { idx }
  if start < 0 || start + ref_len > model.cds_seq.length() {
    return None
  }
  let ins = if model.strand == "-" { csq_revcomp(alt) } else { alt }
  let mutated = model.cds_seq[0:start].to_owned() +
    ins +
    model.cds_seq[start + ref_len:].to_owned()
  let (alt_prot, alt_stopped) = csq_translate_full(mutated)
  if ref_len != alt.length() && (alt.length() - ref_len) % 3 != 0 {
    let pos = start / 3 + 1
    let ref_aa = if pos - 1 < model.ref_prot.length() {
      model.ref_prot[pos - 1:pos].to_owned()
    } else {
      "X"
    }
    return Some(("frameshift_variant", "p." + ref_aa + pos.to_string() + "fs"))
  }
  Some(
    csq_protein_change(model.ref_prot, alt_prot, model.ref_stopped, alt_stopped),
  )
}

///|
fn csq_join(parts : Array[String], sep : String) -> String {
  let sb = StringBuilder()
  for i = 0; i < parts.length(); i = i + 1 {
    if i > 0 {
      sb.write_string(sep)
    }
    sb.write_string(parts[i])
  }
  sb.to_string()
}

///|
/// Split a genotype into two haplotype allele numbers. Returns None for
/// unphased genotypes (unless `phase_a` assigns their ALT to haplotype 1,
/// like `bcftools csq -p a`).
fn csq_gt_haps(gt : String, phase_a : Bool) -> (Int32, Int32)? {
  if gt.contains("|") {
    let parts = gt.split("|").to_array()
    if parts.length() < 2 {
      return None
    }
    let a0 = csq_gt_allele(parts[0].to_owned())
    let a1 = csq_gt_allele(parts[1].to_owned())
    Some((a0, a1))
  } else if phase_a {
    // Unphased: heterozygous ALT goes to haplotype 1 (bcftools `-p a`),
    // homozygous ALT to both, homozygous reference contributes nothing.
    let parts = gt.split("/").to_array()
    if parts.length() < 2 {
      return None
    }
    let a0 = csq_gt_allele(parts[0].to_owned())
    let a1 = csq_gt_allele(parts[1].to_owned())
    if a0 == a1 {
      Some((a0, a1))
    } else {
      let alt = if a0 > a1 { a0 } else { a1 }
      Some((alt, 0))
    }
  } else {
    None
  }
}

///|
fn csq_gt_allele(s : String) -> Int32 {
  if s == "." || s == "" {
    0
  } else {
    parse_int(s)
  }
}

///|
/// Two haplotype groups carry the same variant set (same records and
/// alleles, already in the same order)?
fn csq_hap_sets_equal(a : Array[CsqItem], b : Array[CsqItem]) -> Bool {
  if a.length() != b.length() {
    return false
  }
  let mut i = 0
  while i < a.length() {
    if a[i].rec_idx != b[i].rec_idx || a[i].allele != b[i].allele {
      return false
    }
    i = i + 1
  }
  true
}

///|
/// A codon group and its joint consequence result.
priv struct CsqGroupResult {
  group : Array[CsqItem]
  res : (String, String, String)?
}

///|
/// Split a haplotype's variants into groups of consecutive affected codons:
/// variants whose affected codon ranges touch or are adjacent (gap <= 1
/// codon) merge into one joint group, matching bcftools' grouping.
fn csq_split_codon_groups(
  model : CsqModel,
  records : Array[VcfRecord],
  items : Array[CsqItem],
) -> Array[Array[CsqItem]] {
  let sorted = items.copy()
  sorted.sort_by(fn(a, b) { records[a.rec_idx].pos - records[b.rec_idx].pos })
  let groups : Array[Array[CsqItem]] = []
  let mut cur_max_codon = -1
  for it in sorted {
    let rec = records[it.rec_idx]
    let ref_len = rec.ref_seq.length()
    let lo = match model.gen_to_cds.get(rec.pos - 1) {
      Some(v) => v
      None => continue
    }
    let hi = if model.strand == "-" {
      lo - (ref_len - 1)
    } else {
      lo + ref_len - 1
    }
    let c_a = if lo < hi { lo / 3 } else { hi / 3 }
    let c_b = if lo < hi { hi / 3 } else { lo / 3 }
    let _ = c_a
    if groups.length() == 0 || c_a > cur_max_codon + 1 {
      groups.push([it])
      cur_max_codon = c_b
    } else {
      groups[groups.length() - 1].push(it)
      if c_b > cur_max_codon {
        cur_max_codon = c_b
      }
    }
  }
  groups
}

///|
/// Map the legacy consequence words onto the bcftools vocabulary.
fn csq_bcftools_word(cons : String) -> String {
  if cons == "missense_variant" {
    "missense"
  } else if cons == "synonymous_variant" {
    "synonymous"
  } else {
    cons
  }
}

///|
/// Strip the `p.` prefix from a protein-change string.
fn csq_strip_p(prot : String) -> String {
  if prot.has_prefix("p.") {
    prot[2:prot.length()].to_owned()
  } else {
    prot
  }
}

///|
/// One variant projected onto the CDS of a haplotype group.
priv struct CsqApplied {
  cds_start : Int32
  cds_end : Int32 // start + ref length
  ins : String
  gpos : Int32
  gref : String
  galt : String
  is_indel : Bool
}

///|
/// Evaluate a haplotype group jointly: apply every variant to the CDS (in
/// descending CDS order so upstream coordinates stay valid; overlapping
/// variants are skipped), translate and compare against the reference
/// protein. Returns the bcftools 7-part fields
/// `(consequences, protein_change, variant_string)`.
fn csq_haplotype_effect(
  model : CsqModel,
  records : Array[VcfRecord],
  items : Array[CsqItem],
) -> (String, String, String)? {
  let applied : Array[CsqApplied] = []
  let mut delta = 0
  let mut has_indel = false
  for it in items {
    let rec = records[it.rec_idx]
    if it.allele <= 0 || it.allele > rec.alt.length() {
      return None
    }
    let alt = rec.alt[it.allele - 1]
    if alt == "*" || alt.has_prefix("<") {
      return None
    }
    let ref_len = rec.ref_seq.length()
    let idx = match model.gen_to_cds.get(rec.pos - 1) {
      Some(v) => v
      None => return None
    }
    let start = if model.strand == "-" { idx - (ref_len - 1) } else { idx }
    if start < 0 || start + ref_len > model.cds_seq.length() {
      return None
    }
    let ins = if model.strand == "-" { csq_revcomp(alt) } else { alt }
    delta = delta + (alt.length() - ref_len)
    if alt.length() != ref_len {
      has_indel = true
    }
    applied.push(CsqApplied::{
      cds_start: start,
      cds_end: start + ref_len,
      ins,
      gpos: rec.pos,
      gref: rec.ref_seq,
      galt: alt,
      is_indel: alt.length() != ref_len,
    })
  }
  if applied.length() == 0 {
    return None
  }
  // Apply in descending CDS order; skip variants that overlap an already
  // applied (later) variant.
  let order = applied.copy()
  order.sort_by(fn(a, b) {
    if a.cds_start != b.cds_start {
      b.cds_start - a.cds_start
    } else {
      b.cds_end - a.cds_end
    }
  })
  let used : Array[CsqApplied] = []
  let mut cursor = model.cds_seq.length()
  for a in order {
    if a.cds_end > cursor {
      continue // overlaps a variant applied earlier (further downstream)
    }
    used.push(a)
    cursor = a.cds_start
  }
  // used is in descending cds order (overlap detection); assemble the
  // mutated CDS walking them in ascending order so the cursor never moves
  // backwards.
  let sb = StringBuilder()
  let mut pos = 0
  let mut k = used.length()
  while k > 0 {
    let a = used[k - 1]
    while pos < a.cds_start {
      sb.write_char(model.cds_seq.unsafe_get(pos).unsafe_to_char())
      pos = pos + 1
    }
    sb.write_string(a.ins)
    pos = a.cds_end
    k = k - 1
  }
  while pos < model.cds_seq.length() {
    sb.write_char(model.cds_seq.unsafe_get(pos).unsafe_to_char())
    pos = pos + 1
  }
  let mutated = sb.to_string()
  let variants_str = csq_variants_string(used)
  // Frameshift when the joint length change is not a multiple of three.
  if delta % 3 != 0 {
    let alt_prot = csq_translate_full(mutated).0
    let mut i = 0
    let n = if model.ref_prot.length() < alt_prot.length() {
      model.ref_prot.length()
    } else {
      alt_prot.length()
    }
    while i < n && model.ref_prot.unsafe_get(i) == alt_prot.unsafe_get(i) {
      i = i + 1
    }
    let prot = i.to_string() +
      model.ref_prot[i:].to_owned() +
      ">" +
      i.to_string() +
      alt_prot[i:].to_owned()
    return Some(("frameshift", prot, variants_str))
  }
  let (alt_prot, alt_stopped) = csq_translate_full(mutated)
  let (cons, prot) = csq_protein_change(
    model.ref_prot,
    alt_prot,
    model.ref_stopped,
    alt_stopped,
  )
  let mut cons2 = csq_bcftools_word(cons)
  if has_indel {
    cons2 = cons2 + "&inframe_altering"
  }
  let prot2 = csq_joint_prot(model, used, cons2, alt_prot, alt_stopped)
  Some((cons2, prot2, variants_str))
}

///|
/// Protein-change string in the bcftools 7-part BCSQ format:
///  - pure-SNV single-codon groups use the positional form (`2K>2A`,
///    `2K>2*`, `2*>2Q`) and synonymous variants just `2K`;
///  - groups involving indels or several affected codons use the
///    common-prefix form (`1MKP>1MNR`) over the affected codon range.
fn csq_joint_prot(
  model : CsqModel,
  used : Array[CsqApplied],
  cons : String,
  alt_prot : String,
  alt_stopped : Bool,
) -> String {
  let mut c_min = -1
  let mut c_max = -1
  let mut all_snv = true
  for a in used {
    let lo = a.cds_start / 3
    let hi = (a.cds_end - 1) / 3
    if c_min < 0 || lo < c_min {
      c_min = lo
    }
    if c_max < 0 || hi > c_max {
      c_max = hi
    }
    if a.is_indel {
      all_snv = false
    }
  }
  if c_min < 0 {
    return ""
  }
  let single_codon = c_min == c_max
  if all_snv && single_codon {
    // Positional form at the affected codon.
    if cons == "synonymous" {
      let ref_aa = if c_min < model.ref_prot.length() {
        model.ref_prot.unsafe_get(c_min).unsafe_to_char().to_string()
      } else {
        "?"
      }
      return (c_min + 1).to_string() + ref_aa
    }
    let ref_aa = if c_min < model.ref_prot.length() {
      model.ref_prot.unsafe_get(c_min).unsafe_to_char().to_string()
    } else {
      "?"
    }
    if cons == "stop_gained" {
      return (c_min + 1).to_string() +
        ref_aa +
        ">" +
        (c_min + 1).to_string() +
        "*"
    }
    if cons == "stop_lost" {
      let pos = model.ref_prot.length() + 1
      let alt_aa = if pos - 1 < alt_prot.length() {
        alt_prot.unsafe_get(pos - 1).unsafe_to_char().to_string()
      } else {
        "Q"
      }
      return "*" + pos.to_string() + ">" + pos.to_string() + alt_aa
    }
    let alt_aa = if c_min < alt_prot.length() {
      alt_prot.unsafe_get(c_min).unsafe_to_char().to_string()
    } else {
      "?"
    }
    return (c_min + 1).to_string() +
      ref_aa +
      ">" +
      (c_min + 1).to_string() +
      alt_aa
  }
  // Common-prefix form: bcftools shows the affected codon range extended by
  // one codon towards the start (`1MKP>1MNR` for codons 2-3, common prefix
  // M at codon 1).
  let start_codon = if c_min > 0 { c_min - 1 } else { 0 }
  let range_end = c_max + 1
  let ref_part = model.ref_prot[start_codon:range_end].to_owned()
  let alt_part = alt_prot[start_codon:range_end].to_owned()
  let n = if ref_part.length() < alt_part.length() {
    ref_part.length()
  } else {
    alt_part.length()
  }
  let mut i = 0
  while i < n && ref_part.unsafe_get(i) == alt_part.unsafe_get(i) {
    i = i + 1
  }
  i.to_string() +
  ref_part[i:].to_owned() +
  ">" +
  i.to_string() +
  alt_part[i:].to_owned()
}

///|
/// Genomic variant string of a haplotype group: `posREF>ALT` entries joined
/// by `+`, ordered by genomic position.
fn csq_variants_string(used : Array[CsqApplied]) -> String {
  let sorted = used.copy()
  sorted.sort_by(fn(a, b) { a.gpos - b.gpos })
  let parts : Array[String] = []
  for a in sorted {
    parts.push(a.gpos.to_string() + a.gref + ">" + a.galt)
  }
  csq_join(parts, "+")
}

///|
/// Write the 7-part BCSQ for a joint haplotype group: the record with the
/// smallest position carries the full annotation, the others carry `@POS`.
fn csq_write_joint(
  bcsq : Map[Int32, Array[String]],
  records : Array[VcfRecord],
  group : Array[CsqItem],
  model : CsqModel,
  cons : String,
  prot : String,
  variants : String,
) -> Unit {
  if group.length() == 0 {
    return
  }
  let mut min_idx = group[0].rec_idx
  for it in group {
    if records[it.rec_idx].pos < records[min_idx].pos {
      min_idx = it.rec_idx
    }
  }
  let full = cons +
    "|" +
    model.gene +
    "|" +
    model.id +
    "|protein_coding|" +
    model.strand +
    "|" +
    prot +
    "|" +
    variants
  for it in group {
    let idx = it.rec_idx
    let val = if idx == min_idx {
      full
    } else {
      "@" + records[min_idx].pos.to_string()
    }
    match bcsq.get(idx) {
      Some(arr) => arr.push(val)
      None => bcsq.set(idx, [val])
    }
  }
}

///|
/// `bcftools csq`: annotate each VCF record with consequences derived from a
/// GFF3 CDS annotation and a reference FASTA. The annotated VCF text is
/// returned; records gain a `BCSQ` INFO entry when a consequence is found.
/// See the module header for the two annotation paths.
pub fn bcftools_csq(
  vcf : VcfFile,
  reference : String,
  annotation : String,
  sample? : String,
  phase_a~ : Bool = false,
) -> String raise PysamCliError {
  let samples = cli_vcf_samples(vcf)
  let chosen = match sample {
    Some(s) => {
      let mut found = false
      for x in samples {
        if x == s {
          found = true
        }
      }
      if !found {
        raise PysamCliError("Sample not found in VCF: " + s)
      }
      s
    }
    None =>
      if samples.length() > 0 {
        samples[0]
      } else {
        raise PysamCliError("csq requires a sample column in the VCF")
      }
  }
  let fasta = parse_fasta(reference)
  if fasta.length() == 0 {
    raise PysamCliError("csq requires a non-empty reference FASTA")
  }
  let refs : Map[String, String] = Map([])
  for r in fasta {
    refs.set(r.id, r.seq.to_string())
  }
  let gff = bio_parse_gff(annotation)
  let models = csq_build_models(gff, refs)
  if models.length() == 0 {
    raise PysamCliError("csq annotation has no CDS features")
  }
  // Joint haplotype path: per transcript, group the sample's variants by
  // haplotype and evaluate each group in one shot.
  let bcsq_joint : Map[Int32, Array[String]] = Map([])
  for m in models {
    let hap0 : Array[CsqItem] = []
    let hap1 : Array[CsqItem] = []
    for i = 0; i < vcf.records.length(); i = i + 1 {
      let rec = vcf.records[i]
      if rec.chrom != m.chrom {
        continue
      }
      let gt = match cli_vcf_gt(rec, chosen) {
        Some(g) => g
        None => ""
      }
      match csq_gt_haps(gt, phase_a) {
        Some((a0, a1)) => {
          if a0 > 0 {
            hap0.push({ rec_idx: i, allele: a0, })
          }
          if a1 > 0 {
            hap1.push({ rec_idx: i, allele: a1, })
          }
        }
        None => ()
      }
    }
    // CDS-membership filter: only variants anchored inside the CDS are
    // joint candidates (bcftools behaves the same).
    let g0 : Array[CsqItem] = []
    let g1 : Array[CsqItem] = []
    for it in hap0 {
      if m.gen_to_cds.contains(vcf.records[it.rec_idx].pos - 1) {
        g0.push(it)
      }
    }
    for it in hap1 {
      if m.gen_to_cds.contains(vcf.records[it.rec_idx].pos - 1) {
        g1.push(it)
      }
    }
    if g0.length() == 0 && g1.length() == 0 {
      continue
    }
    // Within each haplotype, variants on consecutive codons merge into one
    // joint group (bcftools grouping); the rest stay independent.
    let sub0 = csq_split_codon_groups(m, vcf.records, g0)
    let sub1 = csq_split_codon_groups(m, vcf.records, g1)
    if csq_hap_sets_equal(g0, g1) {
      for sg in sub0 {
        match csq_haplotype_effect(m, vcf.records, sg) {
          Some((cons, prot, variants)) =>
            csq_write_joint(
              bcsq_joint,
              vcf.records,
              sg,
              m,
              cons,
              prot,
              variants,
            )
          None => ()
        }
      }
    } else {
      // Evaluate every codon group of both haplotypes first, then apply the
      // bcftools masking rule: a haplotype whose other counterpart carries a
      // stop_gained/frameshift consequence gets a `*` prefix.
      let results : Array[CsqGroupResult] = []
      for sg in sub0 {
        results.push({
          group: sg,
          res: csq_haplotype_effect(m, vcf.records, sg),
        })
      }
      let results1 : Array[CsqGroupResult] = []
      for sg in sub1 {
        results1.push({
          group: sg,
          res: csq_haplotype_effect(m, vcf.records, sg),
        })
      }
      let mut any_stop0 = false
      for r in results {
        match r.res {
          Some((c, _, _)) =>
            if c.contains("stop_gained") || c.contains("frameshift") {
              any_stop0 = true
            }
          None => ()
        }
      }
      let mut any_stop1 = false
      for r in results1 {
        match r.res {
          Some((c, _, _)) =>
            if c.contains("stop_gained") || c.contains("frameshift") {
              any_stop1 = true
            }
          None => ()
        }
      }
      for r in results {
        match r.res {
          Some((cons, prot, variants)) => {
            let c = if any_stop1 { "*" + cons } else { cons }
            csq_write_joint(
              bcsq_joint,
              vcf.records,
              r.group,
              m,
              c,
              prot,
              variants,
            )
          }
          None => ()
        }
      }
      for r in results1 {
        match r.res {
          Some((cons, prot, variants)) => {
            let c = if any_stop0 { "*" + cons } else { cons }
            csq_write_joint(
              bcsq_joint,
              vcf.records,
              r.group,
              m,
              c,
              prot,
              variants,
            )
          }
          None => ()
        }
      }
    }
  }
  for i = 0; i < vcf.records.length(); i = i + 1 {
    let rec = vcf.records[i]
    let gt = match cli_vcf_gt(rec, chosen) {
      Some(g) => g
      None => ""
    }
    let parts : Array[String] = []
    match bcsq_joint.get(i) {
      Some(vals) =>
        for v in vals {
          parts.push(v)
        }
      None => ()
    }
    let joint = bcsq_joint.contains(i)
    if !joint && csq_gt_haps(gt, phase_a) is None {
      // Legacy single-variant path (unphased heterozygous genotypes, or any
      // genotype when haplotype phasing is not available).
      let allele = extra_first_alt(gt)
      if allele > 0 {
        for m in models {
          if m.chrom != rec.chrom {
            continue
          }
          match csq_variant_effect(m, rec, allele) {
            Some((cons, prot)) =>
              parts.push(cons + "|" + m.gene + "|" + m.id + "|" + prot)
            None => ()
          }
        }
      }
    }
    if parts.length() > 0 {
      rec.info.set("BCSQ", csq_join(parts, ","))
    }
  }
  let text = vcf.to_string()
  let lines = text.split("\n").to_array()
  let out = StringBuilder()
  let mut inserted = false
  for line in lines {
    let l = line.to_owned()
    if !inserted && l.has_prefix("#CHROM") {
      out.write_string(
        "##INFO=<ID=BCSQ,Number=.,Type=String,Description=\"Consequence annotation\">\n",
      )
      inserted = true
    }
    out.write_string(l)
    out.write_string("\n")
  }
  out.to_string()
}
