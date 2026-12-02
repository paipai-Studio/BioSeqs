// ============================================================================
// pysam_csq — in-memory `bcftools csq` (consequence annotation).
//
// Given a reference FASTA, a GFF3 annotation with CDS features and a VCF, each
// record's ALT allele (per sample) is applied to the CDS of overlapping
// transcripts and the reference / mutated proteins are compared to derive a
// consequence call and a protein change. Results are written into a BCSQ INFO
// field and the annotated VCF text is returned.
//
// Simplifications (documented in README): each variant is evaluated on its own
// (no multi-variant haplotype combination), GFF `phase` offsets are ignored,
// and the consequence vocabulary is a reduced set (synonymous / missense /
// stop_gained / stop_lost / frameshift).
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
    let gene = match f0.attributes.get("gene") {
      Some(g) => g
      None =>
        match f0.attributes.get("gene_id") {
          Some(g) => g
          None => tx
        }
    }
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
/// `bcftools csq`: annotate each VCF record with consequences derived from a
/// GFF3 CDS annotation and a reference FASTA. The annotated VCF text is
/// returned; records gain a `BCSQ` INFO entry when a consequence is found.
pub fn bcftools_csq(
  vcf : VcfFile,
  reference : String,
  annotation : String,
  sample? : String,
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
  for rec in vcf.records {
    let gt = match cli_vcf_gt(rec, chosen) {
      Some(g) => g
      None => ""
    }
    let allele = extra_first_alt(gt)
    if allele > 0 {
      let parts : Array[String] = []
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
      if parts.length() > 0 {
        rec.info.set("BCSQ", csq_join(parts, ","))
      }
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
