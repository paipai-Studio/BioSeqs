///|
/// pysam_bcf_call — `bcftools call` 的内存版实现 (PL + GT + GQ)
///
/// 在 gatk_lite.mbt 的 pileup site 核心之上，额外提供：
/// - diploid genotype call with GQ / PL (Phred-scaled likelihoods)
/// - -c (consensus) and -m (multiallelic) mode 枚举
/// - convenience GT/PL 字符串生成
///
/// 这是 bcftools call 在 BioSeqs 里的基因型层包装。

///|
/// Genotype call mode, matching bcftools call -c / -m flags.
pub enum BcfCallMode {
  /// `-m` : multiallelic calling — up to 3 alleles per site
  Multiallelic
}

///|
/// Configuration for one call run.
pub struct BcfCallConfig {
  min_depth : Int32
  min_af : Double
  min_gq : Double
  mode : BcfCallMode
  sample_name : String
  write_pl : Bool
}

///|
/// Default config — matches `bcftools call -m -v`.
pub fn BcfCallConfig::default() -> BcfCallConfig {
  BcfCallConfig::{
    min_depth: 4,
    min_af: 0.2,
    min_gq: 20.0,
    mode: BcfCallMode::Multiallelic,
    sample_name: "SAMPLE",
    write_pl: true,
  }
}

///|
/// Compute genotype quality GQ and PL scores for a REF/ALT site.
///
/// Returns (gt_index, gq, [pl_rr, pl_ra, pl_aa]).
/// gt_index: 0 = 0/0, 1 = 0/1, 2 = 1/1.
pub fn call_genotype_pl(
  ref_count : Int32,
  alt_count : Int32,
) -> (Int32, Double, Array[String]) {
  let total = ref_count + alt_count
  if total == 0 {
    return (0, 0.0, ["99", "99", "99"])
  }
  let _alt_f = alt_count.to_double() / total.to_double()
  // Diploid prior: 0.25 / 0.5 / 0.25
  let prior_rr : Double = 0.25
  let prior_ra : Double = 0.5
  let prior_aa : Double = 0.25
  // Error rate from base quality assumption (Phred 30 = 0.001)
  let err : Double = 0.001
  // Likelihoods:  binomial-like
  let mut lik_rr : Double = 1.0
  let mut lik_ra : Double = 1.0
  let mut lik_aa : Double = 1.0
  let mut i = 0
  while i < ref_count {
    lik_rr = lik_rr * (1.0 - err)
    lik_ra = lik_ra * 0.5
    lik_aa = lik_aa * err
    i = i + 1
  }
  i = 0
  while i < alt_count {
    lik_rr = lik_rr * err
    lik_ra = lik_ra * 0.5
    lik_aa = lik_aa * (1.0 - err)
    i = i + 1
  }
  lik_rr = lik_rr * prior_rr
  lik_ra = lik_ra * prior_ra
  lik_aa = lik_aa * prior_aa
  // Normalize
  let sum = lik_rr + lik_ra + lik_aa
  let p_rr = lik_rr / sum
  let p_ra = lik_ra / sum
  let p_aa = lik_aa / sum
  // Call best genotype
  let mut gt : Int32 = 0
  let mut gt_prob : Double = p_rr
  if p_ra > gt_prob {
    gt = 1
    gt_prob = p_ra
  }
  if p_aa > gt_prob {
    gt = 2
    gt_prob = p_aa
  }
  // GQ = -10 * log10(1 - posterior)
  let one_minus : Double = 1.0 - gt_prob
  let tiny : Double = 0.000000000000000000000000000001
  let log_arg : Double = if one_minus < tiny { tiny } else { one_minus }
  let gq : Double = -4.34294481903 * @math.ln(log_arg)
  // PL scores: -10 * log10(lik), normalized to best
  let log10_factor : Double = -4.34294481903
  let lr : Double = if lik_rr < tiny { tiny } else { lik_rr }
  let la : Double = if lik_ra < tiny { tiny } else { lik_ra }
  let laa : Double = if lik_aa < tiny { tiny } else { lik_aa }
  let pl_rr_d : Double = log10_factor * @math.ln(lr)
  let pl_ra_d : Double = log10_factor * @math.ln(la)
  let pl_aa_d : Double = log10_factor * @math.ln(laa)
  let best_pl : Double = if pl_rr_d < pl_ra_d {
    if pl_rr_d < pl_aa_d {
      pl_rr_d
    } else {
      pl_aa_d
    }
  } else if pl_ra_d < pl_aa_d {
    pl_ra_d
  } else {
    pl_aa_d
  }
  let pl_rr_s = (pl_rr_d - best_pl).to_int().to_string()
  let pl_ra_s = (pl_ra_d - best_pl).to_int().to_string()
  let pl_aa_s = (pl_aa_d - best_pl).to_int().to_string()
  (gt, gq, [pl_rr_s, pl_ra_s, pl_aa_s])
}

///|
/// Genotype index → diploid GT string ("0/0", "0/1", "1/1").
pub fn gt_str(gt_index : Int32) -> String {
  match gt_index {
    0 => "0/0"
    1 => "0/1"
    2 => "1/1"
    _ => "./."
  }
}

///|
/// Build INFO/FORMAT meta header lines suitable for bcftools-call output.
pub fn bcf_call_meta_headers() -> Array[String] {
  [
    "##INFO=<ID=DP,Number=1,Type=Integer,Description=Total Depth>", "##INFO=<ID=AF,Number=A,Type=Float,Description=Allele Frequency>",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=Genotype>", "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=Normalized Genotype Likelihoods>",
    "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=Genotype Quality>", "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=Read Depth>",
  ]
}

///|
/// ALT alleles kept by `bcftools call -m`: the unseen-allele placeholders
/// `<*>` / `<NON_REF>` are dropped.
fn call_alt_kept(alt : String) -> Bool {
  alt != "<*>" && alt != "<NON_REF>"
}

///|
/// Number=G PL index of genotype (a, b) with a <= b over `n` alleles:
/// (0,0) (0,1) (1,1) (0,2) (1,2) (2,2) ...
fn call_pl_index(a : Int32, b : Int32) -> Int32 {
  b * (b + 1) / 2 + a
}

///|
/// Restrict a Number=G PL vector to the allele subset `keep` (old allele
/// indices, 0 = REF), returning the sub-vector in canonical G order.
fn call_pl_subset(pl : Array[Int32], keep : Array[Int32]) -> Array[Int32] {
  let out : Array[Int32] = []
  let n = keep.length()
  for b = 0; b < n; b = b + 1 {
    for a = 0; a <= b; a = a + 1 {
      let old_idx = call_pl_index(keep[a], keep[b])
      out.push(if old_idx < pl.length() { pl[old_idx] } else { 99 })
    }
  }
  out
}

///|
/// Parse a comma-separated integer PL vector; missing/unparsable -> None.
fn call_parse_pl(v : String) -> Array[Int32]? {
  if v.length() == 0 || v == "." {
    return None
  }
  let out : Array[Int32] = []
  for part in v.split(",") {
    match bcs_parse_int(part.to_owned()) {
      Some(x) => out.push(x)
      None => return None
    }
  }
  Some(out)
}

///|
/// GT string of the PL argmin genotype ("a/b"); the first minimum wins.
fn call_gt_from_pl(pl : Array[Int32]) -> String? {
  if pl.length() == 0 {
    return None
  }
  let mut best = 0
  for i = 1; i < pl.length(); i = i + 1 {
    if pl[i] < pl[best] {
      best = i
    }
  }
  let mut b = 0
  while call_pl_index(0, b + 1) <= best {
    b = b + 1
  }
  let a = best - call_pl_index(0, b)
  Some(a.to_string() + "/" + b.to_string())
}

///|
/// `bcftools call -m` record remap: drop `<*>`/`<NON_REF>` ALTs, re-derive
/// each sample's GT from the Number=G PL argmin, remap Number=R/G vectors
/// (AD/QS/PL), inject AC/AN/DP4 and clear INFO/I16. A site whose samples
/// are all 0/0 collapses to ALT "." with the PL field dropped; with
fn call_remap_record(
  rec : VcfRecord,
  samples : Array[String],
  variant_only : Bool,
) -> VcfRecord? {
  let keep : Array[Int32] = [0]
  let kept_alts : Array[String] = []
  for i = 0; i < rec.alt.length(); i = i + 1 {
    if call_alt_kept(rec.alt[i]) {
      keep.push(i + 1)
      kept_alts.push(rec.alt[i])
    }
  }
  let fmt_names : Array[String] = match rec.format {
    Some(f) => f
    None => []
  }
  let mut gt_pos = -1
  let mut pl_pos = -1
  for i = 0; i < fmt_names.length(); i = i + 1 {
    if fmt_names[i] == "GT" {
      gt_pos = i
    } else if fmt_names[i] == "PL" {
      pl_pos = i
    }
  }
  let gt_inserted = gt_pos < 0
  // New FORMAT list with "GT" inserted up front when missing.
  let new_fmt : Array[String] = []
  if gt_inserted {
    new_fmt.push("GT")
  }
  for name in fmt_names {
    new_fmt.push(name)
  }
  let pl_new = if pl_pos >= 0 && gt_inserted { pl_pos + 1 } else { pl_pos }
  let ac : Array[Int32] = []
  for _i = 0; _i < kept_alts.length(); _i = _i + 1 {
    ac.push(0)
  }
  let mut an = 0
  let mut all_ref = true
  let new_samples : Map[String, Array[String]] = Map([])
  for s in samples {
    let old_vals : Array[String] = match rec.get_genotype(s) {
      Some(v) => v
      None => {
        let fallback : Array[String] = []
        for _i = 0; _i < fmt_names.length(); _i = _i + 1 {
          fallback.push(".")
        }
        fallback
      }
    }
    let new_vals : Array[String] = []
    for i = 0; i < fmt_names.length(); i = i + 1 {
      let name = fmt_names[i]
      let v = if i < old_vals.length() { old_vals[i] } else { "." }
      if name == "AD" || name == "QS" {
        let parts : Array[String] = []
        for p in v.split(",") {
          parts.push(p.to_owned())
        }
        let out : Array[String] = [
          if parts.length() > 0 {
            parts[0]
          } else {
            "."
          },
        ]
        for j = 1; j < keep.length(); j = j + 1 {
          out.push(if j < parts.length() { parts[j] } else { "." })
        }
        new_vals.push(join_str_array(out, ","))
      } else {
        new_vals.push(v)
      }
    }
    // Derive the GT from the Number=G PL argmin when PL is present.
    // new_vals is still in pre-insertion order here (pl_pos, not pl_new).
    let mut gt_val : String? = None
    if pl_pos >= 0 && pl_pos < new_vals.length() {
      match call_parse_pl(new_vals[pl_pos]) {
        Some(pl) => {
          let sub = call_pl_subset(pl, keep)
          match call_gt_from_pl(sub) {
            Some(g) => {
              gt_val = Some(g)
              let strs : Array[String] = []
              for x in sub {
                strs.push(x.to_string())
              }
              new_vals[pl_pos] = join_str_array(strs, ",")
            }
            None => ()
          }
        }
        None => ()
      }
    }
    if gt_val is None && gt_pos >= 0 && gt_pos < new_vals.length() {
      gt_val = Some(new_vals[gt_pos])
    }
    let called = match gt_val {
      Some(g) => g
      None => "."
    }
    new_vals.insert(0, called)
    if called != "." {
      let sep = if called.contains("|") { "|" } else { "/" }
      let parts = called.split(sep).to_array()
      let mut is_nonref = false
      let mut n_called = 0
      for p in parts {
        match bcs_parse_int(p.to_owned()) {
          Some(a) => {
            n_called = n_called + 1
            if a > 0 {
              is_nonref = true
              if a - 1 < ac.length() {
                ac[a - 1] = ac[a - 1] + 1
              }
            }
          }
          None => ()
        }
      }
      if n_called > 0 {
        an = an + n_called
        all_ref = all_ref && !is_nonref
      }
    }
    new_samples.set(s, new_vals)
  }
  // Drop the PL column when every sample is homozygous reference.
  if all_ref && pl_new >= 0 {
    let out_fmt : Array[String] = []
    for name in new_fmt {
      if name != "PL" {
        out_fmt.push(name)
      }
    }
    new_fmt.clear()
    for name in out_fmt {
      new_fmt.push(name)
    }
    for s in samples {
      match new_samples.get(s) {
        Some(vals) => {
          let out_vals : Array[String] = []
          for i = 0; i < vals.length(); i = i + 1 {
            if i != pl_new {
              out_vals.push(vals[i])
            }
          }
          new_samples.set(s, out_vals)
        }
        None => ()
      }
    }
  }
  if variant_only && all_ref {
    return None
  }
  let final_alts : Array[String] = if all_ref { ["."] } else { kept_alts }
  let info : Map[String, String] = rec.info.copy()
  let i16 = info.get("I16")
  info.remove("I16")
  // bcftools consumes INFO/I16 and INFO/QS into DP4/MQ and drops them.
  info.remove("QS")
  match i16 {
    Some(v) => {
      let parts : Array[String] = []
      for p in v.split(",") {
        parts.push(p.to_owned())
      }
      if parts.length() >= 4 {
        info.set(
          "DP4",
          parts[0] + "," + parts[1] + "," + parts[2] + "," + parts[3],
        )
      }
    }
    None => ()
  }
  if an > 0 {
    // bcftools renders AC before AN.
    if kept_alts.length() > 0 {
      let mut any_alt = false
      for x in ac {
        if x > 0 {
          any_alt = true
        }
      }
      if any_alt {
        let strs : Array[String] = []
        for x in ac {
          strs.push(x.to_string())
        }
        info.set("AC", join_str_array(strs, ","))
      }
    }
    info.set("AN", an.to_string())
  }
  Some({
    chrom: rec.chrom,
    pos: rec.pos,
    id: rec.id,
    ref_seq: rec.ref_seq,
    alt: final_alts,
    qual: rec.qual,
    filter: rec.filter,
    info,
    format: Some(new_fmt),
    samples: new_samples,
  })
}

///|
/// `bcftools call -m` in-memory reimplementation: read a mpileup-style VCF
/// (FORMAT/PL with optional AD/QS), drop the `<*>` unseen-allele column,
/// re-derive genotypes from the PL argmin, remap Number=R/G vectors and
/// inject AC/AN/DP4. `-v` keeps only sites with a non-reference call.
pub fn bcftools_call_text(vcf : VcfFile, variant_only? : Bool) -> String {
  let variant_only = match variant_only {
    Some(v) => v
    None => false
  }
  let samples = cli_vcf_samples(vcf)
  let out_records : Array[VcfRecord] = []
  for rec in vcf.records {
    match call_remap_record(rec, samples, variant_only) {
      Some(r) => out_records.push(r)
      None => ()
    }
  }
  // Header: re-render meta with angle brackets restored for structured
  // lines (vcf_to_text drops them); the body then holds the columns and
  // the remapped records.
  let sb = StringBuilder()
  for mh in vcf.meta_headers {
    sb.write_string("##" + mh.key + "=")
    if mh.tags.length() > 0 {
      sb.write_string("<" + mh.value + ">")
    } else {
      sb.write_string(mh.value)
    }
    sb.write_string("\n")
  }
  let out : VcfFile = {
    meta_headers: [],
    fixed_header: vcf.fixed_header,
    records: out_records,
  }
  sb.write_string(vcf_to_text(out))
  sb.to_string()
}
