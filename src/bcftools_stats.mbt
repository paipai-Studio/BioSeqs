// ============================================================================
// bcftools_stats — full `bcftools stats` section output for the default
// (sample-free) mode: SN, TSTV, SiS, AF, QUAL, IDD, ST and DP. Header
// comments and the ID file line are not emitted; `-s` sample splitting and
// the FT/PSC sections are not implemented (bcftools only emits those with
// -s/-S as well).
// ============================================================================

///|
priv struct BcsQualRow {
  mut snps : Int32
  mut ts1 : Int32
  mut tv1 : Int32
  mut indels : Int32
}

///|
/// Per-ALT class: 0 SNP, 1 MNP, 2 indel, 3 other (symbolic, `*` or a
/// complex non-prefix substitution), 4 ref-like (`.` or identical to REF).
/// Pure insertions/deletions require one allele to prefix the other.
fn bcs_alt_class(ref_seq : String, alt : String) -> Int32 {
  if alt == "*" || alt.has_prefix("<") {
    return 3
  }
  if alt == "." || alt == ref_seq {
    return 4
  }
  if ref_seq.length() == alt.length() {
    if ref_seq.length() == 1 {
      return 0
    }
    return 1
  }
  if ref_seq.has_prefix(alt) || alt.has_prefix(ref_seq) {
    return 2
  }
  3
}

///|
/// 1 = transition (A<->G, C<->T), 2 = transversion, 0 = not an ACGT SNP.
fn bcs_allele_ts_tv(r : String, a : String) -> Int32 {
  if r.length() != 1 || a.length() != 1 {
    return 0
  }
  let rc = extra_upper(r.unsafe_get(0).to_int())
  let ac = extra_upper(a.unsafe_get(0).to_int())
  let is_purine = fn(c : Int32) { c == 65 || c == 71 }
  if !((rc == 65 || rc == 67 || rc == 71 || rc == 84) &&
    (ac == 65 || ac == 67 || ac == 71 || ac == 84)) {
    return 0
  }
  if rc == ac {
    return 0
  }
  if is_purine(rc) == is_purine(ac) {
    1
  } else {
    2
  }
}

///|
fn bcs_parse_int(s : String) -> Int32? {
  if s.length() == 0 {
    return None
  }
  let mut v = 0
  for i = 0; i < s.length(); i = i + 1 {
    let c = s.unsafe_get(i).to_int()
    if c >= '0'.to_int() && c <= '9'.to_int() {
      v = v * 10 + (c - '0'.to_int())
    } else {
      return None
    }
  }
  Some(v)
}

///|
fn bcs_fmt_2f(v : Double) -> String {
  let scaled = (v * 100.0 + 0.5).to_int()
  let whole = scaled / 100
  let frac = scaled % 100
  let frac_str = if frac < 10 {
    "0" + frac.to_string()
  } else {
    frac.to_string()
  }
  whole.to_string() + "." + frac_str
}

///|
fn bcs_fmt_6f(v : Double) -> String {
  let scaled = (v * 1000000.0 + 0.5).to_int()
  let whole = scaled / 1000000
  let mut frac = scaled % 1000000
  let mut digits = ""
  for _i = 0; _i < 6; _i = _i + 1 {
    digits = (frac % 10).to_string() + digits
    frac = frac / 10
  }
  whole.to_string() + "." + digits
}

///|
/// QUAL bucket label from the floor-to-0.1 scaled value (-1 = missing '.').
fn bcs_qual_label(scaled : Int32) -> String {
  if scaled < 0 {
    return "."
  }
  let whole = scaled / 10
  let frac = scaled % 10
  whole.to_string() + "." + frac.to_string()
}

///|
fn bcs_base_str(c : Int32) -> String {
  match c {
    65 => "A"
    67 => "C"
    71 => "G"
    84 => "T"
    _ => "N"
  }
}

///|
/// Full `bcftools stats` text for the default (sample-free) mode.
pub fn bcftools_stats_text(vcf : VcfFile) -> String {
  let samples = cli_vcf_samples(vcf).length()
  let mut n_records = 0
  let mut no_alts = 0
  let mut snps = 0
  let mut mnps = 0
  let mut indels = 0
  let mut others = 0
  let mut multi_sites = 0
  let mut multi_snp_sites = 0
  let mut ts = 0
  let mut tv = 0
  let mut ts1 = 0
  let mut tv1 = 0
  let st_types : Array[String] = [
    "A>C", "A>G", "A>T", "C>A", "C>G", "C>T", "G>A", "G>C", "G>T", "T>A", "T>C",
    "T>G",
  ]
  let st_counts : Map[String, Int32] = Map([])
  for t in st_types {
    st_counts.set(t, 0)
  }
  let qual_rows : Map[Int32, BcsQualRow] = Map([])
  let idd : Map[Int32, Int32] = Map([])
  let dp : Map[Int32, Int32] = Map([])
  for rec in vcf.records {
    n_records = n_records + 1
    let n_alt = rec.alt.length()
    let mut any_snp = false
    let mut any_mnp = false
    let mut any_indel = false
    let mut any_other = false
    let mut all_snp_like = n_alt > 0
    let mut n_valid = 0
    let mut first_indel_len : Int32? = None
    for i = 0; i < n_alt; i = i + 1 {
      let a = rec.alt[i]
      let cls = bcs_alt_class(rec.ref_seq, a)
      if cls == 4 {
        all_snp_like = false
        continue
      }
      n_valid = n_valid + 1
      match cls {
        0 => {
          any_snp = true
          let t = bcs_allele_ts_tv(rec.ref_seq, a)
          if t == 1 {
            ts = ts + 1
          } else if t == 2 {
            tv = tv + 1
          }
          if t != 0 {
            let key = bcs_base_str(
                extra_upper(rec.ref_seq.unsafe_get(0).to_int()),
              ) +
              ">" +
              bcs_base_str(extra_upper(a.unsafe_get(0).to_int()))
            st_counts.set(key, st_counts.get(key).unwrap_or(0) + 1)
          }
          if i == 0 {
            if t == 1 {
              ts1 = ts1 + 1
            } else if t == 2 {
              tv1 = tv1 + 1
            }
          }
        }
        1 => any_mnp = true
        2 => {
          any_indel = true
          match first_indel_len {
            Some(_) => ()
            None => first_indel_len = Some(a.length() - rec.ref_seq.length())
          }
        }
        _ => any_other = true
      }
      if a.length() != 1 ||
        a == "." ||
        a == rec.ref_seq ||
        a == "*" ||
        a.has_prefix("<") {
        all_snp_like = false
      }
    }
    if n_valid == 0 {
      no_alts = no_alts + 1
    } else {
      if any_snp {
        snps = snps + 1
      }
      if any_mnp {
        mnps = mnps + 1
      }
      if any_indel {
        indels = indels + 1
        match first_indel_len {
          Some(l) => idd.set(l, idd.get(l).unwrap_or(0) + 1)
          None => ()
        }
      }
      if any_other {
        others = others + 1
      }
    }
    if n_alt > 1 {
      multi_sites = multi_sites + 1
      if all_snp_like {
        multi_snp_sites = multi_snp_sites + 1
      }
    }
    // QUAL row: one per unique QUAL bucket ('.' bucket is keyed by -1).
    let qbin = match rec.qual {
      Some(q) => (q * 10.0).floor().to_int()
      None => -1
    }
    let row = match qual_rows.get(qbin) {
      Some(r) => r
      None => {
        let r : BcsQualRow = { snps: 0, ts1: 0, tv1: 0, indels: 0, }
        qual_rows.set(qbin, r)
        r
      }
    }
    if any_snp {
      row.snps = row.snps + 1
    }
    if any_indel {
      row.indels = row.indels + 1
    }
    // 1st-ALT transitions/transversions land in the record's QUAL bucket.
    if n_alt > 0 {
      let t = bcs_allele_ts_tv(rec.ref_seq, rec.alt[0])
      if t == 1 {
        row.ts1 = row.ts1 + 1
      } else if t == 2 {
        row.tv1 = row.tv1 + 1
      }
    }
    // DP row: keyed on the site INFO/DP value.
    match rec.info.get("DP") {
      Some(v) =>
        match bcs_parse_int(v) {
          Some(d) => dp.set(d, dp.get(d).unwrap_or(0) + 1)
          None => ()
        }
      None => ()
    }
  }
  let sb = StringBuilder()
  // SN, summary numbers.
  sb.write_string("SN\t0\tnumber of samples:\t" + samples.to_string() + "\n")
  sb.write_string("SN\t0\tnumber of records:\t" + n_records.to_string() + "\n")
  sb.write_string("SN\t0\tnumber of no-ALTs:\t" + no_alts.to_string() + "\n")
  sb.write_string("SN\t0\tnumber of SNPs:\t" + snps.to_string() + "\n")
  sb.write_string("SN\t0\tnumber of MNPs:\t" + mnps.to_string() + "\n")
  sb.write_string("SN\t0\tnumber of indels:\t" + indels.to_string() + "\n")
  sb.write_string("SN\t0\tnumber of others:\t" + others.to_string() + "\n")
  sb.write_string(
    "SN\t0\tnumber of multiallelic sites:\t" + multi_sites.to_string() + "\n",
  )
  sb.write_string(
    "SN\t0\tnumber of multiallelic SNP sites:\t" +
    multi_snp_sites.to_string() +
    "\n",
  )
  // TSTV, transitions/transversions (all ALT alleles, then 1st ALT only).
  sb.write_string(
    "TSTV\t0\t" +
    ts.to_string() +
    "\t" +
    tv.to_string() +
    "\t" +
    bcs_fmt_2f(if tv == 0 { 0.0 } else { ts.to_double() / tv.to_double() }) +
    "\t" +
    ts1.to_string() +
    "\t" +
    tv1.to_string() +
    "\t" +
    bcs_fmt_2f(if tv1 == 0 { 0.0 } else { ts1.to_double() / tv1.to_double() }) +
    "\n",
  )
  // SiS, singleton stats: without -s there is no allele count filtering, so
  // the row degenerates to the site-wide counts (repeat consistency is n/a).
  sb.write_string(
    "SiS\t0\t1\t" +
    (ts + tv).to_string() +
    "\t" +
    ts.to_string() +
    "\t" +
    tv.to_string() +
    "\t" +
    indels.to_string() +
    "\t0\t0\t" +
    indels.to_string() +
    "\n",
  )
  // AF, stats by non-reference allele frequency: without -s the frequency is
  // not estimated and all rows collapse into the 0.000000 bucket.
  sb.write_string(
    "AF\t0\t0.000000\t" +
    (ts + tv).to_string() +
    "\t" +
    ts.to_string() +
    "\t" +
    tv.to_string() +
    "\t" +
    indels.to_string() +
    "\t0\t0\t" +
    indels.to_string() +
    "\n",
  )
  // QUAL, stats by quality: '.' bucket (-1) first, then ascending bins.
  let qual_order : Array[Int32] = []
  for k in qual_rows.keys() {
    qual_order.push(k)
  }
  qual_order.sort()
  for k in qual_order {
    let r = qual_rows.get(k).unwrap()
    sb.write_string(
      "QUAL\t0\t" +
      bcs_qual_label(k) +
      "\t" +
      r.snps.to_string() +
      "\t" +
      r.ts1.to_string() +
      "\t" +
      r.tv1.to_string() +
      "\t" +
      r.indels.to_string() +
      "\n",
    )
  }
  // IDD, indel distribution keyed on the first indel ALT length.
  let idd_lens : Array[Int32] = []
  for kv in idd.keys() {
    idd_lens.push(kv)
  }
  idd_lens.sort()
  for l in idd_lens {
    sb.write_string(
      "IDD\t0\t" +
      l.to_string() +
      "\t" +
      idd.get(l).unwrap().to_string() +
      "\t0\t.\n",
    )
  }
  // ST, substitution types: all twelve SNV classes, zero rows included.
  for t in st_types {
    sb.write_string(
      "ST\t0\t" + t + "\t" + st_counts.get(t).unwrap_or(0).to_string() + "\n",
    )
  }
  // DP, depth distribution keyed on INFO/DP (genotype counts need -s).
  let dp_keys : Array[Int32] = []
  for kv in dp.keys() {
    dp_keys.push(kv)
  }
  dp_keys.sort()
  for d in dp_keys {
    let nsites = dp.get(d).unwrap()
    let frac = if n_records == 0 {
      0.0
    } else {
      nsites.to_double() * 100.0 / n_records.to_double()
    }
    sb.write_string(
      "DP\t0\t" +
      d.to_string() +
      "\t0\t0.000000\t" +
      nsites.to_string() +
      "\t" +
      bcs_fmt_6f(frac) +
      "\n",
    )
  }
  sb.to_string()
}
