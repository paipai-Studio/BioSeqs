// ============================================================================
// pysam_extra_ops — in-memory algorithms for commands that previously only
// reported "requires external data": bcftools consensus, bcftools gtcheck
// and samtools ampliconstats.
// ============================================================================

///|
fn extra_upper(c : Int32) -> Int32 {
  if c >= 'a'.to_int() && c <= 'z'.to_int() {
    c - 32
  } else {
    c
  }
}

///|
/// Case-insensitive REF check; `N` in either sequence matches any base.
fn extra_ref_matches(seq : String, off : Int32, ref_allele : String) -> Bool {
  if off < 0 || off + ref_allele.length() > seq.length() {
    return false
  }
  let n = 'N'.to_int()
  for i = 0; i < ref_allele.length(); i = i + 1 {
    let a = extra_upper(seq.unsafe_get(off + i).to_int())
    let b = extra_upper(ref_allele.unsafe_get(i).to_int())
    if a != b && a != n && b != n {
      return false
    }
  }
  true
}

///|
/// First non-reference allele index in a GT string (0 when homozygous REF,
/// missing, or malformed).
fn extra_first_alt(gt : String) -> Int32 {
  let mut cur = -1
  for i = 0; i < gt.length(); i = i + 1 {
    let c = gt.unsafe_get(i).to_int()
    if c >= '0'.to_int() && c <= '9'.to_int() {
      if cur < 0 {
        cur = 0
      }
      cur = cur * 10 + (c - '0'.to_int())
    } else if cur >= 0 {
      if cur > 0 {
        return cur
      }
      cur = -1
    }
  }
  if cur > 0 {
    cur
  } else {
    0
  }
}

///|
/// Canonical genotype: sorted allele indices joined by `/`, or "" when any
/// allele is missing (`.`) or the field is empty.
fn extra_gt_canonical(gt : String) -> String {
  let alleles : Array[Int32] = []
  let mut cur = -1
  let mut missing = false
  for i = 0; i < gt.length(); i = i + 1 {
    let c = gt.unsafe_get(i).to_int()
    if c >= '0'.to_int() && c <= '9'.to_int() {
      if cur < 0 {
        cur = 0
      }
      cur = cur * 10 + (c - '0'.to_int())
    } else if c == '.'.to_int() {
      missing = true
    } else if cur >= 0 {
      alleles.push(cur)
      cur = -1
    }
  }
  if cur >= 0 {
    alleles.push(cur)
  }
  if missing || alleles.length() == 0 {
    return ""
  }
  for i = 1; i < alleles.length(); i = i + 1 {
    let v = alleles[i]
    let mut j = i
    while j > 0 && alleles[j - 1] > v {
      alleles[j] = alleles[j - 1]
      j = j - 1
    }
    alleles[j] = v
  }
  let sb = StringBuilder()
  for i = 0; i < alleles.length(); i = i + 1 {
    if i > 0 {
      sb.write_string("/")
    }
    sb.write_string(alleles[i].to_string())
  }
  sb.to_string()
}

///|
fn extra_sorted_records(recs : Array[VcfRecord]) -> Array[VcfRecord] {
  let out = recs.copy()
  let n = out.length()
  for i = 1; i < n; i = i + 1 {
    let v = out[i]
    let mut j = i
    while j > 0 && out[j - 1].pos > v.pos {
      out[j] = out[j - 1]
      j = j - 1
    }
    out[j] = v
  }
  out
}

///|
/// Apply the sample's alleles to `seq`. Overlapping records and REF
/// mismatches are skipped (the first record in coordinate order wins).
fn extra_consensus_seq(
  seq : String,
  recs : Array[VcfRecord],
  sample : String,
) -> String {
  let ordered = extra_sorted_records(recs)
  let out = StringBuilder()
  let mut cursor = 0
  let mut consumed = 0
  for rec in ordered {
    let off = rec.pos - 1
    if off < 0 || off < consumed || off > seq.length() {
      continue
    }
    let gt = match cli_vcf_gt(rec, sample) {
      Some(g) => g
      None => ""
    }
    let allele = extra_first_alt(gt)
    if allele <= 0 || allele > rec.alt.length() {
      continue
    }
    let alt = rec.alt[allele - 1]
    if alt == "*" || alt.has_prefix("<") {
      continue
    }
    if !extra_ref_matches(seq, off, rec.ref_seq) {
      continue
    }
    let end = off + rec.ref_seq.length()
    if end > seq.length() {
      continue
    }
    out.write_string(seq[cursor:off].to_owned())
    out.write_string(alt)
    cursor = end
    consumed = end
  }
  out.write_string(seq[cursor:seq.length()].to_owned())
  out.to_string()
}

///|
fn extra_wrap_60(s : String) -> String {
  if s.length() == 0 {
    return ""
  }
  let sb = StringBuilder()
  let mut i = 0
  while i < s.length() {
    let e = if i + 60 < s.length() { i + 60 } else { s.length() }
    sb.write_string(s[i:e].to_owned())
    sb.write_string("\n")
    i = e
  }
  sb.to_string()
}

///|
/// `bcftools consensus`: apply one sample's ALT alleles to a reference FASTA.
/// Heterozygous calls use the first non-reference allele; records with missing
/// GT, symbolic ALT, unmatched REF, or overlapping coordinates are skipped.
pub fn bcftools_consensus(
  vcf : VcfFile,
  reference : String,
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
        raise PysamCliError("consensus requires a sample column in the VCF")
      }
  }
  let records = parse_fasta(reference)
  if records.length() == 0 {
    raise PysamCliError("consensus requires a non-empty reference FASTA")
  }
  let by_chrom : Map[String, Array[VcfRecord]] = Map([])
  for rec in vcf.records {
    match by_chrom.get(rec.chrom) {
      Some(arr) => arr.push(rec)
      None => by_chrom.set(rec.chrom, [rec])
    }
  }
  let sb = StringBuilder()
  for r in records {
    let name = r.name
    sb.write_string(">" + name + "\n")
    let seq = r.seq.to_string()
    let recs = match by_chrom.get(name) {
      Some(arr) => arr
      None => []
    }
    sb.write_string(extra_wrap_60(extra_consensus_seq(seq, recs, chosen)))
  }
  sb.to_string()
}

///|
fn extra_site_key(rec : VcfRecord) -> String {
  let sb = StringBuilder()
  sb.write_string(rec.chrom)
  sb.write_string(":")
  sb.write_string(rec.pos.to_string())
  sb.write_string(":")
  sb.write_string(rec.ref_seq)
  sb.write_string(":")
  for i = 0; i < rec.alt.length(); i = i + 1 {
    if i > 0 {
      sb.write_string(",")
    }
    sb.write_string(rec.alt[i])
  }
  sb.to_string()
}

///|
fn extra_sample_exists(samples : Array[String], name : String) -> Bool {
  for s in samples {
    if s == name {
      return true
    }
  }
  false
}

///|
/// `bcftools gtcheck`: pairwise genotype concordance between two VCFs.
/// Sites are matched on CHROM/POS/REF/ALT; missing genotypes are not compared.
/// `samples` selects `"query,genotype"`; defaults to the first sample of each.
pub fn bcftools_gtcheck(
  query : VcfFile,
  genotype : VcfFile,
  samples? : String,
) -> String raise PysamCliError {
  let q_samples = cli_vcf_samples(query)
  let g_samples = cli_vcf_samples(genotype)
  let (qs, gs) = match samples {
    Some(s) => {
      let parts = s.split(",").to_array()
      if parts.length() >= 2 {
        (parts[0].to_owned(), parts[1].to_owned())
      } else {
        (s, s)
      }
    }
    None =>
      (
        if q_samples.length() > 0 {
          q_samples[0]
        } else {
          raise PysamCliError("gtcheck query VCF has no samples")
        },
        if g_samples.length() > 0 {
          g_samples[0]
        } else {
          raise PysamCliError("gtcheck genotype VCF has no samples")
        },
      )
  }
  if !extra_sample_exists(q_samples, qs) {
    raise PysamCliError("Sample not found in query VCF: " + qs)
  }
  if !extra_sample_exists(g_samples, gs) {
    raise PysamCliError("Sample not found in genotype VCF: " + gs)
  }
  let index : Map[String, VcfRecord] = Map([])
  for rec in genotype.records {
    index.set(extra_site_key(rec), rec)
  }
  let mut compared = 0
  let mut discordant = 0
  let mut missing = 0
  for rec in query.records {
    let q_gt = match cli_vcf_gt(rec, qs) {
      Some(g) => g
      None => ""
    }
    let q = extra_gt_canonical(q_gt)
    if q == "" {
      missing = missing + 1
      continue
    }
    match index.get(extra_site_key(rec)) {
      None => missing = missing + 1
      Some(grec) => {
        let g_gt = match cli_vcf_gt(grec, gs) {
          Some(x) => x
          None => ""
        }
        let g = extra_gt_canonical(g_gt)
        if g == "" {
          missing = missing + 1
        } else {
          compared = compared + 1
          if q != g {
            discordant = discordant + 1
          }
        }
      }
    }
  }
  let concordant = compared - discordant
  let rate = if compared == 0 {
    1.0
  } else {
    concordant.to_double() / compared.to_double()
  }
  let sb = StringBuilder()
  sb.write_string("# gtcheck\n")
  sb.write_string(
    "# DC\t0\t0\t0\t1\tQUERY\tGENOTYPE\tCONCORDANCE\tCOMPARED\tCONCORDANT\tDISCORDANT\tMISSING\n",
  )
  sb.write_string(
    "DC\t0\t0\t0\t1\t" +
    qs +
    "\t" +
    gs +
    "\t" +
    rate.to_string() +
    "\t" +
    compared.to_string() +
    "\t" +
    concordant.to_string() +
    "\t" +
    discordant.to_string() +
    "\t" +
    missing.to_string() +
    "\n",
  )
  sb.to_string()
}

///|
fn extra_contig_id(bam : BamFile, name : String) -> Int32 {
  for i = 0; i < bam.header.references.length(); i = i + 1 {
    if bam.header.references[i].name == name {
      return i
    }
  }
  -1
}

///|
/// `samtools ampliconstats`: per-amplicon read counts, strand split, proper
/// pairs, mean depth and covered fraction over the BED intervals (BED is
/// 0-based, half-open).
pub fn samtools_ampliconstats(
  bam : BamFile,
  bed : String,
) -> String raise PysamCliError {
  let sb = StringBuilder()
  sb.write_string("# ampliconstats\n")
  sb.write_string(
    "# AMPLICON\tCHROM\tSTART\tEND\tNAME\tREADS\tFORWARD\tREVERSE\tPROPER_PAIR\tMEAN_DEPTH\tCOVERED_BASES\tLENGTH\tCOVERAGE\n",
  )
  for raw in bed.split("\n") {
    if raw.length() == 0 ||
      raw.has_prefix("#") ||
      raw.has_prefix("track") ||
      raw.has_prefix("browser") {
      continue
    }
    let cols = raw.split("\t").to_array()
    if cols.length() < 3 {
      continue
    }
    let chrom = cols[0].to_owned()
    let start = parse_int(cols[1].to_owned())
    let end = parse_int(cols[2].to_owned())
    if end <= start {
      continue
    }
    let name = if cols.length() > 3 { cols[3].to_owned() } else { "amplicon" }
    let len = end - start
    let ref_id = extra_contig_id(bam, chrom)
    let diff : Array[Int32] = Array::make(len + 1, 0)
    let mut reads = 0
    let mut forward = 0
    let mut reverse = 0
    let mut proper = 0
    if ref_id >= 0 {
      for r in bam.records {
        if r.is_unmapped() || r.ref_id != ref_id {
          continue
        }
        let rs = r.pos
        let re = r.get_end() + 1
        if rs < end && re > start {
          reads = reads + 1
          if (r.flag & 0x10) != 0 {
            reverse = reverse + 1
          } else {
            forward = forward + 1
          }
          if (r.flag & 0x2) != 0 {
            proper = proper + 1
          }
          let s = if rs > start { rs } else { start }
          let e = if re < end { re } else { end }
          if e > s {
            diff[s - start] = diff[s - start] + 1
            diff[e - start] = diff[e - start] - 1
          }
        }
      }
    }
    let mut depth = 0
    let mut total = 0
    let mut covered = 0
    for i = 0; i < len; i = i + 1 {
      depth = depth + diff[i]
      total = total + depth
      if depth > 0 {
        covered = covered + 1
      }
    }
    let mean = if len > 0 { total.to_double() / len.to_double() } else { 0.0 }
    sb.write_string(
      "AMPLICON\t" +
      chrom +
      "\t" +
      start.to_string() +
      "\t" +
      end.to_string() +
      "\t" +
      name +
      "\t" +
      reads.to_string() +
      "\t" +
      forward.to_string() +
      "\t" +
      reverse.to_string() +
      "\t" +
      proper.to_string() +
      "\t" +
      mean.to_string() +
      "\t" +
      covered.to_string() +
      "\t" +
      len.to_string() +
      "\t" +
      cli_pct(covered, len) +
      "\n",
    )
  }
  sb.to_string()
}
