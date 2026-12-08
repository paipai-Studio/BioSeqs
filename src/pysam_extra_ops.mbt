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
/// `bcftools consensus -H` haplotype selection modes (case-insensitive):
/// IUPAC (default for genotype-aware runs), N = allele index from GT,
/// NpIu = index for phased and IUPAC for unphased GTs, R/A = REF/ALT in het
/// genotypes, LR/LA = longer allele with REF/ALT tie-break, SR/SA = shorter.
priv enum ConsensusHap {
  HapIupac
  HapIndex(Int32)
  HapIndexIupac(Int32)
  HapHetRef
  HapHetAlt
  HapLongerRef
  HapLongerAlt
  HapShorterRef
  HapShorterAlt
}

///|
/// Parsed FORMAT/GT: alleles in GT order, phasing flag, missing flag (any
/// `.` or malformed segment such as the empty head of `|1`).
priv struct ConsensusGt {
  alleles : Array[Int32]
  mut phased : Bool
  mut missing : Bool
}

///|
fn extra_gt_parse(gt : String) -> ConsensusGt {
  let g : ConsensusGt = { alleles: [], phased: false, missing: false, }
  if gt.length() == 0 {
    g.missing = true
    return g
  }
  if gt.contains("|") {
    g.phased = true
  }
  let sep = if gt.contains("/") {
    "/"
  } else if gt.contains("|") {
    "|"
  } else {
    ""
  }
  let parts : Array[String] = if sep == "" {
    [gt]
  } else {
    let arr : Array[String] = []
    for p in gt.split(sep) {
      arr.push(p.to_owned())
    }
    arr
  }
  for p in parts {
    if p.length() == 0 {
      g.missing = true
      continue
    }
    let mut v = 0
    let mut ok = true
    for i = 0; i < p.length(); i = i + 1 {
      let c = p.unsafe_get(i).to_int()
      if c >= '0'.to_int() && c <= '9'.to_int() {
        v = v * 10 + (c - '0'.to_int())
      } else {
        ok = false
        break
      }
    }
    if !ok {
      g.missing = true
    } else {
      g.alleles.push(v)
    }
  }
  g
}

///|
fn extra_gt_all_same(g : ConsensusGt) -> Bool {
  for i = 1; i < g.alleles.length(); i = i + 1 {
    if g.alleles[i] != g.alleles[0] {
      return false
    }
  }
  true
}

///|
/// Per-record application decision. ActNoop applies REF (no sequence
/// change, no REF check, no range consumption); ActAlt applies ALT k
/// (checked, consumed); ActIupac replaces the REF span with an equal-length
/// ambiguity string (checked, consumed).
priv enum ConsensusAction {
  ActSkip
  ActNoop
  ActAlt(Int32)
  ActIupac(String)
}

///|
/// Parse the `-H` value (case-insensitive): digits form an allele index,
/// digits + "piu" the NpIu mode, single letters R/A/I and two-letter
/// LR/LA/SR/SA the het/length modes.
fn extra_hap_parse(s : String) -> ConsensusHap raise PysamCliError {
  let sb = StringBuilder()
  for i = 0; i < s.length(); i = i + 1 {
    let c = s.unsafe_get(i).to_int()
    sb.write_char(
      (if c >= 65 && c <= 90 { c + 32 } else { c }).unsafe_to_char(),
    )
  }
  let lo = sb.to_string()
  let is_piu = lo.length() > 3 &&
    lo[lo.length() - 3:lo.length()].to_owned() == "piu"
  let num_part = if is_piu { lo[0:lo.length() - 3].to_owned() } else { lo }
  if num_part.length() > 0 {
    let mut all_digits = true
    let mut v = 0
    for i = 0; i < num_part.length(); i = i + 1 {
      let c = num_part.unsafe_get(i).to_int()
      if c >= '0'.to_int() && c <= '9'.to_int() {
        v = v * 10 + (c - '0'.to_int())
      } else {
        all_digits = false
        break
      }
    }
    if all_digits {
      if v <= 0 {
        raise PysamCliError("Expected positive integer with --haplotype")
      }
      return if is_piu { HapIndexIupac(v) } else { HapIndex(v) }
    }
  }
  if !is_piu {
    if lo == "r" {
      return HapHetRef
    }
    if lo == "a" {
      return HapHetAlt
    }
    if lo == "i" {
      return HapIupac
    }
    if lo == "lr" {
      return HapLongerRef
    }
    if lo == "la" {
      return HapLongerAlt
    }
    if lo == "sr" {
      return HapShorterRef
    }
    if lo == "sa" {
      return HapShorterAlt
    }
  }
  raise PysamCliError(
    "Could not parse \"--haplotype " +
    s +
    "\", expected number of number followed with \"pIu\"",
  )
}

///|
/// `-H N`: the allele at position N of the GT (1-based, phasing ignored).
fn extra_index_action(g : ConsensusGt, n : Int32) -> ConsensusAction {
  if n < 1 || n > g.alleles.length() {
    return ActSkip
  }
  let a = g.alleles[n - 1]
  if a == 0 {
    ActNoop
  } else {
    ActAlt(a)
  }
}

///|
fn extra_iupac_mask(m : Int32) -> Int32 {
  match m {
    1 => 65 // A
    2 => 67 // C
    4 => 71 // G
    8 => 84 // T
    3 => 77 // M = A/C
    5 => 82 // R = A/G
    6 => 83 // S = C/G
    9 => 87 // W = A/T
    10 => 89 // Y = C/T
    12 => 75 // K = G/T
    7 => 86 // V = A/C/G
    11 => 72 // H = A/C/T
    13 => 68 // D = A/G/T
    14 => 66 // B = C/G/T
    _ => 78 // N (incl. full 4-way and non-ACGT input)
  }
}

///|
/// IUPAC mode: equal-length allele sequences are combined per position into
/// ambiguity codes (GT allele set, REF included when present in the GT);
/// unequal lengths (indels) fall back to the first non-reference allele.
fn extra_iupac_action(g : ConsensusGt, rec : VcfRecord) -> ConsensusAction {
  for a in g.alleles {
    if a > 0 {
      let s = rec.alt[a - 1]
      if s == "*" || s.has_prefix("<") {
        return ActSkip
      }
    }
  }
  let mut any_nonref = false
  for a in g.alleles {
    if a > 0 {
      any_nonref = true
    }
  }
  if !any_nonref {
    return ActNoop
  }
  let seqs : Array[String] = []
  for a in g.alleles {
    seqs.push(if a == 0 { rec.ref_seq } else { rec.alt[a - 1] })
  }
  let l0 = seqs[0].length()
  let mut all_eq = true
  for i = 1; i < seqs.length(); i = i + 1 {
    if seqs[i].length() != l0 {
      all_eq = false
      break
    }
  }
  if all_eq {
    let osb = StringBuilder()
    for p = 0; p < l0; p = p + 1 {
      let mut mask = 0
      let mut bad = false
      for i = 0; i < seqs.length(); i = i + 1 {
        let c = extra_upper(seqs[i].unsafe_get(p).to_int())
        if c == 65 {
          mask = mask | 1
        } else if c == 67 {
          mask = mask | 2
        } else if c == 71 {
          mask = mask | 4
        } else if c == 84 {
          mask = mask | 8
        } else {
          bad = true
        }
      }
      if bad {
        osb.write_char('N')
      } else {
        osb.write_char(extra_iupac_mask(mask).unsafe_to_char())
      }
    }
    return ActIupac(osb.to_string())
  }
  for a in g.alleles {
    if a > 0 {
      return ActAlt(a)
    }
  }
  ActNoop
}

///|
/// Length modes LR/LA/SR/SA: candidates are REF plus the GT's ALT alleles;
/// pick the longest/shortest and break ties with REF (R modes) or the first
/// non-REF candidate (A modes). Homozygous non-ref genotypes apply their
/// allele directly.
fn extra_length_action(
  hap : ConsensusHap,
  g : ConsensusGt,
  rec : VcfRecord,
) -> ConsensusAction {
  let mut any_nonref = false
  for a in g.alleles {
    if a > 0 {
      any_nonref = true
    }
  }
  if !any_nonref {
    return ActNoop
  }
  if extra_gt_all_same(g) {
    return ActAlt(g.alleles[0])
  }
  // Candidates are the sequences of the alleles the GT actually lists:
  // allele 0 is the REF, non-zero alleles map to their ALT. A GT with no
  // 0 (e.g. 1/2) therefore has no REF candidate and ties fall to the first
  // listed candidate.
  let cands : Array[ConsensusCand] = []
  for a in g.alleles {
    let mut dup = false
    for c in cands {
      if c.allele == a {
        dup = true
      }
    }
    if !dup {
      cands.push({
        allele: a,
        seq: if a == 0 {
          rec.ref_seq
        } else {
          rec.alt[a - 1]
        },
      })
    }
  }
  let longest = match hap {
    HapLongerRef | HapLongerAlt => true
    _ => false
  }
  let prefer_alt = match hap {
    HapLongerAlt | HapShorterAlt => true
    _ => false
  }
  let mut best = cands[0].seq.length()
  for c in cands {
    if longest && c.seq.length() > best {
      best = c.seq.length()
    }
    if !longest && c.seq.length() < best {
      best = c.seq.length()
    }
  }
  let ties : Array[ConsensusCand] = []
  for c in cands {
    if c.seq.length() == best {
      ties.push(c)
    }
  }
  let mut pick : ConsensusCand? = None
  for c in ties {
    if prefer_alt && c.allele != 0 {
      pick = Some(c)
      break
    }
    if !prefer_alt && c.allele == 0 {
      pick = Some(c)
      break
    }
  }
  let chosen = match pick {
    Some(c) => c
    None => ties[0]
  }
  if chosen.allele == 0 {
    ActNoop
  } else {
    ActAlt(chosen.allele)
  }
}

///|
priv struct ConsensusCand {
  allele : Int32
  seq : String
}

///|
fn extra_hap_action(
  hap : ConsensusHap,
  g : ConsensusGt,
  rec : VcfRecord,
) -> ConsensusAction {
  if g.missing || g.alleles.length() == 0 {
    return ActSkip
  }
  for a in g.alleles {
    if a > rec.alt.length() {
      return ActSkip
    }
  }
  let mut has_ref = false
  let nonref : Array[Int32] = []
  for a in g.alleles {
    if a == 0 {
      has_ref = true
    } else {
      nonref.push(a)
    }
  }
  let hom_alt = nonref.length() > 0 && extra_gt_all_same(g)
  match hap {
    HapIndex(n) => extra_index_action(g, n)
    HapIndexIupac(n) =>
      if g.phased {
        extra_index_action(g, n)
      } else {
        extra_iupac_action(g, rec)
      }
    HapHetRef =>
      if has_ref && nonref.length() > 0 {
        ActNoop
      } else if nonref.length() == 0 {
        ActSkip
      } else if hom_alt {
        ActAlt(nonref[0])
      } else {
        ActAlt(g.alleles[g.alleles.length() - 1])
      }
    HapHetAlt =>
      if nonref.length() == 0 {
        ActSkip
      } else if has_ref || hom_alt {
        ActAlt(nonref[0])
      } else {
        ActAlt(g.alleles[g.alleles.length() - 1])
      }
    HapIupac => extra_iupac_action(g, rec)
    _ => extra_length_action(hap, g, rec)
  }
}

///|
fn extra_consensus_ref_mismatch(rec : VcfRecord) -> PysamCliError {
  PysamCliError(
    "The fasta sequence does not match the REF allele at " +
    rec.chrom +
    ":" +
    rec.pos.to_string(),
  )
}

///|
/// Apply the sample's alleles to `seq` under `hap`. Applied (checked)
/// records consume their span; overlapping later records are skipped. A
/// REF mismatch against the FASTA aborts the sequence, matching bcftools.
fn extra_consensus_seq(
  seq : String,
  recs : Array[VcfRecord],
  sample : String,
  hap : ConsensusHap,
) -> String raise PysamCliError {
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
    let g = extra_gt_parse(gt)
    let action = extra_hap_action(hap, g, rec)
    match action {
      ActSkip => continue
      ActNoop => continue
      ActAlt(k) => {
        let alt = rec.alt[k - 1]
        if alt == "*" || alt.has_prefix("<") {
          continue
        }
        if !extra_ref_matches(seq, off, rec.ref_seq) {
          raise extra_consensus_ref_mismatch(rec)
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
      ActIupac(rep) => {
        if !extra_ref_matches(seq, off, rec.ref_seq) {
          raise extra_consensus_ref_mismatch(rec)
        }
        let end = off + rec.ref_seq.length()
        if end > seq.length() {
          continue
        }
        out.write_string(seq[cursor:off].to_owned())
        out.write_string(rep)
        cursor = end
        consumed = end
      }
    }
  }
  out.write_string(seq[cursor:seq.length()].to_owned())
  out.to_string()
}

///|
/// Sample-free mode (VCF without a sample column): apply the first ALT of
/// every record regardless of genotype.
fn extra_consensus_apply_all(
  seq : String,
  recs : Array[VcfRecord],
) -> String raise PysamCliError {
  let ordered = extra_sorted_records(recs)
  let out = StringBuilder()
  let mut cursor = 0
  let mut consumed = 0
  for rec in ordered {
    let off = rec.pos - 1
    if off < 0 || off < consumed || off > seq.length() {
      continue
    }
    if rec.alt.length() == 0 {
      continue
    }
    let alt = rec.alt[0]
    if alt == "*" || alt.has_prefix("<") {
      continue
    }
    if !extra_ref_matches(seq, off, rec.ref_seq) {
      raise extra_consensus_ref_mismatch(rec)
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
/// `bcftools consensus`: apply one sample's alleles to a reference FASTA.
/// With a sample (explicitly or the first sample of the VCF) genotypes drive
/// the output: heterozygous SNVs and equal-length MNVs produce IUPAC
/// ambiguity codes by default (`-H I` / `-I`), `-H N` takes the allele at
/// position N of the GT, `-H R/A` picks REF/ALT in het genotypes,
/// `-H LR/LA/SR/SA` the longer/shorter allele with REF/ALT tie-breaks and
/// `-H NpIu` combines index-N (phased) with IUPAC (unphased). Without a
/// sample column every record's first ALT is applied. Records with missing
/// GT, symbolic ALT, unmatched REF, or overlapping coordinates are handled
/// per bcftools: REF mismatches abort with an error, applied records consume
/// their span.
pub fn bcftools_consensus(
  vcf : VcfFile,
  reference : String,
  sample? : String,
  haplotype? : String,
) -> String raise PysamCliError {
  let samples = cli_vcf_samples(vcf)
  let chosen : String? = match sample {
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
      Some(s)
    }
    None => if samples.length() > 0 { Some(samples[0]) } else { None }
  }
  let hap = match haplotype {
    Some(h) => extra_hap_parse(h)
    None => HapIupac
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
    match chosen {
      Some(s) =>
        sb.write_string(extra_wrap_60(extra_consensus_seq(seq, recs, s, hap)))
      None =>
        sb.write_string(extra_wrap_60(extra_consensus_apply_all(seq, recs)))
    }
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
pub fn samtools_ampliconstats(bam : BamFile, bed : String) -> String {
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
