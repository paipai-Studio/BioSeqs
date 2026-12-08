// ============================================================================
// pysam_cli — argv-style dispatch over the existing in-memory samtools /
// bcftools implementations.
//
// There is no filesystem or process API on this platform, so commands accept
// in-memory payloads and return in-memory results. `index` returns the raw
// index bytes (BAI/TBI); every other command returns text.
// ============================================================================

///|
pub suberror PysamCliError {
  PysamCliError(String)
}

///|
fn cli_sub(argv : Array[String]) -> (String, Array[String]) {
  if argv.length() == 0 {
    return ("", [])
  }
  if argv[0] == "samtools" || argv[0] == "bcftools" {
    if argv.length() >= 2 {
      return (argv[1], argv[2:].to_owned())
    }
    return ("", [])
  }
  (argv[0], argv[1:].to_owned())
}

///|
fn cli_value(argv : Array[String], flag : String) -> String? {
  let mut i = 0
  while i + 1 < argv.length() {
    if argv[i] == flag {
      return Some(argv[i + 1])
    }
    i = i + 1
  }
  None
}

///|
fn cli_has(argv : Array[String], flag : String) -> Bool {
  for a in argv {
    if a == flag {
      return true
    }
  }
  false
}

///|
fn cli_hex(s : String) -> Int32 {
  let mut v = 0
  for i = 0; i < s.length(); i = i + 1 {
    let c = s.unsafe_get(i).to_int()
    let d = if c >= '0'.to_int() && c <= '9'.to_int() {
      c - '0'.to_int()
    } else if c >= 'a'.to_int() && c <= 'f'.to_int() {
      c - 'a'.to_int() + 10
    } else if c >= 'A'.to_int() && c <= 'F'.to_int() {
      c - 'A'.to_int() + 10
    } else {
      0
    }
    v = v * 16 + d
  }
  v
}

///|
fn cli_int(value : String, fallback : Int32) -> Int32 {
  let v = if value.has_prefix("0x") || value.has_prefix("0X") {
    if value.length() > 2 {
      cli_hex(value[2:value.length()].to_owned())
    } else {
      0
    }
  } else {
    parse_int(value)
  }
  if v == 0 && value != "0" {
    fallback
  } else {
    v
  }
}

///|
fn cli_bam(input : String) -> BamFile raise PysamCliError {
  if input.length() >= 2 &&
    input.unsafe_get(0).to_int() == 0x1F &&
    input.unsafe_get(1).to_int() == 0x8B {
    return parse_bam_from_bgzf(input) catch {
      _ => raise PysamCliError("Cannot parse BGZF BAM")
    }
  }
  sam_to_bam(input)
}

///|
fn cli_pct(v : Int32, total : Int32) -> String {
  if total <= 0 {
    return "0.00%"
  }
  (v.to_double() * 100.0 / total.to_double()).to_string() + "%"
}

///|
/// flagstat-specific percent: exactly two decimals, and N/A when the
/// denominator is zero (matching `samtools flagstat`).
fn cli_flagstat_pct(v : Int32, total : Int32) -> String {
  if total <= 0 {
    return "N/A"
  }
  let scaled = (v.to_double() * 100.0 / total.to_double() * 100.0 + 0.5).to_int()
  let whole = scaled / 100
  let frac = scaled % 100
  let frac_str = if frac < 10 {
    "0" + frac.to_string()
  } else {
    frac.to_string()
  }
  whole.to_string() + "." + frac_str + "%"
}

///|
fn cli_flagstat_text(st : FlagstatResult) -> String {
  let sb = StringBuilder()
  let total = st.total
  sb.write_string(
    total.to_string() + " + 0 in total (QC-passed reads + QC-failed reads)\n",
  )
  sb.write_string(st.primary.to_string() + " + 0 primary\n")
  sb.write_string(st.secondary.to_string() + " + 0 secondary\n")
  sb.write_string(st.supplementary.to_string() + " + 0 supplementary\n")
  sb.write_string(st.duplicates.to_string() + " + 0 duplicates\n")
  sb.write_string(
    st.primary_duplicates.to_string() + " + 0 primary duplicates\n",
  )
  sb.write_string(
    st.mapped.to_string() +
    " + 0 mapped (" +
    cli_flagstat_pct(st.mapped, total) +
    " : N/A)\n",
  )
  sb.write_string(
    st.primary_mapped.to_string() +
    " + 0 primary mapped (" +
    cli_flagstat_pct(st.primary_mapped, total) +
    " : N/A)\n",
  )
  sb.write_string(st.paired.to_string() + " + 0 paired in sequencing\n")
  sb.write_string(st.read1.to_string() + " + 0 read1\n")
  sb.write_string(st.read2.to_string() + " + 0 read2\n")
  sb.write_string(
    st.properly_paired.to_string() +
    " + 0 properly paired (" +
    cli_flagstat_pct(st.properly_paired, st.paired) +
    " : N/A)\n",
  )
  sb.write_string(
    st.both_mapped.to_string() + " + 0 with itself and mate mapped\n",
  )
  sb.write_string(
    st.singletons.to_string() +
    " + 0 singletons (" +
    cli_flagstat_pct(st.singletons, st.paired) +
    " : N/A)\n",
  )
  sb.write_string(
    st.mate_diff_chr.to_string() + " + 0 with mate mapped to a different chr\n",
  )
  sb.write_string(
    st.mate_diff_chr_mapq5.to_string() +
    " + 0 with mate mapped to a different chr (mapQ>=5)\n",
  )
  sb.to_string()
}

///|
/// `samtools consensus -m simple` subset: per covered reference position the
/// dominant base (A/C/G/T votes, N bases excluded) is called when it reaches
/// the 75%% call fraction (`-c 0.75`), otherwise N. Soft-clipped bases are
/// ignored, insertions are shown inline (default `--show-ins yes`), deletions
/// are not rendered (`--show-del no`), reference skips stay N and reverse-
/// strand reads contribute their SEQ bytes unchanged. Each FASTA entry spans
/// from the first covered position to the last one of its contig.
pub fn samtools_consensus_fasta(bam : BamFile) -> String {
  let out = StringBuilder()
  let nref = bam.header.references.length()
  let mut ci = 0
  while ci < nref {
    let contig = bam.header.references[ci]
    let ln = contig.length
    let ca : Array[Int32] = []
    let cc : Array[Int32] = []
    let cg : Array[Int32] = []
    let ct : Array[Int32] = []
    let mut i = 0
    while i < ln {
      ca.push(0)
      cc.push(0)
      cg.push(0)
      ct.push(0)
      i = i + 1
    }
    // Inserted bases keyed by the reference index they follow (0-based, the
    // rp value right after the preceding M run).
    let ins_at : Array[(Int32, String)] = []
    // Deletion votes per reference position: they dilute the call fraction
    // at positions other reads still cover, and a deletion with no base
    // votes at all is not rendered at all (--show-del no).
    let del_at : Array[(Int32, Int32)] = []
    let mut right = 0
    let mut left = -1
    for r in bam.records {
      if r.ref_id == ci && !r.is_unmapped() {
        if left < 0 || r.pos < left {
          left = r.pos
        }
        let mut rp = r.pos
        let mut qp = 0
        let mut k = 0
        while k < r.cigar.length() {
          let e = r.cigar[k]
          let l = e.length
          if e.op == BamCigarOp::Match ||
            e.op == BamCigarOp::Equal ||
            e.op == BamCigarOp::Diff {
            let mut z = 0
            while z < l {
              let rp_idx = rp + z
              let qp_idx = qp + z
              if rp_idx >= 0 && rp_idx < ln && rp_idx + 1 > right {
                right = rp_idx + 1
              }
              if rp_idx >= 0 &&
                rp_idx < ln &&
                qp_idx < r.qual.length() &&
                r.qual.unsafe_get(qp_idx).to_int() - 33 >= 5 {
                let b = r.seq.unsafe_get(qp_idx).to_int() & 0xFF
                if b == 65 {
                  ca[rp_idx] = ca[rp_idx] + 1
                } else if b == 67 {
                  cc[rp_idx] = cc[rp_idx] + 1
                } else if b == 71 {
                  cg[rp_idx] = cg[rp_idx] + 1
                } else if b == 84 {
                  ct[rp_idx] = ct[rp_idx] + 1
                }
              }
              z = z + 1
            }
            rp = rp + l
            qp = qp + l
          } else if e.op == BamCigarOp::Insert {
            let sb = StringBuilder()
            let mut z = 0
            while z < l {
              sb.write_char(r.seq.unsafe_get(qp + z).unsafe_to_char())
              z = z + 1
            }
            ins_at.push((rp, sb.to_string()))
            qp = qp + l
          } else if e.op == BamCigarOp::Delete {
            let mut z = 0
            while z < l {
              if rp + z < ln {
                del_at.push((rp + z, 1))
              }
              z = z + 1
            }
            rp = rp + l
          } else if e.op == BamCigarOp::Skip {
            rp = rp + l
          } else if e.op == BamCigarOp::SoftClip {
            qp = qp + l
          }
          k = k + 1
        }
      }
    }
    out.write_string(">")
    out.write_string(contig.name)
    out.write_string("\n")
    let seq = StringBuilder()
    let mut ins_idx = 0
    let mut del_idx = 0
    let mut i = if left < 0 { 0 } else { left }
    while i < right {
      let base_cov = ca[i] + cc[i] + cg[i] + ct[i]
      let mut dels = 0
      while del_idx < del_at.length() && del_at[del_idx].0 == i {
        dels = dels + del_at[del_idx].1
        del_idx = del_idx + 1
      }
      if base_cov == 0 && dels > 0 {
        // Deletion with no base votes: not rendered (--show-del no).
        // Inline insertions anchored right after a skipped deletion still
        // belong to the following read position, so none are consumed here.
        i = i + 1
        continue
      }
      let cov = base_cov + dels
      if cov == 0 {
        seq.write_char('N')
      } else {
        let mut best = -1
        let mut bb = 78
        if ca[i] > best {
          best = ca[i]
          bb = 65
        }
        if cc[i] > best {
          best = cc[i]
          bb = 67
        }
        if cg[i] > best {
          best = cg[i]
          bb = 71
        }
        if ct[i] > best {
          best = ct[i]
          bb = 84
        }
        // Simple-mode call fraction (-c 0.75): the dominant base must hold
        // at least three quarters of the votes (deletions dilute), else N.
        if best * 4 >= cov * 3 {
          seq.write_char(bb.to_uint16().unsafe_to_char())
        } else {
          seq.write_char('N')
        }
      }
      // Inline insertions anchored after this reference position.
      while ins_idx < ins_at.length() && ins_at[ins_idx].0 == i + 1 {
        seq.write_string(ins_at[ins_idx].1)
        ins_idx = ins_idx + 1
      }
      i = i + 1
    }
    out.write_string(seq.to_string())
    out.write_string("\n")
    ci = ci + 1
  }
  out.to_string()
}

///|
fn cli_vcf_samples(vcf : VcfFile) -> Array[String] {
  match vcf.fixed_header {
    Some(h) => {
      let out : Array[String] = []
      let mut i = 9
      while i < h.columns.length() {
        out.push(h.columns[i])
        i = i + 1
      }
      out
    }
    None => []
  }
}

///|
fn cli_vcf_gt(rec : VcfRecord, sample : String) -> String? {
  let fmt = match rec.format {
    Some(f) => f
    None => return None
  }
  let mut gt_idx = -1
  for i = 0; i < fmt.length(); i = i + 1 {
    if fmt[i] == "GT" {
      gt_idx = i
      break
    }
  }
  if gt_idx < 0 {
    return None
  }
  match rec.get_genotype(sample) {
    Some(vals) => if gt_idx < vals.length() { Some(vals[gt_idx]) } else { None }
    None => None
  }
}

///|
fn cli_gt_homozygous(gt : String) -> Bool {
  let sep = if gt.contains("/") { "/" } else { "|" }
  let parts = gt.split(sep).to_array()
  if parts.length() < 2 {
    return false
  }
  let a = parts[0].to_owned()
  let b = parts[1].to_owned()
  a != "." && a != "" && a == b
}

///|
fn cli_roh_text(vcf : VcfFile) -> String {
  let sb = StringBuilder()
  for sample in cli_vcf_samples(vcf) {
    let mut chrom = ""
    let mut start = 0
    let mut end = 0
    let mut n = 0
    for rec in vcf.records {
      let gt = match cli_vcf_gt(rec, sample) {
        Some(g) => g
        None => ""
      }
      let hom = gt != "" && cli_gt_homozygous(gt)
      if hom {
        if n > 0 && chrom == rec.chrom {
          end = rec.pos
          n = n + 1
        } else {
          if n > 0 {
            sb.write_string(
              sample +
              "\t" +
              chrom +
              "\t" +
              start.to_string() +
              "\t" +
              end.to_string() +
              "\t" +
              n.to_string() +
              "\n",
            )
          }
          chrom = rec.chrom
          start = rec.pos
          end = rec.pos
          n = 1
        }
      } else if n > 0 {
        sb.write_string(
          sample +
          "\t" +
          chrom +
          "\t" +
          start.to_string() +
          "\t" +
          end.to_string() +
          "\t" +
          n.to_string() +
          "\n",
        )
        n = 0
      }
    }
    if n > 0 {
      sb.write_string(
        sample +
        "\t" +
        chrom +
        "\t" +
        start.to_string() +
        "\t" +
        end.to_string() +
        "\t" +
        n.to_string() +
        "\n",
      )
    }
  }
  sb.to_string()
}

///|
/// Dispatch a samtools command. `argv` may start with `samtools`.
pub fn samtools_run(
  argv : Array[String],
  input : String,
  bed? : String,
  inputs? : Array[String],
  header? : String,
  reference? : String,
) -> String raise PysamCliError {
  let (cmd, args) = cli_sub(argv)
  if cmd == "mpileup" {
    let bam = cli_bam(input)
    let region = cli_value(args, "-r").unwrap_or(
      if bam.header.references.length() > 0 {
        bam.header.references[0].name
      } else {
        ""
      },
    )
    let (chrom, start, end) = match region.find(":") {
      Some(_) => vcf_view_parse_region(region)
      None => (region, 1, 0)
    }
    let ref_text = match reference {
      Some(r) => r
      None => ""
    }
    // samtools mpileup: -q skips alignments with a smaller mapping quality
    // (default 0), -Q skips bases with a smaller base quality (default 13).
    let min_mq = cli_value(args, "-q").map(fn(v) { cli_int(v, 0) }).unwrap_or(0)
    let min_bq = cli_value(args, "-Q")
      .map(fn(v) { cli_int(v, 13) })
      .unwrap_or(13)
    return samtools_mpileup_text(
      bam,
      chrom,
      start,
      end,
      mpileup_ref_for(ref_text, chrom),
      min_mq~,
      min_base_quality=min_bq,
    )
  }
  if cmd == "fixmate" {
    return bam_to_sam_text(bam_fixmate(cli_bam(input)))
  }
  if cmd == "markdup" {
    return bam_to_sam_text(bam_markdup(cli_bam(input)))
  }
  if cmd == "reheader" {
    let new_header = match header {
      Some(h) => h
      None =>
        raise PysamCliError(
          "reheader requires a SAM header payload (pass header=...)",
        )
    }
    return bam_to_sam_text(
      bam_reheader(cli_bam(input), bam_parse_sam_header(new_header)),
    )
  }
  if cmd == "merge" {
    let payloads = match inputs {
      Some(v) => v
      None =>
        raise PysamCliError(
          "merge requires multiple payloads (pass inputs=...)",
        )
    }
    // samtools merge performs a k-way coordinate merge; records from all inputs
    // are returned in coordinate order (unlike `samtools cat`, plain concat).
    // Header/reference consistency is validated like the real samtools.
    let bams : Array[BamFile] = Array(capacity=payloads.length())
    for p in payloads {
      bams.push(cli_bam(p))
    }
    return bam_to_sam_text(
      bam_merge_sorted_safe(bams) catch {
        BamError(msg) => raise PysamCliError(msg)
      },
    )
  }
  if cmd == "cat" {
    let payloads = match inputs {
      Some(v) => v
      None =>
        raise PysamCliError("cat requires multiple payloads (pass inputs=...)")
    }
    return samtools_merge_inputs(payloads)
  }
  if cmd == "subsample" {
    let fraction = match cli_value(args, "-s") {
      Some(v) => parse_double(v).unwrap_or(0.5)
      None => 0.5
    }
    if fraction < 0.0 || fraction > 1.0 {
      raise PysamCliError("subsample fraction must be in [0, 1]")
    }
    return bam_to_sam_text(bam_subsample(cli_bam(input), fraction))
  }
  if cmd == "coverage" {
    return samtools_coverage_text(cli_bam(input), cli_value(args, "-r"))
  }
  if cmd == "bedcov" {
    let bed_text = match bed {
      Some(b) => b
      None =>
        raise PysamCliError("bedcov requires a BED payload (pass bed=...)")
    }
    return samtools_bedcov_text(cli_bam(input), bed_text)
  }
  if cmd == "sort" {
    let bam = cli_bam(input)
    if cli_has(args, "-n") {
      return bam_to_sam_text(bam_sort_by_name(bam))
    }
    match cli_value(args, "-t") {
      Some(tag) => return bam_to_sam_text(bam_sort_by_tag(bam, tag))
      None => ()
    }
    return bam_to_sam_text(bam_sort(bam))
  }
  if cmd == "split" {
    return bam_split_by_rg(cli_bam(input))
  }
  if cmd == "view" {
    let mut bam = cli_bam(input)
    if cli_has(args, "-L") {
      let bed_text = match bed {
        Some(b) => b
        None =>
          raise PysamCliError("view -L requires a BED payload (pass bed=...)")
      }
      bam = bam_filter_bed(bam, bed_text)
    }
    let mut filter : BamViewFilter = {
      require_flags: 0,
      exclude_flags: 0,
      min_mapq: 0,
      contig: None,
      region_start: None,
      region_end: None,
      read_group: None,
    }
    match cli_value(args, "-q") {
      Some(v) =>
        filter = BamViewFilter::{
          require_flags: filter.require_flags,
          exclude_flags: filter.exclude_flags,
          min_mapq: cli_int(v, 0),
          contig: filter.contig,
          region_start: filter.region_start,
          region_end: filter.region_end,
          read_group: filter.read_group,
        }
      None => ()
    }
    match cli_value(args, "-f") {
      Some(v) =>
        filter = BamViewFilter::{
          require_flags: cli_int(v, 0),
          exclude_flags: filter.exclude_flags,
          min_mapq: filter.min_mapq,
          contig: filter.contig,
          region_start: filter.region_start,
          region_end: filter.region_end,
          read_group: filter.read_group,
        }
      None => ()
    }
    match cli_value(args, "-F") {
      Some(v) =>
        filter = BamViewFilter::{
          require_flags: filter.require_flags,
          exclude_flags: cli_int(v, 0),
          min_mapq: filter.min_mapq,
          contig: filter.contig,
          region_start: filter.region_start,
          region_end: filter.region_end,
          read_group: filter.read_group,
        }
      None => ()
    }
    let out_bam = bam_view(bam, filter)
    if cli_has(args, "-c") {
      return out_bam.records.length().to_string() + "\n"
    }
    if cli_has(args, "-b") {
      return out_bam.to_bgzf_bytes() catch {
        _ => raise PysamCliError("Cannot write BGZF BAM")
      }
    }
    if cli_has(args, "-C") {
      return bam_to_cram(out_bam).to_cram_bytes()
    }
    if cli_has(args, "-H") {
      return bam_header_to_sam_text(out_bam)
    }
    if cli_has(args, "-h") {
      return bam_to_sam_text(out_bam)
    }
    return bam_to_sam_records_text(out_bam)
  }
  if cmd == "consensus" {
    return samtools_consensus_fasta(cli_bam(input))
  }
  if cmd == "flagstat" {
    return cli_flagstat_text(cli_bam(input).flagstat())
  }
  if cmd == "idxstats" {
    let bam = cli_bam(input)
    let sb = StringBuilder()
    for row in bam.idxstats() {
      sb.write_string(
        row.ref_name +
        "\t" +
        row.ref_length.to_string() +
        "\t" +
        row.mapped.to_string() +
        "\t" +
        row.unmapped.to_string() +
        "\n",
      )
    }
    return sb.to_string()
  }
  if cmd == "astats" {
    let bam = cli_bam(input)
    let sb = StringBuilder()
    sb.write_string("# astats\n")
    for row in bam.idxstats() {
      sb.write_string(
        row.ref_name +
        "\t" +
        row.ref_length.to_string() +
        "\t" +
        row.mapped.to_string() +
        "\t" +
        row.unmapped.to_string() +
        "\n",
      )
    }
    return sb.to_string()
  }
  if cmd == "ampliconstats" {
    let bed_text = match bed {
      Some(b) => b
      None =>
        raise PysamCliError(
          "ampliconstats requires a BED amplicon payload (pass bed=...)",
        )
    }
    return samtools_ampliconstats(cli_bam(input), bed_text)
  }
  if cmd == "depth" {
    let bam = cli_bam(input)
    let contig = cli_value(args, "-r").unwrap_or(
      if bam.header.references.length() > 0 {
        bam.header.references[0].name
      } else {
        ""
      },
    )
    let bed_text = match bed {
      Some(b) => b
      None => ""
    }
    return samtools_depth_text(bam, contig, cli_has(args, "-a"), bed_text)
  }
  if cmd == "index" {
    return serialize_bai(build_bai_from_bgzf(input)) catch {
      _ => raise PysamCliError("Cannot build BAI index")
    }
  }
  if cmd == "faidx" {
    return write_fai(build_fai(input))
  }
  if cmd == "dict" {
    let index = build_fai(input)
    let sb = StringBuilder()
    sb.write_string("@HD\tVN:1.6\tSO:unsorted\n")
    for name in index.get_names() {
      match index.get_record(name) {
        Some(r) =>
          sb.write_string(
            "@SQ\tSN:" + name + "\tLN:" + r.length.to_string() + "\n",
          )
        None => ()
      }
    }
    return sb.to_string()
  }
  if cmd == "quickcheck" {
    let r = bam_quickcheck(input)
    return if r.is_valid { "OK" } else { "FAIL: " + r.error_message }
  }
  if cmd == "fastq" {
    let bam = cli_bam(input)
    return bam_fastq(bam) catch {
      _ => raise PysamCliError("Cannot convert BAM to FASTQ")
    }
  }
  if cmd == "addreplacerg" {
    let bam = cli_bam(input)
    let rg = cli_value(args, "-r").unwrap_or("")
    return bam_to_sam_text(bam_addrg(bam, rg))
  }
  raise PysamCliError("Unsupported samtools subcommand: " + cmd)
}

///|
/// Dispatch a bcftools command. `argv` may start with `bcftools`.
pub fn bcftools_run(
  argv : Array[String],
  input : String,
  reference? : String,
  second? : String,
  annotation? : String,
  inputs? : Array[String],
  regions? : String,
  bed? : String,
  header? : String,
) -> String raise PysamCliError {
  let (cmd, args) = cli_sub(argv)
  let vcf = parse_vcf(input)
  if cmd == "convert" {
    return vcf_to_bcf_bytes(vcf)
  }
  if cmd == "merge" {
    let payloads = match inputs {
      Some(v) => v
      None =>
        raise PysamCliError(
          "merge requires multiple payloads (pass inputs=...)",
        )
    }
    return bcftools_merge_inputs(payloads)
  }
  if cmd == "reheader" {
    let new_header = match header {
      Some(h) => h
      None =>
        raise PysamCliError(
          "reheader requires a VCF header payload (pass header=...)",
        )
    }
    return vcf_reheader(vcf, new_header).to_string()
  }
  if cmd == "concat" {
    let payloads = match inputs {
      Some(v) => v
      None =>
        raise PysamCliError(
          "concat requires multiple payloads (pass inputs=...)",
        )
    }
    let files : Array[VcfFile] = []
    for p in payloads {
      files.push(parse_vcf(p))
    }
    return vcf_concat(files).to_string()
  }
  if cmd == "isec" {
    let other = match second {
      Some(s) => s
      None =>
        raise PysamCliError(
          "isec requires a second VCF payload (pass second=...)",
        )
    }
    let other_vcf = parse_vcf(other)
    let result = if cli_has(args, "-C") {
      vcf_isec_complement(vcf, other_vcf)
    } else if cli_has(args, "-c") {
      vcf_isec_complement(other_vcf, vcf)
    } else {
      vcf_isec(vcf, other_vcf)
    }
    return result.to_string()
  }
  if cmd == "view" {
    let mut out = vcf
    if cli_has(args, "-v") {
      match cli_value(args, "-v") {
        Some("snps") => out = vcf_view_snps(out)
        Some("indels") => out = vcf_view_indels(out)
        _ => ()
      }
    }
    match cli_value(args, "-r") {
      Some(r) => out = vcf_view_select_region(out, r)
      None => ()
    }
    if cli_has(args, "-R") {
      let regions_text = match regions {
        Some(r) => r
        None =>
          raise PysamCliError(
            "view -R requires a region-list payload (pass regions=...)",
          )
      }
      out = vcf_view_select_regions(out, regions_text)
    }
    match cli_value(args, "-s") {
      Some(s) => out = vcf_view_select_samples(out, s)
      None => ()
    }
    match cli_value(args, "-i") {
      Some(e) => out = vcf_view_filter_expr(out, e, true)
      None => ()
    }
    match cli_value(args, "-e") {
      Some(e) => out = vcf_view_filter_expr(out, e, false)
      None => ()
    }
    return out.to_string()
  }
  if cmd == "filter" {
    let mut filtered = vcf
    match cli_value(args, "-q") {
      Some(v) =>
        filtered = vcf_filter_min_qual(filtered, cli_int(v, 0).to_double())
      None => ()
    }
    if cli_has(args, "-i") || cli_has(args, "-e") {
      filtered = vcf_filter_pass_only(filtered)
    }
    return filtered.to_string()
  }
  if cmd == "annotate" {
    let spec = cli_value(args, "-c").unwrap_or("INFO/ANN")
    let key = if spec.has_prefix("INFO/") {
      spec[5:spec.length()].to_owned()
    } else {
      spec
    }
    let result = match second {
      Some(src) => vcf_annotate_info_from_vcf(vcf, parse_vcf(src), key)
      None => {
        let bed_text = match bed {
          Some(b) => b
          None =>
            raise PysamCliError(
              "annotate requires an annotation payload (pass second= for VCF or bed= for BED)",
            )
        }
        vcf_annotate_info_from_bed(vcf, bed_text, key)
      }
    }
    return result.to_string()
  }
  if cmd == "norm" {
    let mode = cli_value(args, "-m").unwrap_or("-")
    let mut out = if mode == "+" {
      vcf_norm_merge(vcf)
    } else {
      vcf_norm_split(vcf)
    }
    if cli_has(args, "-f") {
      let ref_text = match reference {
        Some(r) => r
        None =>
          raise PysamCliError(
            "norm -f requires a reference FASTA payload (pass reference=...)",
          )
      }
      out = vcf_norm_check_ref(out, ref_text)
    }
    return out.to_string()
  }
  if cmd == "sort" {
    return vcf_sort(vcf).to_string()
  }
  if cmd == "roh" {
    return cli_roh_text(vcf)
  }
  if cmd == "csq" {
    let ref_text = match reference {
      Some(r) => r
      None =>
        raise PysamCliError(
          "csq requires a reference FASTA payload (pass reference=...)",
        )
    }
    let annot = match annotation {
      Some(a) => a
      None =>
        raise PysamCliError(
          "csq requires a GFF3 annotation payload (pass annotation=...)",
        )
    }
    let sample_arg = cli_value(args, "-s")
    // bcftools csq -p a: assign unphased heterozygous ALTs to haplotype 1 so
    // they are evaluated jointly with the other haplotype variants.
    let phase_a = match cli_value(args, "-p") {
      Some(v) => v == "a"
      None => false
    }
    return match sample_arg {
      Some(s) => bcftools_csq(vcf, ref_text, annot, sample=s, phase_a~)
      None => bcftools_csq(vcf, ref_text, annot, phase_a~)
    }
  }
  if cmd == "consensus" {
    let ref_text = match reference {
      Some(r) => r
      None =>
        raise PysamCliError(
          "consensus requires a reference FASTA payload (pass reference=...)",
        )
    }
    let sample_arg = cli_value(args, "-s")
    return match sample_arg {
      Some(s) => bcftools_consensus(vcf, ref_text, sample=s)
      None => bcftools_consensus(vcf, ref_text)
    }
  }
  if cmd == "gtcheck" {
    let other = match second {
      Some(s) => s
      None =>
        raise PysamCliError(
          "gtcheck requires a second VCF payload (pass second=...)",
        )
    }
    let other_vcf = parse_vcf(other)
    let samples_arg = cli_value(args, "-s")
    return match samples_arg {
      Some(s) => bcftools_gtcheck(vcf, other_vcf, samples=s)
      None => bcftools_gtcheck(vcf, other_vcf)
    }
  }
  if cmd == "query" {
    match cli_value(args, "-f") {
      Some(fmt) => return vcf_query_format(vcf, fmt)
      None => return vcf_query_basic(vcf)
    }
  }
  if cmd == "stats" {
    let s = vcf_stats(vcf)
    let samples = cli_vcf_samples(vcf).length()
    let indels = s.insertions + s.deletions
    // vcf_stats counts only biallelic SNPs/types; bcftools reports the full SN
    // set, so compute the remaining counters (and multiallelic SNPs) here.
    let mut snps = s.snps
    let mut no_alts = 0
    let mut others = 0
    let mut multi_sites = 0
    let mut multi_snp_sites = 0
    for rec in vcf.records {
      let n_alt = rec.alt.length()
      let ref_only = n_alt == 0 ||
        (n_alt == 1 && (rec.alt[0] == "." || rec.alt[0] == rec.ref_seq))
      if ref_only {
        no_alts = no_alts + 1
      }
      let mut all_single = n_alt > 0
      for i = 0; i < n_alt; i = i + 1 {
        let a = rec.alt[i]
        if a.length() != 1 || a == "." || a == rec.ref_seq {
          all_single = false
        }
      }
      let is_snp_like = rec.ref_seq.length() == 1 && all_single
      let is_mnp_like = !is_snp_like &&
        rec.ref_seq.length() > 1 &&
        n_alt > 0 &&
        rec.alt[0].length() == rec.ref_seq.length() &&
        rec.alt[0] != rec.ref_seq
      if n_alt > 1 {
        multi_sites = multi_sites + 1
        if is_snp_like {
          multi_snp_sites = multi_snp_sites + 1
          snps = snps + 1
        }
      }
      if !ref_only &&
        !is_snp_like &&
        !is_mnp_like &&
        !rec.is_insertion() &&
        !rec.is_deletion() {
        others = others + 1
      }
    }
    let sb = StringBuilder()
    sb.write_string("SN\t0\tnumber of samples:\t" + samples.to_string() + "\n")
    sb.write_string(
      "SN\t0\tnumber of records:\t" + s.total_records.to_string() + "\n",
    )
    sb.write_string("SN\t0\tnumber of no-ALTs:\t" + no_alts.to_string() + "\n")
    sb.write_string("SN\t0\tnumber of SNPs:\t" + snps.to_string() + "\n")
    sb.write_string("SN\t0\tnumber of MNPs:\t" + s.mnps.to_string() + "\n")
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
    sb.write_string(
      "SN\t0\tnumber of PASS:\t" + s.pass_records.to_string() + "\n",
    )
    sb.write_string(
      "SN\t0\tnumber of FAIL:\t" + s.failed_records.to_string() + "\n",
    )
    return sb.to_string()
  }
  if cmd == "index" {
    let bgzf = tabix_compress(input) catch {
      _ => raise PysamCliError("Cannot compress VCF")
    }
    return tabix_index(bgzf) catch {
      _ => raise PysamCliError("Cannot index VCF")
    }
  }
  if cmd == "head" {
    let n = cli_int(cli_value(args, "-n").unwrap_or("10"), 10)
    let lines = vcf.to_string().split("\n").to_array()
    let sb = StringBuilder()
    let mut i = 0
    while i < lines.length() && i < n {
      sb.write_string(lines[i].to_owned() + "\n")
      i = i + 1
    }
    return sb.to_string()
  }
  raise PysamCliError("Unsupported bcftools subcommand: " + cmd)
}

///|
/// Pysam `samtools merge` over multiple in-memory SAM/BAM payloads.
pub fn samtools_merge_inputs(
  inputs : Array[String],
) -> String raise PysamCliError {
  let bams : Array[BamFile] = Array(capacity=inputs.length())
  for input in inputs {
    bams.push(cli_bam(input))
  }
  bam_to_sam_text(bam_merge(bams))
}

///|
/// Pysam `bcftools merge` over multiple in-memory VCF payloads.
pub fn bcftools_merge_inputs(inputs : Array[String]) -> String {
  let files : Array[VcfFile] = Array(capacity=inputs.length())
  for input in inputs {
    files.push(parse_vcf(input))
  }
  vcf_merge_samples(files).to_string()
}
