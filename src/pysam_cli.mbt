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
      return (argv[1], argv[2:].to_array())
    }
    return ("", [])
  }
  (argv[0], argv[1:].to_array())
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
fn cli_flagstat_text(st : FlagstatResult) -> String {
  let sb = StringBuilder()
  sb.write_string(
    st.total.to_string() + " + " + st.secondary.to_string() + " in total\n",
  )
  sb.write_string(
    st.mapped.to_string() +
    " mapped (" +
    st.primary_mapped.to_string() +
    " primary)\n",
  )
  sb.write_string(st.paired.to_string() + " paired\n")
  sb.write_string(st.read1.to_string() + " read1\n")
  sb.write_string(st.read2.to_string() + " read2\n")
  sb.write_string(st.properly_paired.to_string() + " properly paired\n")
  sb.write_string(st.duplicates.to_string() + " duplicates\n")
  sb.to_string()
}

///|
/// Dispatch a samtools command. `argv` may start with `samtools`.
pub fn samtools_run(
  argv : Array[String],
  input : String,
) -> String raise PysamCliError {
  let (cmd, args) = cli_sub(argv)
  if cmd == "sort" {
    let bam = cli_bam(input)
    return bam_to_sam_text(bam_sort(bam))
  }
  if cmd == "view" {
    let bam = cli_bam(input)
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
    return bam_to_sam_text(bam_view(bam, filter))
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
  if cmd == "depth" {
    let bam = cli_bam(input)
    let contig = cli_value(args, "-r").unwrap_or(
      if bam.header.references.length() > 0 {
        bam.header.references[0].name
      } else {
        ""
      },
    )
    let sb = StringBuilder()
    for (pos, depth) in bam_depth(bam, contig) {
      sb.write_string(
        contig + "\t" + pos.to_string() + "\t" + depth.to_string() + "\n",
      )
    }
    return sb.to_string()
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
) -> String raise PysamCliError {
  let (cmd, args) = cli_sub(argv)
  let vcf = parse_vcf(input)
  if cmd == "view" {
    if cli_has(args, "-v") {
      match cli_value(args, "-v") {
        Some("snps") => return vcf_view_snps(vcf).to_string()
        Some("indels") => return vcf_view_indels(vcf).to_string()
        _ => ()
      }
    }
    return vcf.to_string()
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
  if cmd == "norm" {
    let mode = cli_value(args, "-m").unwrap_or("-")
    let out = if mode == "+" {
      vcf_norm_merge(vcf)
    } else {
      vcf_norm_split(vcf)
    }
    return out.to_string()
  }
  if cmd == "sort" {
    return vcf_sort(vcf).to_string()
  }
  if cmd == "query" {
    return vcf_query_basic(vcf)
  }
  if cmd == "stats" {
    let s = vcf_stats(vcf)
    return "{\"total\":" +
      s.total_records.to_string() +
      ",\"snps\":" +
      s.snps.to_string() +
      ",\"indels\":" +
      (s.insertions + s.deletions).to_string() +
      ",\"mnps\":" +
      s.mnps.to_string() +
      ",\"pass\":" +
      s.pass_records.to_string() +
      ",\"failed\":" +
      s.failed_records.to_string() +
      "}"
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
  vcf_merge(files).to_string()
}
