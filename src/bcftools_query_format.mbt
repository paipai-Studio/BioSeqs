// ============================================================================
// bcftools_query_format — `bcftools query -f FORMAT` output.
//
// Supported placeholders: %CHROM %POS %ID %REF %ALT %QUAL %FILTER %GT
// %SAMPLE %END %TYPE %INFO/<KEY> %FORMAT/<KEY>. A bracketed section `[...]`
// is repeated once per sample (samples separated by the section text as-is);
// bare tags inside brackets read the sample's FORMAT field, bare tags
// outside brackets read site INFO. `\t` / `\n` escapes are translated;
// no trailing newline is added automatically. Undefined tags raise, and
// %GT outside brackets is rejected, matching bcftools 1.21.
// ============================================================================

///|
/// Collect the ID attributes of `##INFO=` / `##FORMAT=` header lines.
fn query_header_ids(file : VcfFile, key : String) -> Map[String, Bool] {
  let ids : Map[String, Bool] = Map([])
  for mh in file.meta_headers {
    if mh.key == key {
      match mh.tags.get("ID") {
        Some(id) => ids.set(id, true)
        None => ()
      }
    }
  }
  ids
}

///|
fn query_token_ends(c : Int32) -> Bool {
  (c >= 65 && c <= 90) ||
  (c >= 97 && c <= 122) ||
  (c >= 48 && c <= 57) ||
  c == 47 ||
  c == 95 ||
  c == 46
}

///|
fn query_is_reserved(token : String) -> Bool {
  token == "CHROM" ||
  token == "POS" ||
  token == "ID" ||
  token == "REF" ||
  token == "ALT" ||
  token == "QUAL" ||
  token == "FILTER" ||
  token == "SAMPLE" ||
  token == "END" ||
  token == "TYPE" ||
  token == "INFO"
}

///|
/// Pre-validate every %-token in the format string against the header
/// definitions (bcftools errors out before printing anything).
fn query_validate(file : VcfFile, fmt : String) -> Unit raise PysamCliError {
  let info_ids = query_header_ids(file, "INFO")
  let fmt_ids = query_header_ids(file, "FORMAT")
  let mut i = 0
  let mut depth = 0
  while i < fmt.length() {
    let c = fmt.unsafe_get(i).to_int()
    if c == 91 {
      depth = depth + 1
      i = i + 1
      continue
    }
    if c == 93 {
      depth = depth - 1
      i = i + 1
      continue
    }
    if c == 92 {
      i = i + 2
      continue
    }
    if c == 37 {
      let mut j = i + 1
      while j < fmt.length() && query_token_ends(fmt.unsafe_get(j).to_int()) {
        j = j + 1
      }
      let token = fmt[i + 1:j].to_owned()
      if !query_is_reserved(token) {
        if token == "GT" {
          if depth == 0 {
            raise PysamCliError(
              "no such tag defined in the VCF header: INFO/GT. FORMAT fields must be enclosed in square brackets, e.g. \" [%GT]\"",
            )
          }
          if !fmt_ids.contains("GT") {
            raise PysamCliError(
              "no such tag defined in the VCF header: FORMAT/GT",
            )
          }
        } else if token.has_prefix("INFO/") {
          let key = token[5:token.length()].to_owned()
          if !info_ids.contains(key) {
            raise PysamCliError(
              "no such tag defined in the VCF header: INFO/" + key,
            )
          }
        } else if token.has_prefix("FORMAT/") {
          let key = token[7:token.length()].to_owned()
          if !fmt_ids.contains(key) {
            raise PysamCliError(
              "no such tag defined in the VCF header: FORMAT/" + key,
            )
          }
        } else if depth > 0 {
          if !fmt_ids.contains(token) {
            raise PysamCliError(
              "no such tag defined in the VCF header: FORMAT/" + token,
            )
          }
        } else if !info_ids.contains(token) {
          raise PysamCliError(
            "no such tag defined in the VCF header: INFO/" + token,
          )
        }
      }
      i = j
      continue
    }
    i = i + 1
  }
}

///|
/// Write one sample's value for a FORMAT field ('.' when the record lacks
/// the field or the sample).
fn query_write_fmt_value(
  sb : StringBuilder,
  rec : VcfRecord,
  sample : String,
  key : String,
) -> Unit {
  let idx = match rec.format {
    Some(f) => {
      let mut found = -1
      for i = 0; i < f.length(); i = i + 1 {
        if f[i] == key {
          found = i
          break
        }
      }
      found
    }
    None => -1
  }
  match rec.get_genotype(sample) {
    Some(vals) =>
      if idx >= 0 && idx < vals.length() {
        sb.write_string(vals[idx])
      } else {
        sb.write_string(".")
      }
    None => sb.write_string(".")
  }
}

///|
/// Sample-wide FORMAT string ("0/1:8" for GT:DP), '.' when absent.
fn query_fmt_record_str(rec : VcfRecord, sample : String) -> String {
  match rec.get_genotype(sample) {
    Some(vals) => join_str_array(vals, ":")
    None => "."
  }
}

///|
/// Fixed-order variant-type composition (SNP/MNP/INDEL/OTHER), matching the
/// `bcftools stats` ALT classification.
fn query_type_str(rec : VcfRecord) -> String {
  let mut snp = false
  let mut mnp = false
  let mut indel = false
  let mut other = false
  for a in rec.alt {
    match bcs_alt_class(rec.ref_seq, a) {
      0 => snp = true
      1 => mnp = true
      2 => indel = true
      3 => other = true
      _ => ()
    }
  }
  let parts : Array[String] = []
  if snp {
    parts.push("SNP")
  }
  if mnp {
    parts.push("MNP")
  }
  if indel {
    parts.push("INDEL")
  }
  if other {
    parts.push("OTHER")
  }
  join_str_array(parts, ",")
}

///|
fn query_token(
  sb : StringBuilder,
  token : String,
  rec : VcfRecord,
  sample : String?,
  samples : Array[String],
) -> Unit {
  if token == "CHROM" {
    sb.write_string(rec.chrom)
  } else if token == "POS" {
    sb.write_string(rec.pos.to_string())
  } else if token == "ID" {
    sb.write_string(join_str_array(rec.id, ","))
  } else if token == "REF" {
    sb.write_string(rec.ref_seq)
  } else if token == "ALT" {
    sb.write_string(join_str_array(rec.alt, ","))
  } else if token == "QUAL" {
    match rec.qual {
      Some(q) => sb.write_string(q.to_string())
      None => sb.write_string(".")
    }
  } else if token == "FILTER" {
    sb.write_string(join_str_array(rec.filter, ","))
  } else if token == "END" {
    match rec.info.get("END") {
      Some(v) =>
        match bcs_parse_int(v) {
          Some(p) => sb.write_string(p.to_string())
          None => sb.write_string(".")
        }
      None => sb.write_string((rec.pos + rec.ref_seq.length() - 1).to_string())
    }
  } else if token == "TYPE" {
    sb.write_string(query_type_str(rec))
  } else if token == "GT" {
    match sample {
      Some(s) => sb.write_string(cli_vcf_gt(rec, s).unwrap_or("."))
      None => sb.write_string(".")
    }
  } else if token == "SAMPLE" {
    match sample {
      Some(s) => sb.write_string(s)
      None => ()
    }
  } else if token.has_prefix("FORMAT/") {
    let key = token[7:token.length()].to_owned()
    match sample {
      Some(s) => query_write_fmt_value(sb, rec, s, key)
      None =>
        // bcftools renders the whole FORMAT area followed by "/KEY".
        match rec.format {
          Some(f) => {
            sb.write_string(join_str_array(f, ":"))
            let strs : Array[String] = []
            for s in samples {
              strs.push(query_fmt_record_str(rec, s))
            }
            if strs.length() > 0 {
              sb.write_string("\t" + join_str_array(strs, "\t"))
            }
            sb.write_string("/" + key)
          }
          None => sb.write_string("./" + key)
        }
    }
  } else if token.has_prefix("INFO/") {
    let key = token[5:token.length()].to_owned()
    sb.write_string(rec.info.get(key).unwrap_or("."))
  } else {
    match sample {
      Some(s) => query_write_fmt_value(sb, rec, s, token)
      None => sb.write_string(rec.info.get(token).unwrap_or("."))
    }
  }
}

///|
fn query_render_range(
  sb : StringBuilder,
  fmt : String,
  start : Int32,
  end : Int32,
  rec : VcfRecord,
  sample : String?,
  samples : Array[String],
) -> Int32 {
  let mut last = -1
  let mut i = start
  while i < end {
    let c = fmt.unsafe_get(i).to_int()
    if c == 92 && i + 1 < end {
      let n = fmt.unsafe_get(i + 1).to_int()
      if n == 116 {
        sb.write_char('\t')
        last = 9
        i = i + 2
        continue
      }
      if n == 110 {
        sb.write_char('\n')
        last = 10
        i = i + 2
        continue
      }
      sb.write_char('\\')
      last = 92
      i = i + 1
      continue
    }
    if c == 37 {
      let mut j = i + 1
      while j < end && query_token_ends(fmt.unsafe_get(j).to_int()) {
        j = j + 1
      }
      let token = fmt[i + 1:j].to_owned()
      query_token(sb, token, rec, sample, samples)
      // Keep it simple: token rendering never ends with \t or \n by itself.
      last = 0
      i = j
      continue
    }
    sb.write_char(fmt.unsafe_get(i).unsafe_to_char())
    last = c
    i = i + 1
  }
  last
}

///|
/// Render `file` with a bcftools-style format string.
pub fn vcf_query_format(
  file : VcfFile,
  fmt : String,
) -> String raise PysamCliError {
  query_validate(file, fmt)
  let samples = cli_vcf_samples(file)
  let sb = StringBuilder()
  for rec in file.records {
    let mut i = 0
    let mut seg_start = 0
    while i < fmt.length() {
      if fmt.unsafe_get(i).to_int() == 91 {
        let _ = query_render_range(sb, fmt, seg_start, i, rec, None, samples)
        let inner_start = i + 1
        let mut j = inner_start
        let mut depth = 1
        while j < fmt.length() && depth > 0 {
          let cc = fmt.unsafe_get(j).to_int()
          if cc == 91 {
            depth = depth + 1
          } else if cc == 93 {
            depth = depth - 1
          }
          j = j + 1
        }
        let inner_end = if depth == 0 { j - 1 } else { j }
        // bcftools repeats the bracket section per sample; a tab separator
        // is only inserted when the previous repetition did not already end
        // with a tab or newline.
        let mut prev_char = -1
        for k = 0; k < samples.length(); k = k + 1 {
          if k > 0 && prev_char != 9 && prev_char != 10 {
            sb.write_char('\t')
          }
          prev_char = query_render_range(
            sb,
            fmt,
            inner_start,
            inner_end,
            rec,
            Some(samples[k]),
            samples,
          )
        }
        i = j
        seg_start = i
      } else {
        i = i + 1
      }
    }
    let _ = query_render_range(
      sb,
      fmt,
      seg_start,
      fmt.length(),
      rec,
      None,
      samples,
    )
  }
  sb.to_string()
}
