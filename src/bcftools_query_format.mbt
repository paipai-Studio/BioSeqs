// ============================================================================
// bcftools_query_format — `bcftools query -f FORMAT` output.
//
// Supported placeholders: %CHROM %POS %ID %REF %ALT %QUAL %FILTER %GT
// %SAMPLE %INFO/<KEY>. A bracketed section `[...]` is repeated once per
// sample (samples separated by tabs). `\t` / `\n` escapes are translated;
// no trailing newline is added automatically.
// ============================================================================

///|
fn query_token(
  sb : StringBuilder,
  token : String,
  rec : VcfRecord,
  sample : String?,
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
  } else if token.has_prefix("INFO/") {
    let key = token[5:token.length()].to_owned()
    sb.write_string(rec.info.get(key).unwrap_or("."))
  } else {
    sb.write_string(".")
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
) -> Unit {
  let mut i = start
  while i < end {
    let c = fmt.unsafe_get(i).to_int()
    if c == 92 && i + 1 < end {
      let n = fmt.unsafe_get(i + 1).to_int()
      if n == 116 {
        sb.write_char('\t')
        i = i + 2
        continue
      }
      if n == 110 {
        sb.write_char('\n')
        i = i + 2
        continue
      }
      sb.write_char('\\')
      i = i + 1
      continue
    }
    if c == 37 {
      let mut j = i + 1
      while j < end {
        let ch = fmt.unsafe_get(j).to_int()
        if (ch >= 65 && ch <= 90) ||
          (ch >= 97 && ch <= 122) ||
          (ch >= 48 && ch <= 57) ||
          ch == 47 ||
          ch == 95 ||
          ch == 46 {
          j = j + 1
        } else {
          break
        }
      }
      let token = fmt[i + 1:j].to_owned()
      query_token(sb, token, rec, sample)
      i = j
      continue
    }
    sb.write_char(fmt.unsafe_get(i).unsafe_to_char())
    i = i + 1
  }
}

///|
/// Render `file` with a bcftools-style format string.
pub fn vcf_query_format(file : VcfFile, fmt : String) -> String {
  let samples = cli_vcf_samples(file)
  let sb = StringBuilder()
  for rec in file.records {
    let mut i = 0
    let mut seg_start = 0
    while i < fmt.length() {
      if fmt.unsafe_get(i).to_int() == 91 {
        query_render_range(sb, fmt, seg_start, i, rec, None)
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
        for k = 0; k < samples.length(); k = k + 1 {
          if k > 0 {
            sb.write_char('\t')
          }
          query_render_range(
            sb,
            fmt,
            inner_start,
            inner_end,
            rec,
            Some(samples[k]),
          )
        }
        i = j
        seg_start = i
      } else {
        i = i + 1
      }
    }
    query_render_range(sb, fmt, seg_start, fmt.length(), rec, None)
  }
  sb.to_string()
}
