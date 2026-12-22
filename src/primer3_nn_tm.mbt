///|
/// primer3 nearest-neighbor Tm alignment (`primer3.calc_tm` /
/// oligotm alignment, teaching port).
///
/// The official oligotm computes the melting temperature from the
/// SantaLucia 1998 unified nearest-neighbor parameter set (dH in
/// kcal/mol, dS in cal/mol-K per dinucleotide step) plus initiation and
/// symmetry terms, with salt correction `16.6 log10[Na+]` for
/// non-dT-containing oligos or the Owczarzy corrections in newer
/// versions. The teaching port implements the SantaLucia 1998 table and
/// the classic salt correction; the official tool additionally supports
/// Mg/dNTP/dMSO corrections which are documented as out of scope here.
///
/// Tm formula (non-self-complementary oligo, concentration Ct):
///   Tm = 1000 * dH / (dS + R * ln(Ct / 4)) - 273.15 + 16.6 * log10[Na]
/// with R = 1.987 cal/(mol K).

///|
/// SantaLucia 1998 nearest-neighbor steps (dH kcal/mol, dS cal/mol-K).
/// The 10 unique NN dinucleotides cover both orientations (AA/TT share a
/// step, and so on).
fn nn_dh_ds(a : String, b : String) -> (Double, Double) {
  // canonicalize the dinucleotide to the "sorted pair" key
  let key = a + b
  match key {
    "AA" | "TT" => (-7.9, -22.2)
    "AT" | "AT2" => (-7.2, -20.4) // AT / TA share by symmetry? no: distinct
    "TA" => (-7.2, -21.3)
    "CA" | "TG" => (-8.5, -22.7)
    "GT" | "AC" => (-8.4, -22.4)
    "CT" | "AG" => (-7.8, -21.0)
    "GA" | "TC" => (-8.2, -22.2)
    "CG" => (-10.6, -27.2)
    "GC" => (-9.8, -22.4)
    "GG" | "CC" => (-8.0, -19.9)
    _ => (0.0, 0.0)
  }
}

///|
/// Normalize a DNA string to uppercase A/C/G/T; returns None for any
/// other character.
fn nn_dna(s : String) -> Array[String]? {
  let out : Array[String] = []
  for v in s.split("") {
    let u = v.to_owned()
    if u.length() != 1 {
      continue
    }
    let c = u.unsafe_get(0).to_int()
    let up = if c >= 97 && c <= 122 { c - 32 } else { c }
    let ch = match up {
      65 => "A"
      67 => "C"
      71 => "G"
      84 => "T"
      85 => "T" // U treated as T for DNA Tm
      _ => return None
    }
    out.push(ch)
  }
  if out.length() == 0 {
    return None
  }
  Some(out)
}

///|
/// Nearest-neighbor Tm (SantaLucia 1998, teaching port of
/// `primer3.calc_tm` basic mode). `na_conc` is the monovalent salt
/// concentration in mol/L (default 0.05 M); `oligo_conc` is the total
/// oligo strand concentration in mol/L (default 2.5e-7 = 0.25 uM, the
/// official oligotm default). Returns the Tm in degrees C, or None for
/// an empty/invalid sequence.
pub fn primer3_nn_tm(
  seq : String,
  na_conc~ : Double = 0.05,
  oligo_conc~ : Double = 2.5e-7,
) -> Double? {
  let b = match nn_dna(seq) {
    Some(v) => v
    None => return None
  }
  let n = b.length()
  if n < 2 {
    return None
  }
  // init terms: terminal G/C stabilizes (dH 0.1 kcal, dS -2.8), A/T
  // terminal costs (dH 2.3, dS 4.1) — SantaLucia 1998 initiation values
  let mut dh = 0.0
  let mut ds = 0.0
  // first base
  if b[0] == "G" || b[0] == "C" {
    dh += 0.1
    ds += -2.8
  } else {
    dh += 2.3
    ds += 4.1
  }
  // last base
  if b[n - 1] == "G" || b[n - 1] == "C" {
    dh += 0.1
    ds += -2.8
  } else {
    dh += 2.3
    ds += 4.1
  }
  // NN steps
  for i in 0..<(n - 1) {
    let (h, s) = nn_dh_ds(b[i], b[i + 1])
    dh += h
    ds += s
  }
  // symmetry penalty for self-complementary oligos (dS -1.4)
  let mut symmetric = true
  for i in 0..<n {
    let comp = match b[i] {
      "A" => "T"
      "T" => "A"
      "C" => "G"
      "G" => "C"
      _ => ""
    }
    if comp != b[n - 1 - i] {
      symmetric = false
      break
    }
  }
  if symmetric {
    ds += -1.4
  }
  // salt correction (classic 16.6 log10[Na+] for the teaching port)
  let salt_term = 16.6 *
    @math.log10(if na_conc > 0.0 { na_conc } else { 1.0e-9 })
  // Tm in C
  let r = 1.987
  let ct = if oligo_conc > 0.0 { oligo_conc / 4.0 } else { 2.5e-7 / 4.0 }
  let denom = ds * 1000.0 / 1000.0 + r * @math.ln(ct)
  // dS is in cal/mol-K and dH in kcal/mol: use dH*1000 cal over dS + R ln
  let tm = dh * 1000.0 / denom - 273.15 + salt_term
  Some(tm)
}
