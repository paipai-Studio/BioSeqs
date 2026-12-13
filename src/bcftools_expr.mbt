// ============================================================================
// bcftools_expr — expression engine for `bcftools view -i / -e`.
//
// Recursive-descent parser + evaluator over a small AST, matching the
// bcftools 1.21 filtering semantics that were verified against the real
// binary:
//   - identifiers: QUAL, POS, CHROM, REF, ID, FILTER, ALT, TYPE, N_ALT,
//     N_SAMPLES, N_MISSING, INFO/<TAG>, FMT/<TAG>, GT and bare <TAG>
//     (INFO preferred when both INFO and FORMAT define it; bcftools errors on
//     ambiguity, we resolve to INFO);
//   - operators: `>` `>=` `<` `<=` `==`/`=` `!=`, `+` `-` `*` `/`, `&&`,
//     `||`, `!` and parentheses (&& binds tighter than ||);
//   - array comparisons use bcftools' "any" semantics (any element satisfies
//     a comparison; `!=` is the negation, i.e. *no* element matches);
//   - MIN/MAX/AVG/MEAN/MEDIAN/STDDEV/SUM aggregate numeric arrays ignoring
//     missing values; ABS and STRLEN work on scalars;
//   - GT special comparisons: GT="het" / GT="hom" / GT="ref" (any sample);
//   - a missing tag (or missing array element) makes the comparison false;
//   - unparseable expressions fall back to keeping every record (the old
//     reduced-engine behaviour).
//
// This deliberately does not reuse `hts_expr.mbt` (the hts_expr.c port): that
// engine is scalar-only (no arrays, no any-semantics, no per-sample GT).
// ============================================================================

///|
/// Runtime value of an expression.
priv enum VcfExprVal {
  ENum(Double)
  EStr(String)
  ENumArr(Array[Double])
  EStrArr(Array[String])
  EMissing
}

///|
priv enum ExprAst {
  OrNode(Array[ExprAst])
  AndNode(Array[ExprAst])
  NotNode(ExprAst)
  CmpNode(String, ExprAst, ExprAst)
  AddNode(String, ExprAst, ExprAst)
  MulNode(String, ExprAst, ExprAst)
  NegNode(ExprAst)
  NumLit(Double)
  StrLit(String)
  IdNode(String, Int32?) // identifier plus optional 0-based index
  FuncNode(String, ExprAst)
}

///|
priv enum ExprTok {
  TOr
  TAnd
  TNot
  TLt
  TGt
  TLe
  TGe
  TEqEq
  TNE
  TEq
  TPlus
  TMinus
  TStar
  TSlash
  TLParen
  TRParen
  TLBrack
  TRBrack
  TComma
  TNum(Double)
  TStr(String)
  TIdent(String)
}

///|
fn expr_is_ident_start(c : Int32) -> Bool {
  (c >= 65 && c <= 90) || (c >= 97 && c <= 122) || c == 95
}

///|
fn expr_is_ident_char(c : Int32) -> Bool {
  expr_is_ident_start(c) || (c >= 48 && c <= 57)
}

///|
/// Tokenize an expression. Identifiers may contain `/` (INFO/DP, FMT/DP).
/// Returns None on malformed input (unterminated string, stray character).
fn expr_tokenize(s : String) -> Array[ExprTok]? {
  let out : Array[ExprTok] = Array(capacity=0)
  let n = s.length()
  let mut i = 0
  while i < n {
    let c = s.unsafe_get(i).to_int()
    if c == 32 || c == 9 {
      i = i + 1
      continue
    }
    if c == 124 && i + 1 < n && s.unsafe_get(i + 1).to_int() == 124 {
      out.push(TOr)
      i = i + 2
      continue
    }
    if c == 38 && i + 1 < n && s.unsafe_get(i + 1).to_int() == 38 {
      out.push(TAnd)
      i = i + 2
      continue
    }
    if c == 60 {
      if i + 1 < n && s.unsafe_get(i + 1).to_int() == 61 {
        out.push(TLe)
        i = i + 2
      } else {
        out.push(TLt)
        i = i + 1
      }
      continue
    }
    if c == 62 {
      if i + 1 < n && s.unsafe_get(i + 1).to_int() == 61 {
        out.push(TGe)
        i = i + 2
      } else {
        out.push(TGt)
        i = i + 1
      }
      continue
    }
    if c == 61 {
      if i + 1 < n && s.unsafe_get(i + 1).to_int() == 61 {
        out.push(TEqEq)
        i = i + 2
      } else {
        out.push(TEq)
        i = i + 1
      }
      continue
    }
    if c == 33 {
      if i + 1 < n && s.unsafe_get(i + 1).to_int() == 61 {
        out.push(TNE)
        i = i + 2
      } else {
        out.push(TNot)
        i = i + 1
      }
      continue
    }
    if c == 43 {
      out.push(TPlus)
      i = i + 1
      continue
    }
    if c == 45 {
      out.push(TMinus)
      i = i + 1
      continue
    }
    if c == 42 {
      out.push(TStar)
      i = i + 1
      continue
    }
    if c == 47 {
      out.push(TSlash)
      i = i + 1
      continue
    }
    if c == 40 {
      out.push(TLParen)
      i = i + 1
      continue
    }
    if c == 41 {
      out.push(TRParen)
      i = i + 1
      continue
    }
    if c == 91 {
      out.push(TLBrack)
      i = i + 1
      continue
    }
    if c == 93 {
      out.push(TRBrack)
      i = i + 1
      continue
    }
    if c == 44 {
      out.push(TComma)
      i = i + 1
      continue
    }
    if c == 39 || c == 34 {
      // Quoted string literal.
      let quote = c
      let sb = StringBuilder()
      i = i + 1
      let mut closed = false
      while i < n {
        let cc = s.unsafe_get(i).to_int()
        if cc == quote {
          closed = true
          i = i + 1
          break
        }
        sb.write_char(cc.unsafe_to_char())
        i = i + 1
      }
      if !closed {
        return None
      }
      out.push(TStr(sb.to_string()))
      continue
    }
    if c >= 48 && c <= 57 {
      let mut j = i
      let mut dot = false
      while j < n {
        let d = s.unsafe_get(j).to_int()
        if d >= 48 && d <= 57 {
          j = j + 1
        } else if d == 46 && !dot {
          dot = true
          j = j + 1
        } else {
          break
        }
      }
      match parse_double(s[i:j].to_owned()) {
        Some(v) => out.push(TNum(v))
        None => return None
      }
      i = j
      continue
    }
    if expr_is_ident_start(c) {
      let mut j = i
      while j < n && expr_is_ident_char(s.unsafe_get(j).to_int()) {
        j = j + 1
      }
      // Only INFO/ and FMT/ identifiers carry a slash suffix (INFO/DP,
      // FMT/DP); everything else leaves `/` for the arithmetic parser, so
      // `QUAL/2` parses as a division.
      let head = s[i:j]
      if (head == "INFO" || head == "FMT") &&
        j < n &&
        s.unsafe_get(j).to_int() == 47 {
        let k = j + 1
        let mut j2 = k
        while j2 < n && expr_is_ident_char(s.unsafe_get(j2).to_int()) {
          j2 = j2 + 1
        }
        if j2 > k {
          j = j2
        }
      }
      out.push(TIdent(s[i:j].to_owned()))
      i = j
      continue
    }
    return None
  }
  Some(out)
}

///|
/// Parser state: token stream plus a moving cursor.
priv struct VcfExprParser {
  toks : Array[ExprTok]
  mut pos : Int32
}

///|
fn VcfExprParser::peek(self : VcfExprParser) -> ExprTok? {
  if self.pos < self.toks.length() {
    Some(self.toks[self.pos])
  } else {
    None
  }
}

///|
fn VcfExprParser::advance(self : VcfExprParser) -> Unit {
  self.pos = self.pos + 1
}

///|
/// Parse an expression into an AST, or None when the expression cannot be
/// parsed (callers then keep every record, as the old reduced engine did).
fn vcf_expr_parse(expr : String) -> ExprAst? {
  let toks = match expr_tokenize(expr) {
    None => return None
    Some(t) => t
  }
  if toks.length() == 0 {
    return None
  }
  let p = VcfExprParser::{ toks, pos: 0, }
  match p.parse_or() {
    None => None
    Some(ast) =>
      // Trailing tokens mean the expression was malformed.
      if p.pos < p.toks.length() {
        None
      } else {
        Some(ast)
      }
  }
}

///|
fn VcfExprParser::parse_or(self : VcfExprParser) -> ExprAst? {
  let first = match self.parse_and() {
    None => return None
    Some(a) => a
  }
  let parts : Array[ExprAst] = [first]
  while self.peek() is Some(TOr) {
    self.advance()
    match self.parse_and() {
      None => return None
      Some(a) => parts.push(a)
    }
  }
  if parts.length() == 1 {
    Some(parts[0])
  } else {
    Some(OrNode(parts))
  }
}

///|
fn VcfExprParser::parse_and(self : VcfExprParser) -> ExprAst? {
  let first = match self.parse_cmp() {
    None => return None
    Some(a) => a
  }
  let parts : Array[ExprAst] = [first]
  while self.peek() is Some(TAnd) {
    self.advance()
    match self.parse_cmp() {
      None => return None
      Some(a) => parts.push(a)
    }
  }
  if parts.length() == 1 {
    Some(parts[0])
  } else {
    Some(AndNode(parts))
  }
}

///|
/// Unary `!` binds tighter than comparisons (bcftools: `!FILTER="PASS"` is
/// `(!FILTER)="PASS"`; parenthesise for `!(FILTER="PASS")`).
fn VcfExprParser::parse_unary(self : VcfExprParser) -> ExprAst? {
  if self.peek() is Some(TNot) {
    self.advance()
    match self.parse_unary() {
      None => None
      Some(a) => Some(NotNode(a))
    }
  } else if self.peek() is Some(TMinus) {
    self.advance()
    match self.parse_unary() {
      None => None
      Some(a) => Some(NegNode(a))
    }
  } else {
    self.parse_primary()
  }
}

///|
fn VcfExprParser::parse_cmp(self : VcfExprParser) -> ExprAst? {
  let lhs = match self.parse_add() {
    None => return None
    Some(a) => a
  }
  let op = match self.peek() {
    Some(TGt) => ">"
    Some(TGe) => ">="
    Some(TLt) => "<"
    Some(TLe) => "<="
    Some(TEqEq) | Some(TEq) => "=="
    Some(TNE) => "!="
    _ => ""
  }
  if op == "" {
    return Some(lhs)
  }
  self.advance()
  match self.parse_add() {
    None => None
    Some(rhs) => Some(CmpNode(op, lhs, rhs))
  }
}

///|
fn VcfExprParser::parse_add(self : VcfExprParser) -> ExprAst? {
  let lhs = match self.parse_mul() {
    None => return None
    Some(a) => a
  }
  let mut cur = lhs
  while true {
    let op = match self.peek() {
      Some(TPlus) => "+"
      Some(TMinus) => "-"
      _ => ""
    }
    if op == "" {
      break
    }
    self.advance()
    match self.parse_mul() {
      None => return None
      Some(rhs) => cur = AddNode(op, cur, rhs)
    }
  }
  Some(cur)
}

///|
fn VcfExprParser::parse_mul(self : VcfExprParser) -> ExprAst? {
  let lhs = match self.parse_unary() {
    None => return None
    Some(a) => a
  }
  let mut cur = lhs
  while true {
    let op = match self.peek() {
      Some(TStar) => "*"
      Some(TSlash) => "/"
      _ => ""
    }
    if op == "" {
      break
    }
    self.advance()
    match self.parse_unary() {
      None => return None
      Some(rhs) => cur = MulNode(op, cur, rhs)
    }
  }
  Some(cur)
}

///|
/// Aggregate/other function names recognised before an argument list.
fn expr_is_fn_name(name : String) -> Bool {
  name == "MIN" ||
  name == "MAX" ||
  name == "AVG" ||
  name == "MEAN" ||
  name == "MEDIAN" ||
  name == "STDDEV" ||
  name == "SUM" ||
  name == "ABS" ||
  name == "STRLEN"
}

///|
fn VcfExprParser::parse_primary(self : VcfExprParser) -> ExprAst? {
  match self.peek() {
    Some(TNum(v)) => {
      self.advance()
      Some(NumLit(v))
    }
    Some(TStr(s)) => {
      self.advance()
      Some(StrLit(s))
    }
    Some(TLParen) => {
      self.advance()
      let inner = self.parse_or()
      if self.peek() is Some(TRParen) {
        self.advance()
        inner
      } else {
        None
      }
    }
    Some(TIdent(name)) => {
      self.advance()
      if expr_is_fn_name(name) {
        if self.peek() is Some(TLParen) {
          self.advance()
          match self.parse_or() {
            None => None
            Some(arg) =>
              if self.peek() is Some(TRParen) {
                self.advance()
                Some(FuncNode(name, arg))
              } else {
                None
              }
          }
        } else {
          // Function name used without parentheses: treat as an identifier.
          self.parse_index(name)
        }
      } else {
        self.parse_index(name)
      }
    }
    _ => None
  }
}

///|
/// Parse an optional `[N]` index after an identifier.
fn VcfExprParser::parse_index(self : VcfExprParser, name : String) -> ExprAst? {
  if self.peek() is Some(TLBrack) {
    self.advance()
    match self.peek() {
      Some(TNum(v)) => {
        self.advance()
        if self.peek() is Some(TRBrack) {
          self.advance()
          return Some(IdNode(name, Some(v.to_int())))
        }
        None
      }
      _ => None
    }
  } else {
    Some(IdNode(name, None))
  }
}

///|
/// Classify one ALT allele the way bcftools TYPE does.
fn expr_type_of_allele(ref_seq : String, alt : String) -> String {
  if alt == "*" {
    "other"
  } else if alt == ref_seq {
    "ref"
  } else if ref_seq.length() == 1 && alt.length() == 1 {
    "snp"
  } else if ref_seq.length() == alt.length() {
    "mnp"
  } else {
    "indel"
  }
}

///|
/// Parse a scalar INFO value: numeric when possible, array when comma-
/// separated. Missing values become EMissing.
fn expr_scalar_value(raw : String) -> VcfExprVal {
  if raw == "" || raw == "." {
    return EMissing
  }
  if raw.contains(",") {
    let parts = raw.split(",").to_array()
    let nums : Array[Double] = []
    let strs : Array[String] = []
    let mut all_num = true
    for part in parts {
      match parse_double(part.to_owned()) {
        Some(v) => nums.push(v)
        None => all_num = false
      }
    }
    if all_num {
      return ENumArr(nums)
    }
    for part in parts {
      strs.push(part.to_owned())
    }
    return EStrArr(strs)
  }
  match parse_double(raw) {
    Some(v) => ENum(v)
    None => EStr(raw)
  }
}

///|
/// Convert a FORMAT sample sub-field to a numeric value, or None when
/// missing ('.', empty or non-numeric).
fn expr_sample_num(raw : String) -> Double? {
  if raw == "" || raw == "." {
    return None
  }
  parse_double(raw)
}

///|
/// Locate a FORMAT key in the record's FORMAT column (-1 when absent).
fn expr_format_index(rec : VcfRecord, key : String) -> Int32 {
  match rec.format {
    Some(keys) => {
      let mut idx = -1
      for i = 0; i < keys.length(); i = i + 1 {
        if keys[i] == key {
          idx = i
          break
        }
      }
      idx
    }
    None => -1
  }
}

///|
/// Count samples whose GT is partially or fully missing.
fn expr_count_missing_gt(rec : VcfRecord) -> Int32 {
  let gt_idx = expr_format_index(rec, "GT")
  if gt_idx < 0 {
    return 0
  }
  let mut count = 0
  for _, vals in rec.samples {
    if gt_idx >= vals.length() ||
      vals[gt_idx] == "./." ||
      vals[gt_idx] == ".|." ||
      vals[gt_idx] == "." {
      count = count + 1
    }
  }
  count
}

///|
/// Parse a GT string into its allele list, or None when missing.
fn expr_gt_alleles(gt : String) -> Array[String]? {
  if gt == "./." || gt == ".|." || gt == "." || gt == "" {
    return None
  }
  let parts = if gt.contains("|") {
    gt.split("|").to_array()
  } else {
    gt.split("/").to_array()
  }
  let out : Array[String] = []
  for part in parts {
    out.push(part.to_owned())
  }
  Some(out)
}

///|
/// Does any sample's GT match the requested class (het/hom/ref)?
fn expr_gt_matches_class(rec : VcfRecord, class : String) -> Bool {
  let gt_idx = expr_format_index(rec, "GT")
  if gt_idx < 0 {
    return false
  }
  for _, vals in rec.samples {
    if gt_idx >= vals.length() {
      continue
    }
    match expr_gt_alleles(vals[gt_idx]) {
      None => continue
      Some(alleles) => {
        if alleles.length() == 0 {
          continue
        }
        let mut all_same = true
        let mut all_ref = true
        for a in alleles {
          if a != alleles[0] {
            all_same = false
          }
          if a != "0" {
            all_ref = false
          }
        }
        let hit = if class == "hom" {
          all_same
        } else if class == "ref" {
          all_ref
        } else if class == "het" {
          !(all_same && all_ref) && !all_same
        } else {
          false
        }
        if hit {
          return true
        }
      }
    }
  }
  false
}

///|
/// Resolve a FORMAT tag across all samples (never consults INFO, so
/// `FMT/DP` stays the genotype DP even when an INFO/DP exists).
fn expr_fmt_tag(rec : VcfRecord, name : String) -> VcfExprVal? {
  let idx = expr_format_index(rec, name)
  if idx < 0 {
    return None
  }
  let nums : Array[Double] = []
  let strs : Array[String] = []
  let mut all_num = true
  let mut any = false
  for _, vals in rec.samples {
    if idx < vals.length() {
      let raw = vals[idx]
      if raw == "" || raw == "." {
        continue
      }
      any = true
      match expr_sample_num(raw) {
        Some(v) => nums.push(v)
        None => {
          all_num = false
          strs.push(raw)
        }
      }
    }
  }
  if !any {
    return Some(EMissing)
  }
  if all_num {
    return Some(ENumArr(nums))
  }
  Some(EStrArr(strs))
}

///|
/// Resolve a bare tag name: INFO when defined there, otherwise the FORMAT
/// field across all samples. Returns None when defined in neither.
fn expr_bare_tag(rec : VcfRecord, name : String) -> VcfExprVal? {
  if rec.info.contains(name) {
    return Some(expr_scalar_value(rec.info.get(name).unwrap()))
  }
  expr_fmt_tag(rec, name)
}

///|
/// Resolve an identifier (INFO/<TAG>, FMT/<TAG>, GT or bare <TAG>) to a
/// value, applying an optional 0-based index.
fn expr_eval_ident(rec : VcfRecord, name : String, idx : Int32?) -> VcfExprVal {
  let base = if name == "QUAL" {
    match rec.qual {
      Some(q) => ENum(q)
      None => EMissing
    }
  } else if name == "POS" {
    ENum(rec.pos.to_double())
  } else if name == "CHROM" {
    EStr(rec.chrom)
  } else if name == "REF" {
    EStr(rec.ref_seq)
  } else if name == "ID" {
    EStrArr(rec.id)
  } else if name == "FILTER" {
    EStrArr(rec.filter)
  } else if name == "ALT" {
    EStrArr(rec.alt)
  } else if name == "TYPE" {
    let types : Array[String] = []
    for a in rec.alt {
      types.push(expr_type_of_allele(rec.ref_seq, a))
    }
    EStrArr(types)
  } else if name == "N_ALT" {
    ENum(rec.alt.length().to_double())
  } else if name == "N_SAMPLES" {
    ENum(rec.samples.length().to_double())
  } else if name == "N_MISSING" {
    ENum(expr_count_missing_gt(rec).to_double())
  } else if name.has_prefix("INFO/") && name.length() > 5 {
    let key = name[5:name.length()].to_owned()
    match rec.info.get(key) {
      Some(raw) => expr_scalar_value(raw)
      None => EMissing
    }
  } else if name.has_prefix("FMT/") && name.length() > 4 {
    let key = name[4:name.length()].to_owned()
    match expr_fmt_tag(rec, key) {
      Some(v) => v
      None => EMissing
    }
  } else if name == "GT" {
    // GT is only meaningful inside a special comparison; standalone it
    // evaluates to missing.
    EMissing
  } else {
    match expr_bare_tag(rec, name) {
      Some(v) => v
      None => EMissing
    }
  }
  match idx {
    None => base
    Some(i) =>
      match base {
        ENumArr(a) =>
          if i >= 0 && i < a.length() {
            ENum(a[i])
          } else {
            EMissing
          }
        EStrArr(a) =>
          if i >= 0 && i < a.length() {
            EStr(a[i])
          } else {
            EMissing
          }
        // bcftools indexes a scalar tag as itself: INFO/AF[1] on a single-
        // value AF returns that value rather than missing.
        ENum(_) | EStr(_) => base
        _ => EMissing
      }
  }
}

///|
/// Aggregate a numeric array. Missing/empty arrays yield EMissing.
fn expr_aggregate(fn_name : String, vals : Array[Double]) -> VcfExprVal {
  if vals.length() == 0 {
    return EMissing
  }
  let n = vals.length()
  if fn_name == "MIN" {
    let mut m = vals[0]
    for v in vals {
      if v < m {
        m = v
      }
    }
    ENum(m)
  } else if fn_name == "MAX" {
    let mut m = vals[0]
    for v in vals {
      if v > m {
        m = v
      }
    }
    ENum(m)
  } else if fn_name == "SUM" {
    let mut s = 0.0
    for v in vals {
      s = s + v
    }
    ENum(s)
  } else if fn_name == "AVG" || fn_name == "MEAN" {
    let mut s = 0.0
    for v in vals {
      s = s + v
    }
    ENum(s / n.to_double())
  } else if fn_name == "MEDIAN" {
    let sorted = vals.copy()
    sorted.sort()
    let mid = n / 2
    if n % 2 == 1 {
      ENum(sorted[mid])
    } else {
      ENum((sorted[mid - 1] + sorted[mid]) / 2.0)
    }
  } else if fn_name == "STDDEV" {
    let mut s = 0.0
    for v in vals {
      s = s + v
    }
    let mean = s / n.to_double()
    let mut ss = 0.0
    for v in vals {
      let d = v - mean
      ss = ss + d * d
    }
    let variance = if n > 1 { ss / (n - 1).to_double() } else { 0.0 }
    ENum(variance.sqrt())
  } else {
    EMissing
  }
}

///|
/// Evaluate an AST node to a value.
fn expr_eval_val(rec : VcfRecord, ast : ExprAst) -> VcfExprVal {
  match ast {
    NumLit(v) => ENum(v)
    StrLit(s) => EStr(s)
    IdNode(name, idx) => expr_eval_ident(rec, name, idx)
    NegNode(a) =>
      match expr_eval_val(rec, a) {
        ENum(v) => ENum(-v)
        ENumArr(arr) => {
          let out : Array[Double] = []
          for v in arr {
            out.push(-v)
          }
          ENumArr(out)
        }
        _ => EMissing
      }
    AddNode(op, a, b) =>
      expr_eval_arith(op, expr_eval_val(rec, a), expr_eval_val(rec, b))
    MulNode(op, a, b) =>
      expr_eval_arith(op, expr_eval_val(rec, a), expr_eval_val(rec, b))
    FuncNode(name, arg) => {
      let v = expr_eval_val(rec, arg)
      if name == "ABS" {
        match v {
          ENum(x) => ENum(if x < 0.0 { -x } else { x })
          _ => EMissing
        }
      } else if name == "STRLEN" {
        match v {
          EStr(s) => ENum(s.length().to_double())
          EStrArr(arr) => {
            let out : Array[Double] = []
            for s in arr {
              out.push(s.length().to_double())
            }
            ENumArr(out)
          }
          _ => EMissing
        }
      } else {
        match v {
          ENum(x) => expr_aggregate(name, [x])
          ENumArr(arr) => expr_aggregate(name, arr)
          _ => EMissing
        }
      }
    }
    _ => EMissing
  }
}

///|
/// Numeric arithmetic; arrays broadcast element-wise (mismatched lengths use
/// the shorter prefix).
fn expr_eval_arith(op : String, a : VcfExprVal, b : VcfExprVal) -> VcfExprVal {
  fn apply(x : Double, y : Double) -> Double {
    if op == "+" {
      x + y
    } else if op == "-" {
      x - y
    } else if op == "*" {
      x * y
    } else if y != 0.0 {
      x / y
    } else {
      0.0
    }
  }

  if a is EMissing || b is EMissing {
    return EMissing
  }
  match a {
    ENum(x) =>
      match b {
        ENum(y) => ENum(apply(x, y))
        ENumArr(arr) => {
          let out : Array[Double] = []
          for y in arr {
            out.push(apply(x, y))
          }
          ENumArr(out)
        }
        _ => EMissing
      }
    ENumArr(arr) =>
      match b {
        ENum(y) => {
          let out : Array[Double] = []
          for x in arr {
            out.push(apply(x, y))
          }
          ENumArr(out)
        }
        ENumArr(arr2) => {
          let m = if arr.length() < arr2.length() {
            arr.length()
          } else {
            arr2.length()
          }
          let out : Array[Double] = []
          for i in 0..<m {
            out.push(apply(arr[i], arr2[i]))
          }
          ENumArr(out)
        }
        _ => EMissing
      }
    _ => EMissing
  }
}

///|
fn expr_cmp_pair(op : String, a : Double, b : Double) -> Bool {
  if op == "==" {
    a == b
  } else if op == "!=" {
    a != b
  } else if op == "<" {
    a < b
  } else if op == "<=" {
    a <= b
  } else if op == ">" {
    a > b
  } else {
    a >= b
  }
}

///|
fn expr_cmp_pair_str(op : String, a : String, b : String) -> Bool {
  if op == "==" {
    a == b
  } else if op == "!=" {
    a != b
  } else if op == "<" {
    a < b
  } else if op == "<=" {
    a <= b
  } else if op == ">" {
    a > b
  } else {
    a >= b
  }
}

///|
/// Any-pair comparison for values; `op` is one of == != < <= > >=. Missing
/// operands make the comparison false.
fn expr_any_match(op : String, a : VcfExprVal, b : VcfExprVal) -> Bool {
  if a is EMissing || b is EMissing {
    return false
  }
  // != is the negation of any-match with == (bcftools: *no* element matches).
  let probe_op = if op == "!=" { "==" } else { op }
  let hit = match a {
    ENum(x) =>
      match b {
        ENum(y) => expr_cmp_pair(probe_op, x, y)
        ENumArr(arr) => {
          let mut hit = false
          for y in arr {
            if expr_cmp_pair(probe_op, x, y) {
              hit = true
              break
            }
          }
          hit
        }
        _ => false
      }
    EStr(x) =>
      match b {
        EStr(y) => expr_cmp_pair_str(probe_op, x, y)
        EStrArr(arr) => {
          let mut hit = false
          for y in arr {
            if expr_cmp_pair_str(probe_op, x, y) {
              hit = true
              break
            }
          }
          hit
        }
        _ => false
      }
    ENumArr(arr) =>
      match b {
        ENum(y) => {
          let mut hit = false
          for x in arr {
            if expr_cmp_pair(probe_op, x, y) {
              hit = true
              break
            }
          }
          hit
        }
        ENumArr(arr2) => {
          let mut hit = false
          for x in arr {
            for y in arr2 {
              if expr_cmp_pair(probe_op, x, y) {
                hit = true
                break
              }
            }
          }
          hit
        }
        _ => false
      }
    EStrArr(arr) =>
      match b {
        EStr(y) => {
          let mut hit = false
          for x in arr {
            if expr_cmp_pair_str(probe_op, x, y) {
              hit = true
              break
            }
          }
          hit
        }
        EStrArr(arr2) => {
          let mut hit = false
          for x in arr {
            for y in arr2 {
              if expr_cmp_pair_str(probe_op, x, y) {
                hit = true
                break
              }
            }
          }
          hit
        }
        _ => false
      }
    _ => false
  }
  if op == "!=" {
    !hit
  } else {
    hit
  }
}

///|
/// Evaluate a node as a boolean (comparison results, or numeric non-zero).
fn expr_eval_bool(rec : VcfRecord, ast : ExprAst) -> Bool {
  match ast {
    OrNode(parts) => {
      for p in parts {
        if expr_eval_bool(rec, p) {
          return true
        }
      }
      false
    }
    AndNode(parts) => {
      for p in parts {
        if !expr_eval_bool(rec, p) {
          return false
        }
      }
      true
    }
    NotNode(a) => !expr_eval_bool(rec, a)
    CmpNode(op, lhs, rhs) =>
      // GT="het" / GT="hom" / GT="ref": class check across samples.
      if lhs is IdNode(name, _) && name == "GT" {
        if op == "==" || op == "!=" {
          match expr_eval_val(rec, rhs) {
            EStr(class) => {
              let hit = expr_gt_matches_class(rec, class)
              if op == "!=" {
                !hit
              } else {
                hit
              }
            }
            _ => false
          }
        } else {
          false
        }
      } else {
        expr_any_match(op, expr_eval_val(rec, lhs), expr_eval_val(rec, rhs))
      }
    _ =>
      match expr_eval_val(rec, ast) {
        ENum(v) => v != 0.0
        ENumArr(arr) => {
          let mut hit = false
          for v in arr {
            if v != 0.0 {
              hit = true
              break
            }
          }
          hit
        }
        EStr(s) => s != ""
        EStrArr(arr) => {
          let mut hit = false
          for s in arr {
            if s != "" {
              hit = true
              break
            }
          }
          hit
        }
        _ => false
      }
  }
}

///|
/// Evaluate a parsed bcftools -i/-e expression against one record.
fn vcf_expr_eval(rec : VcfRecord, ast : ExprAst) -> Bool {
  expr_eval_bool(rec, ast)
}
