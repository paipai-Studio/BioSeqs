/// web_api.mbt — Web/API 化: 结构解析、比对、可视化封装成 HTTP 服务.
///
/// BioSeqs 是纯库 (无 socket 监听); 本模块提供**传输无关**的 HTTP 服务核心:
/// 原始请求文本进 → 原始响应文本出 (`handle_raw`), 真实网络栈 (WASM host /
/// JS fetch 事件 / native listener) 由宿主提供并桥接到该入口 — 与仓库既定的
/// 注入式 fetch 客户端惯例互为镜像.
///
/// 三大能力域 + 轨迹域的端点 (内存结构库, ID 引用):
///
/// 1. 解析域: POST /api/structures (上传 PDB 文本) → GET /api/structures/
///    {id} 摘要 JSON → GET .../sequence (FASTA) → DELETE .../{id};
/// 2. 比对域: POST /api/align/tm?ref&mob (TM-align) → GET /api/align/
///    matrix?ids (批量 TM 矩阵) → GET /api/search?query&k (近邻检索) →
///    GET /api/clusters?cutoff (折叠聚类);
/// 3. 可视化域: GET /api/viz/{id}/ca.svg (CA 投影) → GET /api/viz/align.svg
///    → GET /api/clusters.svg → GET /api/search.svg;
/// 4. 轨迹域: POST /api/trajectories (多帧 PDB, `>>>>` 分隔) → GET
///    .../{id}/rmsf.svg / pca.json / fel.svg (复用 flexibility_analysis).
///
/// 泛用层: `register_route` 注册自定义端点; 路由模式 `/a/{id}/b` 通配段;
/// 错误统一 JSON {"error": ...} (400/404/405).
///
/// 诚实声明 (与 FastAPI / Flask / RCSB API 的差距):
/// - HTTP/1.1 文本协议的教学级子集: request line + headers + Content-Length
///   无关的截断式 body; 无 chunked/gzip/TLS/多路复用; URL 解码仅 %XX 与 +;
/// - 无并发/鉴权/限流/持久化 — 内存态服务, 重启即失;
/// - 结构库为全内存 Map, 大结构 (>10 万原子) 的 CA 提取与 TM-align 为
///   O(n²) 教学级成本;
/// - 多帧轨迹采用 `>>>>` 分隔的自定义多文档格式, 非 MMTF/DCF 流式协议;
/// - 筛查/教学/原型级定位, 不作生产部署替代.

// ---------------------------------------------------------------------------
// HTTP 核心 (传输无关)
// ---------------------------------------------------------------------------

///|
/// 解析后的 HTTP 请求.
pub(all) struct WebRequest {
  /// HTTP 方法 (GET/POST/DELETE/...).
  verb : String
  /// 路径 (不含 query).
  path : String
  /// query 参数 (已 URL 解码).
  query : Map[String, String]
  /// 请求头 (小写化键).
  headers : Map[String, String]
  /// 请求体.
  body : String
}

///|
/// 待构造的 HTTP 响应.
pub(all) struct WebResponse {
  /// 状态码.
  status : Int32
  /// Content-Type.
  content_type : String
  /// 响应体.
  body : String
}

///|
/// 十六进制字符 → 0-15 (非法返回 -1).
fn hex_val(c : Char) -> Int32 {
  if c >= '0' && c <= '9' {
    c.to_int() - 48
  } else if c >= 'a' && c <= 'f' {
    c.to_int() - 87
  } else if c >= 'A' && c <= 'F' {
    c.to_int() - 55
  } else {
    -1
  }
}

///|
/// UTF-8 字节流 → 字符串 (教学级: 1-4 字节前缀解码, 非法序列替换 '?').
fn web_bytes_to_string(bytes : Array[Int32]) -> String {
  let out = StringBuilder()
  let mut i = 0
  while i < bytes.length() {
    let b0 = bytes[i]
    // 安全码点组装: continuation byte 校验 + overlong/surrogate/上界拒绝,
    // 非法序列替换 '?' (与文档声明一致) — 防止非法码点 abort 服务
    if b0 < 0x80 {
      out.write_char(b0.unsafe_to_char())
      i = i + 1
    } else if (b0 & 0xE0) == 0xC0 &&
      i + 1 < bytes.length() &&
      (bytes[i + 1] & 0xC0) == 0x80 {
      let cp = ((b0 & 0x1F) << 6) | (bytes[i + 1] & 0x3F)
      if cp >= 0x80 {
        out.write_char(cp.unsafe_to_char())
      } else {
        out.write_char('?')
      }
      i = i + 2
    } else if (b0 & 0xF0) == 0xE0 &&
      i + 2 < bytes.length() &&
      (bytes[i + 1] & 0xC0) == 0x80 &&
      (bytes[i + 2] & 0xC0) == 0x80 {
      let cp = ((b0 & 0x0F) << 12) |
        ((bytes[i + 1] & 0x3F) << 6) |
        (bytes[i + 2] & 0x3F)
      if cp >= 0x800 && !(cp >= 0xD800 && cp <= 0xDFFF) {
        out.write_char(cp.unsafe_to_char())
      } else {
        out.write_char('?')
      }
      i = i + 3
    } else if (b0 & 0xF8) == 0xF0 &&
      i + 3 < bytes.length() &&
      (bytes[i + 1] & 0xC0) == 0x80 &&
      (bytes[i + 2] & 0xC0) == 0x80 &&
      (bytes[i + 3] & 0xC0) == 0x80 {
      let cp = ((b0 & 0x07) << 18) |
        ((bytes[i + 1] & 0x3F) << 12) |
        ((bytes[i + 2] & 0x3F) << 6) |
        (bytes[i + 3] & 0x3F)
      if cp >= 0x10000 && cp <= 0x10FFFF {
        out.write_char(cp.unsafe_to_char())
      } else {
        out.write_char('?')
      }
      i = i + 4
    } else {
      out.write_char('?')
      i = i + 1
    }
  }
  out.to_string()
}

///|
/// 码点 → UTF-8 字节追加.
fn web_utf8_push(bytes : Array[Int32], cp : Int32) -> Unit {
  if cp < 0x80 {
    bytes.push(cp)
  } else if cp < 0x800 {
    bytes.push(0xC0 | (cp >> 6))
    bytes.push(0x80 | (cp & 0x3F))
  } else if cp < 0x10000 {
    bytes.push(0xE0 | (cp >> 12))
    bytes.push(0x80 | ((cp >> 6) & 0x3F))
    bytes.push(0x80 | (cp & 0x3F))
  } else {
    bytes.push(0xF0 | (cp >> 18))
    bytes.push(0x80 | ((cp >> 12) & 0x3F))
    bytes.push(0x80 | ((cp >> 6) & 0x3F))
    bytes.push(0x80 | (cp & 0x3F))
  }
}

///|
/// 路径段解码: 仅 %XX (RFC 3986 — path 段中 '+' 是字面量, 不同于
/// query 的 form 编码). UTF-8 感知同 web_url_decode.
pub fn web_path_decode(s : String) -> String {
  let bytes : Array[Int32] = []
  let mut i = 0
  while i < s.length() {
    let c = s.unsafe_get(i).unsafe_to_char()
    if c == '%' && i + 2 < s.length() {
      let hc = hex_val(s.unsafe_get(i + 1).unsafe_to_char())
      let lc = hex_val(s.unsafe_get(i + 2).unsafe_to_char())
      if hc >= 0 && lc >= 0 {
        bytes.push(hc * 16 + lc)
        i = i + 3
      } else {
        web_utf8_push(bytes, c.to_int())
        i = i + 1
      }
    } else {
      web_utf8_push(bytes, c.to_int())
      i = i + 1
    }
  }
  web_bytes_to_string(bytes)
}

///|
/// URL 解码: %XX 字节流 (UTF-8 感知) + '+' → 空格 (教学级).
pub fn web_url_decode(s : String) -> String {
  let bytes : Array[Int32] = []
  let mut i = 0
  while i < s.length() {
    let c = s.unsafe_get(i).unsafe_to_char()
    if c == '+' {
      bytes.push(32)
      i = i + 1
    } else if c == '%' && i + 2 < s.length() {
      let hc = hex_val(s.unsafe_get(i + 1).unsafe_to_char())
      let lc = hex_val(s.unsafe_get(i + 2).unsafe_to_char())
      if hc >= 0 && lc >= 0 {
        bytes.push(hc * 16 + lc)
        i = i + 3
      } else {
        web_utf8_push(bytes, c.to_int())
        i = i + 1
      }
    } else {
      web_utf8_push(bytes, c.to_int())
      i = i + 1
    }
  }
  web_bytes_to_string(bytes)
}

///|
/// query 串解析: "a=1&b=%20c" → map (键值均 URL 解码).
pub fn web_query_parse(raw : String) -> Map[String, String] {
  let map : Map[String, String] = Map([])
  let mut i = 0
  let key = StringBuilder()
  let val = StringBuilder()
  let mut in_val = false
  while i < raw.length() {
    let c = raw.unsafe_get(i).unsafe_to_char()
    if c == '&' {
      map.set(web_url_decode(key.to_string()), web_url_decode(val.to_string()))
      key.reset()
      val.reset()
      in_val = false
      i = i + 1
    } else if c == '=' && !in_val {
      in_val = true
      i = i + 1
    } else {
      if in_val {
        val.write_char(c)
      } else {
        key.write_char(c)
      }
      i = i + 1
    }
  }
  let k = key.to_string()
  if k != "" || val.to_string() != "" {
    map.set(web_url_decode(k), web_url_decode(val.to_string()))
  }
  map
}

///|
/// 解析原始 HTTP 请求文本 (教学级子集): request line + headers + body.
/// 空行之后的所有内容 (含换行) 视为 body. 格式不合法返回 None.
pub fn web_parse_request(raw : String) -> WebRequest? {
  if raw.length() == 0 {
    return None
  }
  // 头部与 body 以第一个空行分隔 (\r\n\r\n 或 \n\n)
  let mut head_end = -1
  let mut sep_len = 0
  let mut i = 0
  while i < raw.length() {
    if i + 3 < raw.length() &&
      raw.unsafe_get(i).unsafe_to_char() == '\r' &&
      raw.unsafe_get(i + 1).unsafe_to_char() == '\n' &&
      raw.unsafe_get(i + 2).unsafe_to_char() == '\r' &&
      raw.unsafe_get(i + 3).unsafe_to_char() == '\n' {
      head_end = i
      sep_len = 4
      break
    }
    if i + 1 < raw.length() &&
      raw.unsafe_get(i).unsafe_to_char() == '\n' &&
      raw.unsafe_get(i + 1).unsafe_to_char() == '\n' {
      head_end = i
      sep_len = 2
      break
    }
    i = i + 1
  }
  // head/body 提取走 StringBuilder (此前逐字符 String 拼接 O(n²), 大 body
  // 上传呈平方级卡顿)
  let head = if head_end >= 0 { web_take_before(raw, 0, head_end) } else { raw }
  let body = if head_end >= 0 {
    web_take_before(raw, head_end + sep_len, raw.length())
  } else {
    ""
  }
  // 行分割 (容错 \r\n 与 \n)
  let lines : Array[String] = []
  {
    let cur = StringBuilder()
    let mut k = 0
    while k < head.length() {
      let c = head.unsafe_get(k).unsafe_to_char()
      if c == '\r' {
        // 跳过 \r (后续 \n 统一处理)
        k = k + 1
      } else if c == '\n' {
        lines.push(cur.to_string())
        cur.reset()
        k = k + 1
      } else {
        cur.write_char(c)
        k = k + 1
      }
    }
    let last = cur.to_string()
    if last != "" {
      lines.push(last)
    }
  }
  if lines.length() == 0 {
    return None
  }
  // request line: METHOD SP target SP protocol
  let line0 = lines[0]
  let mut sp1 = -1
  let mut sp2 = -1
  let mut k = 0
  while k < line0.length() {
    if line0.unsafe_get(k).unsafe_to_char() == ' ' {
      if sp1 < 0 {
        sp1 = k
      } else if sp2 < 0 {
        sp2 = k
      }
    }
    k = k + 1
  }
  if sp1 < 0 {
    return None
  }
  let verb = web_take_before(line0, 0, sp1)
  let target = if sp2 > sp1 {
    web_take_before(line0, sp1 + 1, sp2)
  } else {
    web_take_before(line0, sp1 + 1, line0.length())
  }
  // headers
  let headers : Map[String, String] = Map([])
  let mut li = 1
  while li < lines.length() {
    let l = lines[li]
    let mut colon = -1
    let mut k = 0
    while k < l.length() {
      if l.unsafe_get(k).unsafe_to_char() == ':' {
        colon = k
        break
      }
      k = k + 1
    }
    if colon > 0 {
      let name = web_take_before(l, 0, colon)
      // 值跳过冒号后的前导空白 (RFC 7230 OWS 含 SP 与 HTAB) 与尾部空白
      let mut vstart = colon + 1
      while vstart < l.length() {
        let c = l.unsafe_get(vstart).unsafe_to_char()
        if c == ' ' || c == '\t' {
          vstart = vstart + 1
        } else {
          break
        }
      }
      let mut vend = l.length()
      while vend > vstart {
        let c = l.unsafe_get(vend - 1).unsafe_to_char()
        if c == ' ' || c == '\t' {
          vend = vend - 1
        } else {
          break
        }
      }
      let value = web_take_before(l, vstart, vend)
      headers.set(web_lower(name), value)
    }
    li = li + 1
  }
  // target → path + query
  let mut qmark = -1
  k = 0
  while k < target.length() {
    if target.unsafe_get(k).unsafe_to_char() == '?' {
      qmark = k
      break
    }
    k = k + 1
  }
  let path = if qmark >= 0 {
    web_path_decode(web_take_before(target, 0, qmark))
  } else {
    web_path_decode(target)
  }
  let query = if qmark >= 0 {
    web_query_parse(web_take_before(target, qmark + 1, target.length()))
  } else {
    let m : Map[String, String] = Map([])
    m
  }
  Some(WebRequest::{ verb, path, query, headers, body, })
}

///|
/// 取字符串 [start, end) 的子串 (字符序).
fn web_take_before(s : String, start : Int32, end : Int32) -> String {
  let out = StringBuilder()
  let mut k = start
  while k < end && k < s.length() {
    out.write_char(s.unsafe_get(k).unsafe_to_char())
    k = k + 1
  }
  out.to_string()
}

///|
/// ASCII 小写化 (header 键用).
fn web_lower(s : String) -> String {
  let out = StringBuilder()
  let mut i = 0
  while i < s.length() {
    let c = s.unsafe_get(i).unsafe_to_char()
    if c >= 'A' && c <= 'Z' {
      out.write_char((c.to_int() + 32).unsafe_to_char())
    } else {
      out.write_char(c)
    }
    i = i + 1
  }
  out.to_string()
}

///|
/// 状态码 → reason phrase (覆盖服务用到的子集).
pub fn web_reason_phrase(status : Int32) -> String {
  if status == 200 {
    "OK"
  } else if status == 201 {
    "Created"
  } else if status == 400 {
    "Bad Request"
  } else if status == 404 {
    "Not Found"
  } else if status == 405 {
    "Method Not Allowed"
  } else if status == 500 {
    "Internal Server Error"
  } else {
    "Status"
  }
}

///|
/// 字符串的 UTF-8 字节数 (Content-Length 用; 字符数在非 ASCII 时小于字节数).
fn web_utf8_byte_len(s : String) -> Int32 {
  let bytes : Array[Int32] = []
  let mut i = 0
  while i < s.length() {
    web_utf8_push(bytes, s.unsafe_get(i).to_int())
    i = i + 1
  }
  bytes.length()
}

///|
/// 响应 → 原始 HTTP 响应文本 (HTTP/1.1; Content-Length 为 UTF-8 字节数,
/// 此前用字符数 — 非 ASCII body 会被宿主截断).
pub fn web_render_response(resp : WebResponse) -> String {
  let head = StringBuilder()
  head.write_string("HTTP/1.1 ")
  head.write_string(resp.status.to_string())
  head.write_string(" ")
  head.write_string(web_reason_phrase(resp.status))
  head.write_string("\r\nContent-Type: ")
  head.write_string(resp.content_type)
  head.write_string("\r\nContent-Length: ")
  head.write_string(web_utf8_byte_len(resp.body).to_string())
  head.write_string("\r\nServer: BioSeqs\r\n\r\n")
  head.write_string(resp.body)
  head.to_string()
}

///|
/// JSON 成功响应 (200).
fn web_json_ok(v : JsonValue) -> WebResponse {
  WebResponse::{
    status: 200,
    content_type: "application/json",
    body: json_to_string(v),
  }
}

///|
/// JSON 错误响应: {"error": msg}.
fn web_json_err(status : Int32, msg : String) -> WebResponse {
  let obj : Map[String, JsonValue] = Map([])
  obj.set("error", JsonStr(msg))
  WebResponse::{
    status,
    content_type: "application/json",
    body: json_to_string(JsonObj(obj)),
  }
}

// ---------------------------------------------------------------------------
// CA 投影 SVG
// ---------------------------------------------------------------------------

///|
/// CA 坐标 xy 投影散点 SVG (残基序蓝→红渐变), 用于结构总览端点.
pub fn web_plot_ca_projection(
  coords : Array[Vector3],
  title~ : String = "CA projection",
  width~ : Int32 = 420,
  height~ : Int32 = 380,
) -> String {
  let sb = StringBuilder()
  sb.write_string(dkp_svg_open(width, height))
  let n = coords.length()
  sb.write_string(
    "<text x=\"8\" y=\"16\" font-size=\"11\">" +
    title +
    " (n=" +
    n.to_string() +
    ")</text>\n",
  )
  if n == 0 {
    sb.write_string("</svg>\n")
    return sb.to_string()
  }
  let mut x_min = 1.0e30
  let mut x_max = -1.0e30
  let mut y_min = 1.0e30
  let mut y_max = -1.0e30
  for p in coords {
    if p.x < x_min {
      x_min = p.x
    }
    if p.x > x_max {
      x_max = p.x
    }
    if p.y < y_min {
      y_min = p.y
    }
    if p.y > y_max {
      y_max = p.y
    }
  }
  let span_x = if x_max - x_min < 1.0e-9 { 1.0 } else { x_max - x_min }
  let span_y = if y_max - y_min < 1.0e-9 { 1.0 } else { y_max - y_min }
  let ox = 36.0
  let oy = 26.0
  let plot_w = width.to_double() - ox - 20.0
  let plot_h = height.to_double() - oy - 36.0
  let denom_x = if span_x > span_y { span_x } else { span_y }
  let mut i = 0
  while i < n {
    let p = coords[i]
    let u = if denom_x > 0.0 { i.to_double() / n.to_double() } else { 0.0 }
    let x = ox +
      (p.x - x_min) / denom_x * plot_w +
      (plot_w - (x_max - x_min) / denom_x * plot_w) / 2.0
    let y = oy +
      (1.0 - (p.y - y_min) / denom_x) * plot_h -
      (plot_h - (y_max - y_min) / denom_x * plot_h) / 2.0
    sb.write_string(
      "<circle cx=\"" +
      dkp_fmt1(x) +
      "\" cy=\"" +
      dkp_fmt1(y) +
      "\" r=\"2.6\" fill=\"" +
      tms_heat_color(u) +
      "\" fill-opacity=\"0.85\"/>\n",
    )
    i = i + 1
  }
  sb.write_string(
    "<line x1=\"" +
    dkp_fmt1(ox) +
    "\" y1=\"" +
    dkp_fmt1(oy + plot_h) +
    "\" x2=\"" +
    dkp_fmt1(ox + plot_w) +
    "\" y2=\"" +
    dkp_fmt1(oy + plot_h) +
    "\" stroke=\"#888888\"/>\n" +
    "<line x1=\"" +
    dkp_fmt1(ox) +
    "\" y1=\"" +
    dkp_fmt1(oy) +
    "\" x2=\"" +
    dkp_fmt1(ox) +
    "\" y2=\"" +
    dkp_fmt1(oy + plot_h) +
    "\" stroke=\"#888888\"/>\n" +
    "<text x=\"" +
    dkp_fmt1(ox + plot_w / 2.0) +
    "\" y=\"" +
    dkp_fmt1(height.to_double() - 6.0) +
    "\" font-size=\"9\" text-anchor=\"middle\">x (A)</text>\n" +
    "<text x=\"6\" y=\"" +
    dkp_fmt1(oy + 10.0) +
    "\" font-size=\"9\">y</text>\n",
  )
  sb.write_string("</svg>\n")
  sb.to_string()
}

// ---------------------------------------------------------------------------
// 服务层
// ---------------------------------------------------------------------------

///|
/// 库内存储的结构 (全原子 AtomArray + 摘要).
pub(all) struct StoredStructure {
  /// 结构 ID ("s1", "s2", ...).
  id : String
  /// 上传时的名称 (query name, 默认 PDB id).
  name : String
  /// 全原子坐标.
  arr : AtomArray
  /// 残基数.
  n_residues : Int32
  /// 链 ID 列表 ("A,B").
  chains : String
  /// 平均 B 因子.
  mean_bfactor : Double
  /// FASTA 文本 (逐链序列, 上传时生成).
  fasta : String
}

///|
/// 路由条目.
pub(all) struct WebRoute {
  /// HTTP 方法.
  verb : String
  /// 路径段模式 ("{id}" 为通配段).
  segments : Array[String]
  /// 处理器 (业务错误自行转为 4xx 响应).
  handler : (WebRequest) -> WebResponse
}

///|
/// BioSeqs 内存 API 服务: 路由 + 结构库 + 轨迹库.
pub struct BioApiServer {
  /// 路由表 (内置端点 + register_route 自定义端点).
  routes : Array[WebRoute]
  /// 结构库 (ID → 存储).
  structures : Map[String, StoredStructure]
  /// 结构上传顺序 (稳定输出/检索库顺序).
  order : Array[String]
  /// 轨迹库 (ID → CA 帧).
  trajectories : Map[String, Array[Array[Vector3]]]
  /// 轨迹残基编号 (首帧).
  traj_res_ids : Map[String, Array[Int32]]
  /// 轨迹上传顺序.
  traj_order : Array[String]
  /// 结构 ID 计数.
  mut next_id : Int32
  /// 轨迹 ID 计数.
  mut next_traj_id : Int32
  /// 服务名 (health 端点回显).
  service_name : String
}

///|
/// Structure → 全原子 AtomArray (首 model).
pub fn web_structure_to_atomarray(st : Structure) -> AtomArray {
  let atoms : Array[Atom] = []
  for model in st.models {
    for chain in model.chains {
      for res in chain.residues {
        for atom in res.atoms {
          atoms.push(atom)
        }
      }
    }
  }
  AtomArray::from_atoms(atoms)
}

///|
/// 创建服务并注册内置端点.
pub fn BioApiServer::new(service_name~ : String = "BioSeqs") -> BioApiServer {
  let srv = BioApiServer::{
    routes: [],
    structures: Map([]),
    order: [],
    trajectories: Map([]),
    traj_res_ids: Map([]),
    traj_order: [],
    next_id: 1,
    next_traj_id: 1,
    service_name,
  }
  let r = srv.routes
  // --- 服务管理 ---
  r.push(WebRoute::{
    verb: "GET",
    segments: web_split_path("/api/health"),
    handler: fn(req) { web_ep_health(srv, req) },
  })
  // --- 解析域 ---
  r.push(WebRoute::{
    verb: "GET",
    segments: web_split_path("/api/structures"),
    handler: fn(req) { web_ep_structures_list(srv, req) },
  })
  r.push(WebRoute::{
    verb: "POST",
    segments: web_split_path("/api/structures"),
    handler: fn(req) { web_ep_structure_create(srv, req) },
  })
  r.push(WebRoute::{
    verb: "GET",
    segments: web_split_path("/api/structures/{id}/sequence"),
    handler: fn(req) { web_ep_sequence(srv, req) },
  })
  r.push(WebRoute::{
    verb: "GET",
    segments: web_split_path("/api/structures/{id}"),
    handler: fn(req) { web_ep_structure_get(srv, req) },
  })
  r.push(WebRoute::{
    verb: "DELETE",
    segments: web_split_path("/api/structures/{id}"),
    handler: fn(req) { web_ep_structure_delete(srv, req) },
  })
  // --- 比对域 ---
  r.push(WebRoute::{
    verb: "POST",
    segments: web_split_path("/api/align/tm"),
    handler: fn(req) { web_ep_align_tm(srv, req) },
  })
  r.push(WebRoute::{
    verb: "GET",
    segments: web_split_path("/api/align/matrix"),
    handler: fn(req) { web_ep_align_matrix(srv, req) },
  })
  r.push(WebRoute::{
    verb: "GET",
    segments: web_split_path("/api/search"),
    handler: fn(req) { web_ep_search(srv, req) },
  })
  r.push(WebRoute::{
    verb: "GET",
    segments: web_split_path("/api/clusters"),
    handler: fn(req) { web_ep_clusters(srv, req) },
  })
  // --- 可视化域 ---
  r.push(WebRoute::{
    verb: "GET",
    segments: web_split_path("/api/viz/{id}/ca.svg"),
    handler: fn(req) { web_ep_viz_ca(srv, req) },
  })
  r.push(WebRoute::{
    verb: "GET",
    segments: web_split_path("/api/viz/align.svg"),
    handler: fn(req) { web_ep_viz_align(srv, req) },
  })
  r.push(WebRoute::{
    verb: "GET",
    segments: web_split_path("/api/clusters.svg"),
    handler: fn(req) { web_ep_clusters_svg(srv, req) },
  })
  r.push(WebRoute::{
    verb: "GET",
    segments: web_split_path("/api/search.svg"),
    handler: fn(req) { web_ep_search_svg(srv, req) },
  })
  // --- 轨迹域 ---
  r.push(WebRoute::{
    verb: "GET",
    segments: web_split_path("/api/trajectories"),
    handler: fn(req) { web_ep_traj_list(srv, req) },
  })
  r.push(WebRoute::{
    verb: "POST",
    segments: web_split_path("/api/trajectories"),
    handler: fn(req) { web_ep_traj_create(srv, req) },
  })
  r.push(WebRoute::{
    verb: "GET",
    segments: web_split_path("/api/trajectories/{id}/rmsf.svg"),
    handler: fn(req) { web_ep_traj_rmsf(srv, req) },
  })
  r.push(WebRoute::{
    verb: "GET",
    segments: web_split_path("/api/trajectories/{id}/pca.json"),
    handler: fn(req) { web_ep_traj_pca(srv, req) },
  })
  r.push(WebRoute::{
    verb: "GET",
    segments: web_split_path("/api/trajectories/{id}/fel.svg"),
    handler: fn(req) { web_ep_traj_fel(srv, req) },
  })
  srv
}

///|
/// 注册自定义端点 (泛用层; 模式段 "{x}" 通配).
pub fn BioApiServer::register_route(
  self : BioApiServer,
  http_method~ : String,
  path~ : String,
  handler~ : (WebRequest) -> WebResponse,
) -> Unit {
  self.routes.push(WebRoute::{
    verb: http_method,
    segments: web_split_path(path),
    handler,
  })
}

///|
/// 路径 → 段数组 ("/api/structures/{id}" → ["api","structures","{id}"]).
fn web_split_path(path : String) -> Array[String] {
  let out : Array[String] = []
  let cur = StringBuilder()
  let mut i = 0
  while i < path.length() {
    let c = path.unsafe_get(i).unsafe_to_char()
    if c == '/' {
      let s = cur.to_string()
      if s != "" {
        out.push(s)
      }
      cur.reset()
      i = i + 1
    } else {
      cur.write_char(c)
      i = i + 1
    }
  }
  let s = cur.to_string()
  if s != "" {
    out.push(s)
  }
  out
}

///|
/// 路由匹配: 返回 (命中的 handler, 路径是否命中).
fn web_match_route(
  routes : Array[WebRoute],
  http_method : String,
  path : String,
) -> ((WebRequest) -> WebResponse)? {
  let path_segs = web_split_path(path)
  let mut path_matched = false
  let mut hit : ((WebRequest) -> WebResponse)? = None
  for r in routes {
    if r.segments.length() != path_segs.length() {
      continue
    }
    let mut ok = true
    let mut k = 0
    while k < r.segments.length() {
      let pat = r.segments[k]
      if !(web_is_wildcard(pat) || pat == path_segs[k]) {
        ok = false
        break
      }
      k = k + 1
    }
    if ok {
      path_matched = true
      if r.verb == http_method {
        hit = Some(r.handler)
        break
      }
    }
  }
  if hit is Some(_) {
    hit
  } else if path_matched {
    // 路径命中但方法不对 → 405 handler (由 handle 统一返回)
    Some(fn(_req) { web_json_err(405, "method not allowed for this path") })
  } else {
    None
  }
}

///|
/// 模式段是否通配 ("{id}").
fn web_is_wildcard(seg : String) -> Bool {
  seg.length() >= 2 && web_take_before(seg, 0, 1) == "{"
}

///|
/// 从通配段路径提取捕获值: path 段对应 pattern "{...}" 的段内容.
fn web_captured(req : WebRequest, pattern : String, index : Int32) -> String {
  let segs = web_split_path(req.path)
  let pats = web_split_path(pattern)
  if index >= 0 && index < pats.length() && index < segs.length() {
    segs[index]
  } else {
    ""
  }
}

///|
/// query 参数 (带默认).
fn web_q_str(req : WebRequest, key : String) -> String? {
  req.query.get(key)
}

///|
/// query Double 参数.
fn web_q_dbl(req : WebRequest, key : String, default : Double) -> Double {
  match req.query.get(key) {
    Some(v) =>
      match web_parse_double(v) {
        Some(d) => d
        None => default
      }
    None => default
  }
}

///|
/// 教学级 Double 解析 (十进制: [+-]?digits[.digits], 其余不认).
fn web_parse_double(v : String) -> Double? {
  if v == "" {
    return None
  }
  let mut sign = 1.0
  let mut i = 0
  let first = v.unsafe_get(0).unsafe_to_char()
  if first == '-' {
    sign = -1.0
    i = 1
  } else if first == '+' {
    i = 1
  }
  let mut int_part = 0.0
  let mut seen_digit = false
  while i < v.length() {
    let c = v.unsafe_get(i).unsafe_to_char()
    if c >= '0' && c <= '9' {
      int_part = int_part * 10.0 + (c.to_int() - 48).to_double()
      seen_digit = true
      i = i + 1
    } else {
      break
    }
  }
  let mut frac = 0.0
  let mut scale = 0.1
  if i < v.length() && v.unsafe_get(i).unsafe_to_char() == '.' {
    i = i + 1
    while i < v.length() {
      let c = v.unsafe_get(i).unsafe_to_char()
      if c >= '0' && c <= '9' {
        frac = frac + (c.to_int() - 48).to_double() * scale
        scale = scale * 0.1
        seen_digit = true
        i = i + 1
      } else {
        break
      }
    }
  }
  if !seen_digit || i != v.length() {
    return None
  }
  Some(sign * (int_part + frac))
}

///|
/// query Int 参数.
fn web_q_int(req : WebRequest, key : String, default : Int32) -> Int32 {
  match req.query.get(key) {
    Some(v) => {
      let mut i = 0
      let mut all_digits = v.length() > 0
      while i < v.length() {
        let c = v.unsafe_get(i).unsafe_to_char()
        if !(c >= '0' && c <= '9') {
          all_digits = false
        }
        i = i + 1
      }
      let _ = all_digits
      match web_parse_double(v) {
        Some(d) => @math.floor(d).to_int()
        None => default
      }
    }
    None => default
  }
}

// ---------------------------------------------------------------------------
// 内置端点
// ---------------------------------------------------------------------------

///|
/// 存储一个 Structure, 返回分配的 ID.
fn web_srv_store(self : BioApiServer, name : String, st : Structure) -> String {
  let id = "s" + self.next_id.to_string()
  self.next_id = self.next_id + 1
  let arr = web_structure_to_atomarray(st)
  let n_atoms = arr.len()
  // 链列表
  let starts = arr.get_chain_starts()
  let chains_sb = StringBuilder()
  let mut i = 0
  while i < starts.length() {
    if i > 0 {
      chains_sb.write_char(',')
    }
    chains_sb.write_char(arr.chain_ids[starts[i]])
    i = i + 1
  }
  // 残基数与平均 B 因子
  let n_res = starts.length()
  let res_starts = arr.get_residue_starts()
  let _ = n_res
  let n_res2 = res_starts.length()
  let mut bsum = 0.0
  for b in arr.b_factors {
    bsum = bsum + b
  }
  let mean_b = if n_atoms > 0 { bsum / n_atoms.to_double() } else { 0.0 }
  self.structures.set(id, StoredStructure::{
    id,
    name,
    arr,
    n_residues: n_res2,
    chains: chains_sb.to_string(),
    mean_bfactor: mean_b,
    fasta: structure_to_fasta(st),
  })
  self.order.push(id)
  id
}

///|
/// 结构摘要 JSON.
fn web_srv_summary(stored : StoredStructure) -> JsonValue {
  let obj : Map[String, JsonValue] = Map([])
  obj.set("id", JsonStr(stored.id))
  obj.set("name", JsonStr(stored.name))
  obj.set("atoms", JsonNum(stored.arr.len().to_double()))
  obj.set("residues", JsonNum(stored.n_residues.to_double()))
  obj.set("chains", JsonStr(stored.chains))
  obj.set("mean_bfactor", JsonNum(stored.mean_bfactor))
  JsonObj(obj)
}

///|
/// 按路径通配段提取结构 (pattern = 完整路由模式, seg_index = 通配段下标).
fn web_srv_get_structure(
  self : BioApiServer,
  req : WebRequest,
  pattern : String,
  seg_index : Int32,
) -> StoredStructure? {
  let id = web_captured(req, pattern, seg_index)
  match self.structures.get(id) {
    Some(stored) => Some(stored)
    None => None
  }
}

///|
/// GET /api/health.
fn web_ep_health(self : BioApiServer, _req : WebRequest) -> WebResponse {
  let obj : Map[String, JsonValue] = Map([])
  obj.set("status", JsonStr("ok"))
  obj.set("service", JsonStr(self.service_name))
  obj.set("structures", JsonNum(self.order.length().to_double()))
  obj.set("trajectories", JsonNum(self.traj_order.length().to_double()))
  web_json_ok(JsonObj(obj))
}

///|
/// GET /api/structures.
fn web_ep_structures_list(
  self : BioApiServer,
  _req : WebRequest,
) -> WebResponse {
  let arr : Array[JsonValue] = []
  for id in self.order {
    match self.structures.get(id) {
      Some(stored) => arr.push(web_srv_summary(stored))
      None => ()
    }
  }
  let obj : Map[String, JsonValue] = Map([])
  obj.set("count", JsonNum(arr.length().to_double()))
  obj.set("structures", JsonArr(arr))
  web_json_ok(JsonObj(obj))
}

///|
/// POST /api/structures?name= — body 为 PDB 文本.
fn web_ep_structure_create(
  self : BioApiServer,
  req : WebRequest,
) -> WebResponse {
  if req.body == "" {
    return web_json_err(400, "empty body: expected PDB text")
  }
  let st = parse_pdb(req.body)
  let arr = web_structure_to_atomarray(st)
  if arr.len() == 0 {
    return web_json_err(400, "no ATOM records parsed from body")
  }
  let name = match web_q_str(req, "name") {
    Some(n) => n
    None => st.get_id()
  }
  let id = web_srv_store(self, name, st)
  match self.structures.get(id) {
    Some(stored) => {
      let obj : Map[String, JsonValue] = Map([])
      obj.set("id", JsonStr(stored.id))
      obj.set("name", JsonStr(stored.name))
      obj.set("atoms", JsonNum(stored.arr.len().to_double()))
      obj.set("residues", JsonNum(stored.n_residues.to_double()))
      obj.set("chains", JsonStr(stored.chains))
      web_json_ok(JsonObj(obj))
    }
    None => web_json_err(500, "store failed")
  }
}

///|
/// GET /api/structures/{id}.
fn web_ep_structure_get(self : BioApiServer, req : WebRequest) -> WebResponse {
  match web_srv_get_structure(self, req, "/api/structures/{id}", 2) {
    Some(stored) => web_json_ok(web_srv_summary(stored))
    None => web_json_err(404, "structure not found")
  }
}

///|
/// DELETE /api/structures/{id}.
fn web_ep_structure_delete(
  self : BioApiServer,
  req : WebRequest,
) -> WebResponse {
  let id = web_captured(req, "/api/structures/{id}", 2)
  if self.structures.get(id) is Some(_) {
    let _ = self.structures.remove(id)
    let mut idx = -1
    let mut i = 0
    while i < self.order.length() {
      if self.order[i] == id {
        idx = i
      }
      i = i + 1
    }
    if idx >= 0 {
      let _ = self.order.remove(idx)
    }
    let obj : Map[String, JsonValue] = Map([])
    obj.set("deleted", JsonStr(id))
    web_json_ok(JsonObj(obj))
  } else {
    web_json_err(404, "structure not found")
  }
}

///|
/// GET /api/structures/{id}/sequence — FASTA.
fn web_ep_sequence(self : BioApiServer, req : WebRequest) -> WebResponse {
  match web_srv_get_structure(self, req, "/api/structures/{id}/sequence", 2) {
    Some(stored) =>
      WebResponse::{
        status: 200,
        content_type: "text/plain; charset=utf-8",
        body: stored.fasta,
      }
    None => web_json_err(404, "structure not found")
  }
}

///|
/// 库内结构的 CA 坐标与残基编号.
fn web_srv_ca(stored : StoredStructure) -> (Array[Vector3], Array[Int32]) {
  let cas = stored.arr.filter_ca()
  let coords : Array[Vector3] = []
  for c in cas.coords {
    coords.push(c)
  }
  let res_ids : Array[Int32] = []
  let starts = cas.get_residue_starts()
  let mut i = 0
  while i < starts.length() {
    res_ids.push(cas.res_ids[starts[i]])
    i = i + 1
  }
  (coords, res_ids)
}

///|
/// POST /api/align/tm?ref=&mob= — 库内两结构 TM-align.
fn web_ep_align_tm(self : BioApiServer, req : WebRequest) -> WebResponse {
  let ref_id = match web_q_str(req, "ref") {
    Some(v) => v
    None => return web_json_err(400, "missing query param: ref")
  }
  let mob_id = match web_q_str(req, "mob") {
    Some(v) => v
    None => return web_json_err(400, "missing query param: mob")
  }
  let ref_stored = match self.structures.get(ref_id) {
    Some(s) => s
    None => return web_json_err(404, "ref structure not found: " + ref_id)
  }
  let mob_stored = match self.structures.get(mob_id) {
    Some(s) => s
    None => return web_json_err(404, "mob structure not found: " + mob_id)
  }
  let result = mob_stored.arr.tm_align_to(ref_stored.arr)
  let obj : Map[String, JsonValue] = Map([])
  obj.set("ref", JsonStr(ref_stored.name))
  obj.set("mob", JsonStr(mob_stored.name))
  obj.set("tm_ref", JsonNum(result.tm_ref))
  obj.set("tm_mob", JsonNum(result.tm_mob))
  obj.set("tm_sym", JsonNum(result.symmetric_tm()))
  obj.set("rmsd", JsonNum(result.rmsd))
  obj.set("n_aligned", JsonNum(result.n_aligned.to_double()))
  obj.set("iterations", JsonNum(result.iterations.to_double()))
  web_json_ok(JsonObj(obj))
}

///|
/// GET /api/align/matrix?ids=a,b,c — 批量对称 TM 矩阵.
fn web_ep_align_matrix(self : BioApiServer, req : WebRequest) -> WebResponse {
  let ids_raw = match web_q_str(req, "ids") {
    Some(v) => v
    None => return web_json_err(400, "missing query param: ids")
  }
  // 按 ',' 分割
  let ids : Array[String] = []
  let cur = StringBuilder()
  let mut i = 0
  while i < ids_raw.length() {
    let c = ids_raw.unsafe_get(i).unsafe_to_char()
    if c == ',' {
      ids.push(cur.to_string())
      cur.reset()
      i = i + 1
    } else {
      cur.write_char(c)
      i = i + 1
    }
  }
  let last = cur.to_string()
  if last != "" {
    ids.push(last)
  }
  if ids.length() < 2 {
    return web_json_err(400, "need at least 2 ids")
  }
  let coords : Array[Array[QsPoint]] = Array(capacity=ids.length())
  for id in ids {
    match self.structures.get(id) {
      Some(stored) => {
        let (ca, _) = web_srv_ca(stored)
        coords.push(flx_to_qs(ca))
      }
      None => return web_json_err(404, "structure not found: " + id)
    }
  }
  let m = tm_similarity_matrix(coords)
  let rows : Array[JsonValue] = []
  for row in m {
    let cells : Array[JsonValue] = []
    for v in row {
      cells.push(JsonNum(v))
    }
    rows.push(JsonArr(cells))
  }
  let id_json : Array[JsonValue] = []
  for id in ids {
    id_json.push(JsonStr(id))
  }
  let obj : Map[String, JsonValue] = Map([])
  obj.set("ids", JsonArr(id_json))
  obj.set("matrix", JsonArr(rows))
  web_json_ok(JsonObj(obj))
}

///|
/// GET /api/search?query=&k= — top-k TM 近邻检索.
fn web_ep_search(self : BioApiServer, req : WebRequest) -> WebResponse {
  let query_id = match web_q_str(req, "query") {
    Some(v) => v
    None => return web_json_err(400, "missing query param: query")
  }
  let k = web_q_int(req, "k", 5)
  let query_stored = match self.structures.get(query_id) {
    Some(s) => s
    None => return web_json_err(404, "query structure not found: " + query_id)
  }
  let (query_ca, _) = web_srv_ca(query_stored)
  // 库 = 上传顺序中除 query 外的结构
  let lib : Array[Array[QsPoint]] = []
  let lib_ids : Array[String] = []
  for oid in self.order {
    if oid != query_id {
      match self.structures.get(oid) {
        Some(stored) => {
          let (ca, _) = web_srv_ca(stored)
          lib.push(flx_to_qs(ca))
          lib_ids.push(oid)
        }
        None => ()
      }
    }
  }
  if lib.length() == 0 {
    return web_json_err(400, "library empty: upload more structures")
  }
  let hits = tm_neighbor_search(flx_to_qs(query_ca), lib, k~)
  let out : Array[JsonValue] = []
  for h in hits {
    let item : Map[String, JsonValue] = Map([])
    item.set(
      "id",
      JsonStr(if h.index < lib_ids.length() { lib_ids[h.index] } else { "?" }),
    )
    item.set("tm", JsonNum(h.tm))
    item.set("tm_sym", JsonNum(h.tm_sym))
    item.set("rmsd", JsonNum(h.rmsd))
    item.set("n_aligned", JsonNum(h.n_aligned.to_double()))
    out.push(JsonObj(item))
  }
  let obj : Map[String, JsonValue] = Map([])
  obj.set("query", JsonStr(query_id))
  obj.set("neighbors", JsonArr(out))
  web_json_ok(JsonObj(obj))
}

///|
/// GET /api/clusters?cutoff= — 折叠聚类.
fn web_ep_clusters(self : BioApiServer, req : WebRequest) -> WebResponse {
  let cutoff = web_q_dbl(req, "cutoff", 0.5)
  if self.order.length() < 2 {
    return web_json_err(400, "need at least 2 structures")
  }
  let coords : Array[Array[QsPoint]] = Array(capacity=self.order.length())
  for oid in self.order {
    match self.structures.get(oid) {
      Some(stored) => {
        let (ca, _) = web_srv_ca(stored)
        coords.push(flx_to_qs(ca))
      }
      None => ()
    }
  }
  let cl = tm_fold_clusters(coords, cutoff~)
  // clusters JSON (members/representative → id 映射)
  let clusters_json : Array[JsonValue] = []
  for c in cl.clusters {
    let members : Array[JsonValue] = []
    for m in c.members {
      if m < self.order.length() {
        members.push(JsonStr(self.order[m]))
      }
    }
    let item : Map[String, JsonValue] = Map([])
    item.set("members", JsonArr(members))
    item.set(
      "representative",
      JsonStr(
        if c.representative < self.order.length() {
          self.order[c.representative]
        } else {
          "?"
        },
      ),
    )
    item.set("mean_tm", JsonNum(c.mean_tm))
    clusters_json.push(JsonObj(item))
  }
  let labels : Array[JsonValue] = []
  for l in cl.labels {
    labels.push(JsonNum(l.to_double()))
  }
  let ids_json : Array[JsonValue] = []
  for oid in self.order {
    ids_json.push(JsonStr(oid))
  }
  let obj : Map[String, JsonValue] = Map([])
  obj.set("ids", JsonArr(ids_json))
  obj.set("labels", JsonArr(labels))
  obj.set("clusters", JsonArr(clusters_json))
  web_json_ok(JsonObj(obj))
}

///|
/// GET /api/viz/{id}/ca.svg — CA 投影散点.
fn web_ep_viz_ca(self : BioApiServer, req : WebRequest) -> WebResponse {
  match web_srv_get_structure(self, req, "/api/viz/{id}/ca.svg", 2) {
    Some(stored) => {
      let (ca, _) = web_srv_ca(stored)
      WebResponse::{
        status: 200,
        content_type: "image/svg+xml",
        body: web_plot_ca_projection(ca, title=stored.name),
      }
    }
    None => web_json_err(404, "structure not found")
  }
}

///|
/// GET /api/viz/align.svg?ref=&mob= — 对齐距离 profile.
fn web_ep_viz_align(self : BioApiServer, req : WebRequest) -> WebResponse {
  let ref_id = match web_q_str(req, "ref") {
    Some(v) => v
    None => return web_json_err(400, "missing query param: ref")
  }
  let mob_id = match web_q_str(req, "mob") {
    Some(v) => v
    None => return web_json_err(400, "missing query param: mob")
  }
  let ref_stored = match self.structures.get(ref_id) {
    Some(s) => s
    None => return web_json_err(404, "ref structure not found")
  }
  let mob_stored = match self.structures.get(mob_id) {
    Some(s) => s
    None => return web_json_err(404, "mob structure not found")
  }
  let result = mob_stored.arr.tm_align_to(ref_stored.arr)
  WebResponse::{
    status: 200,
    content_type: "image/svg+xml",
    body: tm_plot_alignment(
      result,
      ref_name=ref_stored.name,
      mob_name=mob_stored.name,
    ),
  }
}

///|
/// GET /api/clusters.svg?cutoff= — 折叠聚类热图.
fn web_ep_clusters_svg(self : BioApiServer, req : WebRequest) -> WebResponse {
  let cutoff = web_q_dbl(req, "cutoff", 0.5)
  if self.order.length() < 2 {
    return web_json_err(400, "need at least 2 structures")
  }
  let coords : Array[Array[QsPoint]] = Array(capacity=self.order.length())
  let names : Array[String] = []
  for oid in self.order {
    match self.structures.get(oid) {
      Some(stored) => {
        let (ca, _) = web_srv_ca(stored)
        coords.push(flx_to_qs(ca))
        names.push(stored.name)
      }
      None => ()
    }
  }
  let cl = tm_fold_clusters(coords, cutoff~)
  WebResponse::{
    status: 200,
    content_type: "image/svg+xml",
    body: tm_plot_fold_clusters(cl, names~),
  }
}

///|
/// GET /api/search.svg?query=&k= — 检索条形图.
fn web_ep_search_svg(self : BioApiServer, req : WebRequest) -> WebResponse {
  let query_id = match web_q_str(req, "query") {
    Some(v) => v
    None => return web_json_err(400, "missing query param: query")
  }
  let k = web_q_int(req, "k", 5)
  let query_stored = match self.structures.get(query_id) {
    Some(s) => s
    None => return web_json_err(404, "query structure not found")
  }
  let (query_ca, _) = web_srv_ca(query_stored)
  let lib : Array[Array[QsPoint]] = []
  let lib_names : Array[String] = []
  for oid in self.order {
    if oid != query_id {
      match self.structures.get(oid) {
        Some(stored) => {
          let (ca, _) = web_srv_ca(stored)
          lib.push(flx_to_qs(ca))
          lib_names.push(stored.name)
        }
        None => ()
      }
    }
  }
  if lib.length() == 0 {
    return web_json_err(400, "library empty")
  }
  let hits = tm_neighbor_search(flx_to_qs(query_ca), lib, k~)
  // 把库索引映射到名称便于阅读
  let named : Array[TmsNeighbor] = []
  for h in hits {
    named.push(TmsNeighbor::{
      index: h.index,
      tm: h.tm,
      tm_sym: h.tm_sym,
      rmsd: h.rmsd,
      n_aligned: h.n_aligned,
    })
  }
  let _ = lib_names
  WebResponse::{
    status: 200,
    content_type: "image/svg+xml",
    body: tm_plot_search(named, query_name=query_stored.name),
  }
}

// ---------------------------------------------------------------------------
// 轨迹端点
// ---------------------------------------------------------------------------

///|
/// POST /api/trajectories?name= — body 为多帧 PDB 文本 (帧间 ">>>>" 分隔).
fn web_ep_traj_create(self : BioApiServer, req : WebRequest) -> WebResponse {
  if req.body == "" {
    return web_json_err(400, "empty body: expected multi-frame PDB text")
  }
  // 按 ">>>>" 分割
  let texts : Array[String] = []
  {
    let cur = StringBuilder()
    let mut i = 0
    while i < req.body.length() {
      if i + 3 < req.body.length() &&
        req.body.unsafe_get(i).unsafe_to_char() == '>' &&
        req.body.unsafe_get(i + 1).unsafe_to_char() == '>' &&
        req.body.unsafe_get(i + 2).unsafe_to_char() == '>' &&
        req.body.unsafe_get(i + 3).unsafe_to_char() == '>' {
        texts.push(cur.to_string())
        cur.reset()
        i = i + 4
      } else {
        cur.write_char(req.body.unsafe_get(i).unsafe_to_char())
        i = i + 1
      }
    }
    let last = cur.to_string()
    if last != "" {
      texts.push(last)
    }
  }
  if texts.length() < 2 {
    return web_json_err(400, "need at least 2 frames (separate with '>>>>')")
  }
  // 每帧 → CA 坐标 + 残基编号 (首帧); 帧间 CA 数必须一致 (下游
  // rmsf/pca/fel 以 frames[0].length() 遍历所有帧)
  let ca_frames : Array[Array[Vector3]] = Array(capacity=texts.length())
  let res_ids : Array[Int32] = []
  let mut expected_ca = -1
  for text in texts {
    let st = parse_pdb(text)
    let arr = web_structure_to_atomarray(st)
    if arr.len() == 0 {
      return web_json_err(400, "frame with no ATOM records")
    }
    let (ca, rids) = web_srv_ca_of_arr(arr)
    if expected_ca < 0 {
      if ca.length() == 0 {
        return web_json_err(400, "frame with no CA atoms")
      }
      expected_ca = ca.length()
      for r in rids {
        res_ids.push(r)
      }
    } else if ca.length() != expected_ca {
      return web_json_err(
        400,
        "frame CA count mismatch: expected \{expected_ca}, got \{ca.length()}",
      )
    }
    ca_frames.push(ca)
  }
  let id = "t" + self.next_traj_id.to_string()
  self.next_traj_id = self.next_traj_id + 1
  self.trajectories.set(id, ca_frames)
  self.traj_res_ids.set(id, res_ids)
  self.traj_order.push(id)
  let name = match web_q_str(req, "name") {
    Some(n) => n
    None => id
  }
  let obj : Map[String, JsonValue] = Map([])
  obj.set("id", JsonStr(id))
  obj.set("name", JsonStr(name))
  obj.set("frames", JsonNum(ca_frames.length().to_double()))
  obj.set("residues", JsonNum(res_ids.length().to_double()))
  web_json_ok(JsonObj(obj))
}

///|
/// 全原子 AtomArray → (CA 坐标, 残基编号).
fn web_srv_ca_of_arr(arr : AtomArray) -> (Array[Vector3], Array[Int32]) {
  let cas = arr.filter_ca()
  let coords : Array[Vector3] = []
  for c in cas.coords {
    coords.push(c)
  }
  let res_ids : Array[Int32] = []
  let starts = cas.get_residue_starts()
  let mut i = 0
  while i < starts.length() {
    res_ids.push(cas.res_ids[starts[i]])
    i = i + 1
  }
  (coords, res_ids)
}

///|
/// GET /api/trajectories.
fn web_ep_traj_list(self : BioApiServer, _req : WebRequest) -> WebResponse {
  let out : Array[JsonValue] = []
  for id in self.traj_order {
    match self.trajectories.get(id) {
      Some(frames) => {
        let item : Map[String, JsonValue] = Map([])
        item.set("id", JsonStr(id))
        item.set("frames", JsonNum(frames.length().to_double()))
        out.push(JsonObj(item))
      }
      None => ()
    }
  }
  let obj : Map[String, JsonValue] = Map([])
  obj.set("count", JsonNum(out.length().to_double()))
  obj.set("trajectories", JsonArr(out))
  web_json_ok(JsonObj(obj))
}

///|
/// GET /api/trajectories/{id}/rmsf.svg.
fn web_ep_traj_rmsf(self : BioApiServer, req : WebRequest) -> WebResponse {
  let id = web_captured(req, "/api/trajectories/{id}/rmsf.svg", 2)
  match self.trajectories.get(id) {
    Some(frames) => {
      let r = flx_rmsf_aligned(frames)
      let res_ids = match self.traj_res_ids.get(id) {
        Some(v) => v
        None => Array(capacity=0)
      }
      let segs = flx_flexible_segments(res_ids, r.rmsf_per_atom)
      WebResponse::{
        status: 200,
        content_type: "image/svg+xml",
        body: flx_plot_rmsf(res_ids, r.rmsf_per_atom, segments=segs),
      }
    }
    None => web_json_err(404, "trajectory not found")
  }
}

///|
/// GET /api/trajectories/{id}/pca.json.
fn web_ep_traj_pca(self : BioApiServer, req : WebRequest) -> WebResponse {
  let id = web_captured(req, "/api/trajectories/{id}/pca.json", 2)
  match self.trajectories.get(id) {
    Some(frames) => {
      let pca = flx_pca(frames, n_modes=2)
      if pca.projections.length() == 0 {
        return web_json_err(400, "not enough frames for PCA")
      }
      let eig : Array[JsonValue] = []
      let ve : Array[JsonValue] = []
      for v in pca.eigenvalues {
        eig.push(JsonNum(v))
      }
      for v in pca.variance_explained {
        ve.push(JsonNum(v))
      }
      let pc1 : Array[JsonValue] = []
      let pc2 : Array[JsonValue] = []
      for row in pca.projections {
        pc1.push(JsonNum(if row.length() > 0 { row[0] } else { 0.0 }))
        pc2.push(JsonNum(if row.length() > 1 { row[1] } else { 0.0 }))
      }
      let proj1 : Array[Double] = []
      for v in pc1 {
        match v {
          JsonNum(d) => proj1.push(d)
          _ => ()
        }
      }
      let obj : Map[String, JsonValue] = Map([])
      obj.set("frames", JsonNum(pca.n_frames.to_double()))
      obj.set("eigenvalues", JsonArr(eig))
      obj.set("variance_explained", JsonArr(ve))
      obj.set("cosine_content_pc1", JsonNum(flx_cosine_content(proj1)))
      obj.set("pc1", JsonArr(pc1))
      obj.set("pc2", JsonArr(pc2))
      web_json_ok(JsonObj(obj))
    }
    None => web_json_err(404, "trajectory not found")
  }
}

///|
/// GET /api/trajectories/{id}/fel.svg?bins=.
fn web_ep_traj_fel(self : BioApiServer, req : WebRequest) -> WebResponse {
  let id = web_captured(req, "/api/trajectories/{id}/fel.svg", 2)
  // bins clamp: 用户可控参数不得直达网格分配 (越界/内存放大)
  let mut bins = web_q_int(req, "bins", 16)
  if bins < 2 {
    bins = 2
  }
  if bins > 128 {
    bins = 128
  }
  match self.trajectories.get(id) {
    Some(frames) => {
      // PCA 退化 (恒等轨迹/无 CA) → cv 为空 → FEL empty grid, 提前 400
      let pca = flx_pca(frames, n_modes=2)
      if pca.projections.length() == 0 {
        return web_json_err(
          400, "degenerate trajectory: no PCA modes (identical frames or no CA)",
        )
      }
      let fel = flx_fel_traj_qpoints(frames, bins~, energy_unit="kBT")
      let minima = flx_fel_minima(fel, barrier=2.0)
      WebResponse::{
        status: 200,
        content_type: "image/svg+xml",
        body: flx_plot_fel(fel, minima~, cv1_name="PC1", cv2_name="PC2"),
      }
    }
    None => web_json_err(404, "trajectory not found")
  }
}

// ---------------------------------------------------------------------------
// 入口
// ---------------------------------------------------------------------------

///|
/// QsPoint 帧版 CA 级 FEL 管道 (Web 轨迹库直接存坐标, 不再回转 AtomArray).
fn flx_fel_traj_qpoints(
  frames : Array[Array[Vector3]],
  bins~ : Int32 = 30,
  energy_unit~ : String = "kcal/mol",
) -> FlxFel {
  let pca = flx_pca(frames, n_modes=2)
  let cv1 : Array[Double] = []
  let cv2 : Array[Double] = []
  for row in pca.projections {
    cv1.push(if row.length() > 0 { row[0] } else { 0.0 })
    cv2.push(if row.length() > 1 { row[1] } else { 0.0 })
  }
  flx_fel(cv1, cv2, bins~, temperature=300.0, energy_unit~)
}

///|
/// 请求分发: 路由匹配 → handler / 404 / 405.
pub fn BioApiServer::handle(
  self : BioApiServer,
  req : WebRequest,
) -> WebResponse {
  match web_match_route(self.routes, req.verb, req.path) {
    Some(handler) => handler(req)
    None => web_json_err(404, "no such route: " + req.path)
  }
}

///|
/// 宿主接入点: 原始请求文本 → 原始响应文本 (传输无关).
pub fn BioApiServer::handle_raw(self : BioApiServer, raw : String) -> String {
  match web_parse_request(raw) {
    Some(req) => web_render_response(self.handle(req))
    None => web_render_response(web_json_err(400, "malformed http request"))
  }
}

// ===========================================================================
// 公开响应构造与便捷注册 API（todo4 扩展）
// ===========================================================================

///|
/// JSON 响应构造——私有 web_json_ok 的公开正式 API（外部管线直接构造）。
pub fn web_json_response(status~ : Int32, value~ : JsonValue) -> WebResponse {
  { status, content_type: "application/json", body: json_to_string(value), }
}

///|
/// JSON 错误响应——私有 web_json_err 的公开正式 API：
/// body = {"error": message}。
pub fn web_json_error(status~ : Int32, message~ : String) -> WebResponse {
  let obj : Map[String, JsonValue] = Map([("error", JsonStr(message))])
  {
    status,
    content_type: "application/json",
    body: json_to_string(JsonObj(obj)),
  }
}

///|
/// query 便捷取值——键缺失或值为空串时回退 default（查询参数可选化）。
pub fn web_query_get_or(
  req : WebRequest,
  key~ : String,
  default~ : String,
) -> String {
  match req.query.get(key) {
    Some(v) => if v == "" { default } else { v }
    None => default
  }
}

///|
/// 便捷注册 GET 路由（register_route 糖）。
pub fn BioApiServer::register_get(
  self : BioApiServer,
  path~ : String,
  handler~ : (WebRequest) -> WebResponse,
) -> Unit {
  self.register_route(http_method="GET", path~, handler~)
}

///|
/// 便捷注册 POST 路由（register_route 糖）。
pub fn BioApiServer::register_post(
  self : BioApiServer,
  path~ : String,
  handler~ : (WebRequest) -> WebResponse,
) -> Unit {
  self.register_route(http_method="POST", path~, handler~)
}

///|
/// CORS preflight 预设路由（OPTIONS → 204 空体）。教学级诚实声明：
/// WebResponse 结构无 headers 字段，真实 CORS 响应头透传依赖部署层网关/
/// 代理，本端点仅提供 preflight 探测的 204 快速应答。
pub fn BioApiServer::register_cors_preflight(
  self : BioApiServer,
  path~ : String,
) -> Unit {
  self.register_route(http_method="OPTIONS", path~, handler=fn(_req) {
    { status: 204, content_type: "text/plain", body: "", }
  })
}
