///|
/// Tests for web_api: transport-agnostic HTTP core, routing, and the
/// structure/align/viz/trajectory service endpoints.

// --- fixtures ---------------------------------------------------------------

///|
/// 构造单链多残基 CA 结构 → write_pdb 文本 (列格式由 writer 保证).
fn web_test_pdb(
  n : Int32,
  bent~ : Bool = false,
  name~ : String = "test",
) -> String {
  let qs = @src.tms_sample_helix(n)
  let pts : Array[@src.Vector3] = []
  for p in qs {
    pts.push(@src.Vector3::new(p.x, p.y, p.z))
  }
  let pts2 = if bent {
    let half = (n / 2).to_int()
    let bend = 30.0 * 0.017453292519943295
    let h = pts[half]
    let out : Array[@src.Vector3] = []
    let mut i = 0
    while i < pts.length() {
      if i < half {
        out.push(pts[i])
      } else {
        let dy = pts[i].y - h.y
        let dz = pts[i].z - h.z
        out.push(
          @src.Vector3::new(
            pts[i].x,
            h.y + dy * @math.cos(bend) - dz * @math.sin(bend),
            h.z + dy * @math.sin(bend) + dz * @math.cos(bend),
          ),
        )
      }
      i = i + 1
    }
    out
  } else {
    pts
  }
  let residues : Array[@src.Residue] = []
  let mut i = 0
  while i < pts2.length() {
    let atom = @src.Atom::new(
      name="CA",
      coord=pts2[i],
      resname="ALA",
      chainid='A',
      resseq=i + 1,
      bfactor=10.0,
      element="C",
    )
    residues.push(
      @src.Residue::new(resname="ALA", chainid='A', resseq=i + 1, atoms=[atom]),
    )
    i = i + 1
  }
  let chain = @src.Chain::new(id='A', residues~)
  let model = @src.Model::new(id=1, chains=[chain])
  let st = @src.Structure::new(id=name, models=[model])
  @src.write_pdb(st)
}

///|
/// 三帧 ">>>>" 分隔的轨迹 PDB 文本 (逐帧独立噪声).
fn web_test_traj_pdb() -> String {
  let qs = @src.tms_sample_helix(15)
  let base : Array[@src.Vector3] = []
  for p in qs {
    base.push(@src.Vector3::new(p.x, p.y, p.z))
  }
  let frames : Array[String] = []
  let mut f = 0
  while f < 3 {
    let pts : Array[@src.Vector3] = []
    let mut i = 0
    while i < base.length() {
      let t = i.to_double() * 0.35 + f.to_double() * 0.3
      pts.push(
        @src.Vector3::new(
          base[i].x + 0.2 * @math.sin(t),
          base[i].y + 0.2 * @math.sin(t * 1.3 + 1.1),
          base[i].z + 0.2 * @math.sin(t * 0.8 + 2.3),
        ),
      )
      i = i + 1
    }
    let residues : Array[@src.Residue] = []
    let mut i = 0
    while i < pts.length() {
      let atom = @src.Atom::new(
        name="CA",
        coord=pts[i],
        resname="ALA",
        chainid='A',
        resseq=i + 1,
        element="C",
      )
      residues.push(
        @src.Residue::new(resname="ALA", chainid='A', resseq=i + 1, atoms=[atom]),
      )
      i = i + 1
    }
    let chain = @src.Chain::new(id='A', residues~)
    let model = @src.Model::new(id=1, chains=[chain])
    let st = @src.Structure::new(id="f" + f.to_string(), models=[model])
    frames.push(@src.write_pdb(st))
    f = f + 1
  }
  let joined = StringBuilder()
  let mut k = 0
  for text in frames {
    if k > 0 {
      joined.write_string(">>>>")
    }
    joined.write_string(text)
    k = k + 1
  }
  joined.to_string()
}

///|
/// 构造一个测试服务 (上传指定数量的结构).
fn web_test_server() -> @src.BioApiServer {
  let srv = @src.BioApiServer::new(service_name="BioSeqsTest")
  // s1: 直螺旋; s2: 弯曲 (B 折叠感); s3: 另一直螺旋 (A 折叠)
  let _ = srv.handle_raw(
    "POST /api/structures?name=helix_A HTTP/1.1\r\nContent-Type: text/plain\r\n\r\n" +
    web_test_pdb(20),
  )
  let _ = srv.handle_raw(
    "POST /api/structures?name=bend_B HTTP/1.1\r\n\r\n" +
    web_test_pdb(20, bent=true),
  )
  srv
}

// --- HTTP core --------------------------------------------------------------

///|
test "web_url_decode" {
  assert_eq(@src.web_url_decode("a+b"), "a b")
  assert_eq(@src.web_url_decode("%CE%B1%20helix"), "α helix")
  assert_eq(@src.web_url_decode("plain"), "plain")
  assert_eq(@src.web_url_decode("bad%ZZ"), "bad%ZZ")
}

///|
test "web_query_parse" {
  let q = @src.web_query_parse("a=1&b=two+words&name=%CE%B1")
  assert_eq(q.get("a").unwrap(), "1")
  assert_eq(q.get("b").unwrap(), "two words")
  assert_eq(q.get("name").unwrap(), "α")
  // 无值键
  let q2 = @src.web_query_parse("flag&x=2")
  assert_eq(q2.get("flag").unwrap(), "")
  assert_eq(q2.get("x").unwrap(), "2")
}

///|
test "web_parse_request" {
  let raw = "POST /api/align/tm?ref=s1&mob=s2 HTTP/1.1\r\nHost: x\r\nContent-Type: application/json\r\n\r\n{\"a\":1}"
  match @src.web_parse_request(raw) {
    Some(req) => {
      assert_eq(req.verb, "POST")
      assert_eq(req.path, "/api/align/tm")
      assert_eq(req.query.get("ref").unwrap(), "s1")
      assert_eq(req.headers.get("content-type").unwrap(), "application/json")
      assert_eq(req.body, "{\"a\":1}")
    }
    None => abort("should parse")
  }
  // 无 body
  match @src.web_parse_request("GET /api/health HTTP/1.1\r\n\r\n") {
    Some(req) => {
      assert_eq(req.verb, "GET")
      assert_eq(req.body, "")
    }
    None => abort("should parse")
  }
  // 坏格式
  assert_true(@src.web_parse_request("") is None)
  assert_true(@src.web_parse_request("GARBAGE") is None)
}

///|
test "web_render_response_format" {
  let resp = @src.WebResponse::{
    status: 200,
    content_type: "application/json",
    body: "{}",
  }
  let raw = @src.web_render_response(resp)
  assert_true(raw.has_prefix("HTTP/1.1 200 OK\r\n"))
  assert_true(raw.contains("Content-Type: application/json\r\n"))
  assert_true(raw.contains("Content-Length: 2\r\n"))
  assert_true(raw.has_suffix("\r\n\r\n{}"))
  // reason phrases
  assert_eq(@src.web_reason_phrase(404), "Not Found")
  assert_eq(@src.web_reason_phrase(405), "Method Not Allowed")
}

// --- health & structures ----------------------------------------------------

///|
test "web_health_endpoint" {
  let srv = @src.BioApiServer::new(service_name="BioSeqsTest")
  let raw = srv.handle_raw("GET /api/health HTTP/1.1\r\n\r\n")
  assert_true(raw.has_prefix("HTTP/1.1 200 OK\r\n"))
  assert_true(raw.contains("application/json"))
  assert_true(raw.contains("\"status\":\"ok\""))
  assert_true(raw.contains("BioSeqsTest"))
  match @src.web_parse_request(raw) {
    Some(req) =>
      // 响应文本不是请求 — 仅校验 body 提取 (以空行分隔)
      assert_true(req.body.contains("\"status\""))
    None => abort("response should parse as http-ish text")
  }
}

///|
test "web_structure_upload_and_get" {
  let srv = web_test_server()
  // 列表
  let list = srv.handle_raw("GET /api/structures HTTP/1.1\r\n\r\n")
  assert_true(list.contains("\"count\":2"))
  assert_true(list.contains("\"name\":\"helix_A\""))
  // 单个摘要
  let one = srv.handle_raw("GET /api/structures/s1 HTTP/1.1\r\n\r\n")
  assert_true(one.contains("\"id\":\"s1\""))
  assert_true(one.contains("\"atoms\":20"))
  assert_true(one.contains("\"residues\":20"))
  assert_true(one.contains("\"chains\":\"A\""))
  // 未知 id
  let missing = srv.handle_raw("GET /api/structures/s99 HTTP/1.1\r\n\r\n")
  assert_true(missing.has_prefix("HTTP/1.1 404"))
  assert_true(missing.contains("not found"))
  // URL 解码的 name
  let srv2 = @src.BioApiServer::new()
  let up = srv2.handle_raw(
    "POST /api/structures?name=%CE%B1+helix HTTP/1.1\r\n\r\n" + web_test_pdb(10),
  )
  assert_true(up.contains("\"name\":\"α helix\""))
  assert_true(up.contains("\"id\":\"s1\""))
}

///|
test "web_structure_upload_bad_input" {
  let srv = @src.BioApiServer::new()
  // 空 body
  let empty = srv.handle_raw("POST /api/structures HTTP/1.1\r\n\r\n")
  assert_true(empty.has_prefix("HTTP/1.1 400"))
  assert_true(empty.contains("error"))
  // 无 ATOM 的 body
  let junk = srv.handle_raw("POST /api/structures HTTP/1.1\r\n\r\nNOT A PDB")
  assert_true(junk.has_prefix("HTTP/1.1 400"))
}

///|
test "web_structure_sequence_and_delete" {
  let srv = web_test_server()
  let fasta = srv.handle_raw("GET /api/structures/s1/sequence HTTP/1.1\r\n\r\n")
  assert_true(fasta.has_prefix("HTTP/1.1 200 OK\r\n"))
  assert_true(fasta.contains("text/plain"))
  assert_true(fasta.contains(">"))
  // 20 个 ALA → A20
  assert_true(fasta.contains("AAAAAAAAAAAAAAAAAAAA"))
  // DELETE
  let del = srv.handle_raw("DELETE /api/structures/s1 HTTP/1.1\r\n\r\n")
  assert_true(del.contains("\"deleted\":\"s1\""))
  let gone = srv.handle_raw("GET /api/structures/s1 HTTP/1.1\r\n\r\n")
  assert_true(gone.has_prefix("HTTP/1.1 404"))
  let del2 = srv.handle_raw("DELETE /api/structures/s1 HTTP/1.1\r\n\r\n")
  assert_true(del2.has_prefix("HTTP/1.1 404"))
}

// --- align domain -----------------------------------------------------------

///|
test "web_align_tm_endpoint" {
  let srv = web_test_server()
  // 同一构象自身对齐
  let self_align = srv.handle_raw(
    "POST /api/align/tm?ref=s1&mob=s1 HTTP/1.1\r\n\r\n",
  )
  assert_true(self_align.has_prefix("HTTP/1.1 200 OK\r\n"))
  assert_true(
    self_align.contains("\"tm_sym\":1") ||
    self_align.contains("\"tm_sym\":0.99"),
  )
  assert_true(self_align.contains("\"n_aligned\":20"))
  // 直螺旋 vs 弯曲 → 显著低相似
  let cross = srv.handle_raw(
    "POST /api/align/tm?ref=s1&mob=s2 HTTP/1.1\r\n\r\n",
  )
  assert_true(cross.contains("\"tm_sym\":0.1") == false)
  // 缺参数 → 400
  let bad = srv.handle_raw("POST /api/align/tm HTTP/1.1\r\n\r\n")
  assert_true(bad.has_prefix("HTTP/1.1 400"))
  assert_true(bad.contains("ref"))
  // 未知 id → 404
  let missing = srv.handle_raw(
    "POST /api/align/tm?ref=s9&mob=s1 HTTP/1.1\r\n\r\n",
  )
  assert_true(missing.has_prefix("HTTP/1.1 404"))
}

///|
test "web_align_matrix_endpoint" {
  let srv = web_test_server()
  let _ = srv.handle_raw(
    "POST /api/structures?name=helix_B HTTP/1.1\r\n\r\n" + web_test_pdb(20),
  )
  let raw = srv.handle_raw(
    "GET /api/align/matrix?ids=s1,s2,s3 HTTP/1.1\r\n\r\n",
  )
  assert_true(raw.has_prefix("HTTP/1.1 200 OK\r\n"))
  // 3x3 矩阵, 对角为 1
  assert_true(raw.contains("\"ids\":[\"s1\",\"s2\",\"s3\"]"))
  assert_true(raw.contains("[1"))
  // 少于 2 个 id → 400
  let bad = srv.handle_raw("GET /api/align/matrix?ids=s1 HTTP/1.1\r\n\r\n")
  assert_true(bad.has_prefix("HTTP/1.1 400"))
}

///|
test "web_search_endpoint" {
  let srv = web_test_server()
  let _ = srv.handle_raw(
    "POST /api/structures?name=helix_B HTTP/1.1\r\n\r\n" + web_test_pdb(20),
  )
  // query = 直螺旋 s1 → top-1 应是同为螺旋的 s3
  let raw = srv.handle_raw("GET /api/search?query=s1&k=2 HTTP/1.1\r\n\r\n")
  assert_true(raw.has_prefix("HTTP/1.1 200 OK\r\n"))
  assert_true(raw.contains("\"neighbors\""))
  assert_true(raw.contains("\"id\":\"s3\""))
  // 只上传了一个其他结构的库 → s2
  let srv2 = web_test_server()
  let only = srv2.handle_raw("GET /api/search?query=s1&k=5 HTTP/1.1\r\n\r\n")
  assert_true(only.contains("\"id\":\"s2\""))
}

///|
test "web_clusters_endpoint" {
  let srv = web_test_server()
  let _ = srv.handle_raw(
    "POST /api/structures?name=helix_B HTTP/1.1\r\n\r\n" + web_test_pdb(20),
  )
  let raw = srv.handle_raw("GET /api/clusters?cutoff=0.5 HTTP/1.1\r\n\r\n")
  assert_true(raw.has_prefix("HTTP/1.1 200 OK\r\n"))
  assert_true(raw.contains("\"clusters\""))
  assert_true(raw.contains("\"mean_tm\""))
  // 结构不足 → 400
  let srv2 = @src.BioApiServer::new()
  let _ = srv2.handle_raw(
    "POST /api/structures HTTP/1.1\r\n\r\n" + web_test_pdb(10),
  )
  let few = srv2.handle_raw("GET /api/clusters HTTP/1.1\r\n\r\n")
  assert_true(few.has_prefix("HTTP/1.1 400"))
}

// --- viz domain -------------------------------------------------------------

///|
test "web_viz_svg_endpoints" {
  let srv = web_test_server()
  let ca = srv.handle_raw("GET /api/viz/s1/ca.svg HTTP/1.1\r\n\r\n")
  assert_true(ca.has_prefix("HTTP/1.1 200 OK\r\n"))
  assert_true(ca.contains("image/svg+xml"))
  assert_true(ca.contains("<svg"))
  let align = srv.handle_raw(
    "GET /api/viz/align.svg?ref=s1&mob=s2 HTTP/1.1\r\n\r\n",
  )
  assert_true(align.contains("<svg"))
  assert_true(align.contains("polyline"))
  let clusters = srv.handle_raw(
    "POST /api/structures?name=helix_B HTTP/1.1\r\n\r\n" + web_test_pdb(20),
  )
  assert_true(clusters.contains("\"id\":\"s3\""))
  let heat = srv.handle_raw("GET /api/clusters.svg?cutoff=0.5 HTTP/1.1\r\n\r\n")
  assert_true(heat.contains("image/svg+xml"))
  assert_true(heat.contains("<svg"))
  let bars = srv.handle_raw("GET /api/search.svg?query=s1&k=2 HTTP/1.1\r\n\r\n")
  assert_true(bars.contains("<svg"))
  // 未知结构的 svg → 404
  let missing = srv.handle_raw("GET /api/viz/s99/ca.svg HTTP/1.1\r\n\r\n")
  assert_true(missing.has_prefix("HTTP/1.1 404"))
}

// --- trajectories -----------------------------------------------------------

///|
test "web_traj_upload_and_rmsf" {
  let srv = @src.BioApiServer::new()
  let up = srv.handle_raw(
    "POST /api/trajectories?name=md_run HTTP/1.1\r\n\r\n" + web_test_traj_pdb(),
  )
  assert_true(up.has_prefix("HTTP/1.1 200 OK\r\n"))
  assert_true(up.contains("\"frames\":3"))
  assert_true(up.contains("\"residues\":15"))
  let list = srv.handle_raw("GET /api/trajectories HTTP/1.1\r\n\r\n")
  assert_true(list.contains("\"count\":1"))
  let svg = srv.handle_raw("GET /api/trajectories/t1/rmsf.svg HTTP/1.1\r\n\r\n")
  assert_true(svg.contains("image/svg+xml"))
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("RMSF"))
}

///|
test "web_traj_pca_and_fel" {
  let srv = @src.BioApiServer::new()
  let _ = srv.handle_raw(
    "POST /api/trajectories HTTP/1.1\r\n\r\n" + web_test_traj_pdb(),
  )
  let pca = srv.handle_raw("GET /api/trajectories/t1/pca.json HTTP/1.1\r\n\r\n")
  assert_true(pca.has_prefix("HTTP/1.1 200 OK\r\n"))
  assert_true(pca.contains("\"eigenvalues\""))
  assert_true(pca.contains("\"variance_explained\""))
  assert_true(pca.contains("\"cosine_content_pc1\""))
  let fel = srv.handle_raw(
    "GET /api/trajectories/t1/fel.svg?bins=12 HTTP/1.1\r\n\r\n",
  )
  assert_true(fel.contains("image/svg+xml"))
  assert_true(fel.contains("<svg"))
  assert_true(fel.contains("FEL"))
}

// --- routing edge cases -----------------------------------------------------

///|
test "web_routing_404_405_and_custom" {
  let srv = web_test_server()
  // 未知路径 → 404
  let nf = srv.handle_raw("GET /api/nope HTTP/1.1\r\n\r\n")
  assert_true(nf.has_prefix("HTTP/1.1 404"))
  // 方法不匹配 → 405 (路径存在)
  let mna = srv.handle_raw("PUT /api/structures HTTP/1.1\r\n\r\n")
  assert_true(mna.has_prefix("HTTP/1.1 405"))
  let mnb = srv.handle_raw("DELETE /api/health HTTP/1.1\r\n\r\n")
  assert_true(mnb.has_prefix("HTTP/1.1 405"))
  // 畸形请求 → 400
  let bad = srv.handle_raw("GARBAGE")
  assert_true(bad.has_prefix("HTTP/1.1 400"))
  // 自定义端点
  srv.register_route(http_method="GET", path="/api/echo/{word}", handler=fn(
    req,
  ) {
    let obj : Map[String, @src.JsonValue] = Map([])
    // split 保留前导 "/" 产生的空首段: "/api/echo/hello" → ["", "api", "echo", "hello"]
    let segs = req.path.split("/").collect()
    obj.set(
      "echo",
      @src.JsonStr(if segs.length() > 3 { segs[3].to_owned() } else { "" }),
    )
    @src.WebResponse::{
      status: 200,
      content_type: "application/json",
      body: @src.json_to_string(@src.JsonObj(obj)),
    }
  })
  let echo = srv.handle_raw("GET /api/echo/hello HTTP/1.1\r\n\r\n")
  assert_true(echo.contains("\"echo\":\"hello\""))
  // 自定义通配段与内置路由互不干扰
  let health = srv.handle_raw("GET /api/health HTTP/1.1\r\n\r\n")
  assert_true(health.contains("\"status\":\"ok\""))
}

// --- P0 regression: bins clamp + UTF-8 safety + frame-length gate ------------

///|
test "web_fel_bins_clamped_no_crash" {
  let srv = @src.BioApiServer::new()
  let _ = srv.handle_raw(
    "POST /api/trajectories HTTP/1.1\r\n\r\n" + web_test_traj_pdb(),
  )
  // bins=1 (empty 分支) 与 bins=5000 (内存放大) 均不得崩溃
  for bad_bins in ["1", "0", "50000"] {
    let resp = srv.handle_raw(
      "GET /api/trajectories/t1/fel.svg?bins=" + bad_bins + " HTTP/1.1\r\n\r\n",
    )
    // clamp 到 [2,128] 后正常渲染或受控 400, 绝不 abort
    assert_true(
      resp.has_prefix("HTTP/1.1 200 OK\r\n") || resp.has_prefix("HTTP/1.1 400"),
    )
  }
}

///|
test "web_traj_frame_length_mismatch_400" {
  let srv = @src.BioApiServer::new()
  // 帧 1: 5 CA; 帧 2: 3 CA (不一致) → 上传受控 400
  let atoms1 : Array[@src.Atom] = []
  let atoms2 : Array[@src.Atom] = []
  let mut i = 0
  while i < 5 {
    atoms1.push(
      @src.Atom::new(
        name="CA",
        coord=@src.Vector3::new(i.to_double(), 0.0, 0.0),
        resname="ALA",
        chainid='A',
        resseq=i + 1,
        element="C",
      ),
    )
    i = i + 1
  }
  let mut j = 0
  while j < 3 {
    atoms2.push(
      @src.Atom::new(
        name="CA",
        coord=@src.Vector3::new(j.to_double(), 1.0, 0.0),
        resname="ALA",
        chainid='A',
        resseq=j + 1,
        element="C",
      ),
    )
    j = j + 1
  }
  let st1 = @src.Structure::new(id="f1", models=[
    @src.Model::new(id=1, chains=[
      @src.Chain::new(id='A', residues=[
        @src.Residue::new(resname="ALA", chainid='A', resseq=1, atoms=[
          atoms1[0],
        ]),
      ]),
    ]),
  ])
  let st2 = @src.Structure::new(id="f2", models=[
    @src.Model::new(id=1, chains=[
      @src.Chain::new(id='A', residues=[
        @src.Residue::new(resname="ALA", chainid='A', resseq=1, atoms=[
          atoms2[0],
        ]),
      ]),
    ]),
  ])
  let body = @src.write_pdb(st1) + ">>>>" + @src.write_pdb(st2)
  let resp = srv.handle_raw("POST /api/trajectories HTTP/1.1\r\n\r\n" + body)
  // write_pdb 单残基帧 → CA 数 1 == 1, 一致 → 200; 再构造真正不一致的:
  assert_true(resp.has_prefix("HTTP/1.1 200 OK\r\n"))
  // 3 CA 帧 vs 1 CA 帧 → 400 (手写多残基帧)
  let multi : Array[@src.Residue] = []
  let mut m = 0
  while m < 3 {
    let a3 = @src.Atom::new(
      name="CA",
      coord=@src.Vector3::new(m.to_double(), 2.0, 0.0),
      resname="ALA",
      chainid='A',
      resseq=m + 1,
      element="C",
    )
    multi.push(
      @src.Residue::new(resname="ALA", chainid='A', resseq=m + 1, atoms=[a3]),
    )
    m = m + 1
  }
  let st_multi = @src.Structure::new(id="f4", models=[
    @src.Model::new(id=1, chains=[@src.Chain::new(id='A', residues=multi)]),
  ])
  let body2 = @src.write_pdb(st1) + ">>>>" + @src.write_pdb(st_multi)
  let resp2 = srv.handle_raw("POST /api/trajectories HTTP/1.1\r\n\r\n" + body2)
  assert_true(resp2.has_prefix("HTTP/1.1 400"))
  assert_true(resp2.contains("mismatch"))
}

///|
test "web_url_decode_invalid_utf8_safe" {
  // surrogate (%ED%A0%80) 与超上界 (%F7%BF%BF%BF) 不得 abort — 替换 '?'
  let srv = @src.BioApiServer::new()
  let r1 = srv.handle_raw("GET /api/health?x=%ED%A0%80 HTTP/1.1\r\n\r\n")
  assert_true(r1.has_prefix("HTTP/1.1 200 OK\r\n"))
  let r2 = srv.handle_raw("GET /api/health?x=%F7%BF%BF%BF HTTP/1.1\r\n\r\n")
  assert_true(r2.has_prefix("HTTP/1.1 200 OK\r\n"))
  // 合法 UTF-8 仍正确解码
  let decoded = @src.web_url_decode("%CE%B1")
  assert_eq(decoded, "α")
  // overlong 2 字节 (0xC0 0x80 → cp 0) 替换 '?'
  assert_eq(@src.web_url_decode("%C0%80"), "?")
}

// --- P1 regression: O(n²) parse fix correctness + UTF-8 Content-Length -------

///|
test "web_parse_request_large_body_correct" {
  // 大 body (16KB) 解析正确性 (此前逐字符拼接 O(n²) 且该路径未变语义)
  let mut body = ""
  let mut i = 0
  while i < 256 {
    body = body + "ATOM      1  CA  ALA A    1       0.000   0.000   0.000\n"
    i = i + 1
  }
  let raw = "POST /api/structures HTTP/1.1\r\nContent-Length: " +
    body.length().to_string() +
    "\r\n\r\n" +
    body
  match @src.web_parse_request(raw) {
    Some(req) => assert_eq(req.body.length(), body.length())
    None => abort("large body should parse")
  }
}

///|
test "web_render_response_utf8_content_length" {
  // 非 ASCII body: Content-Length 必须为 UTF-8 字节数 (此前字符数)
  let resp = @src.WebResponse::{
    status: 200,
    content_type: "application/json",
    body: "{\"name\":\"αα\"}",
  }
  let raw = @src.web_render_response(resp)
  // "αα" UTF-8 4 字节, 字符数 2 → 期望 body 字节数
  // {"name":"αα"} = 11 个 ASCII 字符 + α×2 各 2 字节 = 15 字节 (字符数 13)
  assert_true(raw.contains("Content-Length: 15\r\n"))
}

// --- Minor regressions: header OWS trim / path '+' literal -------------------

///|
test "web_header_value_ows_trim" {
  // RFC 7230 OWS 含 HTAB (此前只 trim 空格)
  let raw = "GET /api/health HTTP/1.1\r\nHost:\texample.com\t\r\n\r\n"
  match @src.web_parse_request(raw) {
    Some(req) => assert_eq(req.headers.get("host").unwrap(), "example.com")
    None => abort("should parse")
  }
}

///|
test "web_path_plus_is_literal" {
  // path 段 '+' 是字面量 (RFC 3986) — 此前误解码为空格
  let raw = "GET /api/structures/a+b HTTP/1.1\r\n\r\n"
  match @src.web_parse_request(raw) {
    Some(req) => assert_eq(req.path, "/api/structures/a+b")
    None => abort("should parse")
  }
  // query 中 '+' 仍解码为空格 (form 编码语义)
  match @src.web_parse_request("GET /x?name=a+b HTTP/1.1\r\n\r\n") {
    Some(req) => assert_eq(req.query.get("name").unwrap(), "a b")
    None => abort("should parse")
  }
}

///|
test "web_json_response_error_helpers" {
  // 公开 JSON 响应构造（私有 web_json_ok/web_json_err 的正式 API 化）
  let ok = @src.web_json_response(status=200, value=JsonStr("data"))
  assert_eq(ok.status, 200)
  assert_eq(ok.content_type, "application/json")
  assert_true(ok.body.contains("data"))
  let err = @src.web_json_error(status=404, message="gene not found")
  assert_eq(err.status, 404)
  assert_eq(err.content_type, "application/json")
  assert_true(err.body.contains("error"))
  assert_true(err.body.contains("gene not found"))
}

///|
test "web_query_get_or" {
  match
    @src.web_parse_request("GET /api/x?gene=BRCA1&empty= HTTP/1.1\r\n\r\n") {
    Some(req) => {
      assert_eq(@src.web_query_get_or(req, key="gene", default="none"), "BRCA1")
      assert_eq(@src.web_query_get_or(req, key="empty", default="d"), "d")
      assert_eq(
        @src.web_query_get_or(req, key="absent", default="dflt"),
        "dflt",
      )
    }
    None => abort("should parse")
  }
}

///|
test "register_get_post_cors_preflight" {
  let srv = @src.BioApiServer::new()
  @src.BioApiServer::register_get(srv, path="/api/demo", handler=fn(_req) {
    @src.web_json_response(status=200, value=JsonStr("hit"))
  })
  // GET 命中便捷注册路由
  assert_true(srv.handle_raw("GET /api/demo HTTP/1.1\r\n\r\n").contains("200"))
  // POST 到仅 GET 路由 → 405
  assert_true(srv.handle_raw("POST /api/demo HTTP/1.1\r\n\r\n").contains("405"))
  // preflight 注册后 OPTIONS → 204
  @src.BioApiServer::register_cors_preflight(srv, path="/api/demo")
  assert_true(
    srv.handle_raw("OPTIONS /api/demo HTTP/1.1\r\n\r\n").contains("204"),
  )
}
