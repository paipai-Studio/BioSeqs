///|
/// web_api demo — 结构解析/比对/可视化封装成 (传输无关的) HTTP 服务.
///
/// BioSeqs 是纯库; 本 demo 模拟宿主: 构造原始 HTTP 请求文本喂给
/// `BioApiServer::handle_raw` (字节进字节出), 打印响应状态行与 JSON 摘要.
/// 真实部署时把 handle_raw 接到任意 HTTP 监听器 (WASM host / JS / native).
///
/// 流程: health → 上传 3 个结构 (PDB 文本) → TM-align / 批量矩阵 / 近邻
/// 检索 / 折叠聚类 → SVG 可视化端点 → 多帧轨迹上传 → RMSF/PCA/FEL 端点 →
/// register_route 自定义端点.

///|
fn helix_pdb(n : Int32) -> String {
  let qs = @src.tms_sample_helix(n)
  let residues : Array[@src.Residue] = []
  let mut i = 0
  for p in qs {
    let atom = @src.Atom::new(
      name="CA",
      coord=@src.Vector3::new(p.x, p.y, p.z),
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
  let st = @src.Structure::new(id="demo", models=[
    @src.Model::new(id=1, chains=[@src.Chain::new(id='A', residues~)]),
  ])
  @src.write_pdb(st)
}

///|
fn bent_pdb(n : Int32) -> String {
  let qs = @src.tms_sample_helix(n)
  let pts : Array[@src.Vector3] = []
  for p in qs {
    pts.push(@src.Vector3::new(p.x, p.y, p.z))
  }
  let half = (n / 2).to_int()
  let bend = 30.0 * 0.017453292519943295
  let h = pts[half]
  let residues : Array[@src.Residue] = []
  let mut i = 0
  while i < pts.length() {
    let p = if i < half {
      pts[i]
    } else {
      let dy = pts[i].y - h.y
      let dz = pts[i].z - h.z
      @src.Vector3::new(
        pts[i].x,
        h.y + dy * @math.cos(bend) - dz * @math.sin(bend),
        h.z + dy * @math.sin(bend) + dz * @math.cos(bend),
      )
    }
    let atom = @src.Atom::new(
      name="CA",
      coord=p,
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
  let st = @src.Structure::new(id="bent", models=[
    @src.Model::new(id=1, chains=[@src.Chain::new(id='A', residues~)]),
  ])
  @src.write_pdb(st)
}

///|
fn traj_pdb(n_frames : Int32) -> String {
  let joined = StringBuilder()
  let mut f = 0
  while f < n_frames {
    let qs = @src.tms_sample_helix(15)
    let residues : Array[@src.Residue] = []
    let mut i = 0
    for p in qs {
      let t = i.to_double() * 0.35 + f.to_double() * 0.3
      let atom = @src.Atom::new(
        name="CA",
        coord=@src.Vector3::new(
          p.x + 0.2 * @math.sin(t),
          p.y + 0.2 * @math.sin(t * 1.3 + 1.1),
          p.z + 0.2 * @math.sin(t * 0.8 + 2.3),
        ),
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
    let st = @src.Structure::new(id="f" + f.to_string(), models=[
      @src.Model::new(id=1, chains=[@src.Chain::new(id='A', residues~)]),
    ])
    if f > 0 {
      joined.write_string(">>>>")
    }
    joined.write_string(@src.write_pdb(st))
    f = f + 1
  }
  joined.to_string()
}

///|
fn body_of(resp : String) -> String {
  // 以空行分隔取 body (演示用)
  let parts = resp.split("\r\n\r\n").collect()
  if parts.length() > 1 {
    parts[1].to_owned()
  } else {
    ""
  }
}

///|
fn status_line(resp : String) -> String {
  let lines = resp.split("\r\n").collect()
  if lines.length() > 0 {
    lines[0].to_owned()
  } else {
    ""
  }
}

///|
fn main {
  let srv = @src.BioApiServer::new(service_name="BioSeqs")

  println("=== 0. Health ===")
  let health = srv.handle_raw("GET /api/health HTTP/1.1\r\n\r\n")
  println(status_line(health))
  println(body_of(health))

  println("\n=== 1. Upload structures (POST /api/structures) ===")
  let uploads : Array[(String, String)] = [
    ("helix_A", helix_pdb(20)),
    ("helix_A2", helix_pdb(20)),
    ("bend_B", bent_pdb(20)),
  ]
  for (name, text) in uploads {
    let resp = srv.handle_raw(
      "POST /api/structures?name=\{name} HTTP/1.1\r\n\r\n" + text,
    )
    println("\{name}: \{status_line(resp)} → \{body_of(resp)}")
  }

  println("\n=== 2. TM-align (POST /api/align/tm) ===")
  let align = srv.handle_raw(
    "POST /api/align/tm?ref=s1&mob=s3 HTTP/1.1\r\n\r\n",
  )
  println(status_line(align))
  println(body_of(align))

  println("\n=== 3. Batch matrix (GET /api/align/matrix) ===")
  let matrix = srv.handle_raw(
    "GET /api/align/matrix?ids=s1,s2,s3 HTTP/1.1\r\n\r\n",
  )
  println(body_of(matrix))

  println("\n=== 4. Neighbor search (GET /api/search) ===")
  let search = srv.handle_raw("GET /api/search?query=s3&k=2 HTTP/1.1\r\n\r\n")
  println(body_of(search))

  println("\n=== 5. Fold clusters (GET /api/clusters) ===")
  let clusters = srv.handle_raw("GET /api/clusters?cutoff=0.5 HTTP/1.1\r\n\r\n")
  println(body_of(clusters))

  println("\n=== 6. SVG visualization endpoints ===")
  let svgs : Array[(String, String)] = [
    ("ca.svg", srv.handle_raw("GET /api/viz/s1/ca.svg HTTP/1.1\r\n\r\n")),
    (
      "align.svg",
      srv.handle_raw("GET /api/viz/align.svg?ref=s1&mob=s3 HTTP/1.1\r\n\r\n"),
    ),
    ("clusters.svg", srv.handle_raw("GET /api/clusters.svg HTTP/1.1\r\n\r\n")),
    (
      "search.svg",
      srv.handle_raw("GET /api/search.svg?query=s3&k=2 HTTP/1.1\r\n\r\n"),
    ),
  ]
  for (name, resp) in svgs {
    println(
      "\{name}: \{status_line(resp)} (\{resp.length()} bytes, svg=\{resp.contains("<svg")})",
    )
  }

  println("\n=== 7. Trajectory endpoints ===")
  let traj = srv.handle_raw(
    "POST /api/trajectories?name=md_run HTTP/1.1\r\n\r\n" + traj_pdb(8),
  )
  println("upload: \{status_line(traj)} → \{body_of(traj)}")
  let rmsf = srv.handle_raw(
    "GET /api/trajectories/t1/rmsf.svg HTTP/1.1\r\n\r\n",
  )
  println("rmsf.svg: \{status_line(rmsf)} (\{rmsf.length()} bytes)")
  let pca = srv.handle_raw("GET /api/trajectories/t1/pca.json HTTP/1.1\r\n\r\n")
  println("pca.json: \{body_of(pca)}")
  let fel = srv.handle_raw(
    "GET /api/trajectories/t1/fel.svg?bins=14 HTTP/1.1\r\n\r\n",
  )
  println("fel.svg: \{status_line(fel)} (\{fel.length()} bytes)")

  println("\n=== 8. Custom endpoint (register_route) ===")
  srv.register_route(http_method="GET", path="/api/ping/{word}", handler=fn(
    req,
  ) {
    let segs = req.path.split("/").collect()
    let obj : Map[String, @src.JsonValue] = Map([])
    obj.set(
      "pong",
      @src.JsonStr(if segs.length() > 3 { segs[3].to_owned() } else { "" }),
    )
    @src.WebResponse::{
      status: 200,
      content_type: "application/json",
      body: @src.json_to_string(@src.JsonObj(obj)),
    }
  })
  let ping = srv.handle_raw("GET /api/ping/bioseqs HTTP/1.1\r\n\r\n")
  println(status_line(ping))
  println(body_of(ping))

  println("\n=== 9. Error handling ===")
  let nf = srv.handle_raw("GET /api/nope HTTP/1.1\r\n\r\n")
  println(status_line(nf) + " → " + body_of(nf))
  let mna = srv.handle_raw("DELETE /api/health HTTP/1.1\r\n\r\n")
  println(status_line(mna) + " → " + body_of(mna))
}
