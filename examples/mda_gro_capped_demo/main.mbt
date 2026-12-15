///|
/// mda_gro_capped demo — GRO Writer + capped_distance（第 30 项，读有写无
/// 对称补齐 + lib.distances.capped_distance 对照）.

///|
fn main {
  println("=== 1. GRO Writer（3 原子，Å → nm 单位转换） ===")
  let atoms = [
    @src.UnivAtom::new(
      name="C1",
      resname="ETH",
      chain="A",
      segid="SYS",
      element="C",
      atom_type="C",
      resid=0,
      mass=12.011,
      charge=0.0,
      is_protein=false,
      is_water=false,
      is_backbone=false,
    ),
    @src.UnivAtom::new(
      name="C2",
      resname="ETH",
      chain="A",
      segid="SYS",
      element="C",
      atom_type="C",
      resid=0,
      mass=12.011,
      charge=0.0,
      is_protein=false,
      is_water=false,
      is_backbone=false,
    ),
    @src.UnivAtom::new(
      name="O1",
      resname="ETH",
      chain="A",
      segid="SYS",
      element="O",
      atom_type="O",
      resid=0,
      mass=15.999,
      charge=0.0,
      is_protein=false,
      is_water=false,
      is_backbone=false,
    ),
  ]
  let frame = [
    @src.Vector3::new(10.0, 0.0, 0.0),
    @src.Vector3::new(20.0, 0.0, 0.0),
    @src.Vector3::new(30.0, 0.0, 0.0),
  ]
  let u = @src.Universe::new(
    atoms,
    trajectory=[frame],
    box=@src.PBCBox::from_lengths(30.0, 30.0, 30.0),
  )
  let gro = u.to_gro(title="demo gro")
  println("  gro text (\{gro.length()} chars):")
  for line in gro.split("\n") {
    if line != "" {
      println("    \{line}")
    }
  }

  println("\n=== 2. GRO round-trip（to_gro → from_gro） ===")
  let back = @src.Universe::from_gro(gro)
  println("  atoms=\{back.n_atoms()} frames=\{back.n_frames()}")
  println("  coord[0][0] = \{back.positions_at(0)[0][0]} (Å, 0.01 精度)")

  println("\n=== 3. capped_distance（PBC 最小镜像） ===")
  let a = [[9.0, 0.0, 0.0]]
  let b = [[1.0, 0.0, 0.0]]
  let (p1, d1) = @src.mda_capped_distance(
    a,
    b,
    3.0,
    box=Some([10.0, 10.0, 10.0]),
  )
  println("  with PBC box: pairs=\{p1.length()} d=\{d1[0]} (mirror)")
  let (p2, _) = @src.mda_capped_distance(a, b, 3.0)
  println("  without box:  pairs=\{p2.length()} (raw 8.0 > 3.0)")
  let tri = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [3.0, 0.0, 0.0]]
  let (p3, d3) = @src.mda_capped_distance(tri, tri, 2.0, same=true)
  println(
    "  same-set self: pairs=\{p3.length()} (d(0,1)=\{d3[0]}, d(1,2)=\{d3[1]})",
  )
}
