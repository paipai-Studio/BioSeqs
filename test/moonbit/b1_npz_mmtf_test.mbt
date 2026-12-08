///|
/// B1: NPZ DEFLATE-compressed writes and MMTF group-type deduplication with
/// b-factor / occupancy round-trip.

///|
fn b1_close(a : Double, b : Double) -> Bool {
  let d = a - b
  let abs = if d < 0.0 { -d } else { d }
  abs < 0.001
}

///|
test "b1_npz_deflate_write_roundtrip" {
  // A highly repetitive payload compresses to well below its stored size and
  // reads back identical.
  let values : Array[Double] = Array(capacity=300)
  for i in 0..<300 {
    let _ = i
    values.push((values.length() % 7).to_double())
  }
  let npy = @src.npy_build_int32([300], values.map(fn(v) { v.to_int() }))
  let entries : Array[(String, String)] = [("bulk", npy)]
  let archive = @src.npz_build(entries)
  assert_true(archive.length() < npy.length() * 60 / 100)
  let parsed = @src.npz_parse(archive) catch { _ => abort("npz_parse") }
  assert_eq(parsed.names(), ["bulk"])
  let back = parsed.get("bulk").unwrap().to_ints() catch {
      _ => abort("to_ints")
    }
  assert_eq(back.length(), 300)
  assert_eq(back[0], 0)
  assert_eq(back[6], 6)
  assert_eq(back[299], 299 % 7)
}

///|
test "b1_npz_incompressible_falls_back_stored" {
  // A payload larger than one BGZF block (65505 bytes) is written STORED;
  // reading it back must still succeed.
  let values : Array[Double] = Array(capacity=20000)
  let mut acc = 12345
  for _ in 0..<20000 {
    // LCG pseudo-random integers: incompressible.
    acc = (acc * 1103515245 + 12345) & 0x3FFFFFFF
    values.push(acc.to_double())
  }
  let npy = @src.npy_build_int32([20000], values.map(fn(v) { v.to_int() }))
  let archive = @src.npz_build([("rand", npy)])
  assert_true(archive.length() > npy.length())
  let parsed = @src.npz_parse(archive) catch { _ => abort("npz_parse rand") }
  let back = parsed.get("rand").unwrap().to_ints() catch {
      _ => abort("to_ints rand")
    }
  assert_eq(back.length(), 20000)
  assert_eq(back[17], values[17].to_int())
}

///|
test "b1_mmtf_group_dedup_and_bfactor_roundtrip" {
  let s = @src.MmtfStructure::new()
  let model = @src.MmtfModel::new(model_id=0)
  let chain = @src.MmtfChain::new(chain_id="A", chain_name="A")
  // Two identical ALA residues plus one GLY: the two ALAs must share a
  // single groupList entry.
  for (num, bf, oc) in [(1, 42.5, 0.75), (2, 43.5, 0.85), (3, 9.0, 1.0)] {
    let gname = if num < 3 { "ALA" } else { "GLY" }
    let group = @src.MmtfGroup::new(group_name=gname, group_number=num)
    group.add_atom(
      @src.MmtfAtom::new(
        name="CA",
        serial=num,
        x=num.to_double(),
        y=2.0,
        z=3.0,
        b_factor=bf,
        occupancy=oc,
      ),
    )
    chain.add_group(group)
  }
  model.add_chain(chain)
  s.add_model(model)
  let binary = @src.mmtf_write_binary(s)
  let back = @src.mmtf_read_binary(binary) catch { _ => abort("mmtf_read") }
  assert_eq(back.count_groups(), 3)
  assert_eq(back.count_atoms(), 3)
  let atoms = back.get_atoms()
  assert_eq(atoms.length(), 3)
  assert_true(b1_close(atoms[0].b_factor, 42.5))
  assert_true(b1_close(atoms[0].occupancy, 0.75))
  assert_true(b1_close(atoms[1].b_factor, 43.5))
  assert_true(b1_close(atoms[1].occupancy, 0.85))
  assert_true(b1_close(atoms[2].b_factor, 9.0))
  assert_true(b1_close(atoms[2].occupancy, 1.0))
  assert_eq(atoms[0].name, "CA")
  assert_eq(atoms[2].name, "CA")
  // The two ALA residues deduplicate into one groupList entry.
  assert_eq(back.group_list.length(), 2)
}
