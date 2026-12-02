///|
/// Tests for the P2-30 binary MMTF (MessagePack) reader.

///|
fn mmtf_bin_close(a : Double, b : Double) -> Bool {
  let d = a - b
  let abs = if d < 0.0 { -d } else { d }
  abs < 0.001
}

///|
let mmtf_bin_fixture : String = "\u{00de}\u{0000}\u{0013}\u{00ab}\u{006d}\u{006d}\u{0074}\u{0066}\u{0056}\u{0065}\u{0072}\u{0073}\u{0069}\u{006f}\u{006e}\u{00a5}" +
  "\u{0031}\u{002e}\u{0030}\u{002e}\u{0030}\u{00ac}\u{006d}\u{006d}\u{0074}\u{0066}\u{0050}\u{0072}\u{006f}\u{0064}\u{0075}\u{0063}" +
  "\u{0065}\u{0072}\u{00a4}\u{0074}\u{0065}\u{0073}\u{0074}\u{00ab}\u{0073}\u{0074}\u{0072}\u{0075}\u{0063}\u{0074}\u{0075}\u{0072}" +
  "\u{0065}\u{0049}\u{0064}\u{00a4}\u{0054}\u{0045}\u{0053}\u{0054}\u{00a5}\u{0074}\u{0069}\u{0074}\u{006c}\u{0065}\u{00ab}\u{0062}" +
  "\u{0069}\u{006e}\u{0061}\u{0072}\u{0079}\u{0020}\u{006d}\u{006d}\u{0074}\u{0066}\u{00a9}\u{006e}\u{0075}\u{006d}\u{004d}\u{006f}" +
  "\u{0064}\u{0065}\u{006c}\u{0073}\u{0001}\u{00a9}\u{006e}\u{0075}\u{006d}\u{0043}\u{0068}\u{0061}\u{0069}\u{006e}\u{0073}\u{0001}" +
  "\u{00a9}\u{006e}\u{0075}\u{006d}\u{0047}\u{0072}\u{006f}\u{0075}\u{0070}\u{0073}\u{0001}\u{00a8}\u{006e}\u{0075}\u{006d}\u{0041}" +
  "\u{0074}\u{006f}\u{006d}\u{0073}\u{0002}\u{00a8}\u{006e}\u{0075}\u{006d}\u{0042}\u{006f}\u{006e}\u{0064}\u{0073}\u{0001}\u{00ae}" +
  "\u{0063}\u{0068}\u{0061}\u{0069}\u{006e}\u{0073}\u{0050}\u{0065}\u{0072}\u{004d}\u{006f}\u{0064}\u{0065}\u{006c}\u{0093}\u{0002}" +
  "\u{0001}\u{00c4}\u{0008}\u{0000}\u{0000}\u{0000}\u{0001}\u{0000}\u{0000}\u{0000}\u{0001}\u{00ae}\u{0067}\u{0072}\u{006f}\u{0075}" +
  "\u{0070}\u{0073}\u{0050}\u{0065}\u{0072}\u{0043}\u{0068}\u{0061}\u{0069}\u{006e}\u{0093}\u{0002}\u{0001}\u{00c4}\u{0008}\u{0000}" +
  "\u{0000}\u{0000}\u{0001}\u{0000}\u{0000}\u{0000}\u{0001}\u{00ad}\u{0067}\u{0072}\u{006f}\u{0075}\u{0070}\u{0054}\u{0079}\u{0070}" +
  "\u{0065}\u{004c}\u{0069}\u{0073}\u{0074}\u{0093}\u{0002}\u{0001}\u{00c4}\u{0008}\u{0000}\u{0000}\u{0000}\u{0000}\u{0000}\u{0000}" +
  "\u{0000}\u{0001}\u{00ab}\u{0063}\u{0068}\u{0061}\u{0069}\u{006e}\u{0049}\u{0064}\u{004c}\u{0069}\u{0073}\u{0074}\u{0091}\u{00a1}" +
  "\u{0041}\u{00a9}\u{0067}\u{0072}\u{006f}\u{0075}\u{0070}\u{004c}\u{0069}\u{0073}\u{0074}\u{0091}\u{0086}\u{00a9}\u{0067}\u{0072}" +
  "\u{006f}\u{0075}\u{0070}\u{004e}\u{0061}\u{006d}\u{0065}\u{00a3}\u{0047}\u{004c}\u{0059}\u{00ac}\u{0061}\u{0074}\u{006f}\u{006d}" +
  "\u{004e}\u{0061}\u{006d}\u{0065}\u{004c}\u{0069}\u{0073}\u{0074}\u{0092}\u{00a1}\u{004e}\u{00a2}\u{0043}\u{0041}\u{00ab}\u{0065}" +
  "\u{006c}\u{0065}\u{006d}\u{0065}\u{006e}\u{0074}\u{004c}\u{0069}\u{0073}\u{0074}\u{0092}\u{00a1}\u{004e}\u{00a1}\u{0043}\u{00b0}" +
  "\u{0066}\u{006f}\u{0072}\u{006d}\u{0061}\u{006c}\u{0043}\u{0068}\u{0061}\u{0072}\u{0067}\u{0065}\u{004c}\u{0069}\u{0073}\u{0074}" +
  "\u{0092}\u{0000}\u{0000}\u{00ac}\u{0063}\u{0068}\u{0065}\u{006d}\u{0043}\u{006f}\u{006d}\u{0070}\u{0054}\u{0079}\u{0070}\u{0065}" +
  "\u{00a7}\u{0070}\u{0065}\u{0070}\u{0074}\u{0069}\u{0064}\u{0065}\u{00b0}\u{0073}\u{0069}\u{006e}\u{0067}\u{006c}\u{0065}\u{004c}" +
  "\u{0065}\u{0074}\u{0074}\u{0065}\u{0072}\u{0043}\u{006f}\u{0064}\u{0065}\u{00a1}\u{0047}\u{00a7}\u{0078}\u{0043}\u{006f}\u{006f}" +
  "\u{0072}\u{0064}\u{0073}\u{0093}\u{0003}\u{0002}\u{00c4}\u{0008}\u{0000}\u{0000}\u{0003}\u{00e8}\u{0000}\u{0000}\u{0000}\u{0002}" +
  "\u{00a7}\u{0079}\u{0043}\u{006f}\u{006f}\u{0072}\u{0064}\u{0073}\u{0093}\u{0003}\u{0002}\u{00c4}\u{0010}\u{0000}\u{0000}\u{000b}" +
  "\u{00b8}\u{0000}\u{0000}\u{0000}\u{0001}\u{0000}\u{0000}\u{0003}\u{00e8}\u{0000}\u{0000}\u{0000}\u{0001}\u{00a7}\u{007a}\u{0043}" +
  "\u{006f}\u{006f}\u{0072}\u{0064}\u{0073}\u{0093}\u{0003}\u{0002}\u{00c4}\u{0010}\u{0000}\u{0000}\u{0013}\u{0088}\u{0000}\u{0000}" +
  "\u{0000}\u{0001}\u{0000}\u{0000}\u{0003}\u{00e8}\u{0000}\u{0000}\u{0000}\u{0001}\u{00ac}\u{0062}\u{006f}\u{006e}\u{0064}\u{0041}" +
  "\u{0074}\u{006f}\u{006d}\u{004c}\u{0069}\u{0073}\u{0074}\u{0093}\u{0002}\u{0002}\u{00c4}\u{0010}\u{0000}\u{0000}\u{0000}\u{0000}" +
  "\u{0000}\u{0000}\u{0000}\u{0001}\u{0000}\u{0000}\u{0000}\u{0001}\u{0000}\u{0000}\u{0000}\u{0001}\u{00ad}\u{0062}\u{006f}\u{006e}" +
  "\u{0064}\u{004f}\u{0072}\u{0064}\u{0065}\u{0072}\u{004c}\u{0069}\u{0073}\u{0074}\u{0093}\u{0002}\u{0001}\u{00c4}\u{0008}\u{0000}" +
  "\u{0000}\u{0000}\u{0001}\u{0000}\u{0000}\u{0000}\u{0001}"

///|
test "p2_30_read_binary_hierarchy" {
  let structure = @src.mmtf_read_binary(mmtf_bin_fixture) catch {
    _ => abort("mmtf_read_binary")
  }
  assert_eq(structure.structure_id, "TEST")
  assert_eq(structure.total_num_models, 1)
  assert_eq(structure.get_num_models(), 1)
  let models = structure.get_models()
  let chains = models[0].get_chains()
  assert_eq(chains.length(), 1)
  assert_eq(chains[0].chain_id, "A")
  let groups = chains[0].get_groups()
  assert_eq(groups.length(), 1)
  assert_eq(groups[0].group_name, "GLY")
  assert_eq(groups[0].single_letter_code, "G")
  let atoms = groups[0].get_atoms()
  assert_eq(atoms.length(), 2)
  assert_eq(atoms[0].name, "N")
  assert_eq(atoms[1].name, "CA")
  assert_true(mmtf_bin_close(atoms[0].x, 1.0))
  assert_true(mmtf_bin_close(atoms[1].x, 2.0))
  assert_true(mmtf_bin_close(atoms[1].y, 4.0))
  assert_true(mmtf_bin_close(atoms[1].z, 6.0))
  assert_eq(structure.bonds.length(), 1)
  assert_eq(structure.bonds[0].atom_index1, 0)
  assert_eq(structure.bonds[0].atom_index2, 1)
}

///|
test "p2_30_load_structure_mmtf" {
  let array = @src.load_structure(mmtf_bin_fixture, format="mmtf") catch {
    _ => abort("load mmtf")
  }
  assert_eq(array.len(), 2)
  assert_eq(array.names[0], "N")
  assert_eq(array.names[1], "CA")
  assert_eq(array.elements[1], "C")
  assert_eq(array.res_names[0], "GLY")
  assert_eq(array.chain_ids[0], 'A')
  assert_true(mmtf_bin_close(array.coords[0].x, 1.0))
  assert_true(mmtf_bin_close(array.coords[1].z, 6.0))
  assert_eq(array.bonds.len(), 1)
  assert_true(array.bonds.are_bonded(0, 1))
}

///|
test "p2_30_text_reader_still_works" {
  let structure = @src.mmtf_sample()
  let text = @src.mmtf_write_text(structure)
  let back = @src.mmtf_read_text(text)
  assert_eq(back.total_num_models, structure.total_num_models)
  assert_eq(back.get_num_models(), structure.get_num_models())
}

///|
test "mmtf_write_binary: round-trip sample structure" {
  let original = @src.mmtf_sample()
  let binary = @src.mmtf_write_binary(original)
  assert_true(binary.length() > 0)
  let back = @src.mmtf_read_binary(binary) catch {
    _ => abort("mmtf_write_binary round-trip")
  }
  assert_eq(back.structure_id, original.structure_id)
  assert_eq(back.total_num_models, original.get_num_models())
  assert_eq(back.total_num_chains, original.get_chains().length())
  assert_eq(back.total_num_groups, original.get_groups().length())
  assert_eq(back.total_num_atoms, original.get_atoms().length())
  assert_eq(back.total_num_bonds, original.bonds.length())
  let orig_chains = original.get_chains()
  let back_chains = back.get_chains()
  assert_eq(back_chains.length(), orig_chains.length())
  for i = 0; i < orig_chains.length(); i = i + 1 {
    assert_eq(back_chains[i].chain_id, orig_chains[i].chain_id)
    let orig_groups = orig_chains[i].get_groups()
    let back_groups = back_chains[i].get_groups()
    assert_eq(back_groups.length(), orig_groups.length())
    for g = 0; g < orig_groups.length(); g = g + 1 {
      assert_eq(back_groups[g].group_name, orig_groups[g].group_name)
      assert_eq(
        back_groups[g].single_letter_code,
        orig_groups[g].single_letter_code,
      )
    }
  }
  let orig_atoms = original.get_atoms()
  let back_atoms = back.get_atoms()
  assert_eq(back_atoms.length(), orig_atoms.length())
  for i = 0; i < orig_atoms.length(); i = i + 1 {
    assert_eq(back_atoms[i].name, orig_atoms[i].name)
    assert_eq(back_atoms[i].element, orig_atoms[i].element)
    assert_true(mmtf_bin_close(back_atoms[i].x, orig_atoms[i].x))
    assert_true(mmtf_bin_close(back_atoms[i].y, orig_atoms[i].y))
    assert_true(mmtf_bin_close(back_atoms[i].z, orig_atoms[i].z))
  }
  assert_eq(back.bonds.length(), original.bonds.length())
  for i = 0; i < original.bonds.length(); i = i + 1 {
    assert_eq(back.bonds[i].atom_index1, original.bonds[i].atom_index1)
    assert_eq(back.bonds[i].atom_index2, original.bonds[i].atom_index2)
    assert_eq(back.bonds[i].bond_order, original.bonds[i].bond_order)
  }
}
