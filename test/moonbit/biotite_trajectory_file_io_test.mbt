///|
fn biotite_traj_io_frames() -> @src.Trajectory {
  @src.Trajectory::new([
    [[0.0, 0.0, 0.0], [1.0, 2.0, 3.0]],
    [[1.0, 0.0, 0.0], [2.0, 2.0, 3.0]],
  ])
}

///|
fn biotite_traj_io_topology() -> @src.AtomArray {
  let pdb = "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\n" +
    "ATOM      2  CB  ALA A   1       1.000   2.000   3.000  1.00  0.00           C\nEND\n"
  @src.load_structure(pdb, format="pdb") catch {
    _ => abort("valid topology PDB should parse")
  }
}

///|
test "biotite_dcd_file_roundtrip" {
  let trajectory = biotite_traj_io_frames()
  let text = @src.write_dcd(trajectory)
  let file = @src.DCDFile::from_text(text) catch {
    _ => abort("valid DCD should parse")
  }
  assert_eq(file.get_trajectory().num_frames(), 2)
  let frame = file.get_structure(biotite_traj_io_topology(), frame=1) catch {
    _ => abort("DCD frame should map to topology")
  }
  assert_true(@moonbit.assert_num_close(frame.get_coord(0).x, 1.0, 1.0e-6))
  assert_true(@moonbit.assert_num_close(frame.get_coord(1).z, 3.0, 1.0e-6))
  let rewritten = file.to_text() catch {
    _ => abort("DCD writing should succeed")
  }
  assert_true(rewritten.length() > 0)
}

///|
test "biotite_trr_file_roundtrip" {
  let file = @src.TrajectoryFile::from_frames("trr", biotite_traj_io_frames())
  let data = file.to_bytes() catch { _ => abort("TRR writing should succeed") }
  let reread = @src.TRRFile::from_bytes(data) catch {
    _ => abort("written TRR should parse")
  }
  assert_eq(reread.get_trajectory().num_frames(), 2)
  let frame = reread.get_structure(biotite_traj_io_topology(), frame=1) catch {
    _ => abort("TRR frame should map to topology")
  }
  assert_true(@moonbit.assert_num_close(frame.get_coord(0).x, 1.0, 1.0e-4))
}

///|
test "biotite_xtc_file_roundtrip" {
  let box : Array[Double] = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]
  let file = @src.TrajectoryFile::from_frames("xtc", biotite_traj_io_frames(), boxes=[
    box,
  ])
  let data = file.to_bytes() catch { _ => abort("XTC writing should succeed") }
  let reread = @src.XTCFile::from_bytes(data) catch {
    _ => abort("written XTC should parse")
  }
  assert_eq(reread.get_trajectory().num_frames(), 2)
  assert_eq(reread.file.get_box(frame=0).length(), 9)
  let frame = reread.get_structure(biotite_traj_io_topology(), frame=1) catch {
    _ => abort("XTC frame should map to topology")
  }
  assert_true(@moonbit.assert_num_close(frame.get_coord(1).z, 3.0, 1.0e-3))
}

///|
test "biotite_netcdf_file_roundtrip" {
  let file = @src.TrajectoryFile::from_frames("ncdf", biotite_traj_io_frames())
  let data = file.to_bytes() catch {
    _ => abort("NetCDF writing should succeed")
  }
  let reread = @src.NetCDFFile::from_bytes(data) catch {
    _ => abort("written NetCDF should parse")
  }
  assert_eq(reread.get_trajectory().num_frames(), 2)
  let frame = reread.get_structure(biotite_traj_io_topology(), frame=0) catch {
    _ => abort("NetCDF frame should map to topology")
  }
  assert_true(@moonbit.assert_num_close(frame.get_coord(1).y, 2.0, 1.0e-5))
}

///|
test "biotite_trajectory_frame_out_of_range" {
  let file = @src.TrajectoryFile::from_frames("dcd", biotite_traj_io_frames())
  let failed = try {
    ignore(file.get_structure(biotite_traj_io_topology(), frame=5))
    false
  } catch {
    _ => true
  }
  assert_true(failed)
}
