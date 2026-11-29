///|
fn biotite_trajectory_bytes_to_string(data : Array[Int32]) -> String {
  let buf : FixedArray[UInt16] = FixedArray::make(data.length(), 0)
  for i = 0; i < data.length(); i = i + 1 {
    buf[i] = (data[i] & 0xFF).to_uint16()
  }
  unsafe_from_uint16_fixedarray(buf)
}

///|
fn biotite_xtc_to_trajectory(frames : Array[XtcFrame]) -> Trajectory {
  let out : Array[Array[Array[Double]]] = Array(capacity=frames.length())
  for frame in frames {
    let atoms : Array[Array[Double]] = Array(capacity=frame.natoms)
    for i = 0; i < frame.natoms; i = i + 1 {
      atoms.push([
        frame.coords[i * 3],
        frame.coords[i * 3 + 1],
        frame.coords[i * 3 + 2],
      ])
    }
    out.push(atoms)
  }
  Trajectory::new(out)
}

///|
pub struct TrajectoryFile {
  format : String
  mut trajectory : Trajectory
  boxes : Array[Array[Double]]
}

///|
pub fn TrajectoryFile::from_frames(
  format : String,
  trajectory : Trajectory,
  boxes~ : Array[Array[Double]] = [],
) -> TrajectoryFile {
  { format: format.to_lower(), trajectory, boxes, }
}

///|
pub fn TrajectoryFile::from_bytes(
  format : String,
  data : Array[Int32],
) -> TrajectoryFile raise StructureIOError {
  let fmt = format.to_lower()
  if fmt == "dcd" {
    let trajectory = parse_dcd(biotite_trajectory_bytes_to_string(data))
    return { format: fmt, trajectory, boxes: [], }
  }
  if fmt == "trr" {
    let frames = trr_read(data) catch {
      TrrError(message) => raise StructureIOError(message)
    }
    let boxes : Array[Array[Double]] = Array(capacity=frames.length())
    for frame in frames {
      boxes.push(frame.box)
    }
    return { format: fmt, trajectory: trr_to_trajectory(frames), boxes, }
  }
  if fmt == "xtc" {
    let frames = xtc_read(data) catch {
      XtcError(message) => raise StructureIOError(message)
    }
    let boxes : Array[Array[Double]] = Array(capacity=frames.length())
    for frame in frames {
      boxes.push(frame.box)
    }
    return {
      format: fmt,
      trajectory: biotite_xtc_to_trajectory(frames),
      boxes,
    }
  }
  if fmt == "ncdf" || fmt == "netcdf" {
    let frames = ncdf_read_amber(data) catch {
      NcdfError(message) => raise StructureIOError(message)
    }
    return { format: fmt, trajectory: ncdf_to_trajectory(frames), boxes: [], }
  }
  raise StructureIOError("Unsupported trajectory format: " + format)
}

///|
pub fn TrajectoryFile::read(
  format : String,
  data : Array[Int32],
) -> TrajectoryFile raise StructureIOError {
  TrajectoryFile::from_bytes(format, data)
}

///|
pub fn TrajectoryFile::format(self : TrajectoryFile) -> String {
  self.format
}

///|
pub fn TrajectoryFile::num_frames(self : TrajectoryFile) -> Int32 {
  self.trajectory.num_frames()
}

///|
pub fn TrajectoryFile::num_atoms(self : TrajectoryFile) -> Int32 {
  self.trajectory.num_atoms()
}

///|
pub fn TrajectoryFile::get_trajectory(self : TrajectoryFile) -> Trajectory {
  self.trajectory
}

///|
pub fn TrajectoryFile::set_trajectory(
  self : TrajectoryFile,
  trajectory : Trajectory,
) -> Unit {
  self.trajectory = trajectory
}

///|
pub fn TrajectoryFile::get_box(
  self : TrajectoryFile,
  frame~ : Int32 = 0,
) -> Array[Double] {
  if frame < 0 || frame >= self.boxes.length() {
    []
  } else {
    self.boxes[frame]
  }
}

///|
pub fn TrajectoryFile::get_structure(
  self : TrajectoryFile,
  topology : AtomArray,
  frame~ : Int32 = 0,
) -> AtomArray raise StructureIOError {
  if frame < 0 || frame >= self.trajectory.num_frames() {
    raise StructureIOError("trajectory frame index out of range")
  }
  let coords = self.trajectory.get_frame(frame)
  if coords.length() != topology.len() {
    raise StructureIOError(
      "trajectory frame atom count does not match topology",
    )
  }
  let result = topology.filter(Array::make(topology.len(), true))
  for i = 0; i < coords.length(); i = i + 1 {
    result.coords[i] = Vector3::new(coords[i][0], coords[i][1], coords[i][2])
  }
  result
}

///|
pub fn TrajectoryFile::to_bytes(
  self : TrajectoryFile,
) -> Array[Int32] raise StructureIOError {
  if self.format == "dcd" {
    return string_to_bytes(write_dcd(self.trajectory))
  }
  if self.format == "trr" {
    let frames : Array[TrrFrame] = Array(capacity=self.trajectory.num_frames())
    for i = 0; i < self.trajectory.num_frames(); i = i + 1 {
      let frame = self.trajectory.get_frame(i)
      let coords : Array[Double] = Array(capacity=frame.length() * 3)
      for atom in frame {
        coords.push(atom[0])
        coords.push(atom[1])
        coords.push(atom[2])
      }
      let box = if i < self.boxes.length() { self.boxes[i] } else { [] }
      frames.push(TrrFrame::{
        step: i,
        time: i.to_double(),
        lambda: 0.0,
        box,
        coords,
        velocities: [],
        forces: [],
      })
    }
    let data : Array[Int32] = Array(capacity=0)
    for frame in frames {
      for byte in trr_write_frame(frame) {
        data.push(byte)
      }
    }
    return data
  }
  if self.format == "xtc" {
    let data : Array[Int32] = Array(capacity=0)
    for i = 0; i < self.trajectory.num_frames(); i = i + 1 {
      let frame = self.trajectory.get_frame(i)
      let coords : Array[Double] = Array(capacity=frame.length() * 3)
      for atom in frame {
        coords.push(atom[0])
        coords.push(atom[1])
        coords.push(atom[2])
      }
      let box = if i < self.boxes.length() && self.boxes[i].length() >= 9 {
        self.boxes[i]
      } else {
        let zeros : Array[Double] = Array(capacity=9)
        for _j = 0; _j < 9; _j = _j + 1 {
          zeros.push(0.0)
        }
        zeros
      }
      let xtc = XtcFrame::{
        step: i,
        time: i.to_double(),
        natoms: frame.length(),
        box,
        coords,
      }
      for byte in xtc_write_frame(xtc) {
        data.push(byte)
      }
    }
    return data
  }
  if self.format == "ncdf" || self.format == "netcdf" {
    let frames : Array[NcdfFrame] = Array(capacity=self.trajectory.num_frames())
    for i = 0; i < self.trajectory.num_frames(); i = i + 1 {
      let frame = self.trajectory.get_frame(i)
      let coords : Array[Double] = Array(capacity=frame.length() * 3)
      for atom in frame {
        coords.push(atom[0])
        coords.push(atom[1])
        coords.push(atom[2])
      }
      frames.push(NcdfFrame::{
        coords,
        box_lengths: [],
        box_angles: [],
        time: i.to_double(),
      })
    }
    return ncdf_write_amber(frames, self.trajectory.num_atoms())
  }
  raise StructureIOError("Unsupported trajectory format: " + self.format)
}

///|
pub fn TrajectoryFile::write(
  self : TrajectoryFile,
) -> Array[Int32] raise StructureIOError {
  self.to_bytes()
}

///|
pub struct DCDFile {
  file : TrajectoryFile
}

///|
pub fn DCDFile::from_text(content : String) -> DCDFile raise StructureIOError {
  { file: TrajectoryFile::from_bytes("dcd", string_to_bytes(content)), }
}

///|
pub fn DCDFile::get_trajectory(self : DCDFile) -> Trajectory {
  self.file.get_trajectory()
}

///|
pub fn DCDFile::set_trajectory(self : DCDFile, trajectory : Trajectory) -> Unit {
  self.file.set_trajectory(trajectory)
}

///|
pub fn DCDFile::get_structure(
  self : DCDFile,
  topology : AtomArray,
  frame~ : Int32 = 0,
) -> AtomArray raise StructureIOError {
  self.file.get_structure(topology, frame~)
}

///|
pub fn DCDFile::to_text(self : DCDFile) -> String raise StructureIOError {
  biotite_trajectory_bytes_to_string(self.file.to_bytes())
}

///|
pub struct TRRFile {
  file : TrajectoryFile
}

///|
pub fn TRRFile::from_bytes(
  data : Array[Int32],
) -> TRRFile raise StructureIOError {
  { file: TrajectoryFile::from_bytes("trr", data), }
}

///|
pub fn TRRFile::get_trajectory(self : TRRFile) -> Trajectory {
  self.file.get_trajectory()
}

///|
pub fn TRRFile::get_structure(
  self : TRRFile,
  topology : AtomArray,
  frame~ : Int32 = 0,
) -> AtomArray raise StructureIOError {
  self.file.get_structure(topology, frame~)
}

///|
pub fn TRRFile::to_bytes(self : TRRFile) -> Array[Int32] raise StructureIOError {
  self.file.to_bytes()
}

///|
pub struct XTCFile {
  file : TrajectoryFile
}

///|
pub fn XTCFile::from_bytes(
  data : Array[Int32],
) -> XTCFile raise StructureIOError {
  { file: TrajectoryFile::from_bytes("xtc", data), }
}

///|
pub fn XTCFile::get_trajectory(self : XTCFile) -> Trajectory {
  self.file.get_trajectory()
}

///|
pub fn XTCFile::get_structure(
  self : XTCFile,
  topology : AtomArray,
  frame~ : Int32 = 0,
) -> AtomArray raise StructureIOError {
  self.file.get_structure(topology, frame~)
}

///|
pub fn XTCFile::to_bytes(self : XTCFile) -> Array[Int32] raise StructureIOError {
  self.file.to_bytes()
}

///|
pub struct NetCDFFile {
  file : TrajectoryFile
}

///|
pub fn NetCDFFile::from_bytes(
  data : Array[Int32],
) -> NetCDFFile raise StructureIOError {
  { file: TrajectoryFile::from_bytes("ncdf", data), }
}

///|
pub fn NetCDFFile::get_trajectory(self : NetCDFFile) -> Trajectory {
  self.file.get_trajectory()
}

///|
pub fn NetCDFFile::get_structure(
  self : NetCDFFile,
  topology : AtomArray,
  frame~ : Int32 = 0,
) -> AtomArray raise StructureIOError {
  self.file.get_structure(topology, frame~)
}

///|
pub fn NetCDFFile::to_bytes(
  self : NetCDFFile,
) -> Array[Int32] raise StructureIOError {
  self.file.to_bytes()
}
