// ============================================================================
// index_detect — identify the on-disk index format from its magic bytes.
// ============================================================================

///|
/// Returns `"bai"`, `"tbi"`, `"csi"` or `"unknown"` for raw index bytes.
pub fn index_format(data : String) -> String {
  if data.length() < 4 {
    return "unknown"
  }
  let b0 = data.unsafe_get(0).to_int()
  let b1 = data.unsafe_get(1).to_int()
  let b2 = data.unsafe_get(2).to_int()
  let b3 = data.unsafe_get(3).to_int()
  if b0 == 0x42 && b1 == 0x41 && b2 == 0x49 && b3 == 0x01 {
    return "bai"
  }
  if b0 == 0x54 && b1 == 0x42 && b2 == 0x49 && b3 == 0x01 {
    return "tbi"
  }
  if b0 == 0x43 && b1 == 0x53 && b2 == 0x49 && b3 == 0x01 {
    return "csi"
  }
  "unknown"
}
