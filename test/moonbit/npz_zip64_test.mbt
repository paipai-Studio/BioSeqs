///|
/// Tests for ZIP64 NPZ reading. The fixture is a hand-built ZIP64 archive
/// containing one `data.npy` float32 array [1.0, 2.0].

///|
let zip64_npz_base64 = "UEsDBC0AAAAAAAAAAAAAAAAA//////////8IAAAAZGF0YS5ucHmTTlVNUFkBAHYAeydkZXNjcic6ICc8ZjQnLCAnZm9ydHJhbl9vcmRlcic6IEZhbHNlLCAnc2hhcGUnOiAoMiwpLCB9ICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgICAgCgAAgD8AAABAUEsBAi0ALQAAAAAAAAAAAAAAAAD//////////wgAHAAAAAAAAAAAAAAA/////2RhdGEubnB5AQAYAIgAAAAAAAAAiAAAAAAAAAAAAAAAAAAAAFBLBgYsAAAAAAAAAC0ALQAAAAAAAAAAAAEAAAAAAAAAAQAAAAAAAABSAAAAAAAAAK4AAAAAAAAAUEsGBwAAAAAAAQAAAAAAAAEAAABQSwUGAAAAAP///////////////wAA"

///|
test "npz_parse: ZIP64 central directory and EOCD" {
  let data = @src.base64_decode(zip64_npz_base64)
  let archive = @src.npz_parse(data) catch {
    _ => abort("ZIP64 NPZ should parse")
  }
  let names = archive.names()
  assert_eq(names.length(), 1)
  assert_eq(names[0], "data")
  let array = archive.get("data").unwrap()
  assert_eq(array.descr(), "<f4")
  assert_eq(array.shape().length(), 1)
  assert_eq(array.shape()[0], 2)
}
