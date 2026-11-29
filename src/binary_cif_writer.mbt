///|
fn bcif_write_f64_le(output : Array[Int32], value : Double) -> Unit {
  let bytes : Array[Int32] = Array(capacity=8)
  if value == 0.0 {
    for _i = 0; _i < 8; _i = _i + 1 {
      bytes.push(0)
    }
  } else {
    let sign = if value < 0.0 { 0x80 } else { 0 }
    let mut normalized = value.abs()
    let mut exponent = 0
    while normalized >= 2.0 {
      normalized = normalized / 2.0
      exponent = exponent + 1
    }
    while normalized < 1.0 {
      normalized = normalized * 2.0
      exponent = exponent - 1
    }
    let biased = exponent + 1023
    let mut fraction = normalized - 1.0
    fraction = fraction * 16.0
    let first_nibble = fraction.to_int()
    fraction = fraction - first_nibble.to_double()
    bytes.push(sign + (biased >> 4))
    bytes.push(((biased & 0x0F) << 4) + first_nibble)
    for _i = 0; _i < 6; _i = _i + 1 {
      fraction = fraction * 256.0
      let byte = fraction.to_int()
      bytes.push(byte)
      fraction = fraction - byte.to_double()
    }
  }
  for i = 7; i >= 0; i = i - 1 {
    output.push(bytes[i])
  }
}

///|
fn bcif_write_column(column : BinaryCifColumn) -> BcifMessage {
  let data = match column.data {
    BinaryCifIntegers(values) => {
      let bytes : Array[Int32] = Array(capacity=values.length() * 4)
      for value in values {
        bcif_write_i32_le(bytes, value)
      }
      bcif_message_map([
        ("data", BcifBinaryValue(bytes)),
        ("encoding", bcif_message_array([bcif_byte_array_encoding(3)])),
      ])
    }
    BinaryCifFloats(values) => {
      let bytes : Array[Int32] = Array(capacity=values.length() * 8)
      for value in values {
        bcif_write_f64_le(bytes, value)
      }
      bcif_message_map([
        ("data", BcifBinaryValue(bytes)),
        ("encoding", bcif_message_array([bcif_byte_array_encoding(33)])),
      ])
    }
    BinaryCifStrings(values) => {
      let dictionary : Array[String] = []
      let indices : Array[Int32] = []
      let lookup : Map[String, Int32] = Map([], capacity=values.length())
      for value in values {
        let index = match lookup.get(value) {
          Some(existing) => existing
          None => {
            let created = dictionary.length()
            dictionary.push(value)
            lookup[value] = created
            created
          }
        }
        indices.push(index)
      }
      let mut string_data = ""
      let offsets = [0]
      for value in dictionary {
        string_data = string_data + value
        offsets.push(string_data.length())
      }
      let offset_bytes : Array[Int32] = Array(capacity=offsets.length() * 4)
      for value in offsets {
        bcif_write_i32_le(offset_bytes, value)
      }
      let index_bytes : Array[Int32] = Array(capacity=indices.length())
      for value in indices {
        index_bytes.push(value)
      }
      bcif_message_map([
        ("data", BcifBinaryValue(index_bytes)),
        (
          "encoding",
          bcif_message_array([
            bcif_message_map([
              ("kind", BcifTextValue("StringArray")),
              (
                "dataEncoding",
                bcif_message_array([bcif_byte_array_encoding(4)]),
              ),
              ("stringData", BcifTextValue(string_data)),
              (
                "offsetEncoding",
                bcif_message_array([bcif_byte_array_encoding(3)]),
              ),
              ("offsets", BcifBinaryValue(offset_bytes)),
            ]),
          ]),
        ),
      ])
    }
  }
  let mask = column.mask
  let has_mask = {
    let mut found = false
    for value in mask {
      if value != 0 {
        found = true
        break
      }
    }
    found
  }
  let entries : Array[(String, BcifMessage)] = [
    ("name", BcifTextValue(column.name)),
    ("data", data),
  ]
  if has_mask {
    entries.push(
      (
        "mask",
        bcif_message_map([
          ("data", BcifBinaryValue(mask)),
          ("encoding", bcif_message_array([bcif_byte_array_encoding(4)])),
        ]),
      ),
    )
  }
  bcif_message_map(entries)
}

///|
fn bcif_write_category(category : BinaryCifCategory) -> BcifMessage {
  let columns : Array[BcifMessage] = Array(capacity=category.columns.length())
  for column in category.columns {
    columns.push(bcif_write_column(column))
  }
  bcif_message_map([
    ("name", BcifTextValue(category.name)),
    ("rowCount", BcifIntegerValue(category.row_count)),
    ("columns", bcif_message_array(columns)),
  ])
}

///|
fn bcif_write_block(block : BinaryCifDataBlock) -> BcifMessage {
  let categories : Array[BcifMessage] = Array(
    capacity=block.categories.length(),
  )
  for category in block.categories {
    categories.push(bcif_write_category(category))
  }
  bcif_message_map([
    ("header", BcifTextValue(block.header)),
    ("categories", bcif_message_array(categories)),
  ])
}

///|
pub fn binary_cif_write(file : BinaryCifFile) -> Array[Int32] {
  let blocks : Array[BcifMessage] = Array(capacity=file.data_blocks.length())
  for block in file.data_blocks {
    blocks.push(bcif_write_block(block))
  }
  let root = bcif_message_map([
    ("version", BcifTextValue(file.version)),
    ("encoder", BcifTextValue(file.encoder)),
    ("dataBlocks", bcif_message_array(blocks)),
  ])
  let output : Array[Int32] = Array(capacity=1024)
  bcif_pack_message(output, root)
  output
}
