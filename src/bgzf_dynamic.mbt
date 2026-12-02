// ============================================================================
// bgzf_dynamic — dynamic-Huffman DEFLATE encoder (BTYPE=10) for BGZF blocks.
//
// Replays the shared LZ77 token stream from `bgzf_lz77_tokens`, builds
// length-limited Huffman codes (15 bits for literals/lengths and distances,
// 7 bits for the code-length alphabet), and emits an RFC 1951 dynamic block.
// `bgzf_build_block` picks the smallest of fixed, dynamic and stored.
// ============================================================================

///|
/// One run-length encoded code-length token for the dynamic block header.
priv struct BgzfClToken {
  sym : Int32
  extra_bits : Int32
  extra_val : Int32
}

///|
/// Build length-limited Huffman code lengths from symbol frequencies using a
/// classic O(n^2) tree build. If the tree depth exceeds `max_bits` the
/// frequencies are halved (non-zero values stay at least 1) and the tree is
/// rebuilt, which converges to a balanced tree of depth <= ceil(log2(n)).
fn bgzf_huffman_lengths(freqs : Array[Int32], max_bits : Int32) -> Array[Int32] {
  let n = freqs.length()
  let lens : Array[Int32] = Array::make(n, 0)
  if n == 0 {
    return lens
  }
  let work : Array[Int32] = Array::make(n, 0)
  for i = 0; i < n; i = i + 1 {
    work[i] = freqs[i]
  }
  let mut iter = 0
  while iter < 24 {
    for i = 0; i < n; i = i + 1 {
      lens[i] = 0
    }
    let active : Array[Bool] = Array::make(n, false)
    let mut used = 0
    for i = 0; i < n; i = i + 1 {
      if work[i] > 0 {
        active[i] = true
        used = used + 1
      }
    }
    if used == 0 {
      // No symbols to encode.
      return lens
    }
    if used == 1 {
      // DEFLATE requires at least two codes; promote one zero-frequency
      // symbol so the single real symbol gets a 1-bit code.
      for i = 0; i < n; i = i + 1 {
        if work[i] == 0 {
          active[i] = true
          used = 2
          break
        }
      }
    }
    let nodes_w : Array[Int32] = Array(capacity=n * 2)
    let nodes_parent : Array[Int32] = Array(capacity=n * 2)
    let nodes_sym : Array[Int32] = Array(capacity=n * 2)
    for i = 0; i < n; i = i + 1 {
      if active[i] {
        nodes_w.push(work[i])
        nodes_parent.push(-1)
        nodes_sym.push(i)
      }
    }
    let mut roots = nodes_w.length()
    while roots > 1 {
      let mut min1 = -1
      for j = 0; j < nodes_w.length(); j = j + 1 {
        if nodes_parent[j] == -1 && (min1 < 0 || nodes_w[j] < nodes_w[min1]) {
          min1 = j
        }
      }
      let mut min2 = -1
      for j = 0; j < nodes_w.length(); j = j + 1 {
        if nodes_parent[j] == -1 &&
          j != min1 &&
          (min2 < 0 || nodes_w[j] < nodes_w[min2]) {
          min2 = j
        }
      }
      if min1 < 0 || min2 < 0 {
        break
      }
      let parent = nodes_w.length()
      nodes_w.push(nodes_w[min1] + nodes_w[min2])
      nodes_parent.push(-1)
      nodes_sym.push(-1)
      nodes_parent[min1] = parent
      nodes_parent[min2] = parent
      roots = roots - 1
    }
    let mut max_depth = 0
    for j = 0; j < nodes_w.length(); j = j + 1 {
      let sym = nodes_sym[j]
      if sym >= 0 {
        let mut depth = 0
        let mut p = j
        while nodes_parent[p] >= 0 {
          p = nodes_parent[p]
          depth = depth + 1
        }
        if depth == 0 {
          depth = 1
        }
        lens[sym] = depth
        if depth > max_depth {
          max_depth = depth
        }
      }
    }
    if max_depth <= max_bits {
      return lens
    }
    // Depth overflow: flatten the frequency distribution and rebuild.
    for i = 0; i < n; i = i + 1 {
      if work[i] > 1 {
        work[i] = work[i] / 2
      }
    }
    iter = iter + 1
  }
  lens
}

///|
/// Canonical Huffman codes for `lens`, bit-reversed for LSB-first output.
fn bgzf_canonical_codes(lens : Array[Int32], max_bits : Int32) -> Array[Int32] {
  let codes : Array[Int32] = Array::make(lens.length(), 0)
  let bl_count : Array[Int32] = Array::make(max_bits + 1, 0)
  for i = 0; i < lens.length(); i = i + 1 {
    let l = lens[i]
    if l > 0 && l <= max_bits {
      bl_count[l] = bl_count[l] + 1
    }
  }
  let next_code : Array[Int32] = Array::make(max_bits + 1, 0)
  let mut code = 0
  for bits = 1; bits <= max_bits; bits = bits + 1 {
    code = (code + bl_count[bits - 1]) << 1
    next_code[bits] = code
  }
  for i = 0; i < lens.length(); i = i + 1 {
    let l = lens[i]
    if l > 0 && l <= max_bits {
      codes[i] = bgzf_fixed_reverse(next_code[l], l)
      next_code[l] = next_code[l] + 1
    }
  }
  codes
}

///|
/// Run-length encode a concatenated lit/len + dist code-length sequence into
/// the DEFLATE 16/17/18 repeat tokens.
fn bgzf_rle_code_lengths(lens : Array[Int32]) -> Array[BgzfClToken] {
  let out : Array[BgzfClToken] = Array(capacity=lens.length())
  let n = lens.length()
  let mut i = 0
  while i < n {
    let v = lens[i]
    let mut run = 1
    while i + run < n && lens[i + run] == v {
      run = run + 1
    }
    if v == 0 {
      let mut r = run
      while r >= 11 {
        let take = if r > 138 { 138 } else { r }
        out.push(BgzfClToken::{ sym: 18, extra_bits: 7, extra_val: take - 11, })
        r = r - take
      }
      if r >= 3 {
        out.push(BgzfClToken::{ sym: 17, extra_bits: 3, extra_val: r - 3, })
        r = 0
      }
      while r > 0 {
        out.push(BgzfClToken::{ sym: 0, extra_bits: 0, extra_val: 0, })
        r = r - 1
      }
    } else {
      out.push(BgzfClToken::{ sym: v, extra_bits: 0, extra_val: 0, })
      let mut r = run - 1
      while r >= 3 {
        let take = if r > 6 { 6 } else { r }
        out.push(BgzfClToken::{ sym: 16, extra_bits: 2, extra_val: take - 3, })
        r = r - take
      }
      while r > 0 {
        out.push(BgzfClToken::{ sym: v, extra_bits: 0, extra_val: 0, })
        r = r - 1
      }
    }
    i = i + run
  }
  out
}

///|
/// Order in which the code-length alphabet lengths are written (RFC 1951).
let bgzf_cl_order : Array[Int32] = [
  16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
]

///|
/// Emit a dynamic-Huffman (BTYPE=10) DEFLATE stream (BFINAL=1) for `tokens`.
fn bgzf_dynamic_emit(tokens : Array[BgzfToken]) -> String {
  let lit_freq : Array[Int32] = Array::make(286, 0)
  let dist_freq : Array[Int32] = Array::make(30, 0)
  // End-of-block is always present.
  lit_freq[256] = 1
  for t in tokens {
    if t.len_sym < 0 {
      lit_freq[t.lit] = lit_freq[t.lit] + 1
    } else {
      lit_freq[t.len_sym] = lit_freq[t.len_sym] + 1
      dist_freq[t.dist_sym] = dist_freq[t.dist_sym] + 1
    }
  }
  let lit_lens = bgzf_huffman_lengths(lit_freq, 15)
  let dist_lens = bgzf_dynamic_dist_lengths(dist_freq)
  let mut hlit = 286
  while hlit > 257 && lit_lens[hlit - 1] == 0 {
    hlit = hlit - 1
  }
  let mut hdist = 30
  while hdist > 1 && dist_lens[hdist - 1] == 0 {
    hdist = hdist - 1
  }
  let seq : Array[Int32] = Array(capacity=hlit + hdist)
  for i = 0; i < hlit; i = i + 1 {
    seq.push(lit_lens[i])
  }
  for i = 0; i < hdist; i = i + 1 {
    seq.push(dist_lens[i])
  }
  let cl_tokens = bgzf_rle_code_lengths(seq)
  let cl_freq : Array[Int32] = Array::make(19, 0)
  for t in cl_tokens {
    cl_freq[t.sym] = cl_freq[t.sym] + 1
  }
  let cl_lens = bgzf_huffman_lengths(cl_freq, 7)
  let cl_codes = bgzf_canonical_codes(cl_lens, 7)
  let lit_codes = bgzf_canonical_codes(lit_lens, 15)
  let dist_codes = bgzf_canonical_codes(dist_lens, 15)
  let mut hclen = 19
  while hclen > 4 && cl_lens[bgzf_cl_order[hclen - 1]] == 0 {
    hclen = hclen - 1
  }
  let bw = BgzfBitWriter::new()
  // BFINAL=1, BTYPE=10
  bw.put(1, 1)
  bw.put(2, 2)
  bw.put(hlit - 257, 5)
  bw.put(hdist - 1, 5)
  bw.put(hclen - 4, 4)
  for i = 0; i < hclen; i = i + 1 {
    bw.put(cl_lens[bgzf_cl_order[i]], 3)
  }
  for t in cl_tokens {
    bw.put(cl_codes[t.sym], cl_lens[t.sym])
    if t.extra_bits > 0 {
      bw.put(t.extra_val, t.extra_bits)
    }
  }
  for t in tokens {
    if t.len_sym < 0 {
      bw.put(lit_codes[t.lit], lit_lens[t.lit])
    } else {
      bw.put(lit_codes[t.len_sym], lit_lens[t.len_sym])
      if t.len_extra_bits > 0 {
        bw.put(t.len_extra_val, t.len_extra_bits)
      }
      bw.put(dist_codes[t.dist_sym], dist_lens[t.dist_sym])
      if t.dist_extra_bits > 0 {
        bw.put(t.dist_extra_val, t.dist_extra_bits)
      }
    }
  }
  bw.put(lit_codes[256], lit_lens[256])
  bw.finish()
}

///|
/// Distance code lengths. Unlike the literal tree, an all-zero distance table
/// stays all zero (no distance codes are emitted for a literal-only block).
fn bgzf_dynamic_dist_lengths(dist_freq : Array[Int32]) -> Array[Int32] {
  let mut used = 0
  for f in dist_freq {
    if f > 0 {
      used = used + 1
    }
  }
  if used == 0 {
    Array::make(dist_freq.length(), 0)
  } else {
    bgzf_huffman_lengths(dist_freq, 15)
  }
}
