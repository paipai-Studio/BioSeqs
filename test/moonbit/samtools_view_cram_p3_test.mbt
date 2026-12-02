///|
/// Tests for P3: `samtools view -C` CRAM output via `bam_to_cram`.

///|
/// Base64-encoded raw BAM (read1/read2/read3 on chr1 at 100/200/300).
let p3_bam_base64 = "QkFNAR8AAABASEQJVk46MS42CkBTUQlTTjpjaHIxCUxOOjEwMDAKAQAAAAUAAABjaHIxAOgDAABNAAAAAAAAAGQAAAAGPEkSAQADAAgAAAD//////////wAAAAByZWFkMQCAAAAAEkgSSAAAAAAAAAAATk1pAAAAAE1EWjgAQVNpCAAAAFhTQStXAAAAAAAAAMgAAAAGFEkSAgAABgUAAAD//////////wAAAAByZWFkMgBAAAAAEQAAABJIEAAAAAAATk1pAQAAAEFTZgAAkEBSR1pncnAxAFhBQkMDAAAAAQIDRQAAAAAAAAAsAQAABihJEgEAEAAGAAAA//////////8AAAAAcmVhZDMAYAAAAP///wAAAAAAAE1DYwFTQ0P6U0lz/f9VSVNg6g=="

///|
let p3_sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\nread1\t0\tchr1\t101\t60\t4M\t*\t0\t0\tACGT\tIIII\nread2\t0\tchr1\t201\t60\t4M\t*\t0\t0\tACGT\tIIII\n"

///|
test "P3: samtools view -C emits CRAM that round-trips" {
  let cram_bytes = @src.samtools_run(["view", "-C"], p3_sam) catch {
    _ => abort("samtools view -C")
  }
  assert_true(@src.is_cram_magic(cram_bytes))
  let cram = @src.parse_cram(cram_bytes) catch { _ => abort("parse_cram") }
  assert_eq(cram.records.length(), 2)
  assert_eq(cram.records[0].read_features.read_name, "read1")
  assert_eq(cram.records[1].read_features.read_name, "read2")
}

///|
test "P3: bam_to_cram preserves record positions" {
  let bam = @src.parse_bam(@src.base64_decode(p3_bam_base64)) catch {
    _ => abort("parse_bam")
  }
  let cram = @src.bam_to_cram(bam)
  assert_eq(cram.records[0].pos, 100)
  assert_eq(cram.records[1].pos, 200)
  assert_eq(cram.records[2].pos, 300)
  assert_eq(cram.header.references.length(), 1)
  assert_eq(cram.header.references[0].name, "chr1")
  let bytes = cram.to_cram_bytes()
  let back = @src.parse_cram(bytes) catch { _ => abort("parse_cram direct") }
  assert_eq(back.records.length(), 3)
}
