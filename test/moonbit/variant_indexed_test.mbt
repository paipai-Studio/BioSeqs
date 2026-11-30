///|
/// Tests for unified VCF/BCF opening and indexed region access (tabix/CSI +
/// BGZF virtual-offset seeks).

///|
let vi_vcf_text : String = "##fileformat=VCFv4.2\n" +
  "##contig=<ID=chr1,length=1000>\n" +
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
  "chr1\t100\t.\tA\tC\t30\tPASS\t.\n" +
  "chr1\t200\t.\tG\tT\t40\tPASS\t.\n"

///|
test "open_variant_text_and_bgzf" {
  let text = @src.open_variant(vi_vcf_text)
  match text {
    Some(@src.VariantSource::Vcf(f)) => assert_eq(f.records.length(), 2)
    _ => abort("text VCF should open")
  }
  let bgzf = @src.bgzf_compress(vi_vcf_text) catch { _ => abort("compress") }
  let gz = @src.open_variant(bgzf)
  match gz {
    Some(@src.VariantSource::Vcf(f)) => assert_eq(f.records.length(), 2)
    _ => abort("bgzf VCF should open")
  }
  let recs = match gz {
    Some(src) => src.fetch("chr1", 190, 210)
    None => []
  }
  assert_eq(recs.length(), 1)
}

///|
test "vcf_indexed_fetch_region" {
  let bgzf = @src.bgzf_compress(vi_vcf_text) catch { _ => abort("compress") }
  let bytes = @src.tabix_index(bgzf) catch { _ => abort("tabix_index") }
  let idx = @src.VcfIndexedFile::open(bgzf, bytes) catch {
    _ => abort("open vcf indexed")
  }
  let recs = idx.fetch("chr1", 190, 210) catch { _ => abort("fetch") }
  assert_eq(recs.length(), 1)
  assert_eq(recs[0].pos, 200)
  let all = idx.fetch("chr1", 1, 1000) catch { _ => abort("fetch all") }
  assert_eq(all.length(), 2)
}

///|
test "bcf_indexed_fetch_region" {
  let raw = bcf_fixture()
  let bgzf = @src.bgzf_compress(raw) catch { _ => abort("compress bcf") }
  let csi_bytes = @src.csi_index(bgzf) catch { _ => abort("csi_index") }
  let idx = @src.BcfIndexedFile::open(bgzf, csi_bytes) catch {
    _ => abort("open bcf indexed")
  }
  let chr1 = idx.fetch("chr1", 100, 110) catch { _ => abort("fetch chr1") }
  assert_eq(chr1.length(), 1)
  assert_eq(chr1[0].chrom, "chr1")
  let chr2 = idx.fetch("chr2", 190, 210) catch { _ => abort("fetch chr2") }
  assert_eq(chr2.length(), 1)
  assert_eq(chr2[0].chrom, "chr2")
}

///|
test "open_indexed_variant_dispatch" {
  let vcf_bgzf = @src.bgzf_compress(vi_vcf_text) catch {
    _ => abort("compress")
  }
  let tbi = @src.build_tabix_index_from_bgzf(vcf_bgzf) catch {
    _ => abort("build tabix")
  }
  let vcf_idx = @src.open_indexed_variant(vcf_bgzf, @src.serialize_tabix(tbi))
  match vcf_idx {
    Some(@src.VariantIndexedFile::Vcf(_)) => ()
    _ => abort("should dispatch to VCF")
  }
  let bcf_bgzf = @src.bgzf_compress(bcf_fixture()) catch {
    _ => abort("compress bcf")
  }
  let csi = @src.build_csi_from_bgzf(bcf_bgzf) catch { _ => abort("build csi") }
  let bcf_bytes = @src.csi_index(bcf_bgzf) catch { _ => abort("csi_index") }
  let bcf_idx = @src.open_indexed_variant(bcf_bgzf, bcf_bytes)
  match bcf_idx {
    Some(@src.VariantIndexedFile::Bcf(_)) => ()
    _ => abort("should dispatch to BCF")
  }
  let recs = match bcf_idx {
    Some(src) => src.fetch("chr1", 100, 110) catch { _ => [] }
    None => []
  }
  assert_eq(recs.length(), 1)
  ignore(csi)
}
