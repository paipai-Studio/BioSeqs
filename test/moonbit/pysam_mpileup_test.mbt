///|
/// Tests for `samtools mpileup` CLI output.

///|
let cli_mp_ref : String = ">chr1\n" + "A".repeat(1000) + "\n"

///|
test "samtools_cli_mpileup_without_reference" {
  let out = @src.samtools_run(["mpileup", "-B", "-r", "chr1:101-104"], cli_sam) catch {
    _ => abort("mpileup")
  }
  assert_true(out.contains("chr1\t101\tN\t"))
  assert_true(out.contains("chr1\t104\tN\t"))
  assert_true(!out.contains("chr1\t105\t"))
}

///|
test "samtools_cli_mpileup_with_reference" {
  let out = @src.samtools_run(
    ["mpileup", "-B", "-r", "chr1:101-102"],
    cli_sam,
    reference=cli_mp_ref,
  ) catch {
    _ => abort("mpileup ref")
  }
  assert_true(out.contains("chr1\t101\tA\t"))
  assert_true(out.contains("chr1\t102\tA\t"))
  assert_true(!out.contains("chr1\t103\t"))
}
