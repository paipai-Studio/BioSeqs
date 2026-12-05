///|
fn biotite_seq_io_fastq_sample() -> String {
  "@read1\nACGT\n+\nIIII\n@read2\nTGCA\n+\nJJJJ\n"
}

///|
fn biotite_seq_io_genbank_sample() -> String {
  "LOCUS       TEST               21 bp    DNA     linear   PRI 01-JAN-2000\n" +
  "DEFINITION  Test sequence.\n" +
  "ACCESSION   TEST\n" +
  "VERSION     TEST.1  GI:12345\n" +
  "SOURCE      synthetic construct\n" +
  "DBLINK      BioProject: PRJNA1\n" +
  "FEATURES             Location/Qualifiers\n" +
  "     source          1..21\n" +
  "                     /organism=\"synthetic\"\n" +
  "     CDS             1..21\n" +
  "                     /gene=\"test\"\n" +
  "ORIGIN\n" +
  "        1 atgcatgcat gcatgcatgc a\n" +
  "//\n"
}

///|
fn biotite_seq_io_gff_sample() -> String {
  "##gff-version 3\n" +
  "chr1\ttest\tgene\t1\t100\t.\t+\t.\tID=g1;Name=gene1\n" +
  "chr1\ttest\tCDS\t10\t90\t.\t+\t0\tID=c1;Parent=g1\n" +
  "##FASTA\n" +
  ">chr1\n" +
  "ACGTACGTACGTACGT\n"
}

///|
fn biotite_seq_io_clustal_sample() -> String {
  "CLUSTAL W (1.81) multiple sequence alignment\n" +
  "\n" +
  "\n" +
  "seq1     AC-DEFG\n" +
  "seq2     ACDEFG-\n" +
  "          *\n"
}

///|
fn biotite_seq_io_a3m_sample() -> String {
  ">query\nACDEFG\n>target1\nACdEFG\n>target2\nAC-FG\n"
}

///|
test "biotite_fastq_file_roundtrip" {
  let file = @src.FastqFile::from_text(biotite_seq_io_fastq_sample()) catch {
    _ => abort("valid FASTQ should parse")
  }
  assert_eq(file.len(), 2)
  assert_eq(file.get_sequence("read1"), Some("ACGT"))
  assert_eq(file.get_quality("read1"), Some([40, 40, 40, 40]))
  file.set_sequence("read1", "AAAA", quality=Some([40, 40, 40, 40])) catch {
    _ => abort("FASTQ update should succeed")
  }
  assert_eq(file.get_sequence("read1"), Some("AAAA"))
  let text = file.to_text() catch { _ => abort("FASTQ writing should succeed") }
  let reparsed = @src.FastqFile::from_text(text) catch {
    _ => abort("written FASTQ should parse")
  }
  assert_eq(reparsed.len(), 2)
  assert_eq(reparsed.get_sequence("read1"), Some("AAAA"))
}

///|
test "biotite_fasta_a3m_alignments" {
  let file = @src.FastaFile::from_a3m_text(biotite_seq_io_a3m_sample())
  assert_eq(file.get_sequence("query"), Some("ACDEFG"))
  let alignments = file.get_a3m_alignments() catch {
    _ => abort("valid A3M should parse")
  }
  assert_eq(alignments.length(), 2)
  assert_eq(alignments[0].query, "AC-DEFG")
  assert_eq(alignments[0].target, "ACDEFG-")
  assert_eq(alignments[1].query, "ACDEFG")
  assert_eq(alignments[1].target, "AC-FG-")
}

///|
test "biotite_fasta_a3m_set_roundtrip" {
  let file = @src.FastaFile::from_a3m_text(biotite_seq_io_a3m_sample())
  let alignments = file.get_a3m_alignments() catch {
    _ => abort("valid A3M should parse")
  }
  let rebuilt = @src.FastaFile::from_text(">placeholder\nA\n")
  rebuilt.set_a3m_alignments(alignments) catch {
    _ => abort("A3M rebuild should succeed")
  }
  assert_eq(rebuilt.get_sequence("query"), Some("ACDEFG"))
  let again = rebuilt.get_a3m_alignments() catch {
    _ => abort("rebuilt A3M should parse")
  }
  assert_eq(again.length(), 2)
  assert_eq(again[0].query, "AC-DEFG")
  assert_eq(again[0].target, "ACDEFG-")
}

///|
test "biotite_fasta_file_alignment" {
  let file = @src.FastaFile::from_text(">a\nAC-D\n>b\nACED\n")
  let align = file.get_alignment() catch {
    _ => abort("aligned FASTA should convert")
  }
  assert_eq(align.sequences.length(), 2)
  assert_eq(align.sequences[0].0, "a")
  assert_eq(align.sequences[0].1, "AC-D")
}

///|
test "biotite_genbank_file_metadata" {
  let file = @src.GenBankFile::from_text(biotite_seq_io_genbank_sample())
  assert_eq(file.len(), 1)
  assert_eq(file.get_sequence(), Some("ATGCATGCATGCATGCATGCA"))
  match file.get_locus() {
    Some(locus) => {
      assert_eq(locus.name, "TEST")
      assert_eq(locus.length, 21)
      assert_eq(locus.molecule_type, "DNA")
      assert_eq(locus.topology, "linear")
      assert_eq(locus.division, "PRI")
      assert_eq(locus.date, "01-JAN-2000")
    }
    None => fail("LOCUS should parse")
  }
  assert_eq(file.get_accession(), Some("TEST"))
  assert_eq(file.get_version(), Some("TEST.1"))
  assert_eq(file.get_gi(), Some("12345"))
  assert_eq(file.get_source(), Some("synthetic construct"))
  assert_eq(file.get_db_link(), Some("BioProject: PRJNA1"))
  assert_eq(file.get_definition(), Some("Test sequence."))
  assert_eq(file.get_annotation().features.length(), 2)
  match file.get_annotated_sequence() {
    Some(annotated) => assert_eq(annotated.sequence.length(), 21)
    None => fail("annotated sequence should exist")
  }
}

///|
test "biotite_genbank_file_set_sequence" {
  let file = @src.GenBankFile::from_text(biotite_seq_io_genbank_sample())
  file.set_sequence("AAAAAA")
  assert_eq(file.get_sequence(), Some("AAAAAA"))
  assert_true(file.to_text().contains("aaaaaa"))
  match @src.GenBankFile::from_text(file.to_text()).get_sequence() {
    Some(sequence) => assert_eq(sequence, "AAAAAA")
    None => fail("rewritten GenBank sequence should parse")
  }
}

///|
test "biotite_gff_file_annotation" {
  let file = @src.GFFFile::from_text(biotite_seq_io_gff_sample())
  let annotation = file.get_annotation()
  assert_eq(annotation.features.length(), 2)
  assert_eq(file.get_sequence("chr1"), Some("ACGTACGTACGTACGT"))
  match file.get_annotated_sequence(seqid="chr1") {
    Some(annotated) => {
      assert_eq(annotated.sequence, "ACGTACGTACGTACGT")
      assert_eq(annotated.annotation.features.length(), 2)
    }
    None => fail("GFF embedded FASTA should yield annotated sequence")
  }
}

///|
test "biotite_gff_file_set_annotation" {
  let source = @src.GFFFile::from_text(biotite_seq_io_gff_sample())
  let annotation = source.get_annotation()
  let target = @src.GFFFile::from_text("##gff-version 3\n")
  target.set_annotation(annotation)
  assert_eq(target.get_annotation().features.length(), 2)
  let text = target.to_text()
  assert_true(text.contains("ID=g1"))
  assert_true(text.contains("ID=c1"))
}

///|
test "biotite_clustal_file_roundtrip" {
  let file = @src.ClustalFile::from_text(biotite_seq_io_clustal_sample()) catch {
    _ => abort("valid CLUSTAL should parse")
  }
  assert_eq(file.num_sequences(), 2)
  let align = file.get_alignment()
  assert_eq(align.sequences.length(), 2)
  assert_eq(align.sequences[0].0, "seq1")
  assert_eq(align.sequences[0].1, "AC-DEFG")
  let text = file.to_text() catch {
    _ => abort("CLUSTAL writing should succeed")
  }
  let reparsed = @src.ClustalFile::from_text(text) catch {
    _ => abort("written CLUSTAL should parse")
  }
  assert_eq(reparsed.get_alignment().sequences[1].1, "ACDEFG-")
}
