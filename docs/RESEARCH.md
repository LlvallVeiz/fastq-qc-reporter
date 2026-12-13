# Research notes — FASTQ QC

## Why QC first
Raw sequencing reads carry adapter contamination, quality decay
toward the 3' end, duplication from PCR, and base-composition bias.
Checking these before alignment/assembly prevents wasted compute
and silent bias. FastQC (Andrews) established the module-based
Pass/Warn/Fail report this tool mirrors in miniature; MultiQC
(Ewels et al. 2016) aggregates such reports across samples — the
`batch` subcommand's summary CSV is a step in that direction.

## FASTQ format and Phred scores
A FASTQ record is four lines: `@` header, sequence, `+` separator,
quality string (Cock et al. 2010). Each quality character encodes a
Phred score Q = -10*log10(P_error): Q20 = 1% error, Q30 = 0.1%.
Two ASCII offsets exist historically: Phred+33 (Sanger, Illumina
1.8+) and Phred+64 (legacy Illumina 1.3-1.7). This tool
auto-detects from the observed byte range (any byte < '@' implies
+33; any byte > 'I' with none < '@' implies +64; the overlap
defaults to +33) and accepts an explicit `--phred` override.

## Module thresholds (FastQC-inspired, simplified)
- Per-base quality: FastQC warns when the median falls below 25 and
  fails below 20; here the per-position **mean** is used.
- Per-sequence quality: warn if the peak of the per-read mean
  quality distribution is below 27, fail below 20 (as FastQC).
- N content: warn above 5%, fail above 20% (as FastQC, whole-file).
- Adapter content: warn above 5% of reads, fail above 10% (as
  FastQC). Adapters are matched verbatim (TruSeq, Nextera, small
  RNA prefixes); FastQC additionally does k-mer based detection,
  approximated here by the top overrepresented k-mers table.
- Duplication: warn above 20%, fail above 50% (as FastQC). Estimated
  by exact-sequence hashing (FNV-1a); FastQC subsamples and tracks
  duplicate levels, so numbers are comparable in spirit, not exact.
- GC content: simplified whole-file band (warn outside 20-60%, fail
  outside 10-80%); FastQC instead compares the per-read GC
  distribution against a normal model.
- Sequence length: warn on variable length, fail on empty reads.

## Limitations
Single-end only (no paired-end concordance), no tile/lane effects,
no overrepresented-sequence BLAST-style identification, verbatim
adapter matching only. The synthetic example is a documented
simulation (see tools/generate_example.py), not real data.

## References
- Andrews S. FastQC: A Quality Control Tool for High Throughput
  Sequence Data. https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
- Cock PJA, Fields CJ, Goto N, Heuer ML, Rice PM (2010). The Sanger
  FASTQ file format for sequences with quality scores, and the
  Solexa/Illumina FASTQ variants. Nucleic Acids Research 38(6):
  1767-1771. https://doi.org/10.1093/nar/gkp1137
- Ewels P, Magnusson M, Lundin S, Kallers M (2016). MultiQC:
  summarize analysis results for multiple tools and samples in a
  single report. Bioinformatics 32(19): 3047-3048.
  https://doi.org/10.1093/bioinformatics/btw354
- Illumina. Quality Scores for Next-Generation Sequencing.
  https://www.illumina.com/documents/products/technotes/technote_Q-Scores.pdf
- Ewing B, Green P (1998). Base-calling of automated sequencer
  traces using phred. II. Error probabilities. Genome Research
  8(3): 186-194. https://doi.org/10.1101/gr.8.3.186
