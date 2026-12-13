// Package fastq parses FASTQ records (plain or gzip) and decodes
// Phred quality scores. Format reference: Cock et al. (2010),
// "The Sanger FASTQ file format for sequences with quality scores".
package fastq

// Record is one FASTQ entry: header, sequence, quality string.
type Record struct {
	ID   string
	Seq  string
	Qual string
}

// Scores decodes the quality string with the given Phred offset
// (33 for Sanger/Illumina 1.8+, 64 for legacy Illumina 1.3-1.7).
func (r Record) Scores(offset int) []int {
	out := make([]int, len(r.Qual))
	for i := 0; i < len(r.Qual); i++ {
		out[i] = int(r.Qual[i]) - offset
	}
	return out
}
