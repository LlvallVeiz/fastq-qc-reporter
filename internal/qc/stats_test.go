package qc

import (
	"math"
	"testing"

	"github.com/LlvallVeiz/fastq-qc-reporter/internal/fastq"
)

func analyze(recs []fastq.Record, opts Options) Report {
	a := NewAnalyzer(opts)
	for _, r := range recs {
		a.Add(r)
	}
	return a.Finalize("test")
}

func approx(t *testing.T, name string, got, want float64) {
	t.Helper()
	if math.Abs(got-want) > 1e-9 {
		t.Errorf("%s = %v, want %v", name, got, want)
	}
}

// Hand check: ACGTACGT has 4 GC of 8 -> 50% GC; IIIIIIII = Q40 each.
func TestHandCheckGCAndQuality(t *testing.T) {
	r := analyze([]fastq.Record{{ID: "r1", Seq: "ACGTACGT", Qual: "IIIIIIII"}}, Options{})
	approx(t, "GC", r.GCPercent, 50)
	approx(t, "meanQ", r.MeanQual, 40)
	approx(t, "pctQ20", r.PctQ20, 100)
	approx(t, "pctQ30", r.PctQ30, 100)
	if r.Reads != 1 || r.TotalBases != 8 || r.MinLength != 8 || r.MaxLength != 8 {
		t.Fatalf("basic stats wrong: %+v", r)
	}
}

// Hand check: qualities Q0,Q10,Q20,Q30 ('!', '+', '5', '?') ->
// mean 15, %Q20 = 50 (Q20,Q30), %Q30 = 25.
func TestHandCheckQ20Q30(t *testing.T) {
	r := analyze([]fastq.Record{{ID: "r", Seq: "ACGT", Qual: "!+5?"}}, Options{PhredOffset: 33})
	approx(t, "meanQ", r.MeanQual, 15)
	approx(t, "pctQ20", r.PctQ20, 50)
	approx(t, "pctQ30", r.PctQ30, 25)
}

// Hand check: GGCCNNAA -> GC 4/8=50%, N 2/8=25%.
func TestHandCheckNContent(t *testing.T) {
	r := analyze([]fastq.Record{{ID: "r", Seq: "GGCCNNAA", Qual: "IIIIIIII"}}, Options{})
	approx(t, "GC", r.GCPercent, 50)
	approx(t, "N", r.NPercent, 25)
}

// Phred+64: 'hhhh' = Q40 each; auto-detect must pick +64.
func TestPhred64AutoDetect(t *testing.T) {
	r := analyze([]fastq.Record{{ID: "r", Seq: "ACGT", Qual: "hhhh"}}, Options{})
	if r.PhredOffset != 64 {
		t.Fatalf("offset = %d", r.PhredOffset)
	}
	approx(t, "meanQ", r.MeanQual, 40)
	approx(t, "perBaseQ30", r.PerBase[0].PctQ30, 100)
}

func TestLengthDistribution(t *testing.T) {
	r := analyze([]fastq.Record{
		{Seq: "ACGT", Qual: "IIII"},
		{Seq: "ACGTAC", Qual: "IIIIII"},
		{Seq: "ACGTAC", Qual: "IIIIII"},
	}, Options{})
	if r.MinLength != 4 || r.MaxLength != 6 {
		t.Fatalf("length range %d-%d", r.MinLength, r.MaxLength)
	}
	approx(t, "meanLen", r.MeanLength, 16.0/3.0)
	if r.LengthHist[6] != 2 || r.LengthHist[4] != 1 {
		t.Fatalf("hist %v", r.LengthHist)
	}
}

func TestPerBaseQuality(t *testing.T) {
	// Position 1: Q40,Q0 -> mean 20; position 2: Q40,Q40 -> 40.
	r := analyze([]fastq.Record{
		{Seq: "AC", Qual: "II"},
		{Seq: "AC", Qual: "!I"},
	}, Options{PhredOffset: 33})
	approx(t, "pos1 mean", r.PerBase[0].MeanQual, 20)
	approx(t, "pos2 mean", r.PerBase[1].MeanQual, 40)
	approx(t, "pos1 pctQ30", r.PerBase[0].PctQ30, 50)
}

// 4 reads, 2 identical -> unique 3, duplication 25%.
func TestDuplication(t *testing.T) {
	r := analyze([]fastq.Record{
		{Seq: "ACGT", Qual: "IIII"},
		{Seq: "ACGT", Qual: "IIII"},
		{Seq: "TTTT", Qual: "IIII"},
		{Seq: "GGGG", Qual: "IIII"},
	}, Options{})
	if r.UniqueSequences != 3 {
		t.Fatalf("unique = %d", r.UniqueSequences)
	}
	approx(t, "dup", r.DuplicationPct, 25)
}

func TestAdapterDetection(t *testing.T) {
	r := analyze([]fastq.Record{
		{Seq: "ACGTAGATCGGAAGAGC", Qual: "IIIIIIIIIIIIIIIII"},
		{Seq: "ACGTACGTACGTACGTA", Qual: "IIIIIIIIIIIIIIIII"},
	}, Options{})
	for _, ad := range r.Adapters {
		if ad.Name == "Illumina TruSeq" {
			if ad.Reads != 1 {
				t.Fatalf("truseq reads = %d", ad.Reads)
			}
			approx(t, "truseq pct", ad.Percent, 50)
		}
	}
}

func TestCustomAdapter(t *testing.T) {
	r := analyze([]fastq.Record{{Seq: "AAAACCCC", Qual: "IIIIIIII"}},
		Options{Adapters: []string{"cccc"}})
	found := false
	for _, ad := range r.Adapters {
		if ad.Name == "custom" && ad.Reads == 1 {
			found = true
		}
	}
	if !found {
		t.Fatalf("custom adapter not counted: %+v", r.Adapters)
	}
}

func TestTopKmer(t *testing.T) {
	// AAAAAAAA with k=4 -> AAAA x5, 100% of k-mers.
	r := analyze([]fastq.Record{{Seq: "AAAAAAAA", Qual: "IIIIIIII"}}, Options{KmerSize: 4})
	if len(r.TopKmers) == 0 || r.TopKmers[0].Kmer != "AAAA" || r.TopKmers[0].Count != 5 {
		t.Fatalf("top kmer %+v", r.TopKmers)
	}
	approx(t, "kmer pct", r.TopKmers[0].Percent, 100)
}

func TestGCHistogram(t *testing.T) {
	// One read 0% GC (bin 0), one 100% GC (bin 19).
	r := analyze([]fastq.Record{
		{Seq: "AAAA", Qual: "IIII"},
		{Seq: "GGGG", Qual: "IIII"},
	}, Options{})
	if r.GCHist[0] != 1 || r.GCHist[19] != 1 {
		t.Fatalf("gc hist %v", r.GCHist)
	}
}

func TestEmptyInput(t *testing.T) {
	r := analyze(nil, Options{})
	if r.Reads != 0 || r.Overall != "FAIL" {
		t.Fatalf("empty report: %+v", r)
	}
}
