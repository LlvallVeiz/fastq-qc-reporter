package qc

import (
	"testing"

	"github.com/LlvallVeiz/fastq-qc-reporter/internal/fastq"
)

func moduleStatus(r Report, name string) Status {
	for _, m := range r.Modules {
		if m.Name == name {
			return m.Status
		}
	}
	return ""
}

func TestModulesAllPass(t *testing.T) {
	// 20 distinct 8-mers, Q40, GC 50%, fixed length.
	seqs := []string{"ACGTACGT", "ACGTACGA", "ACGTACGG", "ACGTACGC", "ACGTAGGT",
		"ACGTTCGT", "ACGAACGT", "ACCTACGT", "AGGTACGT", "TCGTACGT",
		"ACGTACCT", "ACGTAGCT", "ACGTATGT", "ACGTTGGT", "ACGCACGT",
		"ACGTCCGT", "ACGTAAGT", "ACGTACAT", "ACGTACCT", "ACGTACGT"}
	// last two repeat intentionally? No: make them unique below.
	seqs[18] = "ACGTACAA"
	seqs[19] = "ACGTACAG"
	var recs []fastq.Record
	for _, s := range seqs {
		recs = append(recs, fastq.Record{Seq: s, Qual: "IIIIIIII"})
	}
	r := analyze(recs, Options{})
	if r.Overall != "PASS" {
		t.Fatalf("overall %s modules %+v", r.Overall, r.Modules)
	}
}

func TestModulePerBaseFail(t *testing.T) {
	// Q0 everywhere -> per-base quality FAIL.
	r := analyze([]fastq.Record{{Seq: "ACGTACGT", Qual: "!!!!!!!!"}}, Options{PhredOffset: 33})
	if got := moduleStatus(r, "per_base_quality"); got != Fail {
		t.Fatalf("per_base_quality = %s", got)
	}
	if r.Overall != "FAIL" {
		t.Fatalf("overall = %s", r.Overall)
	}
}

func TestModuleNWarnAndFail(t *testing.T) {
	// 1 N of 10 = 10% -> WARN; 3 N of 10 = 30% -> FAIL.
	r := analyze([]fastq.Record{{Seq: "ACGTACGTAN", Qual: "IIIIIIIIII"}}, Options{})
	if got := moduleStatus(r, "n_content"); got != Warn {
		t.Fatalf("n 10%% = %s", got)
	}
	r = analyze([]fastq.Record{{Seq: "ACGTACNNNA", Qual: "IIIIIIIIII"}}, Options{})
	if got := moduleStatus(r, "n_content"); got != Fail {
		t.Fatalf("n 30%% = %s", got)
	}
}

func TestModuleAdapterFail(t *testing.T) {
	// 1 of 2 reads has TruSeq adapter = 50% > 10% -> FAIL.
	r := analyze([]fastq.Record{
		{Seq: "ACGTAGATCGGAAGAGC", Qual: "IIIIIIIIIIIIIIIII"},
		{Seq: "ACGTACGTACGTACGTA", Qual: "IIIIIIIIIIIIIIIII"},
	}, Options{})
	if got := moduleStatus(r, "adapter_content"); got != Fail {
		t.Fatalf("adapter = %s", got)
	}
}

func TestModuleDuplicationWarn(t *testing.T) {
	// 4 reads, 1 duplicate pair -> 25% duplication -> WARN (>20, <=50).
	r := analyze([]fastq.Record{
		{Seq: "ACGT", Qual: "IIII"}, {Seq: "ACGT", Qual: "IIII"},
		{Seq: "TTTT", Qual: "IIII"}, {Seq: "GGGG", Qual: "IIII"},
	}, Options{})
	if got := moduleStatus(r, "sequence_duplication"); got != Warn {
		t.Fatalf("duplication = %s", got)
	}
}

func TestModuleVariableLengthWarn(t *testing.T) {
	r := analyze([]fastq.Record{
		{Seq: "ACGT", Qual: "IIII"},
		{Seq: "ACGTACGT", Qual: "IIIIIIII"},
	}, Options{})
	if got := moduleStatus(r, "sequence_length"); got != Warn {
		t.Fatalf("length = %s", got)
	}
}

func TestOverallIsWorst(t *testing.T) {
	mods := []ModuleResult{{Status: Pass}, {Status: Warn}, {Status: Pass}}
	if Overall(mods) != "WARN" {
		t.Fatal("overall should be WARN")
	}
	mods = append(mods, ModuleResult{Status: Fail})
	if Overall(mods) != "FAIL" {
		t.Fatal("overall should be FAIL")
	}
}
