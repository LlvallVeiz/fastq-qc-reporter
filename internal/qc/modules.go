package qc

import "fmt"

// Status is a FastQC-style module verdict.
type Status string

const (
	Pass Status = "PASS"
	Warn Status = "WARN"
	Fail Status = "FAIL"
)

// ModuleResult is one QC module verdict with its measured value.
type ModuleResult struct {
	Name   string `json:"name"`
	Status Status `json:"status"`
	Detail string `json:"detail"`
}

func worst(a, b Status) Status {
	rank := map[Status]int{Pass: 0, Warn: 1, Fail: 2}
	if rank[b] > rank[a] {
		return b
	}
	return a
}

// Overall folds module verdicts into the worst one.
func Overall(mods []ModuleResult) string {
	o := Pass
	for _, m := range mods {
		o = worst(o, m.Status)
	}
	return string(o)
}

// EvaluateModules applies FastQC-inspired thresholds (documented in
// docs/RESEARCH.md; simplified where noted in the README):
// per-base quality warn <25 / fail <20 (mean), per-sequence quality
// peak warn <27 / fail <20, N content warn >5% / fail >20%,
// adapter warn >5% / fail >10%, duplication warn >20% / fail >50%.
func EvaluateModules(r Report) []ModuleResult {
	var mods []ModuleResult
	add := func(name string, st Status, format string, args ...any) {
		mods = append(mods, ModuleResult{Name: name, Status: st, Detail: fmt.Sprintf(format, args...)})
	}
	// Basic statistics.
	if r.Reads == 0 {
		add("basic_statistics", Fail, "no reads")
	} else {
		add("basic_statistics", Pass, "%d reads, %d bases, length %d-%d", r.Reads, r.TotalBases, r.MinLength, r.MaxLength)
	}
	// Per-base quality (worst position mean).
	worstMean := 1e9
	for _, p := range r.PerBase {
		if p.MeanQual < worstMean {
			worstMean = p.MeanQual
		}
	}
	switch {
	case len(r.PerBase) == 0:
		add("per_base_quality", Fail, "no positions")
	case worstMean < 20:
		add("per_base_quality", Fail, "worst position mean Q%.1f < 20", worstMean)
	case worstMean < 25:
		add("per_base_quality", Warn, "worst position mean Q%.1f < 25", worstMean)
	default:
		add("per_base_quality", Pass, "worst position mean Q%.1f", worstMean)
	}
	// Per-sequence quality: mode of per-read mean quality.
	peak, peakCount := 0, int64(-1)
	for q, c := range r.MeanQualHist {
		if c > peakCount {
			peak, peakCount = q, c
		}
	}
	switch {
	case r.Reads == 0:
		add("per_sequence_quality", Fail, "no reads")
	case peak < 20:
		add("per_sequence_quality", Fail, "peak mean quality Q%d < 20", peak)
	case peak < 27:
		add("per_sequence_quality", Warn, "peak mean quality Q%d < 27", peak)
	default:
		add("per_sequence_quality", Pass, "peak mean quality Q%d", peak)
	}
	// GC content (simplified whole-file band).
	switch {
	case r.GCPercent < 10 || r.GCPercent > 80:
		add("gc_content", Fail, "GC %.2f%% outside 10-80%%", r.GCPercent)
	case r.GCPercent < 20 || r.GCPercent > 60:
		add("gc_content", Warn, "GC %.2f%% outside 20-60%%", r.GCPercent)
	default:
		add("gc_content", Pass, "GC %.2f%%", r.GCPercent)
	}
	// N content.
	switch {
	case r.NPercent > 20:
		add("n_content", Fail, "N %.2f%% > 20%%", r.NPercent)
	case r.NPercent > 5:
		add("n_content", Warn, "N %.2f%% > 5%%", r.NPercent)
	default:
		add("n_content", Pass, "N %.2f%%", r.NPercent)
	}
	// Sequence length.
	switch {
	case r.Reads == 0 || r.MinLength == 0:
		add("sequence_length", Fail, "empty reads present")
	case r.MinLength != r.MaxLength:
		add("sequence_length", Warn, "variable length %d-%d", r.MinLength, r.MaxLength)
	default:
		add("sequence_length", Pass, "all reads %d bp", r.MaxLength)
	}
	// Adapter content (worst adapter).
	worstAdapter := 0.0
	for _, ad := range r.Adapters {
		if ad.Percent > worstAdapter {
			worstAdapter = ad.Percent
		}
	}
	switch {
	case worstAdapter > 10:
		add("adapter_content", Fail, "adapter in %.2f%% of reads > 10%%", worstAdapter)
	case worstAdapter > 5:
		add("adapter_content", Warn, "adapter in %.2f%% of reads > 5%%", worstAdapter)
	default:
		add("adapter_content", Pass, "adapter in %.2f%% of reads", worstAdapter)
	}
	// Duplication estimate.
	switch {
	case r.DuplicationPct > 50:
		add("sequence_duplication", Fail, "duplication %.2f%% > 50%%", r.DuplicationPct)
	case r.DuplicationPct > 20:
		add("sequence_duplication", Warn, "duplication %.2f%% > 20%%", r.DuplicationPct)
	default:
		add("sequence_duplication", Pass, "duplication %.2f%%", r.DuplicationPct)
	}
	return mods
}
