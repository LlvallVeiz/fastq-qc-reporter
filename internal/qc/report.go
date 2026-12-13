package qc

import (
	"encoding/csv"
	"encoding/json"
	"fmt"
	"io"
	"sort"
	"strconv"
)

// WriteText writes the human-readable report.
func WriteText(w io.Writer, r Report) {
	fmt.Fprintf(w, "FASTQ QC report: %s\n", r.File)
	fmt.Fprintf(w, "Phred offset: +%d\n", r.PhredOffset)
	fmt.Fprintf(w, "Reads: %d  Bases: %d  Length: %d-%d (mean %.1f)\n",
		r.Reads, r.TotalBases, r.MinLength, r.MaxLength, r.MeanLength)
	fmt.Fprintf(w, "GC: %.2f%%  N: %.2f%%\n", r.GCPercent, r.NPercent)
	fmt.Fprintf(w, "Mean quality: Q%.2f  %%Q20: %.2f%%  %%Q30: %.2f%%\n", r.MeanQual, r.PctQ20, r.PctQ30)
	fmt.Fprintf(w, "Unique sequences: %d  Duplication: %.2f%%\n", r.UniqueSequences, r.DuplicationPct)
	fmt.Fprintln(w, "\nModules:")
	for _, m := range r.Modules {
		fmt.Fprintf(w, "  [%-4s] %-24s %s\n", m.Status, m.Name, m.Detail)
	}
	fmt.Fprintf(w, "Overall: %s\n", r.Overall)
	fmt.Fprintln(w, "\nAdapters:")
	for _, ad := range r.Adapters {
		fmt.Fprintf(w, "  %-20s %s  %d reads (%.2f%%)\n", ad.Name, ad.Seq, ad.Reads, ad.Percent)
	}
	fmt.Fprintln(w, "\nTop overrepresented k-mers:")
	for _, k := range r.TopKmers {
		fmt.Fprintf(w, "  %s  %d (%.3f%% of k-mers)\n", k.Kmer, k.Count, k.Percent)
	}
}

// WriteJSON writes the full report as indented JSON.
func WriteJSON(w io.Writer, r Report) error {
	enc := json.NewEncoder(w)
	enc.SetIndent("", "  ")
	return enc.Encode(r)
}

// WritePerBaseCSV writes per-position statistics as CSV.
func WritePerBaseCSV(w io.Writer, r Report) error {
	cw := csv.NewWriter(w)
	cw.Write([]string{"position", "count", "mean_qual", "pct_q20", "pct_q30", "gc_percent", "n_percent"})
	for _, p := range r.PerBase {
		cw.Write([]string{
			strconv.Itoa(p.Position), strconv.FormatInt(p.Count, 10),
			strconv.FormatFloat(p.MeanQual, 'f', 3, 64),
			strconv.FormatFloat(p.PctQ20, 'f', 3, 64),
			strconv.FormatFloat(p.PctQ30, 'f', 3, 64),
			strconv.FormatFloat(p.GCPercent, 'f', 3, 64),
			strconv.FormatFloat(p.NPercent, 'f', 3, 64),
		})
	}
	cw.Flush()
	return cw.Error()
}

// SummaryRow is one line of the batch summary CSV.
func SummaryHeader() []string {
	return []string{"file", "reads", "bases", "mean_length", "gc_percent", "n_percent",
		"mean_qual", "pct_q20", "pct_q30", "duplication_percent", "overall"}
}

// SummaryRow renders r as a summary CSV row.
func SummaryRow(r Report) []string {
	f := func(v float64) string { return strconv.FormatFloat(v, 'f', 3, 64) }
	return []string{r.File, strconv.FormatInt(r.Reads, 10), strconv.FormatInt(r.TotalBases, 10),
		f(r.MeanLength), f(r.GCPercent), f(r.NPercent), f(r.MeanQual),
		f(r.PctQ20), f(r.PctQ30), f(r.DuplicationPct), r.Overall}
}

// Compare returns human-readable metric differences b - a.
func Compare(a, b Report) []string {
	lines := []string{fmt.Sprintf("Compare %s (A) vs %s (B)", a.File, b.File)}
	row := func(name string, va, vb float64, unit string) {
		lines = append(lines, fmt.Sprintf("  %-18s A=%10.3f%s B=%10.3f%s diff=%+.3f%s",
			name, va, unit, vb, unit, vb-va, unit))
	}
	row("reads", float64(a.Reads), float64(b.Reads), "")
	row("mean_length", a.MeanLength, b.MeanLength, " bp")
	row("gc_percent", a.GCPercent, b.GCPercent, "%")
	row("n_percent", a.NPercent, b.NPercent, "%")
	row("mean_qual", a.MeanQual, b.MeanQual, "")
	row("pct_q20", a.PctQ20, b.PctQ20, "%")
	row("pct_q30", a.PctQ30, b.PctQ30, "%")
	row("duplication", a.DuplicationPct, b.DuplicationPct, "%")
	lines = append(lines, fmt.Sprintf("  overall            A=%s B=%s", a.Overall, b.Overall))
	// Sorted module status changes.
	am := map[string]Status{}
	for _, m := range a.Modules {
		am[m.Name] = m.Status
	}
	var names []string
	for _, m := range b.Modules {
		names = append(names, m.Name)
	}
	sort.Strings(names)
	bm := map[string]Status{}
	for _, m := range b.Modules {
		bm[m.Name] = m.Status
	}
	for _, n := range names {
		if am[n] != bm[n] {
			lines = append(lines, fmt.Sprintf("  module %-24s %s -> %s", n, am[n], bm[n]))
		}
	}
	return lines
}
