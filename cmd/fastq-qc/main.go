// Command fastq-qc reports quality-control statistics for FASTQ
// files (plain or gzip), FastQC-style, with text/JSON/CSV output.
package main

import (
	"encoding/csv"
	"flag"
	"fmt"
	"os"
	"path/filepath"
	"strings"

	"github.com/LlvallVeiz/fastq-qc-reporter/internal/fastq"
	"github.com/LlvallVeiz/fastq-qc-reporter/internal/qc"
)

const version = "1.0.0"

func usage() {
	fmt.Fprintln(os.Stderr, `fastq-qc `+version+` — FASTQ quality-control reporter

Usage:
  fastq-qc qc      --input reads.fastq[.gz] [--format text|json|csv] [--out FILE]
                   [--per-base FILE.csv] [--phred auto|33|64] [--adapter SEQ] [--kmer 8]
  fastq-qc batch   --out DIR [--phred auto|33|64] file1.fastq[.gz] [file2...]
  fastq-qc compare [--phred auto|33|64] a.fastq[.gz] b.fastq[.gz]
  fastq-qc version`)
}

func main() {
	if len(os.Args) < 2 {
		usage()
		os.Exit(2)
	}
	var err error
	switch os.Args[1] {
	case "qc":
		err = runQC(os.Args[2:])
	case "batch":
		err = runBatch(os.Args[2:])
	case "compare":
		err = runCompare(os.Args[2:])
	case "version":
		fmt.Println("fastq-qc", version)
	default:
		usage()
		os.Exit(2)
	}
	if err != nil {
		fmt.Fprintln(os.Stderr, "error:", err)
		os.Exit(1)
	}
}

func parseOpts(phredFlag, adapter string, kmer int) (qc.Options, error) {
	off, err := fastq.ParseOffsetFlag(phredFlag)
	if err != nil {
		return qc.Options{}, err
	}
	opts := qc.Options{PhredOffset: off, KmerSize: kmer}
	if adapter != "" {
		opts.Adapters = []string{adapter}
	}
	return opts, nil
}

func runQC(args []string) error {
	fs := flag.NewFlagSet("qc", flag.ContinueOnError)
	input := fs.String("input", "", "input FASTQ (plain or .gz)")
	format := fs.String("format", "text", "text|json|csv (csv = summary row)")
	out := fs.String("out", "", "output file (default stdout)")
	perBase := fs.String("per-base", "", "also write per-base CSV here")
	phred := fs.String("phred", "auto", "auto|33|64")
	adapter := fs.String("adapter", "", "extra adapter sequence to search")
	kmer := fs.Int("kmer", 8, "k-mer size for overrepresentation")
	if err := fs.Parse(args); err != nil {
		return err
	}
	if *input == "" && fs.NArg() == 1 {
		*input = fs.Arg(0)
	}
	if *input == "" {
		return fmt.Errorf("--input is required")
	}
	opts, err := parseOpts(*phred, *adapter, *kmer)
	if err != nil {
		return err
	}
	rep, err := qc.AnalyzeFile(*input, opts)
	if err != nil {
		return err
	}
	w := os.Stdout
	if *out != "" {
		f, err := os.Create(*out)
		if err != nil {
			return err
		}
		defer f.Close()
		w = f
	}
	switch *format {
	case "text":
		qc.WriteText(w, rep)
	case "json":
		if err := qc.WriteJSON(w, rep); err != nil {
			return err
		}
	case "csv":
		cw := csv.NewWriter(w)
		cw.Write(qc.SummaryHeader())
		cw.Write(qc.SummaryRow(rep))
		cw.Flush()
		if err := cw.Error(); err != nil {
			return err
		}
	default:
		return fmt.Errorf("invalid --format %q", *format)
	}
	if *perBase != "" {
		f, err := os.Create(*perBase)
		if err != nil {
			return err
		}
		defer f.Close()
		if err := qc.WritePerBaseCSV(f, rep); err != nil {
			return err
		}
	}
	return nil
}

func runBatch(args []string) error {
	fs := flag.NewFlagSet("batch", flag.ContinueOnError)
	outDir := fs.String("out", "", "output directory")
	phred := fs.String("phred", "auto", "auto|33|64")
	if err := fs.Parse(args); err != nil {
		return err
	}
	if *outDir == "" || fs.NArg() == 0 {
		return fmt.Errorf("--out DIR and at least one input file are required")
	}
	opts, err := parseOpts(*phred, "", 8)
	if err != nil {
		return err
	}
	if err := os.MkdirAll(*outDir, 0o755); err != nil {
		return err
	}
	summary, err := os.Create(filepath.Join(*outDir, "summary.csv"))
	if err != nil {
		return err
	}
	defer summary.Close()
	cw := csv.NewWriter(summary)
	cw.Write(qc.SummaryHeader())
	for _, path := range fs.Args() {
		rep, err := qc.AnalyzeFile(path, opts)
		if err != nil {
			return err
		}
		base := strings.TrimSuffix(filepath.Base(path), ".gz")
		base = strings.TrimSuffix(base, filepath.Ext(base))
		jf, err := os.Create(filepath.Join(*outDir, base+".json"))
		if err != nil {
			return err
		}
		err = qc.WriteJSON(jf, rep)
		jf.Close()
		if err != nil {
			return err
		}
		cw.Write(qc.SummaryRow(rep))
		fmt.Printf("%s: %d reads, GC %.2f%%, %%Q30 %.2f%%, overall %s\n",
			path, rep.Reads, rep.GCPercent, rep.PctQ30, rep.Overall)
	}
	cw.Flush()
	return cw.Error()
}

func runCompare(args []string) error {
	fs := flag.NewFlagSet("compare", flag.ContinueOnError)
	phred := fs.String("phred", "auto", "auto|33|64")
	if err := fs.Parse(args); err != nil {
		return err
	}
	if fs.NArg() != 2 {
		return fmt.Errorf("compare needs exactly two FASTQ files")
	}
	opts, err := parseOpts(*phred, "", 8)
	if err != nil {
		return err
	}
	a, err := qc.AnalyzeFile(fs.Arg(0), opts)
	if err != nil {
		return err
	}
	b, err := qc.AnalyzeFile(fs.Arg(1), opts)
	if err != nil {
		return err
	}
	for _, line := range qc.Compare(a, b) {
		fmt.Println(line)
	}
	return nil
}
