// Package qc computes FASTQ quality-control statistics and
// FastQC-style Pass/Warn/Fail module verdicts.
package qc

import (
	"hash/fnv"
	"math"
	"sort"
	"strings"

	"github.com/LlvallVeiz/fastq-qc-reporter/internal/fastq"
)

// KnownAdapters are common Illumina adapter prefixes searched
// verbatim in reads (see docs/RESEARCH.md).
var KnownAdapters = map[string]string{
	"Illumina TruSeq":    "AGATCGGAAGAGC",
	"Illumina Nextera":   "CTGTCTCTTATAC",
	"Illumina small RNA": "TGGAATTCTCGG",
}

// Options controls an analysis run.
type Options struct {
	PhredOffset int      // 0 = auto-detect
	Adapters    []string // extra adapter sequences to search
	KmerSize    int      // k for overrepresentation (default 8)
}

// PositionStats aggregates one base position across reads.
type PositionStats struct {
	Position   int     `json:"position"`
	Count      int64   `json:"count"`
	MeanQual   float64 `json:"mean_qual"`
	PctQ20     float64 `json:"pct_q20"`
	PctQ30     float64 `json:"pct_q30"`
	GCPercent  float64 `json:"gc_percent"`
	NPercent   float64 `json:"n_percent"`
	qualSum    int64
	q20, q30   int64 // counted vs Phred+33
	q20b, q30b int64 // counted vs Phred+64
	gc, nCount int64
}

// KmerCount is one overrepresented k-mer.
type KmerCount struct {
	Kmer    string  `json:"kmer"`
	Count   int64   `json:"count"`
	Percent float64 `json:"percent_of_kmers"`
}

// AdapterHit reports reads containing one adapter sequence.
type AdapterHit struct {
	Name    string  `json:"name"`
	Seq     string  `json:"sequence"`
	Reads   int64   `json:"reads_with_adapter"`
	Percent float64 `json:"percent_of_reads"`
}

// Report is the full QC result for one file.
type Report struct {
	File            string           `json:"file"`
	PhredOffset     int              `json:"phred_offset"`
	Reads           int64            `json:"reads"`
	TotalBases      int64            `json:"total_bases"`
	MinLength       int              `json:"min_length"`
	MaxLength       int              `json:"max_length"`
	MeanLength      float64          `json:"mean_length"`
	GCPercent       float64          `json:"gc_percent"`
	NPercent        float64          `json:"n_percent"`
	MeanQual        float64          `json:"mean_qual"`
	PctQ20          float64          `json:"pct_q20"`
	PctQ30          float64          `json:"pct_q30"`
	BaseCounts      map[string]int64 `json:"base_counts"`
	LengthHist      map[int]int64    `json:"length_histogram"`
	GCHist          []int64          `json:"gc_histogram_5pct_bins"`
	MeanQualHist    []int64          `json:"mean_qual_histogram"`
	UniqueSequences int64            `json:"unique_sequences"`
	DuplicationPct  float64          `json:"duplication_percent"`
	Adapters        []AdapterHit     `json:"adapters"`
	TopKmers        []KmerCount      `json:"top_kmers"`
	PerBase         []PositionStats  `json:"per_base"`
	Modules         []ModuleResult   `json:"modules"`
	Overall         string           `json:"overall"`
}

// Analyzer accumulates statistics record by record. Because the
// Phred offset may need auto-detection, records are buffered only
// as quality byte ranges plus per-record aggregates that do not
// depend on the offset; quality sums use raw bytes and the offset
// is subtracted at Finalize time.
type Analyzer struct {
	opts        Options
	reads       int64
	bases       int64
	minLen      int
	maxLen      int
	gc, nCount  int64
	baseCounts  map[byte]int64
	lengthHist  map[int]int64
	gcHist      []int64 // 20 bins of 5%
	rawQualSum  int64
	byteHist    [256]int64
	perBase     []*PositionStats
	seqHashes   map[uint64]int64
	adapterSeqs []AdapterHit
	kmerCounts  map[string]int64
	kmerTotal   int64
	minByte     byte
	maxByte     byte
	readMeanRaw []float64 // per-read mean raw quality byte
}

// NewAnalyzer creates an Analyzer with the given options.
func NewAnalyzer(opts Options) *Analyzer {
	if opts.KmerSize <= 0 {
		opts.KmerSize = 8
	}
	a := &Analyzer{
		opts:       opts,
		minLen:     math.MaxInt32,
		baseCounts: map[byte]int64{},
		lengthHist: map[int]int64{},
		gcHist:     make([]int64, 20),
		seqHashes:  map[uint64]int64{},
		kmerCounts: map[string]int64{},
		minByte:    255,
	}
	names := make([]string, 0, len(KnownAdapters))
	for n := range KnownAdapters {
		names = append(names, n)
	}
	sort.Strings(names)
	for _, n := range names {
		a.adapterSeqs = append(a.adapterSeqs, AdapterHit{Name: n, Seq: KnownAdapters[n]})
	}
	for _, s := range opts.Adapters {
		a.adapterSeqs = append(a.adapterSeqs, AdapterHit{Name: "custom", Seq: strings.ToUpper(s)})
	}
	return a
}

// Add folds one record into the statistics.
func (a *Analyzer) Add(rec fastq.Record) {
	a.reads++
	L := len(rec.Seq)
	a.bases += int64(L)
	if L < a.minLen {
		a.minLen = L
	}
	if L > a.maxLen {
		a.maxLen = L
	}
	a.lengthHist[L]++
	for len(a.perBase) < L {
		a.perBase = append(a.perBase, &PositionStats{Position: len(a.perBase) + 1})
	}
	readGC := 0
	var readRawSum int64
	for i := 0; i < L; i++ {
		b := rec.Seq[i]
		a.baseCounts[b]++
		p := a.perBase[i]
		p.Count++
		switch b {
		case 'G', 'C':
			a.gc++
			p.gc++
			readGC++
		case 'N':
			a.nCount++
			p.nCount++
		}
		qb := rec.Qual[i]
		a.byteHist[qb]++
		if qb < a.minByte {
			a.minByte = qb
		}
		if qb > a.maxByte {
			a.maxByte = qb
		}
		a.rawQualSum += int64(qb)
		readRawSum += int64(qb)
		p.qualSum += int64(qb)
		// Count Q20/Q30 against both candidate offsets; Finalize
		// picks the pair matching the resolved offset.
		if int(qb)-33 >= 20 {
			p.q20++
		}
		if int(qb)-33 >= 30 {
			p.q30++
		}
		if int(qb)-64 >= 20 {
			p.q20b++
		}
		if int(qb)-64 >= 30 {
			p.q30b++
		}
	}
	if L > 0 {
		gcPct := 100 * float64(readGC) / float64(L)
		bin := int(gcPct / 5)
		if bin > 19 {
			bin = 19
		}
		a.gcHist[bin]++
		a.readMeanRaw = append(a.readMeanRaw, float64(readRawSum)/float64(L))
	}
	h := fnv.New64a()
	h.Write([]byte(rec.Seq))
	a.seqHashes[h.Sum64()]++
	for i := range a.adapterSeqs {
		if strings.Contains(rec.Seq, a.adapterSeqs[i].Seq) {
			a.adapterSeqs[i].Reads++
		}
	}
	k := a.opts.KmerSize
	for i := 0; i+k <= L; i++ {
		kmer := rec.Seq[i : i+k]
		if strings.Contains(kmer, "N") {
			continue
		}
		a.kmerCounts[kmer]++
		a.kmerTotal++
	}
}

// Finalize computes derived percentages and module verdicts.
func (a *Analyzer) Finalize(file string) Report {
	offset := a.opts.PhredOffset
	if offset == 0 {
		offset = fastq.DetectOffset(a.minByte, a.maxByte)
	}
	r := Report{
		File: file, PhredOffset: offset, Reads: a.reads, TotalBases: a.bases,
		BaseCounts: map[string]int64{}, LengthHist: a.lengthHist,
		GCHist: a.gcHist, UniqueSequences: int64(len(a.seqHashes)),
	}
	if a.reads > 0 {
		r.MinLength = a.minLen
		r.MaxLength = a.maxLen
		r.MeanLength = float64(a.bases) / float64(a.reads)
		r.DuplicationPct = 100 * (1 - float64(len(a.seqHashes))/float64(a.reads))
	}
	if a.bases > 0 {
		r.GCPercent = 100 * float64(a.gc) / float64(a.bases)
		r.NPercent = 100 * float64(a.nCount) / float64(a.bases)
		r.MeanQual = float64(a.rawQualSum)/float64(a.bases) - float64(offset)
		var q20, q30 int64
		for b := 0; b < 256; b++ {
			if b-offset >= 20 {
				q20 += a.byteHist[b]
			}
			if b-offset >= 30 {
				q30 += a.byteHist[b]
			}
		}
		r.PctQ20 = 100 * float64(q20) / float64(a.bases)
		r.PctQ30 = 100 * float64(q30) / float64(a.bases)
	}
	for b, c := range a.baseCounts {
		r.BaseCounts[string(b)] = c
	}
	// Per-read mean quality histogram, bins 0..50.
	r.MeanQualHist = make([]int64, 51)
	for _, m := range a.readMeanRaw {
		bin := int(m - float64(offset))
		if bin < 0 {
			bin = 0
		}
		if bin > 50 {
			bin = 50
		}
		r.MeanQualHist[bin]++
	}
	for _, p := range a.perBase {
		cp := *p
		if cp.Count > 0 {
			cp.MeanQual = float64(cp.qualSum)/float64(cp.Count) - float64(offset)
			q20c, q30c := cp.q20, cp.q30
			if offset == 64 {
				q20c, q30c = cp.q20b, cp.q30b
			}
			cp.PctQ20 = 100 * float64(q20c) / float64(cp.Count)
			cp.PctQ30 = 100 * float64(q30c) / float64(cp.Count)
			cp.GCPercent = 100 * float64(cp.gc) / float64(cp.Count)
			cp.NPercent = 100 * float64(cp.nCount) / float64(cp.Count)
		}
		r.PerBase = append(r.PerBase, cp)
	}
	r.Adapters = a.adapterSeqs
	for i := range r.Adapters {
		if a.reads > 0 {
			r.Adapters[i].Percent = 100 * float64(r.Adapters[i].Reads) / float64(a.reads)
		}
	}
	kmers := make([]KmerCount, 0, len(a.kmerCounts))
	for k, c := range a.kmerCounts {
		pct := 0.0
		if a.kmerTotal > 0 {
			pct = 100 * float64(c) / float64(a.kmerTotal)
		}
		kmers = append(kmers, KmerCount{Kmer: k, Count: c, Percent: pct})
	}
	sort.Slice(kmers, func(i, j int) bool {
		if kmers[i].Count != kmers[j].Count {
			return kmers[i].Count > kmers[j].Count
		}
		return kmers[i].Kmer < kmers[j].Kmer
	})
	if len(kmers) > 10 {
		kmers = kmers[:10]
	}
	r.TopKmers = kmers
	r.Modules = EvaluateModules(r)
	r.Overall = Overall(r.Modules)
	return r
}

// AnalyzeFile streams a FASTQ (plain or .gz) file into a Report.
func AnalyzeFile(path string, opts Options) (Report, error) {
	rc, err := fastq.Open(path)
	if err != nil {
		return Report{}, err
	}
	defer rc.Close()
	a := NewAnalyzer(opts)
	if err := fastq.Scan(rc, func(rec fastq.Record) error { a.Add(rec); return nil }); err != nil {
		return Report{}, err
	}
	return a.Finalize(path), nil
}
