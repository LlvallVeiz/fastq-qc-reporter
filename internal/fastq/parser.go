package fastq

import (
	"bufio"
	"bytes"
	"compress/gzip"
	"fmt"
	"io"
	"os"
	"strings"
)

// Open opens a FASTQ file, transparently decompressing gzip input
// (detected by magic bytes, not only by extension).
func Open(path string) (io.ReadCloser, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	br := bufio.NewReader(f)
	magic, err := br.Peek(2)
	if err == nil && len(magic) == 2 && magic[0] == 0x1f && magic[1] == 0x8b {
		gz, err := gzip.NewReader(br)
		if err != nil {
			f.Close()
			return nil, fmt.Errorf("%s: gzip: %w", path, err)
		}
		return &multiCloser{Reader: gz, closers: []io.Closer{gz, f}}, nil
	}
	return &multiCloser{Reader: br, closers: []io.Closer{f}}, nil
}

type multiCloser struct {
	io.Reader
	closers []io.Closer
}

func (m *multiCloser) Close() error {
	var first error
	for _, c := range m.closers {
		if err := c.Close(); err != nil && first == nil {
			first = err
		}
	}
	return first
}

// Parse reads all records from r. It validates the 4-line record
// structure ('@' header, sequence, '+' separator, quality) and that
// sequence and quality lengths match. Wrapped/multi-line sequences
// are not supported (standard for Illumina FASTQ).
func Parse(r io.Reader) ([]Record, error) {
	var records []Record
	err := Scan(r, func(rec Record) error {
		records = append(records, rec)
		return nil
	})
	return records, err
}

// Scan streams records to fn without holding them all in memory.
func Scan(r io.Reader, fn func(Record) error) error {
	sc := bufio.NewScanner(r)
	// Allow long reads (up to 16 MiB per line).
	sc.Buffer(make([]byte, 0, 64*1024), 16*1024*1024)
	lineNo := 0
	next := func() (string, bool) {
		if sc.Scan() {
			lineNo++
			return strings.TrimRight(sc.Text(), "\r"), true
		}
		return "", false
	}
	for {
		header, ok := next()
		if !ok {
			break
		}
		if header == "" {
			continue
		}
		if !strings.HasPrefix(header, "@") {
			return fmt.Errorf("line %d: expected '@' header, got %q", lineNo, header)
		}
		seq, ok1 := next()
		plus, ok2 := next()
		qual, ok3 := next()
		if !ok1 || !ok2 || !ok3 {
			return fmt.Errorf("line %d: truncated record %q", lineNo, header)
		}
		if !strings.HasPrefix(plus, "+") {
			return fmt.Errorf("line %d: expected '+' separator, got %q", lineNo, plus)
		}
		if len(seq) != len(qual) {
			return fmt.Errorf("record %q: sequence length %d != quality length %d",
				header, len(seq), len(qual))
		}
		id := strings.Fields(strings.TrimPrefix(header, "@"))
		name := ""
		if len(id) > 0 {
			name = id[0]
		}
		if err := fn(Record{ID: name, Seq: strings.ToUpper(seq), Qual: qual}); err != nil {
			return err
		}
	}
	return sc.Err()
}

// ParseBytes is a convenience wrapper for tests and small inputs.
func ParseBytes(data []byte) ([]Record, error) {
	return Parse(bytes.NewReader(data))
}
