package fastq

import (
	"bytes"
	"compress/gzip"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

const sample = "@read1 description\nACGTACGT\n+\nIIIIIIII\n@read2\nNNNN\n+\n!!!!\n"

func TestParseBasic(t *testing.T) {
	recs, err := ParseBytes([]byte(sample))
	if err != nil {
		t.Fatal(err)
	}
	if len(recs) != 2 || recs[0].ID != "read1" || recs[0].Seq != "ACGTACGT" {
		t.Fatalf("unexpected records: %+v", recs)
	}
}

func TestParseLowercaseUppercased(t *testing.T) {
	recs, err := ParseBytes([]byte("@r\nacgtn\n+\nIIIII\n"))
	if err != nil {
		t.Fatal(err)
	}
	if recs[0].Seq != "ACGTN" {
		t.Fatalf("seq = %q", recs[0].Seq)
	}
}

func TestParseErrors(t *testing.T) {
	cases := map[string]string{
		"bad header":      "read1\nACGT\n+\nIIII\n",
		"bad separator":   "@r\nACGT\n-\nIIII\n",
		"length mismatch": "@r\nACGTAC\n+\nIIII\n",
		"truncated":       "@r\nACGT\n+\n",
	}
	for name, in := range cases {
		if _, err := ParseBytes([]byte(in)); err == nil {
			t.Errorf("%s: expected error", name)
		}
	}
}

func TestScoresPhred33(t *testing.T) {
	// 'I' = ASCII 73 -> Q40 at +33; '!' = 33 -> Q0.
	r := Record{Qual: "I!5"}
	got := r.Scores(33)
	want := []int{40, 0, 20} // '5' = 53 -> Q20
	for i := range want {
		if got[i] != want[i] {
			t.Fatalf("scores %v want %v", got, want)
		}
	}
}

func TestScoresPhred64(t *testing.T) {
	// 'h' = ASCII 104 -> Q40 at +64; '@' = 64 -> Q0.
	r := Record{Qual: "h@"}
	got := r.Scores(64)
	if got[0] != 40 || got[1] != 0 {
		t.Fatalf("scores %v", got)
	}
}

func TestDetectOffset(t *testing.T) {
	if got := DetectOffset('!', 'I'); got != 33 {
		t.Errorf("sanger range -> %d", got)
	}
	if got := DetectOffset('@', 'h'); got != 64 {
		t.Errorf("legacy range -> %d", got)
	}
	if got := DetectOffset('B', 'I'); got != 33 { // ambiguous overlap defaults +33
		t.Errorf("overlap -> %d", got)
	}
}

func TestParseOffsetFlag(t *testing.T) {
	for in, want := range map[string]int{"auto": 0, "33": 33, "64": 64} {
		got, err := ParseOffsetFlag(in)
		if err != nil || got != want {
			t.Errorf("%q -> %d, %v", in, got, err)
		}
	}
	if _, err := ParseOffsetFlag("42"); err == nil {
		t.Error("expected error for 42")
	}
}

func TestOpenGzipByMagic(t *testing.T) {
	dir := t.TempDir()
	path := filepath.Join(dir, "reads.fastq") // no .gz extension on purpose
	var buf bytes.Buffer
	gz := gzip.NewWriter(&buf)
	gz.Write([]byte(sample))
	gz.Close()
	if err := os.WriteFile(path, buf.Bytes(), 0o644); err != nil {
		t.Fatal(err)
	}
	rc, err := Open(path)
	if err != nil {
		t.Fatal(err)
	}
	defer rc.Close()
	recs, err := Parse(rc)
	if err != nil {
		t.Fatal(err)
	}
	if len(recs) != 2 {
		t.Fatalf("gzip records = %d", len(recs))
	}
}

func TestScanStreaming(t *testing.T) {
	n := 0
	err := Scan(strings.NewReader(sample), func(Record) error { n++; return nil })
	if err != nil || n != 2 {
		t.Fatalf("n=%d err=%v", n, err)
	}
}
