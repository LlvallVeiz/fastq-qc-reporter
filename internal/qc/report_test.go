package qc

import (
	"bytes"
	"encoding/json"
	"strings"
	"testing"

	"github.com/LlvallVeiz/fastq-qc-reporter/internal/fastq"
)

func sampleReport() Report {
	return analyze([]fastq.Record{
		{Seq: "ACGTACGT", Qual: "IIIIIIII"},
		{Seq: "ACGTACGA", Qual: "IIIIIIII"},
	}, Options{})
}

func TestWriteTextContainsKeyFigures(t *testing.T) {
	var buf bytes.Buffer
	WriteText(&buf, sampleReport())
	out := buf.String()
	for _, want := range []string{"Reads: 2", "GC:", "Overall:", "per_base_quality"} {
		if !strings.Contains(out, want) {
			t.Errorf("text report missing %q", want)
		}
	}
}

func TestWriteJSONRoundTrip(t *testing.T) {
	var buf bytes.Buffer
	if err := WriteJSON(&buf, sampleReport()); err != nil {
		t.Fatal(err)
	}
	var decoded map[string]any
	if err := json.Unmarshal(buf.Bytes(), &decoded); err != nil {
		t.Fatal(err)
	}
	if decoded["reads"].(float64) != 2 {
		t.Fatalf("reads = %v", decoded["reads"])
	}
	if _, ok := decoded["per_base"]; !ok {
		t.Fatal("per_base missing in JSON")
	}
}

func TestWritePerBaseCSV(t *testing.T) {
	var buf bytes.Buffer
	if err := WritePerBaseCSV(&buf, sampleReport()); err != nil {
		t.Fatal(err)
	}
	lines := strings.Split(strings.TrimSpace(buf.String()), "\n")
	if len(lines) != 9 { // header + 8 positions
		t.Fatalf("csv lines = %d", len(lines))
	}
	if !strings.HasPrefix(lines[0], "position,count,mean_qual") {
		t.Fatalf("header %q", lines[0])
	}
}

func TestSummaryRowAndCompare(t *testing.T) {
	a := sampleReport()
	b := analyze([]fastq.Record{{Seq: "GGGGGGGG", Qual: "!!!!!!!!"}}, Options{PhredOffset: 33})
	row := SummaryRow(a)
	if len(row) != len(SummaryHeader()) {
		t.Fatalf("row width %d", len(row))
	}
	lines := Compare(a, b)
	joined := strings.Join(lines, "\n")
	if !strings.Contains(joined, "gc_percent") || !strings.Contains(joined, "overall") {
		t.Fatalf("compare output:\n%s", joined)
	}
}
