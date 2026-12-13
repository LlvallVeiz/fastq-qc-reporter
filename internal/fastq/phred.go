package fastq

import "fmt"

// DetectOffset guesses the Phred offset from observed quality bytes.
// Sanger/Illumina 1.8+ uses ASCII 33-73 ('!'..'I'); legacy Illumina
// 1.3-1.7 uses ASCII 64-104 ('@'..'h'). Any byte below '@' (64) can
// only be Phred+33; any byte above 'I' (73) can only be Phred+64.
// The overlap region is ambiguous and defaults to Phred+33, the
// modern convention. Pass an explicit offset to override.
func DetectOffset(minByte, maxByte byte) int {
	if maxByte > 'I' && minByte >= '@' {
		return 64
	}
	return 33
}

// ParseOffsetFlag converts a CLI flag value ("auto", "33", "64")
// into an offset, where 0 means auto-detect.
func ParseOffsetFlag(s string) (int, error) {
	switch s {
	case "auto", "":
		return 0, nil
	case "33":
		return 33, nil
	case "64":
		return 64, nil
	default:
		return 0, fmt.Errorf("invalid --phred %q (want auto, 33 or 64)", s)
	}
}
