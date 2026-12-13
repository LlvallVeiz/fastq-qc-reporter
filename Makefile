.PHONY: build test vet fmt example preview

build:
	go build -o fastq-qc ./cmd/fastq-qc

test:
	go test ./...

vet:
	go vet ./...

fmt:
	gofmt -l .

example: build
	./fastq-qc qc --input examples/sample.fastq --format text

preview:
	python3 tools/make_preview.py examples/output/report.json assets/preview.png
