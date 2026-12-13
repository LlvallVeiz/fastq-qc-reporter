#!/usr/bin/env python3
"""Generate the deterministic synthetic example FASTQ.

Model (documented, not real sequencing data): 800 reads of 100 bp,
base composition GC ~42%, per-base quality declining from ~Q35 at
position 1 to ~Q24 at position 100 with Gaussian noise, ~3% of
reads carrying a TruSeq adapter prefix in the tail, ~4% exact
duplicates, and a sprinkle of N bases (0.2%). Seed fixed at 42 so
the example output in examples/output/ is reproducible byte-for-byte.
"""
import random
import sys

random.seed(42)
N_READS = 800
LENGTH = 100
ADAPTER = "AGATCGGAAGAGC"

def rand_base():
    r = random.random()
    if r < 0.002:
        return "N"
    # GC 42%: G=C=21%, A=T=29%
    if r < 0.21:
        return "G"
    if r < 0.42:
        return "C"
    if r < 0.71:
        return "A"
    return "T"

def rand_qual(pos):
    mean = 35 - 11 * pos / (LENGTH - 1)
    q = int(round(random.gauss(mean, 3)))
    return max(2, min(40, q))

reads = []
for i in range(N_READS):
    if reads and random.random() < 0.04:
        seq = random.choice(reads)  # exact duplicate
    else:
        seq = "".join(rand_base() for _ in range(LENGTH))
        if random.random() < 0.03:
            cut = LENGTH - len(ADAPTER)
            seq = seq[:cut] + ADAPTER
    reads.append(seq)
    qual = "".join(chr(rand_qual(p) + 33) for p in range(LENGTH))
    sys.stdout.write(f"@synthetic_read_{i+1}\n{seq}\n+\n{qual}\n")
