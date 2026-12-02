#!/usr/bin/env python3
"""Simulate noisy long reads from the auto4 benchmark truth FASTA."""

import argparse
import gzip
from pathlib import Path
import random

from make_auto4_fixture import BASES, reverse_complement


def load_fasta(path):
    sequences = {}
    with path.open(encoding="ascii") as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                sequences[name] = []
            else:
                sequences[name].append(line.strip())
    return {name: "".join(parts) for name, parts in sequences.items()}


def simulate(truth, output, seed, reads_per_copy):
    rng = random.Random(seed)
    print("homolog\treads\ttemplate_bases\tread_bases\ttemplate_depth_x")
    with output.open("xb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as compressed:
        for name, sequence in truth.items():
            if len(sequence) < 17_000:
                raise ValueError(f"truth segment {name} is shorter than 17,000 bases")
            template_bases = read_bases = 0
            for index in range(reads_per_copy):
                length = rng.randint(7_000, 17_000)
                start = index * (len(sequence) - length) // (reads_per_copy - 1)
                bases = sequence[start:start + length]
                if index % 2:
                    bases = reverse_complement(bases)
                read, quality = [], []
                for base in bases:
                    value = rng.random()
                    if value < 0.008:
                        continue
                    if value < 0.016:
                        read.append(rng.choice(BASES))
                        quality.append("0")
                    read.append(rng.choice(BASES.replace(base, "")) if 0.016 <= value < 0.041 else base)
                    quality.append("0" if value < 0.041 else "5")
                template_bases += length
                read_bases += len(read)
                entry = f"@{name}_ont{index:05d}_{start}\n{''.join(read)}\n+\n{''.join(quality)}\n"
                compressed.write(entry.encode("ascii"))
            print(f"{name}\t{reads_per_copy}\t{template_bases}\t{read_bases}\t{template_bases / len(sequence):.2f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("truth", type=Path)
    parser.add_argument("output", type=Path, help="new FASTQ gzip file")
    parser.add_argument("--seed", type=int, default=4821)
    parser.add_argument("--reads-per-copy", type=int, default=150)
    args = parser.parse_args()
    if args.reads_per_copy < 2:
        parser.error("--reads-per-copy must be at least 2")
    simulate(load_fasta(args.truth), args.output, args.seed, args.reads_per_copy)
