#!/usr/bin/env python3
"""Generate a tiny synthetic autotetraploid graph/Hi-C benchmark."""

import argparse
from collections import Counter
import math
from pathlib import Path
import random


BASES = "ACGT"
COMPLEMENT = str.maketrans(BASES, "TGCA")
CHROMOSOME_LENGTH = 84_000
ALL_SHARED = (32_000, 47_000)
TWO_SHARED = (58_000, 67_000)
HIFI_DEPTH = 24
HIC_PAIRS_PER_HOMOLOG = 1_600
HIC_READ_LENGTH = 150
MARKER_LENGTH = 31


def canonical(sequence):
    return min(sequence, reverse_complement(sequence))


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def haplotypes(rng):
    for chrom in ("chr1", "chr2"):
        ancestor = "".join(rng.choices(BASES, k=CHROMOSOME_LENGTH))
        first = None
        for copy in range(1, 5):
            sequence = list(ancestor)
            for position in range(CHROMOSOME_LENGTH):
                if not ALL_SHARED[0] <= position < ALL_SHARED[1] and rng.random() < 0.018:
                    sequence[position] = rng.choice(BASES.replace(sequence[position], ""))
            if copy == 1:
                first = sequence
            if copy == 2:
                start, end = TWO_SHARED
                sequence[start:end] = first[start:end]
            yield (chrom, copy, "".join(sequence))


def write_hifi(output, truth):
    with (output / "hifi.fa").open("w", encoding="ascii", newline="\n") as reads:
        for chrom, copy, sequence in truth:
            count = math.ceil(len(sequence) * HIFI_DEPTH / 8_000)
            for index in range(count):
                length = 7_000 + (index * 811) % 2_001
                start = index * (len(sequence) - length) // (count - 1)
                bases = sequence[start : start + length]
                if index % 2:
                    bases = reverse_complement(bases)
                reads.write(f">{chrom}_h{copy}_hifi{index:04d}_{start}\n{bases}\n")


def write_hic(output, truth, rng):
    quality = "I" * HIC_READ_LENGTH
    with (
        (output / "hic_R1.fq").open("w", encoding="ascii", newline="\n") as read1,
        (output / "hic_R2.fq").open("w", encoding="ascii", newline="\n") as read2,
        (output / "truth_hic.tsv").open("w", encoding="ascii", newline="\n") as coordinates,
    ):
        coordinates.write("pair\tchromosome\thomolog\tR1_start0\tR1_strand\tR2_start0\tR2_strand\n")
        pair = 0
        for chrom, copy, sequence in truth:
            last_start = len(sequence) - HIC_READ_LENGTH
            for index in range(HIC_PAIRS_PER_HOMOLOG):
                if index % 3 == 0:
                    left = rng.randrange(ALL_SHARED[0] - HIC_READ_LENGTH + 1)
                    right = rng.randint(ALL_SHARED[1], last_start)
                else:
                    distance = rng.randint(300, 30_000)
                    left = rng.randint(0, last_start - distance)
                    right = left + distance
                starts = [left, right]
                rng.shuffle(starts)
                pair += 1
                name = f"pair{pair:06d}"
                strands = [rng.choice("+-") for _ in starts]
                for mate, (start, strand, stream) in enumerate(zip(starts, strands, (read1, read2)), 1):
                    bases = sequence[start : start + HIC_READ_LENGTH]
                    if strand == "-":
                        bases = reverse_complement(bases)
                    stream.write(f"@{name}/{mate}\n{bases}\n+\n{quality}\n")
                coordinates.write(f"{name}\t{chrom}\t{copy}\t{starts[0]}\t{strands[0]}\t{starts[1]}\t{strands[1]}\n")


def write_truth(output, truth):
    with (
        (output / "truth.fa").open("w", encoding="ascii", newline="\n") as fasta,
        (output / "truth_shared.tsv").open("w", encoding="ascii", newline="\n") as shared,
    ):
        for chrom, copy, sequence in truth:
            fasta.write(f">{chrom}_h{copy}\n")
            for start in range(0, len(sequence), 80):
                fasta.write(sequence[start : start + 80] + "\n")
        shared.write("chromosome\tstart0\tend0\thomologs\n")
        for chrom in ("chr1", "chr2"):
            shared.write(f"{chrom}\t{ALL_SHARED[0]}\t{ALL_SHARED[1]}\t1,2,3,4\n")
            shared.write(f"{chrom}\t{TWO_SHARED[0]}\t{TWO_SHARED[1]}\t1,2\n")

    candidates = [
        (chrom, copy, start, canonical(sequence[start : start + MARKER_LENGTH]))
        for chrom, copy, sequence in truth
        for start in range(0, len(sequence) - MARKER_LENGTH + 1, 53)
    ]
    candidate_kmers = {marker for _, _, _, marker in candidates}
    counts = Counter()
    for _, _, sequence in truth:
        for start in range(len(sequence) - MARKER_LENGTH + 1):
            marker = canonical(sequence[start : start + MARKER_LENGTH])
            if marker in candidate_kmers:
                counts[marker] += 1
    with (output / "truth_markers.tsv").open("w", encoding="ascii", newline="\n") as markers:
        markers.write("chromosome\thomolog\tstart0\tcanonical_31mer\n")
        for chrom, copy, start, marker in candidates:
            if counts[marker] == 1:
                markers.write(f"{chrom}\t{copy}\t{start}\t{marker}\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New directory for fixture files")
    parser.add_argument("--seed", type=int, default=1907)
    args = parser.parse_args()
    args.output.mkdir()
    rng = random.Random(args.seed)
    truth = list(haplotypes(rng))
    write_truth(args.output, truth)
    write_hifi(args.output, truth)
    write_hic(args.output, truth, rng)


if __name__ == "__main__":
    main()
