#!/usr/bin/env python3
"""Summarize truth marker assignment and changes along GFA segments."""

import argparse
from collections import Counter
import csv
from pathlib import Path
import sys

from make_auto4_fixture import MARKER_LENGTH, canonical


def load_markers(path):
    with path.open(encoding="ascii", newline="") as handle:
        return {
            row["canonical_31mer"]: (row["chromosome"], row["homolog"])
            for row in csv.DictReader(handle, delimiter="\t")
        }


def segments(path):
    with path.open(encoding="ascii") as handle:
        for line in handle:
            if line.startswith("S\t"):
                _, name, sequence, *_ = line.rstrip("\n").split("\t")
                if sequence == "*":
                    raise ValueError(f"{path}: {name} has no sequence")
                yield sequence.upper()


def score(path, marker_labels, labels):
    segment_count = 0
    base_count = 0
    covered_segments = 0
    observed = set()
    counts = Counter()
    adjacent_on_chromosome = 0
    homolog_changes = 0
    chromosome_changes = 0
    for sequence in segments(path):
        segment_count += 1
        base_count += len(sequence)
        previous = None
        for start in range(len(sequence) - MARKER_LENGTH + 1):
            marker = canonical(sequence[start : start + MARKER_LENGTH])
            label = marker_labels.get(marker)
            if label is None:
                continue
            counts[label] += 1
            observed.add(marker)
            if previous is None:
                covered_segments += 1
            elif previous[0] == label[0]:
                adjacent_on_chromosome += 1
                homolog_changes += previous[1] != label[1]
            else:
                chromosome_changes += 1
            previous = label
    return [
        path.name, segment_count, base_count, covered_segments, len(observed),
        adjacent_on_chromosome, homolog_changes, chromosome_changes,
        *(counts[label] for label in labels),
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("markers", type=Path)
    parser.add_argument("gfa", nargs="+", type=Path)
    args = parser.parse_args()
    markers = load_markers(args.markers)
    labels = sorted(set(markers.values()))
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow([
        "file", "segments", "bases", "segments_with_markers", "unique_truth_markers",
        "adjacent_pairs_same_chr", "homolog_changes", "chromosome_changes",
        *(f"{chrom}_h{copy}_markers" for chrom, copy in labels),
    ])
    for path in args.gfa:
        writer.writerow(score(path, markers, labels))


if __name__ == "__main__":
    main()
