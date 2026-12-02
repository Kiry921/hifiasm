#!/usr/bin/env python3
"""Keep raw-read-supported alternatives from a less aggressively cleaned ONT graph."""

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
import csv
import json
from pathlib import Path
import shutil

from auto4 import kmers, read_graph, read_sequences


@dataclass(frozen=True)
class AnchorSpan:
    start: int
    end: int
    direction: int
    query_at_start: int
    query_at_end: int


def index_novel_anchors(baseline, candidate, kmer, stride):
    anchors = {}
    repeated = set()
    for name, sequence in candidate.items():
        for position, code, forward in kmers(sequence, kmer):
            if code % stride or code in repeated:
                continue
            if code in anchors:
                repeated.add(code)
                del anchors[code]
            else:
                anchors[code] = (name, position, forward)
    for sequence in baseline.values():
        for _, code, _ in kmers(sequence, kmer):
            anchors.pop(code, None)
    return anchors


def window_span(hits, direction, width, kmer, min_anchors, min_fraction):
    chain = []
    for target, query in sorted(hits):
        if not chain:
            chain.append((target, query))
            continue
        target_step = target - chain[-1][0]
        query_step = query - chain[-1][1]
        if min(target_step, query_step) < kmer:
            continue
        if abs(target_step - query_step) <= 45 + 0.12 * target_step:
            chain.append((target, query))
    if len(chain) < min_anchors:
        return None
    start, query_at_start = chain[0]
    last, query_at_end = chain[-1]
    if last + kmer - start < width * min_fraction:
        return None
    return AnchorSpan(start, last + kmer, direction, query_at_start, query_at_end)


def collect_support(reads, anchors, sizes, args):
    support = defaultdict(dict)
    stats = Counter(read_records=0, unique_read_ids=0, duplicate_read_ids=0)
    seen = set()
    for read_id, sequence in read_sequences(reads):
        stats["read_records"] += 1
        if read_id in seen:
            stats["duplicate_read_ids"] += 1
            continue
        seen.add(read_id)
        stats["unique_read_ids"] += 1

        hits = defaultdict(list)
        codes = set()
        repeated_codes = set()
        for query, code, forward in kmers(sequence, args.kmer):
            if code not in anchors:
                continue
            name, position, target_forward = anchors[code]
            if position % args.window_bp + args.kmer > args.window_bp:
                continue
            if code in codes:
                repeated_codes.add(code)
            codes.add(code)
            direction = 1 if forward == target_forward else -1
            hits[name, position // args.window_bp, direction].append((position, direction * query, code))

        calls = defaultdict(list)
        for (name, window, direction), entries in hits.items():
            width = min(args.window_bp, sizes[name] - window * args.window_bp)
            if width < args.min_fragment_bp:
                continue
            observed = [(position, query) for position, query, code in entries if code not in repeated_codes]
            span = window_span(observed, direction, width, args.kmer, args.min_anchors, args.min_window_fraction)
            if span is not None:
                calls[name, window].append(span)
        for key, spans in calls.items():
            if len(spans) == 1:
                support[key][read_id] = spans[0]
    return support, stats


def compatible(left, right, kmer):
    target_step = right.start - (left.end - kmer)
    query_step = right.query_at_start - left.query_at_end
    return left.direction == right.direction and min(target_step, query_step) >= kmer and (
        abs(target_step - query_step) <= 45 + 0.12 * target_step
    )


def fragments(candidate, support, args):
    for name, sequence in candidate.items():
        previous = first = {}
        accepted = None
        for window in range((len(sequence) + args.window_bp - 1) // args.window_bp):
            current = support[name, window]
            if accepted is not None:
                shared = {read for read in previous.keys() & current.keys()
                          if compatible(previous[read], current[read], args.kmer)}
                if len(shared) >= args.min_reads:
                    start = max(first[read].start for read in shared)
                    end = min(current[read].end for read in shared)
                    if args.min_fragment_bp <= end - start <= args.max_fragment_bp:
                        previous = {read: current[read] for read in shared}
                        accepted = (start, end, shared)
                        continue
                yield name, *accepted
                accepted = None
            if len(current) >= args.min_reads:
                start = max(span.start for span in current.values())
                end = min(span.end for span in current.values())
                if args.min_fragment_bp <= end - start <= args.max_fragment_bp:
                    previous = first = current
                    accepted = (start, end, set(current))
        if accepted is not None:
            yield name, *accepted


def write_graphs(args, baseline, candidate, support, stats, anchors):
    args.output_dir.mkdir()
    added_bases = added_segments = 0
    occupied = set(baseline) | set(candidate)
    with (
        (args.output_dir / "rescued.gfa").open("w", encoding="utf-8", newline="\n") as additions,
        (args.output_dir / "rescued.tsv").open("w", encoding="utf-8", newline="") as manifest,
    ):
        writer = csv.writer(manifest, delimiter="\t", lineterminator="\n")
        writer.writerow(("segment", "candidate_segment", "start0", "end0", "independent_reads", "read_ids"))
        for serial, (name, start, end, ids) in enumerate(fragments(candidate, support, args), 1):
            segment = f"ont_rescue_{serial:06d}"
            while segment in occupied:
                segment += "_"
            occupied.add(segment)
            length = end - start
            added_bases += length
            added_segments += 1
            additions.write(f"S\t{segment}\t{candidate[name][start:end]}\tLN:i:{length}\n")
            writer.writerow((segment, name, start, end, len(ids), ",".join(sorted(ids))))
    with (args.output_dir / "guarded.r_utg.gfa").open("wb") as combined:
        with args.baseline_gfa.open("rb") as source:
            shutil.copyfileobj(source, combined)
            if added_segments:
                source.seek(-1, 2)
                if source.read(1) != b"\n":
                    combined.write(b"\n")
        with (args.output_dir / "rescued.gfa").open("rb") as additions:
            shutil.copyfileobj(additions, combined)
    summary = dict(stats, baseline_segments=len(baseline), candidate_segments=len(candidate),
                   indexed_anchors=len(anchors), added_segments=added_segments, added_bases=added_bases,
                   added_links=0)
    (args.output_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-gfa", required=True, type=Path, help="standard cleaned unitig graph")
    parser.add_argument("--candidate-gfa", required=True, type=Path, help="less aggressively cleaned unitig graph")
    parser.add_argument("--reads", required=True, type=Path, help="original ONT FASTQ or FASTA, optionally gzip")
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--kmer", type=int, default=21)
    parser.add_argument("--anchor-stride", type=int, default=7)
    parser.add_argument("--window-bp", type=int, default=1500)
    parser.add_argument("--min-anchors", type=int, default=3)
    parser.add_argument("--min-reads", type=int, default=3)
    parser.add_argument("--min-window-fraction", type=float, default=0.6)
    parser.add_argument("--min-fragment-bp", type=int, default=500)
    parser.add_argument("--max-fragment-bp", type=int, default=8000)
    args = parser.parse_args()
    if (args.kmer not in range(11, 32, 2) or args.anchor_stride < 1 or args.min_anchors < 3 or args.min_reads < 3
            or not 0.5 < args.min_window_fraction <= 1 or not 1 <= args.min_fragment_bp <= args.window_bp <= args.max_fragment_bp):
        parser.error("invalid anchor, molecule or window thresholds")
    try:
        if args.output_dir.exists():
            raise ValueError("--output-dir must be new")
        baseline, _, _ = read_graph(args.baseline_gfa)
        candidate, _, _ = read_graph(args.candidate_gfa)
        anchors = index_novel_anchors(baseline, candidate, args.kmer, args.anchor_stride)
        support, stats = collect_support(args.reads, anchors, {name: len(seq) for name, seq in candidate.items()}, args)
        write_graphs(args, baseline, candidate, support, stats, anchors)
    except (OSError, EOFError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
