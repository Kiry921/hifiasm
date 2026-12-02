#!/usr/bin/env python3
"""Generate and validate small, deterministic long-read-only auto4 cases."""

import argparse
import csv
import gzip
import io
import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile

BASES = "ACGT"
COMPLEMENT = str.maketrans(BASES, "TGCA")
PERMUTATION = (3, 1, 4, 2)
SECOND_PERMUTATION = (2, 4, 1, 3)
ORIENTATIONS = {"b1_3": "-", "b2_2": "-", "b3_2a": "-", "b3_3b": "-"}


def revcomp(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def dna(length, rng):
    return "".join(rng.choices(BASES, k=length))


def homolog_sequences(length, rng):
    ancestor = dna(length, rng)
    for _ in range(4):
        allele = list(ancestor)
        for position in rng.sample(range(length), k=round(length * 0.023)):
            allele[position] = rng.choice(BASES.replace(allele[position], ""))
        yield "".join(allele)


def make_graph(case_path, bridge_length, rng, chain=False, collapsed=False):
    sequences = {"entry": dna(800, rng), "bridge": dna(bridge_length, rng), "exit": dna(800, rng)}
    for bubble in ("b1", "b2"):
        for allele, sequence in enumerate(homolog_sequences(1500, rng), start=1):
            sequences[f"{bubble}_{allele}"] = sequence
    if collapsed:
        sequences["b2_4"] = sequences["b2_1"]
    graph_sequences = dict(sequences)
    if collapsed:
        del graph_sequences["b2_4"]
    if chain:
        sequences["bridge_right"] = graph_sequences["bridge_right"] = dna(920, rng)
        for allele, sequence in enumerate(homolog_sequences(1500, rng), start=1):
            name = f"b3_{allele}"
            sequences[name] = sequence
            graph_sequences[f"{name}a"], graph_sequences[f"{name}b"] = sequence[:710], sequence[710:]
    names = list(graph_sequences)
    rng.shuffle(names)
    links = []
    for allele in range(1, 5):
        links.extend([
            ("entry", f"b1_{allele}"),
            (f"b1_{allele}", "bridge"),
        ])
        if not (collapsed and allele == 4):
            links.extend([
                ("bridge", f"b2_{allele}"),
                (f"b2_{allele}", "bridge_right" if chain else "exit"),
            ])
        if chain:
            links.extend([
                ("bridge_right", f"b3_{allele}a"),
                (f"b3_{allele}a", f"b3_{allele}b"),
                (f"b3_{allele}b", "exit"),
            ])
    rng.shuffle(links)
    with (case_path / "graph.gfa").open("w", encoding="ascii", newline="\n") as stream:
        stream.write("H\tVN:Z:1.0\n")
        for name in names:
            sequence = graph_sequences[name]
            if ORIENTATIONS.get(name) == "-":
                sequence = revcomp(sequence)
            stream.write(f"S\t{name}\t{sequence}\n")
        for source, target in links:
            stream.write(
                f"L\t{source}\t{ORIENTATIONS.get(source, '+')}\t"
                f"{target}\t{ORIENTATIONS.get(target, '+')}\t0M\n"
            )
    return sequences


def recode_graph(graph):
    recoded = {"entry", "bridge", "b1_1", "b1_3", "b2_2", "b2_4"}
    records = []
    with graph.open(encoding="ascii") as stream:
        for record in stream:
            fields = record.rstrip("\n").split("\t")
            if fields[0] == "S" and fields[1] in recoded:
                fields[2] = revcomp(fields[2])
            if fields[0] == "L":
                for index in (1, 3):
                    if fields[index] in recoded:
                        fields[index + 1] = "-" if fields[index + 1] == "+" else "+"
            records.append("\t".join(fields))
    graph.write_text("\n".join(records) + "\n", encoding="ascii", newline="\n")


def observed_sequence(sequence, rng):
    """Simulate substitutions and single-base indels at an aggregate 4% event rate."""
    observed = []
    for base in sequence:
        event = rng.random()
        if event < 0.008:
            continue
        if event < 0.03:
            observed.append(rng.choice(BASES.replace(base, "")))
        else:
            observed.append(base)
            if event < 0.04:
                observed.append(rng.choice(BASES))
    return "".join(observed)


def vary_molecule(template, molecule_number, rng):
    left_trim, right_trim = rng.randint(8, 125), rng.randint(8, 125)
    seq = observed_sequence(template[left_trim:-right_trim], rng)
    return revcomp(seq) if molecule_number % 2 else seq


def make_reads(case, sequences, rng):
    reads = []

    def emit(template, count, label, duplicates=0):
        for _ in range(count):
            read_id = f"{label}_{len(reads):05}"
            seq = vary_molecule(template, len(reads), rng)
            reads.append((read_id, seq))
            reads.extend([(read_id, seq)] * duplicates)

    if case == "three_bubbles":
        for first, second in enumerate(PERMUTATION, start=1):
            third = SECOND_PERMUTATION[second - 1]
            left = "".join(sequences[n] for n in ("entry", f"b1_{first}", "bridge", f"b2_{second}"))
            right = "".join(sequences[n] for n in (f"b2_{second}", "bridge_right", f"b3_{third}", "exit"))
            emit(left + sequences["bridge_right"][:425], 8, "first_link")
            emit(sequences["bridge"][-425:] + right, 8, "second_link")
        rng.shuffle(reads)
        return reads
    if case in {"unbridged", "duplicate_ids"}:
        for i in range(1, 5):
            emit(sequences["entry"] + sequences[f"b1_{i}"] + sequences["bridge"][:450], 6, "left")
            emit(sequences["bridge"][-450:] + sequences[f"b2_{i}"] + sequences["exit"], 6, "right")
    depths = {
        "bridged": (12, 12, 12, 12),
        "unbridged": (0, 0, 0, 0),
        "contested": (10, 10, 10, 10),
        "uneven_depth": (28, 12, 7, 5),
        "duplicate_ids": (1, 1, 1, 1),
        "collapsed": (12, 12, 12, 12),
        "row_conflict": (7, 10, 10, 10),
        "relative_conflict": (12, 12, 12, 12),
    }
    for i, count in enumerate(depths[case], start=1):
        right = PERMUTATION[i - 1]
        template = "".join(sequences[n] for n in ("entry", f"b1_{i}", "bridge", f"b2_{right}", "exit"))
        emit(template, count, "bridged", duplicates=11 if case == "duplicate_ids" else 0)
    if case == "contested":
        for i in (1, 2):
            right = PERMUTATION[2 - i]
            template = "".join(sequences[n] for n in ("entry", f"b1_{i}", "bridge", f"b2_{right}", "exit"))
            emit(template, 10, "contradictory")
    if case == "row_conflict":
        template = "".join(sequences[n] for n in ("entry", "b1_1", "bridge", "b2_1", "exit"))
        emit(template, 9, "contradictory")
    if case == "relative_conflict":
        for i in range(1, 5):
            right = PERMUTATION[i % 4]
            template = "".join(sequences[n] for n in ("entry", f"b1_{i}", "bridge", f"b2_{right}", "exit"))
            emit(template, 11, "contradictory")
    rng.shuffle(reads)
    return reads


def write_reads(path, reads, fasta):
    def write(stream):
        for name, sequence in reads:
            if fasta:
                stream.write(f">{name}\n{sequence}\n")
            else:
                stream.write(f"@{name}\n{sequence}\n+\n{'I' * len(sequence)}\n")

    if path.suffix == ".gz":
        with path.open("wb") as target:
            with gzip.GzipFile(filename="", fileobj=target, mode="wb", mtime=0) as compressed:
                with io.TextIOWrapper(compressed, encoding="ascii", newline="\n") as stream:
                    write(stream)
    else:
        with path.open("w", encoding="ascii", newline="\n") as stream:
            write(stream)


def generate(output, seed):
    configs = (
        ("bridged", 1150, "reads.fastq.gz", "phased"),
        ("unbridged", 12_000, "reads.fasta", "insufficient_support"),
        ("contested", 1150, "reads.fasta.gz", "ambiguous"),
        ("uneven_depth", 1150, "reads.fastq", "phased"),
        ("duplicate_ids", 1150, "reads.fastq.gz", "insufficient_support"),
        ("three_bubbles", 1150, "reads.fastq.gz", "phased"),
        ("collapsed", 1150, "reads.fastq.gz", "local_only"),
        ("row_conflict", 1150, "reads.fastq.gz", "conflicting"),
        ("relative_conflict", 1150, "reads.fastq.gz", "conflicting"),
        ("recoded_graph", 1150, "reads.fastq.gz", "phased"),
    )
    output.mkdir()
    manifest = {}
    for case, bridge_length, filename, expected in configs:
        case_path = output / case
        case_path.mkdir()
        source_case = "bridged" if case == "recoded_graph" else case
        rng = random.Random(f"{seed}:{source_case}")
        chain = case == "three_bubbles"
        collapsed = case == "collapsed"
        sequences = make_graph(case_path, bridge_length, rng, chain, collapsed)
        if case == "recoded_graph":
            recode_graph(case_path / "graph.gfa")
        reads = make_reads(source_case, sequences, rng)
        truth_paths = []
        for first, second in enumerate(PERMUTATION, start=1):
            path = [[f"b1_{first}"]]
            if not collapsed:
                path.append([f"b2_{second}"])
            if chain:
                third = SECOND_PERMUTATION[second - 1]
                path.append([f"b3_{third}a", f"b3_{third}b"])
            truth_paths.append(path)
        write_reads(case_path / filename, reads, fasta="fasta" in filename)
        manifest[case] = {
            "reads": filename,
            "expected": expected,
            "truth_paths": truth_paths,
            "records": len(reads),
            "molecules": len({name for name, _ in reads}),
        }
        if collapsed:
            manifest[case]["collapsed_copies"] = ["b2_1", "b2_4"]
            manifest[case]["shared_graph_path"] = "b2_1"
    with (output / "manifest.json").open("w", encoding="ascii", newline="\n") as stream:
        json.dump({"seed": seed, "cases": manifest}, stream, indent=2)
        stream.write("\n")


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def directed_graph_links(path):
    def reverse(node):
        return node[:-1] + ("-" if node[-1] == "+" else "+")

    links = set()
    with path.open(encoding="ascii") as stream:
        for record in stream:
            if record.startswith("L\t"):
                _, source, source_sign, target, target_sign, _ = record.split()
                first, second = source + source_sign, target + target_sign
                links.add((first, second))
                links.add((reverse(second), reverse(first)))
    return links


def check_results(results, case, config):
    paths = table(results / "paths.tsv")
    graph_links = directed_graph_links(results.parent / "graph.gfa")
    links = table(results / "links.tsv")
    truth_paths = config["truth_paths"]
    bubble_count = len(truth_paths[0])
    path_count = bubble_count * len(truth_paths)
    if len(paths) != path_count:
        raise AssertionError(f"{case}: expected {path_count} allele paths; found {len(paths)}")
    bubbles = {}
    by_haplotype = {}
    for row in paths:
        nodes = row["allele_path"].split(",")
        ordered = [row["entry"], *nodes, row["exit"]]
        if any((left, right) not in graph_links for left, right in zip(ordered, ordered[1:])):
            raise AssertionError(f"{case}: path orientation conflicts with graph links: {row}")
        allele = frozenset(node[:-1] for node in nodes)
        bubbles.setdefault(row["bubble"], []).append(allele)
        by_haplotype.setdefault((row["phase_set"], row["haplotype"]), []).append(allele)
    expected_bubbles = {
        frozenset(frozenset(path) for path in bubble)
        for bubble in zip(*truth_paths)
    }
    if {frozenset(paths) for paths in bubbles.values()} != expected_bubbles:
        raise AssertionError(f"{case}: incorrect bubble partition: {bubbles}")
    expected_status = config["expected"]
    statuses = [row["status"] for row in links]
    if expected_status in {"phased", "local_only"}:
        expected_haplotypes = {frozenset(frozenset(path) for path in hap) for hap in truth_paths}
        observed_haplotypes = {frozenset(paths) for paths in by_haplotype.values()}
        if len({row["phase_set"] for row in paths}) != 1 or observed_haplotypes != expected_haplotypes:
            raise AssertionError(f"{case}: wrong inter-bubble phase: {by_haplotype}")
        if statuses != ["phased"] * (bubble_count - 1):
            raise AssertionError(f"{case}: expected phased link, found {statuses}")
    else:
        if len({row["phase_set"] for row in paths}) != 2 or any(len(names) != 1 for names in by_haplotype.values()):
            raise AssertionError(f"{case}: unresolved bubbles must retain independent phase sets: {by_haplotype}")
        if statuses != [expected_status]:
            raise AssertionError(f"{case}: expected {expected_status}, found {statuses}")
    if case == "relative_conflict":
        row = links[0]
        scores = tuple(int(row[field]) for field in ("best_support", "runner_up_support", "min_pair_support"))
        if scores != (48, 44, 12):
            raise AssertionError(f"{case}: incorrect best, runner-up, or minimum support: {scores}")


def check_recoding(original, recoded):
    def support(path):
        return {
            frozenset(node[:-1] for node in row["allele_path"].split(",")): int(row["read_support"])
            for row in table(path / "paths.tsv")
        }

    def link_scores(path):
        return [
            tuple(int(row[field]) for field in ("best_support", "runner_up_support", "min_pair_support"))
            for row in table(path / "links.tsv")
        ]

    if support(original) != support(recoded) or link_scores(original) != link_scores(recoded):
        raise AssertionError("reverse-complement GFA recoding changed read support")
    with (original / "summary.json").open(encoding="utf-8") as a, (recoded / "summary.json").open(encoding="utf-8") as b:
        if json.load(a) != json.load(b):
            raise AssertionError("reverse-complement GFA recoding changed run summary")


def run(auto4, workdir, seed):
    fixtures = workdir / "fixtures"
    generate(fixtures, seed)
    with (fixtures / "manifest.json").open(encoding="ascii") as stream:
        manifest = json.load(stream)
    for case, config in manifest["cases"].items():
        case_path = fixtures / case
        results = case_path / "results"
        command = [
            sys.executable, str(auto4.resolve()), "--gfa", str(case_path / "graph.gfa"),
            "--reads", str(case_path / config["reads"]), "--output-dir", str(results),
            "--kmer", "17", "--min-markers", "3", "--min-reads", "3", "--min-margin", "2",
        ]
        subprocess.run(command, check=True)
        check_results(results, case, config)
        print(f"{case}: {config['expected']} on {config['molecules']} molecules", flush=True)
    check_recoding(fixtures / "bridged" / "results", fixtures / "recoded_graph" / "results")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=1907)
    subcommands = parser.add_subparsers(dest="action", required=True)
    generator = subcommands.add_parser("generate", help="write graphs, reads and truth to a new directory")
    generator.add_argument("output", type=Path)
    runner = subcommands.add_parser("run", help="generate and check fixtures with an auto4 Python script")
    runner.add_argument("auto4", type=Path)
    runner.add_argument("--work-dir", type=Path, help="retain all generated input and output in a new directory")
    args = parser.parse_args()
    if args.action == "generate":
        generate(args.output, args.seed)
    elif args.work_dir:
        args.work_dir.mkdir()
        run(args.auto4, args.work_dir, args.seed)
    else:
        with tempfile.TemporaryDirectory(prefix="auto4-ont-") as directory:
            run(args.auto4, Path(directory), args.seed)


if __name__ == "__main__":
    main()
