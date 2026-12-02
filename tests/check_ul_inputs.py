#!/usr/bin/env python3
"""Check UL input validation with small FASTQ and FASTA fixtures."""

import argparse
import gzip
from pathlib import Path
import subprocess
import tempfile


def fastq(name, sequence):
    return f"@{name}\n{sequence}\n+\n{'I' * len(sequence)}\n"


def check(binary):
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        (root / "main.fq").write_text(fastq("main", "ACGT" * 10), encoding="ascii")
        (root / "empty.fq").touch()
        (root / "empty.fq.gz").write_bytes(gzip.compress(b"", mtime=0))
        (root / "short.fq").write_text(fastq("short", "A" * 18), encoding="ascii")
        exact = fastq("exact", "A" * 25)
        (root / "boundary.fq.gz").write_bytes(gzip.compress(exact.encode("ascii"), mtime=0))
        (root / "mixed.fq").write_text(fastq("short", "C" * 18) + exact, encoding="ascii")
        (root / "boundary.fa").write_text(f">exact\n{'A' * 19}\n", encoding="ascii")
        (root / "truncated.fq").write_text("@bad\nACGT\n+\nI\n", encoding="ascii")

        cases = [
            ("empty plain", "empty.fq", [], "no UL reads have length >= 19 bp"),
            ("empty gzip", "empty.fq.gz", [], "no UL reads have length >= 19 bp"),
            ("below k-mer floor", "short.fq", [], "no UL reads have length >= 19 bp"),
            ("below configured cutoff", "boundary.fq.gz", ["--ul-cut", "26"], "no UL reads have length >= 26 bp"),
            ("truncated FASTQ", "truncated.fq", [], "Cannot read FASTA/FASTQ records"),
            ("missing shard after eligible shard", "boundary.fq.gz,missing.fq", [], "Cannot find the input file: missing.fq (--ul)"),
        ]
        # A later validation error gives a fast check that the UL parser accepted the input.
        sentinel = ["--telo-m", "Z"]
        later_error = "[--telo-m] must be A/C/G/T"
        cases.extend([
            ("exact cutoff", "boundary.fq.gz", ["--ul-cut", "25"] + sentinel, later_error),
            ("empty shard with eligible shard", "empty.fq.gz,boundary.fq.gz", sentinel, later_error),
            ("short record before eligible record", "mixed.fq", ["--ul-cut", "25"] + sentinel, later_error),
            ("FASTA at default k-mer floor", "boundary.fa", sentinel, later_error),
        ])
        for name, files, options, expected in cases:
            result = subprocess.run(
                [str(binary), "--ont", "-t", "1", "-f", "0", "-o", "asm", "--ul", files, *options, "main.fq"],
                cwd=root, capture_output=True, text=True, timeout=30, check=False,
            )
            if result.returncode != 1 or expected not in result.stderr:
                raise AssertionError(f"{name}: expected exit 1 and {expected!r}; got {result.returncode}\n{result.stderr}")
            if any(root.glob("asm.*")):
                raise AssertionError(f"{name}: unexpected assembly output before validation")
        print(f"UL input validation passed ({len(cases)} cases).")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, help="built hifiasm binary")
    check(parser.parse_args().binary.resolve(strict=True))
