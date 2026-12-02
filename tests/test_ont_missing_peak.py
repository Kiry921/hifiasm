#!/usr/bin/env python3
"""Check ONT minimizer retention when four reads cannot produce a coverage peak."""

import argparse
from pathlib import Path
import random
import re
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, help="built hifiasm binary")
    binary = parser.parse_args().binary.resolve(strict=True)
    rng = random.Random(731)
    reference = "".join(rng.choices("ACGT", k=35_000))

    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        with (root / "reads.fq").open("w", encoding="ascii") as output:
            for index in range(4):
                start = index * 5_000
                sequence = reference[start:start + 20_000]
                output.write(f"@read{index}\n{sequence}\n+\n{'I' * len(sequence)}\n")

        for options, diagnostic in (
            ([], "masking only saturated k-mers"),
            (["-F"], "retaining k-mer counts from 2 through"),
        ):
            command = [
                str(binary), "--ont", "-k", "51", "-t", "1", "-f", "0", "-r", "1", "-e",
                "-o", "filtered" if options else "default", *options, "reads.fq",
            ]
            result = subprocess.run(
                command, cwd=root, capture_output=True, text=True, timeout=60, check=False,
            )
            indexed = re.findall(r"indexed (\d+) positions", result.stderr)
            if result.returncode or diagnostic not in result.stderr or not any(int(n) for n in indexed):
                raise AssertionError(f"{' '.join(command)} returned {result.returncode}:\n{result.stderr}")

    print("ONT missing-peak minimizer retention passed with and without a filter table.")


if __name__ == "__main__":
    main()
