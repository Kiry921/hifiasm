#!/bin/sh
set -eu

binary=${1:-./hifiasm}
scratch=$(mktemp -d)
trap 'rm -f -- "$scratch/reads.fa" "$scratch/reads.fq"; rmdir -- "$scratch"' EXIT

expect_error() {
    expected=$1
    shift
    status=0
    output=$("$binary" "$@" 2>&1) || status=$?
    if [ "$status" -ne 1 ] || ! printf '%s\n' "$output" | grep -Fq -- "$expected"; then
        printf 'Expected an error with "%s" for %s (status %s)\n%s\n' "$expected" "$*" "$status" "$output" >&2
        exit 1
    fi
}

short_help=$("$binary" -h 2>&1)
long_help=$("$binary" --help 2>&1)
[ "$short_help" = "$long_help" ]
printf '%s\n' "$long_help" | grep -Fq 'Usage: hifiasm'
[ "$("$binary" 2>&1)" = "$short_help" ]
version=$("$binary" --version)
[ -n "$version" ]
[ "$("$binary" -v)" = "$version" ]

expect_error 'unknown or ambiguous option "--unrecognized-option"' --unrecognized-option
expect_error 'unknown or ambiguous option "--max"' --max
expect_error 'unknown option -Z' -FZx
expect_error 'missing option argument in "--ul"' "$scratch/reads.fq" --ul
expect_error 'missing option argument in "-t"' -t
expect_error 'missing input: please specify a read file' -t 2
expect_error 'Cannot find the input read file' "$scratch/missing.fq"

printf '>read\nACGT\n' > "$scratch/reads.fa"
expect_error 'is in fasta format rather than fastq format' --ont "$scratch/reads.fa"

printf '@read\nACGT\n+\nIIII\n' > "$scratch/reads.fq"
divergence_error="max_ov_diff_ec shouldn't be smaller than max_ov_diff_final"
# The invalid telomere motif stops good configurations before assembly.
expect_error "$divergence_error" -f 0 --max-od-ec 0.06 --ont --max-od-final 0.065 --telo-m Z "$scratch/reads.fq"
expect_error "$divergence_error" -f 0 --ont --max-od-ec 0.06 --max-od-final 0.065 --telo-m Z "$scratch/reads.fq"
expect_error "[--telo-m] must be A/C/G/T" -f 0 --ont --max-od-final 0.065 --telo-m Z "$scratch/reads.fq"
expect_error "[--telo-m] must be A/C/G/T" -f 0 --max-od-ec 0.08 --ont --max-od-final 0.075 --telo-m Z "$scratch/reads.fq"
expect_error "[--telo-m] must be A/C/G/T" -f 0 --ont --max-od-ec 0.08 --max-od-final 0.075 --telo-m Z "$scratch/reads.fq"
expect_error "$divergence_error" -f 0 --max-od-final 0.065 --telo-m Z "$scratch/reads.fq"

printf 'CLI options and exit statuses passed\n'
