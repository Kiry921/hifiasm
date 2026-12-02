#!/bin/sh
set -eu

binary=${1:-./hifiasm}
scratch=$(mktemp -d)
trap 'rm -f -- "$scratch/reads.fa"; rmdir -- "$scratch"' EXIT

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

printf 'CLI options and exit statuses passed\n'
