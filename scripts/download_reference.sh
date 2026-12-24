#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
accession="${1:-NC_016845.1}"   # K. pneumoniae HS11286 chromosome
out="${repo_root}/resources/reference/kpneumoniae_ref.fasta"

mkdir -p "$(dirname "$out")"

tmp="$(mktemp "${TMPDIR:-/tmp}/kpneumoniae_ref.XXXXXX.fasta")"
trap 'rm -f "$tmp"' EXIT

curl -L --fail --retry 3 \
    --output "$tmp" \
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${accession}&rettype=fasta&retmode=text"

grep -q '^>' "$tmp"
[[ "$(grep -vc '^>' "$tmp")" -gt 0 ]]

mv "$tmp" "$out"
trap - EXIT

echo "Reference written to $out"
