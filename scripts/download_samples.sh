#!/usr/bin/env bash
set -euo pipefail

while read -r accession; do
    fastq-dl --accession "$accession" --provider ena --outdir data/samples
done < config/isolates.txt
