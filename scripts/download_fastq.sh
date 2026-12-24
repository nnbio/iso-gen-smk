#!/usr/bin/env bash
set -euo pipefail

while read -r accession; do
    fastq-dl --accession "$accession" --provider ena --outdir data/fastq
done < config/isolates.txt
