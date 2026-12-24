#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

DB_ROOT="${repo_root}/resources/databases"

for tool in curl tar amrfinder mob_init checkm2; do
    command -v "$tool" >/dev/null || { echo "Missing tool: $tool" >&2; exit 1; }
done

# Kraken2 standard 8 GB index
KRAKEN_PARENT="$DB_ROOT/kraken2"
KRAKEN_DIR="$KRAKEN_PARENT/k2_standard_08gb_20261022"
KRAKEN_URL="https://genome-idx.s3.amazonaws.com/kraken/k2_standard_08_GB_20261022.tar.gz"

if [[ ! -f "$KRAKEN_DIR/hash.k2d" ]]; then
    echo "Downloading Kraken2 index (about 5.5 GB) ..."
    mkdir -p "$KRAKEN_DIR"
    archive="$(mktemp "${TMPDIR:-/tmp}/kraken2.XXXXXX.tar.gz")"
    trap 'rm -f "$archive"' EXIT

    curl -L --fail --retry 3 --output "$archive" "$KRAKEN_URL"
    tar -xzf "$archive" -C "$KRAKEN_DIR" --strip-components=1

    [[ -f "$KRAKEN_DIR/hash.k2d" ]] || {
        echo "Kraken2 extraction failed" >&2
        exit 1
    }

    rm -f "$archive"
    trap - EXIT
else
    echo "Kraken2 index exists: $KRAKEN_DIR"
fi

# CheckM2 DIAMOND database
CHECKM2_DB="$DB_ROOT/checkm2/CheckM2_database/uniref100.KO.1.dmnd"
if [[ ! -f "$CHECKM2_DB" ]]; then
    echo "Downloading CheckM2 database ..."
    mkdir -p "$DB_ROOT/checkm2"
    checkm2 database --download --path "$DB_ROOT/checkm2"
else
    echo "CheckM2 database exists: $CHECKM2_DB"
fi

# AMRFinderPlus database
AMRFINDER_DIR="$DB_ROOT/amrfinderplus"
if [[ ! -e "$AMRFINDER_DIR/latest" ]]; then
    echo "Downloading AMRFinderPlus database ..."
    mkdir -p "$AMRFINDER_DIR"
    AMRFINDER_DB="$AMRFINDER_DIR" amrfinder --update
else
    echo "AMRFinderPlus database exists: $AMRFINDER_DIR"
fi

# MOB-suite database
MOBSUITE_DIR="$DB_ROOT/mob_suite"
if [[ ! -f "$MOBSUITE_DIR/mob.proteins.faa" ]]; then
    echo "Downloading MOB-suite database ..."
    mkdir -p "$MOBSUITE_DIR"
    mob_init -d "$MOBSUITE_DIR"
else
    echo "MOB-suite database exists: $MOBSUITE_DIR"
fi

echo "Databases ready under $DB_ROOT"
