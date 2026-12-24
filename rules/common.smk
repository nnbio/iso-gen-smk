"""Shared paths and parameters loaded from config/config.yaml."""

from pathlib import Path

# Inputs and output directories
SAMPLES_TSV = config["samples"]
RESULTS = Path(config["results_dir"])
LOGS = Path(config["logs_dir"])

# Reference and databases
REFERENCE = config["reference"]
KRAKEN2_DB = config["databases"]["kraken2"]
CHECKM2_DB = config["databases"]["checkm2"]
MOBSUITE_DB = config["databases"]["mobsuite"]

# Organism and typing
ORGANISM = config["organism"]
KLEBORATE_PRESET = config["kleborate_preset"]
BRACKEN_READ_LENGTH = config["bracken_read_length"]

# QC thresholds
MIN_SPECIES_FRACTION = config["thresholds"]["min_species_fraction"]
MIN_COMPLETENESS = config["thresholds"]["min_completeness"]
MAX_CONTAMINATION = config["thresholds"]["max_contamination"]

# Phylogeny
IQTREE_MODEL = config["phylogeny"]["iqtree_model"]
IQTREE_BOOTSTRAPS = config["phylogeny"]["iqtree_bootstraps"]
TRANSMISSION_SNP_THRESHOLD = config["phylogeny"]["transmission_snp_threshold"]

# Resources
THREADS = config["resources"]["threads"]
RAM_GB = config["resources"]["ram_gb"]
