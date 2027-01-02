.PHONY: help download-db download-samples download-all

help:
	@echo "Available targets:"
	@echo "  make download-db     Download analysis databases (scripts/download_db.sh)"
	@echo "  make download-samples  Download sample FASTQ files listed in config/isolates.txt (scripts/download_samples.sh)"
	@echo "  make download-all    Run all download targets"

download-db:
	./scripts/download_db.sh

download-samples:
	./scripts/download_samples.sh

download-all: download-db download-samples
