.PHONY: help download-db download-reference download-fastq download-all

help:
	@echo "Available targets:"
	@echo "  make download-db         Download reference databases (scripts/download_db.sh)"
	@echo "  make download-reference  Download the K. pneumoniae reference (scripts/download_reference.sh)"
	@echo "  make download-fastq      Download FASTQ files listed in config/isolates.txt (scripts/download_fastq.sh)"
	@echo "  make download-all        Run all download targets"

download-db:
	./scripts/download_db.sh

download-reference:
	./scripts/download_reference.sh

download-fastq:
	./scripts/download_fastq.sh

download-all: download-db download-reference download-fastq
