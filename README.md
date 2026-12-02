# Universal Multi-Kingdom & Single-Gene Synteny Pipeline

A rootless (non-`sudo`, non-Conda) comparative genomics pipeline for **1 to 200+ genomes** across **Viruses, Bacteria, Archaea, Fungi, Plants, and Animals**.

## Features
- **Rootless User-Space Execution:** Runs natively using user-space `diamond`, NCBI `datasets`, and a standard Python virtual environment (`jcvi`, `biopython`, `pycirclize`, `matplotlib`).
- **Kingdom-Adaptive Filtering:** Automatically calibrates chromosome/contig length cutoffs, rescues fragmented short-read draft assemblies, deduplicates isoforms to one longest protein per gene, and scales collinear block thresholds (`min_size`) from viral (~30 kb) to eukaryotic (>100 Mb) genomes.
- **Linear $O(N)$ Cohort Scaling:** Supports single-genome self-synteny (WGD detection), pairwise/chain comparisons, and reference-anchored cohorts of 100+ strains.
- **Automated Multi-Page Publication Deliverables:**
  - `karyotype_macro_all_pages.pdf` & `.png` — Paginated multi-genome macro-synteny karyotypes.
  - `microsynteny_all_pages.pdf` & `.png` — High-resolution gene-arrow collinearity plots around any `--focal_gene`.
  - `circos_all_pages.pdf` & `.png` — Collision-free 360° dual-genome circular gene-family Circos plots.
  - `cohort_conservation_ranking.pdf` & `.png` — Pan-cohort conservation ranking across all strains.
  - `universal_synteny_summary.csv` & `synteny_publication_report.html` — Quantitative metrics table and standalone HTML manuscript report.

## Quick Start

### 1. Environment Setup (Rootless)
    python3 -m venv .venv
    source .venv/bin/activate
    pip install -r requirements.txt
    # Ensure `diamond` and NCBI `datasets` CLI binaries are in ~/bin and on your $PATH

### 2. Run Directly from an NCBI Taxon ID (1 to 200+ Genomes)
    python3 universal_synteny.py \
        --auto_taxon 318829 \
        --max_samples 100 \
        --workspace ./fungi_cohort_run \
        --mode reference \
        --focal_gene MGG_10914 \
        --threads 64

### 3. Run from a Custom Sample Sheet (`samples.tsv`)
Provide a 4-column tab-separated file (`sample_id`, `source`, `gff_path`, `faa_path`) mixing NCBI accessions (`GCF_...`/`GCA_...`) and `local` `.gff3`/`.faa` files:
    python3 universal_synteny.py \
        --samples samples_example.tsv \
        --workspace ./viral_run \
        --mode chain \
        --focal_gene S \
        --threads 16
