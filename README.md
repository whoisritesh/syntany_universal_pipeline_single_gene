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

---

## Validated Cross-Kingdom Benchmark Results

This pipeline has been benchmarked end-to-end across **four distinct biological domains** ranging from **~30 kb viral genomes** to **~200 Mb plant chromosomes** and **60+ strain fungal cohorts**:

| Kingdom & Cohort | Genome Scale | Focal Gene Tracked | Quantitative Synteny Results |
| :--- | :--- | :--- | :--- |
| **Viruses** (`SARS-CoV-2` vs. `SARS-CoV-1` vs. `MERS-CoV`) | 3 genomes (~30 kb, 10–13 genes) | `S` (Spike glycoprotein) | **81.82%** conserved (`SARS-CoV-2` ↔ `SARS-CoV-1`, 9/11 anchors); **30.77%** (`SARS-CoV-1` ↔ `MERS-CoV`) |
| **Bacteria** (*E. coli* K-12 vs. *S. flexneri* vs. *S. enterica*) | 3 genomes (~4.6–4.9 Mb, ~4,300 genes) | `ompF` (Outer membrane porin) | **3,117** anchors across 26 blocks (`E. coli` ↔ `Shigella`, 72.7%); **2,771** anchors (`Shigella` ↔ `Salmonella`, 63.04%) |
| **Fungi — Multi-Strain Cohort** (*Magnaporthe oryzae*) | 62 unique assemblies (~41 Mb, 7 chromosomes + drafts) | `MGG_10914` (`BAS4` effector) | **79.2%–99.05%** gene conservation across 30 chromosome-level strains; automatic rescue of 32 draft isolates |
| **Plants** (*Arabidopsis thaliana* vs. *Arabidopsis lyrata*) | 2 genomes (~120–200 Mb, 27k–29k genes) | `AT1G01010` (`NAC001`) | **22,898** anchors across 60 blocks (`1:1` depth); **106** syntenic NAC family pairs mapped in Circos |

---

## Visual Proof & Showcase Gallery

### 1. Pan-Cohort Syntenic Conservation Across 62 *Magnaporthe oryzae* Strains
Ranks all isolates against reference `Sp_70_15`, cleanly separating chromosome-level assemblies (blue, $\ge 70\%$ collinearity) from short-read draft assemblies (amber):

![62-Strain Fungal Cohort Ranking](examples/fungi_62strains_ranking.png)

### 2. Multi-Track Fungal Macro-Synteny & Effector Micro-Synteny (`MGG_10914` / `BAS4`)
Paginated chromosome collinearity across complete *M. oryzae* genomes alongside local gene-arrow conservation around `MGG_10914`:

![Fungal Macro Karyotype](examples/fungi_karyotype_page1.png)
![Fungal BAS4 Micro-Synteny](examples/fungi_BAS4_microsynteny_page1.png)

### 3. Plant Dual-Species Circular Gene-Family Synteny (`NAC` Family) & Local Inversion (`AT1G01010`)
Collision-free $360^\circ$ Circos view mapping 106 syntenic NAC transcription factor ortholog pairs (crimson chords) over 60 genome-wide collinear blocks (grey ribbons), paired with local micro-synteny around `AT1G01010`:

![Plant NAC Circos Plot](examples/plant_NAC_circos.png)
![Plant AT1G01010 Micro-Synteny](examples/plant_AT1G01010_microsynteny.png)

### 4. Bacterial Porin (`ompF`) & Viral Spike (`S`) Micro-Synteny
Prokaryotic and viral local gene neighborhood conservation generated with the exact same command-line interface:

![Bacterial ompF Micro-Synteny](examples/bacteria_ompF_microsynteny.png)
![Viral Spike Micro-Synteny](examples/virus_spike_microsynteny.png)

---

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
