#!/usr/bin/env bash
set -euo pipefail
export PATH="/mnt/d/Hospital-AMR-Genomic-Surveillance/work/linux-env/bin:/home/vusi/miniforge3/envs/wastewater-amr/bin:/home/vusi/miniforge3/envs/wastewater-sim/bin:/home/vusi/miniforge3/envs/wastewater-phylogeny/bin:/usr/bin:/bin"
cd /mnt/d/Candida-Auris-Surveillance-NF
python3 scripts/fetch_public.py
/mnt/d/Hospital-AMR-Genomic-Surveillance/work/nextflow -C nextflow.config run public_reads.nf -ansi-log false -resume
