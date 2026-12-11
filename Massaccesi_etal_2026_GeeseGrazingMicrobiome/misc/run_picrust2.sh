#!/usr/bin/env bash
# Run PICRUSt2 (v2.6.2, conda env `picrust2`) on the exported prokaryote OTUs.
# From the project root, on a dev node:
#   ssh dev-amd20 'bash -lc "cd <proj> && bash slurm/run_picrust2.sh"'
set -euo pipefail
cd "$(dirname "$0")/.."
module purge; module load Miniforge3; conda activate picrust2
IN=output/picrust2/input; OUT=output/picrust2/out
rm -rf "$OUT"     # picrust2 refuses to write into an existing directory
picrust2_pipeline.py -s $IN/otus.fna -i $IN/otu_table.tsv -o "$OUT" \
  -p ${PICRUST_THREADS:-32} --verbose
