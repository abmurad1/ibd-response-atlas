#!/usr/bin/env bash
# Rebuild the whole atlas from the companion study's outputs.
#   STUDY_DIR   the study repository (default ~/claude-projects/ibd-biologic-response); read only
#   ATLAS_CORES worker processes for the gene sweep (default 10; about 8 minutes on an M4 Pro)
# Steps: data layer -> gene summaries and aliases -> associations (study's frozen estimators)
#        -> check against the paper's tables -> Parquet, dictionary, manifest -> app data -> site check
set -euo pipefail
cd "$(dirname "$0")/.."
export STUDY_DIR="${STUDY_DIR:-$HOME/claude-projects/ibd-biologic-response}"
VER="$(tr -d '[:space:]' < config/VERSION)"
PY=".venv/bin/python -I"
mkdir -p work/logs
if [[ "${1:-}" == "--fresh" ]]; then rm -rf "work/$VER/full" "work/$VER/permutation"; fi
$PY code/00_check_inputs.py
$PY code/01_data_layer.py
Rscript code/02_gene_summaries.R
Rscript code/02b_gene_aliases.R
Rscript code/03_associations.R 2>&1 | tee work/logs/03_associations.log
Rscript code/04_check_against_paper.R
$PY code/10_resource_analyses.py
Rscript code/10b_permutation_null.R 2>&1 | tee work/logs/10b_permutation.log   # caches per seed in work/
$PY code/11_unifi_subset.py   # the UNIFI note shown on the site and in the README
$PY code/05_package_data.py   # after 10b, whose provenance file belongs to the data layer
$PY code/06_site_data.py
# downloads served by the app: a copy of the data layer inside the site (not committed; the Pages
# workflow makes the same copy from data/ at deploy time)
rm -rf "site/downloads/$VER" && mkdir -p site/downloads && cp -R "data/$VER" "site/downloads/$VER"
$PY code/07_verify_site.py
$PY code/00_check_inputs.py   # inputs unchanged during the build
echo "done: serve with  python3 -m http.server -d site 8765"
