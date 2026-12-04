#!/usr/bin/env bash
# Rerun the whole analysis in order. Run from anywhere:  bash run_all.sh
# Needs Python 3.10+ with the packages in requirements.txt, the data in data/ (see README),
# and ModelSEED Biochemistry in ModelSEEDDatabase/ or at $MODELSEED_DIR.
set -euo pipefail
cd "$(dirname "$0")"
export MODELSEED_DIR="${MODELSEED_DIR:-$PWD/ModelSEEDDatabase/Biochemistry}"
PY="${PYTHON:-python3}"
mkdir -p results/intermediate figures

# 1. RNA-seq: leaf vs root fold change per transcript
$PY scripts/leaf_root_fold_change.py

# 2. NMR: reproduce the course basis-set matching; save GISSMO score matrices
$PY scripts/check_nmr_reproduction.py > results/intermediate/nmr_reproduction_output.txt

# 3. Gene -> EC -> ModelSEED -> compound network, and the planned test
$PY scripts/map_gissmo.py
$PY scripts/compound_support.py
$PY scripts/prediction_test.py | tee results/prediction_test_output.txt

# 4. Profiling data (Module 7): fit basis sets, paired root vs shoot test
$PY scripts/profiling.py
$PY scripts/profiling_stats.py

# 5. Exploratory tests (labelled exploratory in the paper)
$PY scripts/explore_direction.py | tee results/direction_test_output.txt
$PY scripts/explore_presence.py | tee results/presence_filter_output.txt
{ $PY scripts/explore_pathways.py --hubs cpd00020,cpd00023,cpd00024,cpd00036 --csv results/pathway_level_exploratory.csv
  $PY scripts/explore_pathways.py; } | tee results/pathway_level_output.txt
$PY scripts/explore_substrate_product.py | tee results/substrate_product_output.txt
$PY scripts/metabolite_ratios.py

# 6. expr2nmr pipeline and its evaluation against the profiling spectra
$PY expr2nmr/expr2nmr.py --expression results/leaf_root_log2fc.csv \
    --tissue shoot=mean_tpm_leaf --tissue root=mean_tpm_root \
    --emapper data/annotation/query.emapper.annotations --modelseed "$MODELSEED_DIR" \
    --library data/nmr/Gissmo_1100.mat --weights expression --out results/intermediate/expr2nmr
cp results/intermediate/expr2nmr/predicted_compounds.csv results/expr2nmr_predicted_compounds.csv
$PY expr2nmr/evaluate.py --weights expression --modelseed "$MODELSEED_DIR" | tee results/pipeline_evaluation_expression.txt
$PY expr2nmr/evaluate.py --weights presence --modelseed "$MODELSEED_DIR" 2>/dev/null | tee results/pipeline_evaluation_presence.txt

# 7. Extra HMDB / NP-MRD / literature reference spectra
$PY scripts/match_extra.py > /dev/null

# 8. Figure 1
$PY scripts/make_figure.py
echo "Done. Outputs are in results/ and figures/."
