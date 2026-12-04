# expr2nmr

Predicts a 1H NMR spectrum for each tissue from gene expression, then scores the prediction against observed NMR.

## What it does
1. Maps each gene to EC numbers using eggNOG-mapper output.
2. Maps EC numbers to reactions and compounds using ModelSEED Biochemistry (github.com/ModelSEED/ModelSEEDDatabase). Currency metabolites are removed.
3. Matches compounds to a reference 1H library (GISSMO .mat) by normalized name.
4. Gives each compound a weight per tissue, from the expression of its linked enzymes:
   - `presence`: 1 if any linked enzyme is expressed, 0 otherwise.
   - `expression`: mean log2(TPM+1) of the linked enzymes.
5. Builds the predicted spectrum as the weighted sum of unit-area reference spectra.

## Run
From the main folder:

    python3 expr2nmr/expr2nmr.py --expression results/leaf_root_log2fc.csv --tissue shoot=mean_tpm_leaf --tissue root=mean_tpm_root \
      --emapper data/annotation/query.emapper.annotations --modelseed <ModelSEEDDatabase>/Biochemistry \
      --library data/nmr/Gissmo_1100.mat --weights expression --out results/expr2nmr

Requires numpy, scipy, pandas and mat-io (see requirements.txt).

`evaluate.py` runs the privet validation (tests T1 to T3 against the Module 7 profiling data):

    python3 expr2nmr/evaluate.py --weights expression --modelseed <ModelSEEDDatabase>/Biochemistry

Then `python3 scripts/make_figure.py` redraws Figure 1. `bash run_all.sh` in the main folder runs all of this.

## Privet result (Nov 27, 2026)
See `results/pipeline_evaluation_expression.txt`.
- T1: predicted spectra are no closer to the observed spectra than random compound sets are (p ≈ 0.27).
- T2: 18% of samples are assigned to the correct tissue (lower-tail p = 0.04).
- T3: the difference spectra are uncorrelated (r = −0.02).

To extend it, add reference spectra for the compounds that are missing (Oleaceae specialized metabolites) and swap in a weighting model that accounts for transport and turnover.
