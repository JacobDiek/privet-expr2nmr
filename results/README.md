# Results

Outputs from the paper run. `bash run_all.sh` regenerates all of them; the main README says which
script writes which file.

Network: privet gene -> EC number (eggNOG-mapper, BRAKER Hap1) -> ModelSEED reactions -> compounds
(ModelSEED Biochemistry, commit fb980c7). Currency metabolites (H2O, ATP, NAD(P)H, CoA, Pi, CO2,
NH3, ...) are left out.

- gissmo_to_modelseed.csv: GISSMO name -> ModelSEED compound (566 of 658 entries mapped by normalized name).
- gissmo_top3_matches.csv: top three GISSMO matches for every root and shoot basis set.
- enzyme_genes.csv: 12,816 expressed privet genes with a full EC number, and their tissue direction.
- compound_gene_support.csv: per compound, the number of leaf-up, root-up and not-DE enzyme genes, and
  one-sided binomial p values for tissue bias against the genome-wide DE ratio (53.4% root-up).
- prediction_test_output.txt: the planned permutation test (10,000 random size-matched compound sets)
  and gene support for the confident matches.
- candidate_identities.csv: the best gene-predicted compound for each unannotated basis set (best
  GISSMO score < 0.70).
- profiling_basis_set_tissue_test.csv: paired root vs shoot test for each basis set in the 19-plant
  profiling data.
- pipeline_evaluation_*.txt, eval_expression.npz, expr2nmr_predicted_compounds.csv: the expr2nmr
  pipeline and tests T1 to T3.
- extra_reference_*: matches to the extra HMDB / NP-MRD / literature spectra, and the planned test rerun
  with them.
- Files named *exploratory* and direction_test, presence_filter, pathway_level and substrate_product
  outputs: exploratory tests, reported as such in the paper.

Not tracked in git: leaf_root_log2fc.csv (contains per-sample TPMs from the course RNA-seq data) and
intermediate/ (score matrices and model fits passed between scripts).
