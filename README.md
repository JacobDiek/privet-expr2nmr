# expr2nmr: privet leaf vs root gene expression and NMR metabolites

Code for the BINF/PBIO 6550 term project by Jacob Diek (University of Georgia, Fall 2026):
can tissue-level gene expression in Chinese privet (*Ligustrum sinense*) predict which metabolites
show up in leaf and root 1H NMR, and help name the unannotated basis sets of the NMR fraction
libraries?

The pipeline links each privet gene to EC numbers (eggNOG-mapper), each EC number to reactions and
compounds (ModelSEED Biochemistry), and each compound to a reference 1H spectrum (GISSMO). It then
tests the gene-based predictions against two NMR data sets: the root and shoot fraction-library
basis sets, and the 19-plant root/shoot profiling spectra.

## Setup

Python 3.10 or newer. Python 3.13 was used for the results in this repository.

    git clone <this repository>
    cd <repository folder>
    python3 -m pip install -r requirements.txt

ModelSEED Biochemistry is public but too large to include (about 2.7 GB). Clone it into the project
folder and check out the commit used for the paper:

    git clone https://github.com/ModelSEED/ModelSEEDDatabase
    git -C ModelSEEDDatabase checkout fb980c79c119f7e29ccfdd7ce88e01a42d2650cc

To keep the clone somewhere else, set `MODELSEED_DIR` to its `Biochemistry` folder:

    export MODELSEED_DIR=/path/to/ModelSEEDDatabase/Biochemistry

## Data

The input data came from the course and are not included here. `data/README.md` lists every file,
where it came from and where to put it. In short:

| Folder | Contents | Source |
|---|---|---|
| `data/rnaseq/` | Kallisto `abundance.tsv` for 5 leaf and 5 root samples, `samples.csv`, Sleuth table `LeafRoot_Table.csv` | Lab 12 (differential expression), GACRC teaching cluster |
| `data/annotation/` | `query.emapper.annotations` for the BRAKER Hap1 privet proteins | Lab 9, eggNOG-mapper web server (emapper 3.0) |
| `data/nmr/` | `Privet_mFL_data.mat` (fraction-library basis sets), `Gissmo_1100.mat` (GISSMO reference library) | Module 11/13 course files |
| `data/nmr/reference_extra/` | extra reference spectra (HMDB, NP-MRD, literature shift tables) | downloaded by hand, see `data/README.md` |
| `data/nmrbox_course/mod7_analytical/Privet_profiling/` | `data_privet_profiling.mat` (root/shoot profiling spectra) | Module 7, NMRbox course folder |

## Running

Everything runs with one command (about 1.5 minutes on a laptop-class machine):

    bash run_all.sh

Scripts find their files relative to the repository, so they can also be run one at a time from any
folder, in this order:

| Step | Script | Writes |
|---|---|---|
| 1 | `scripts/leaf_root_fold_change.py` | `results/leaf_root_log2fc.csv` (mean TPM per tissue, log2 fold change, Sleuth q) |
| 2 | `scripts/check_nmr_reproduction.py` | `results/intermediate/*_gissmo_scores.npy`, `results/gissmo_top3_matches.csv`; prints the shared root/shoot pairs and best GISSMO match per basis set (matches the course MATLAB results) |
| 3 | `scripts/map_gissmo.py` | `results/gissmo_to_modelseed.csv` |
| 4 | `scripts/compound_support.py` | `results/enzyme_genes.csv`, `results/compound_gene_support.csv` |
| 5 | `scripts/prediction_test.py` | `results/prediction_test_output.txt` (planned permutation test), `results/candidate_identities.csv` |
| 6 | `scripts/profiling.py` | `results/intermediate/profiling_fit.npz` (NNLS fit of the 66 basis sets to each profiling spectrum) |
| 7 | `scripts/profiling_stats.py` | `results/profiling_basis_set_tissue_test.csv` |
| 8 | `scripts/explore_direction.py` | `results/direction_test_output.txt` (exploratory) |
| 9 | `scripts/explore_presence.py` | `results/presence_filter_output.txt` (exploratory) |
| 10 | `scripts/explore_pathways.py` | `results/pathway_level_output.txt`, `results/pathway_level_exploratory.csv` (exploratory) |
| 11 | `scripts/explore_substrate_product.py` | `results/substrate_product_output.txt` (exploratory) |
| 12 | `scripts/metabolite_ratios.py` | `results/metabolite_ratios_exploratory.csv` (exploratory) |
| 13 | `expr2nmr/expr2nmr.py` | `results/expr2nmr_predicted_compounds.csv` (predicted compounds and weights per tissue) |
| 14 | `expr2nmr/evaluate.py` | `results/pipeline_evaluation_{expression,presence}.txt`, `results/eval_{expression,presence}.npz` (tests T1 to T3) |
| 15 | `scripts/match_extra.py` | `results/extra_reference_matches.csv`, `results/extra_reference_output.txt` |
| 16 | `scripts/make_figure.py` | `figures/figure1.png`, `figures/figure1.pdf` |

`run_all.sh` saves the printed output of the testing scripts to the `results/*_output.txt` files listed
above. The `.txt` files in `results/` are those printouts from the paper run.

Every permutation test uses a fixed seed (`numpy.random.default_rng(6550)`), so a rerun gives the same
p values.

`scripts/run_eggnog_gacrc.sh` is a SLURM script for running eggNOG-mapper on the GACRC cluster. It was
not used for the paper (the web server output was used instead) and is kept as an alternative.

## Layout

    expr2nmr/      the pipeline (expression -> predicted 1H spectrum) and its evaluation
    scripts/       analysis steps; paths.py holds every file location
    results/       outputs from the paper run (intermediate/ is regenerated and not tracked)
    figures/       Figure 1
    data/          inputs, not tracked (see data/README.md)

## Reproducibility check (December 4, 2026)

A clean run of `run_all.sh` with the package versions in `requirements.txt` reproduces every number
in `results/` and Figure 1. Two notes:

- `leaf_root_log2fc.csv` was first made with Python 3.10. Python 3.12 changed how `sum()` adds floats,
  so 88 of 38,762 transcripts differed in the fourth decimal of their mean TPM. The script now uses
  `math.fsum`, which gives the same result on every Python version. Fold-change calls and every
  downstream result are unchanged.
- Row order in `compound_gene_support.csv`, and which of two identical MetaCyc pathways names a row in
  `pathway_level_exploratory.csv`, used to depend on Python's string hashing. Both are now sorted.
  The values did not change.

## References

- eggNOG-mapper v2: Cantalapiedra CP et al. Mol Biol Evol. 2021;38(12):5825-5829.
- ModelSEED Biochemistry: Seaver SMD et al. Nucleic Acids Res. 2021;49:D575-D588. Data from https://github.com/ModelSEED/ModelSEEDDatabase (commit fb980c7).
- GISSMO: Dashti H et al. Anal Chem. 2017;89(22):12201-12208.
- BRAKER3 (privet gene models): Gabriel L et al. Genome Res. 2024;34:769-777.
- Kallisto and Sleuth: Bray NL et al. Nat Biotechnol. 2016;34:525-527; Pimentel H et al. Nat Methods. 2017;14:687-690.
