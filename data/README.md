# Input data

These files came from the BINF/PBIO 6550 course (University of Georgia, Fall 2026) and are not
redistributed in this repository. Ask the course instructors (A. S. Edison, J. Leebens-Mack) for
access. Put each file at the path shown; the scripts read these paths through `scripts/paths.py`.

## RNA-seq (Lab 12, differential expression)

Five leaf and five root libraries, quantified with Kallisto against the BRAKER Hap1 privet CDS and
tested with Sleuth (likelihood ratio test). Copied from the GACRC teaching cluster (`Lab12_DGE/`).

    data/rnaseq/samples.csv                     sample, condition (leaf/root), path to the Kallisto folder
    data/rnaseq/quant/<Leaf|Root>_rep<1-5>/abundance.tsv   Kallisto output, one folder per sample
    data/rnaseq/LeafRoot_Table.csv              Sleuth results table (target_id, qval, ...)
    data/rnaseq/Sleuth_Privet.r                 course Sleuth script (for reference; not run here)

Only `abundance.tsv` is read. Transcript IDs look like `g1.t1` and match the BRAKER Hap1 gene models.

## Functional annotation (Lab 9)

    data/annotation/query.emapper.annotations   eggNOG-mapper output (19.5 MB)

Made with the eggNOG-mapper web server (http://eggnog-mapper.embl.de/, emapper 3.0) from the BRAKER
Hap1 proteins (`Privet_Hap1_peptides.filter.fasta`). Column 11 (EC) is the only column used.
`scripts/run_eggnog_gacrc.sh` makes an equivalent file on the GACRC cluster.

## NMR fraction libraries and GISSMO (Modules 11 and 13)

    data/nmr/Privet_mFL_data.mat                root and shoot fraction libraries with their SVD basis sets (62.1 MB)
    data/nmr/Gissmo_1100.mat                    GISSMO reference 1H library as used in the course (658 entries, 30.0 MB)

## NMR profiling (Module 7)

    data/nmrbox_course/mod7_analytical/Privet_profiling/data_privet_profiling.mat   (16.1 MB)

Root and shoot extracts from 19 plants plus pooled and blank samples. Copied from the course folder on
NMRbox (`EVENTS/mod8_analytica/Privet_profiling`).

## Extra reference spectra

    data/nmr/reference_extra/<compound>_<source>_<exp|pred>_<solvent>_<MHz>.<txt|jdx>

Downloaded by hand from HMDB (https://hmdb.ca) and NP-MRD (https://np-mrd.org) as peak lists (TXT)
and JCAMP-DX files. The `*_lit_exp_CD3OD_400.txt` files are 1H shift tables typed in from He et al.
2018, Molecules 23:3353 (CD3OD, 400 MHz). `expr2nmr/extra_refs.py` documents the accepted formats,
and `scripts/match_extra.py` lists which compounds are expected and checks each file's molecular
formula. Files used in the paper:

    acteoside_lit_exp_CD3OD_400.txt          acteoside_npmrd_pred_CD3OD_200.{txt,jdx}
    chlorogenic_acid_hmdb_exp_H2O_500.{txt,jdx}   chlorogenic_acid_hmdb_pred_D2O_600.{txt,jdx}
    echinacoside_lit_exp_CD3OD_400.txt       galactinol_hmdb_pred_D2O_600.{txt,jdx}
    hydroxytyrosol_hmdb_pred_D2O_600.{txt,jdx}    ligustroside_npmrd_pred_CD3OD_400.{txt,jdx}
    mannitol_hmdb_exp_H2O_500.{txt,jdx}      oleuropein_npmrd_pred_CD3OD_400.{txt,jdx}
    quinic_acid_hmdb_exp_H2O_600_hsqc.txt    quinic_acid_hmdb_pred_H2O_600.{txt,jdx}
    raffinose_hmdb_pred_D2O_600.{txt,jdx}    salidroside_hmdb_pred_D2O_600.{txt,jdx}
    salidroside_lit_exp_CD3OD_400.txt        specnuezhenide_lit_exp_CD3OD_400.txt
    stachyose_hmdb_exp_H2O_600.{txt,jdx}

The NP-MRD acteoside, ligustroside and oleuropein files turned out to be other molecules, and the HMDB
salidroside prediction has every peak below 0.1 ppm. `match_extra.py` detects and skips these.

## ModelSEED

Not in `data/`. See the main README: clone https://github.com/ModelSEED/ModelSEEDDatabase at commit
fb980c79c119f7e29ccfdd7ce88e01a42d2650cc into `ModelSEEDDatabase/`, or set `MODELSEED_DIR`.
