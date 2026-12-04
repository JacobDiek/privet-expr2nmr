#!/bin/bash
#SBATCH --job-name=privet_emapper
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32gb
#SBATCH --time=12:00:00
#SBATCH --output=emapper.%j.out
#SBATCH --error=emapper.%j.err

# Only use this if no eggNOG output turns up from Labs 8-9 or instructor_data.
# Annotates the privet HAP1 CDS (the same file Kallisto used) with eggNOG-mapper, giving EC numbers,
# KEGG KO/pathways and best Arabidopsis-style descriptions for each transcript.
# Run from ~/Lab12_DGE:   sbatch run_eggnog_gacrc.sh
# Before submitting, check the module name:   module spider eggnog
# If the module does not set the database path, add --data_dir <path to eggNOG DB> (ask the TA or check the module help).

cd "$SLURM_SUBMIT_DIR"
module load eggNOG-mapper   # replace with the exact name/version shown by `module spider eggnog`

emapper.py -i Privet_CDS.fa --itype CDS -m diamond \
  --tax_scope Viridiplantae --cpu 8 \
  -o privet_hap1 --output_dir emapper_out --override
# Result needed: emapper_out/privet_hap1.emapper.annotations  -> copy to data/annotation/
