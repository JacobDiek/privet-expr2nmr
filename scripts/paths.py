"""Shared file locations. Every script imports this, so the project runs from any working directory.

ModelSEED Biochemistry is looked up in this order:
  1. the MODELSEED_DIR environment variable (path to the Biochemistry folder)
  2. ModelSEEDDatabase/Biochemistry inside the project folder (see README for the clone command)
"""
import os

PROJECT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def P(*parts):
    """Path inside the project folder."""
    return os.path.join(PROJECT, *parts)


MODELSEED = os.environ.get('MODELSEED_DIR') or P('ModelSEEDDatabase', 'Biochemistry')
B = os.path.join(MODELSEED, '')                      # with trailing slash, for B + 'reaction_*.tsv'

EMAPPER = P('data', 'annotation', 'query.emapper.annotations')
MFL = P('data', 'nmr', 'Privet_mFL_data.mat')
GISSMO = P('data', 'nmr', 'Gissmo_1100.mat')
PROFILING = P('data', 'nmrbox_course', 'mod7_analytical', 'Privet_profiling', 'data_privet_profiling.mat')
RNASEQ = P('data', 'rnaseq')

RESULTS = P('results')
INTERMEDIATE = P('results', 'intermediate')         # score matrices and model fits passed between scripts
FC = P('results', 'leaf_root_log2fc.csv')
GISSMO_MAP = P('results', 'gissmo_to_modelseed.csv')


def scores_file(tissue):
    return os.path.join(INTERMEDIATE, f'{tissue}_gissmo_scores.npy')


os.makedirs(INTERMEDIATE, exist_ok=True)
