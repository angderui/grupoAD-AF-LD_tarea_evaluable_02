"""Helpers shared by the scripts (in a script: sys.path.insert(0, snakemake.scriptdir); from common import ...)."""

import pandas as pd

ROLES = ["probando", "padre", "madre"]


def read_ped(path):
    """Map each role to its sample ID in a trio PED file: {"probando": ..., "padre": ..., "madre": ...}."""
    ped = pd.read_csv(path, sep = r"\s+", header = None, dtype = str) # .ped file separated by spaces or tabs
    probando = ped[(ped[2] != "0") & (ped[3] != "0")] # only the proband has both parents
    ped_ids = probando.iloc[0, 1:4]
    return dict(zip(ROLES, ped_ids)) 


def to_float(values):
    """VEP text values (pd.Series) to floats: "" or "." -> NaN; several values ("0.1&0.3") -> the largest."""
    raise NotImplementedError


def is_clinvar_plp(clnsig):
    """True if a ClinVar_CLNSIG value is pathogenic or likely pathogenic, without conflicting interpretations."""
    raise NotImplementedError
