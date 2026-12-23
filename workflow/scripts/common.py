"""Helpers shared by the scripts (in a script: sys.path.insert(0, snakemake.scriptdir); from common import ...)."""

import pandas as pd

ROLES = ["probando", "padre", "madre"]


def read_ped(path):
    """Map each role to its sample ID in a trio PED file: {"probando": ..., "padre": ..., "madre": ...}."""
    raise NotImplementedError


def to_float(values):
    """VEP text values (pd.Series) to floats: "" or "." -> NaN; several values ("0.1&0.3") -> the largest."""
    raise NotImplementedError


def is_clinvar_plp(clnsig):
    """True if a ClinVar_CLNSIG value is pathogenic or likely pathogenic, without conflicting interpretations."""
    raise NotImplementedError
