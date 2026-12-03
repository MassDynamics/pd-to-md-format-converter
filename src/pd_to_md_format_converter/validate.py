"""MD Format checks, so errors are caught here rather than at upload (docs/spec.md section 9)."""

from __future__ import annotations

import pandas as pd

PROTEIN_REQUIRED = [
    "ProteinGroupId",
    "ProteinGroup",
    "GeneNames",
    "SampleName",
    "ProteinIntensity",
    "Imputed",
]
PEPTIDE_REQUIRED = [
    "ModifiedSequence",
    "StrippedSequence",
    "Unique",
    "ProteinGroup",
    "ProteinGroupId",
    "GeneNames",
    "SampleName",
    "PeptideIntensity",
    "Imputed",
]
VALUE_COLS = {"ProteinIntensity", "PeptideIntensity", "Imputed", "SampleName"}


def _fail(rule: str, rows: pd.DataFrame | None = None) -> None:
    extra = "" if rows is None or rows.empty else "\n" + rows.head(5).to_string()
    raise ValueError(f"MD Format check failed: {rule}{extra}")


def _check(
    df: pd.DataFrame, name: str, key: str, value: str, required: list[str], sample_names: list[str]
) -> None:
    missing = [c for c in required if c not in df]
    if missing:
        _fail(f"{name} table is missing required columns {missing}")
    bad = df[~df["SampleName"].isin(sample_names)]
    if len(bad):
        _fail(f"{name} SampleName values not in sample_names", bad)
    n_ent = df[key].nunique()
    if len(df) != n_ent * len(sample_names):
        _fail(
            f"{name} table is not a full matrix: {len(df)} rows for {n_ent} entities x "
            f"{len(sample_names)} samples"
        )
    dup = df[df.duplicated([key, "SampleName"], keep=False)]
    if len(dup):
        _fail(f"{name} table has duplicate entity/sample rows", dup)
    if not df["Imputed"].isin([0, 1]).all():
        _fail(f"{name} Imputed must be 0 or 1")
    if (df[value] < 0).any():
        _fail(f"{name} has negative intensities", df[df[value] < 0])
    measured = df[df["Imputed"] == 0]
    if not (measured[value] > 0).all():
        _fail(
            f"{name} rows with Imputed = 0 must have a positive value",
            measured[~(measured[value] > 0)],
        )
    if not pd.api.types.is_integer_dtype(df["ProteinGroupId"]):
        _fail(f"{name} ProteinGroupId must be integer")
    meta = [c for c in df.columns if c not in VALUE_COLS and c != key]
    varying = [c for c in meta if (df.groupby(key)[c].nunique(dropna=False) > 1).any()]
    if varying:
        _fail(f"{name} metadata columns vary within one entity: {varying}")


def validate(tables: dict[str, pd.DataFrame | None], sample_names: list[str]) -> None:
    """Raise ValueError naming the broken MD Format rule and a few example rows."""
    if set(tables) != {"protein", "peptide"}:
        _fail("tables must have exactly the keys 'protein' and 'peptide'")
    prot = tables["protein"]
    if prot is None:
        _fail("protein table is required")
    _check(prot, "Protein", "ProteinGroupId", "ProteinIntensity", PROTEIN_REQUIRED, sample_names)
    if {"ModifiedSequence", "StrippedSequence"} & set(prot.columns):
        _fail("protein table must not contain ModifiedSequence or StrippedSequence")
    pep = tables["peptide"]
    if pep is None:
        return
    _check(pep, "Peptide", "ModifiedSequence", "PeptideIntensity", PEPTIDE_REQUIRED, sample_names)
    if not pep["Unique"].isin(["TRUE", "FALSE"]).all():
        _fail("Peptide Unique must be TRUE or FALSE")
    orphan = pep[~pep["ProteinGroupId"].isin(prot["ProteinGroupId"])]
    if len(orphan):
        _fail("peptide ProteinGroupId not in the protein table", orphan)
    if set(pep["SampleName"]) != set(prot["SampleName"]):
        _fail("peptide and protein SampleName values differ")
