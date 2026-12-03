"""detect(input_dir): recognise a PD export and describe it, without converting.

Decide whether a folder holds a PD text export, and propose
sample names (one row per sample, with the key to use in convert's file_map). Reads
headers and the small mapping files only. Never raises for an ordinary folder.
Rules: docs/spec.md section 2b.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from .inputs import (
    NORMALIZED_ABUNDANCE,
    RAW_ABUNDANCE,
    _header,
    detect_files,
    file_map_key,
    header_name_proposals,
    is_ratio_only,
    multiplex_message,
    per_sample_columns,
    sample_map,
    tmt_plexes,
)


def detect(input_dir: str | Path) -> dict[str, Any]:
    result: dict[str, Any] = {
        "is_pd_export": False,
        "reason": None,
        "labelling": None,
        "quantity_types": [],
        "samples": [],
        "has_peptides": False,
        "produces_peptide_table": False,
        "peptide_level": None,
        "files": {},
        "problems": [],
        "notes": [],
        "proposed_name_source": None,
    }
    try:
        files = detect_files(input_dir)
    except ValueError as e:
        result["reason"] = str(e)
        return result

    result["is_pd_export"] = True
    result["files"] = {
        "proteins": files.proteins.name,
        "peptides": files.peptides.name if files.peptides else None,
        "study_information": files.study_information.name if files.study_information else None,
        "design": files.design.name if files.design else None,
    }
    columns = _header(files.proteins)
    raw = per_sample_columns(columns, RAW_ABUNDANCE)
    norm = per_sample_columns(columns, NORMALIZED_ABUNDANCE)
    result["quantity_types"] = [q for q, cols in (("raw", raw), ("normalized", norm)) if cols]
    if is_ratio_only(columns):
        result["problems"].append(
            "Only Abundance Ratio columns were exported. Re-export with the Abundance columns."
        )
    elif not raw and not norm:
        result["problems"].append("No Abundance columns found in the Proteins export.")

    qcols, pattern = (raw, RAW_ABUNDANCE) if raw else (norm, NORMALIZED_ABUNDANCE)
    keys = list(qcols)
    is_tmt = any(ch is not None for _, ch in keys)
    result["labelling"] = "tmt" if is_tmt else "lfq"
    plexes = tmt_plexes(keys)
    if len(plexes) > 1:
        result["problems"].append(multiplex_message(plexes))
    result["has_peptides"] = files.peptides is not None
    result["produces_peptide_table"] = files.peptides is not None and not is_tmt
    result["peptide_level"] = files.peptide_level
    if result["produces_peptide_table"] and files.peptide_level == "sequence":
        result["notes"].append(
            "Peptide Sequence Groups export: peptides are sequence-level (modified forms merged), "
            "so no PTM sites reach MD. Export Peptide Groups for modification-level peptides."
        )

    proposed: dict = {}
    try:
        proposed = sample_map(files, is_tmt)
        result["proposed_name_source"] = (
            "study_information" if files.study_information is not None and not is_tmt else "design"
        )
    except ValueError:
        if keys:
            proposed = header_name_proposals(qcols, pattern)
            result["proposed_name_source"] = "headers"
            result["notes"].append(
                "No Study Information export or design CSV: sample names were proposed from the "
                "column headers. Confirm them, then pass them to convert() with file_map."
            )
    result["samples"] = [
        {
            "file_id": fid,
            "channel": ch,
            "file_map_key": file_map_key(fid, ch),
            "proposed_name": proposed.get((fid, ch)),
        }
        for fid, ch in keys
    ]
    return result
