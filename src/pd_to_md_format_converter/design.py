"""Experiment design CSV to upload alongside the MD Format tables."""

from __future__ import annotations

import csv
from pathlib import Path

HEADER = ["filename", "sample_name", "condition"]


def write_experiment_design(
    path: str | Path, sample_names: list[str], conditions: dict[str, str] | None = None
) -> None:
    """Write filename, sample_name, condition with one row per sample.

    Mass Dynamics matches the SampleName column of the MD Format tables to the design's
    sample_name, so filename and sample_name both carry the converted sample name. A sample
    with no condition gets an empty condition cell, to fill in before uploading.
    """
    conditions = conditions or {}
    with Path(path).open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(HEADER)
        for s in sample_names:
            w.writerow([s, s, conditions.get(s, "")])
