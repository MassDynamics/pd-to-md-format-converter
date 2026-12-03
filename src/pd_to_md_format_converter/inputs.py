"""Find and read PD export files, parse per-sample headers, and map samples to names."""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

logger = logging.getLogger(__name__)

# A sample is a PD file ID plus, for TMT, a reporter channel.
SampleKey = tuple[str, str | None]

_CHANNEL = r"(1[23]\d[NC]?)"
_REST = r"(?:[:\s,]+(?:" + _CHANNEL + r"[,\s]+)?)"

RAW_ABUNDANCE = re.compile(r"^Abundance:?\s*(F\d+)" + _REST)
NORMALIZED_ABUNDANCE = re.compile(r"^Abundances?\s*\(?Normali[sz]ed\)?:?\s*(F\d+)" + _REST)
FOUND_IN_SAMPLE = re.compile(
    r"^Found in Sample:?\s*(?:\[S\d+\]\s*|in S\d+\s+)?(F\d+)(?:[:\s,]+(?:" + _CHANNEL + r"\b)?)?"
)
LOCAL_Q = re.compile(r"^Local q-Value:?\s*(F\d+)\s*$")


def normalise_channel(ch: str | None) -> str | None:
    if ch is None or str(ch).strip() in ("", "nan"):
        return None
    ch = str(ch).strip().upper()
    return "135N" if ch == "135" else ch


def per_sample_columns(columns: list[str], pattern: re.Pattern[str]) -> dict[SampleKey, str]:
    """Map SampleKey -> column name for columns matching ``pattern``."""
    out: dict[SampleKey, str] = {}
    for c in columns:
        m = pattern.match(c)
        if not m:
            continue
        groups = [g for g in m.groups()]
        file_id = groups[0]
        channel = normalise_channel(next((g for g in groups[1:] if g), None))
        key = (file_id, channel)
        if key in out:
            raise ValueError(f"Two columns refer to the same sample {key}: {out[key]!r}, {c!r}")
        out[key] = c
    return out


def is_ratio_only(columns: list[str]) -> bool:
    has_ratio = any(c.startswith("Abundance Ratio") for c in columns)
    return has_ratio and not per_sample_columns(columns, RAW_ABUNDANCE)


def tmt_plexes(keys) -> list[str]:
    """PD file IDs that carry TMT channels, in header order. More than one = multi-plex."""
    return list(dict.fromkeys(fid for fid, ch in keys if ch is not None))


def multiplex_message(plexes: list[str]) -> str:
    return (
        f"Multi-plex TMT is not supported: the channels come from {len(plexes)} PD "
        f"files/plexes ({', '.join(plexes)}). Reporter abundances from different plexes are "
        "not comparable without a bridge or reference-channel normalisation, which this "
        "converter does not do. Export and upload one plex at a time."
    )


# ---------------------------------------------------------------------------- reading


def read_pd_table(path: Path) -> pd.DataFrame:
    """Read a PD text export as strings, keeping empty cells as ''."""
    for enc in ("utf-8-sig", "latin-1"):
        try:
            return pd.read_csv(
                path,
                sep=None if path.suffix == ".csv" else "\t",
                engine="python",
                dtype=str,
                keep_default_na=False,
                encoding=enc,
            )
        except UnicodeDecodeError:
            continue
    raise ValueError(f"Could not read {path.name}: unknown text encoding")


def _header(path: Path) -> list[str]:
    try:
        with open(path, encoding="utf-8-sig", errors="replace") as fh:
            line = fh.readline()
    except OSError:
        return []
    sep = "\t" if "\t" in line else ","
    return [c.strip().strip('"') for c in line.rstrip("\r\n").split(sep)]


@dataclass
class InputFiles:
    proteins: Path
    peptides: Path | None
    study_information: Path | None
    design: Path | None
    peptide_level: str | None = None  # "modified" (Peptide Groups) or "sequence"


def detect_files(input_dir: str | Path) -> InputFiles:
    d = Path(input_dir)
    if not d.is_dir():
        raise ValueError(f"Input folder not found: {d}")
    found: dict[str, list[Path]] = {
        "proteins": [],
        "peptides": [],
        "peptide sequence groups": [],
        "study": [],
        "design": [],
    }
    for p in sorted(d.iterdir()):
        if not p.is_file() or p.suffix.lower() not in (".txt", ".tsv", ".csv"):
            continue
        h = set(_header(p))
        if "Annotated Sequence" in h and "Master Protein Accessions" in h:
            kind = "peptides" if "Modifications" in h else "peptide sequence groups"
            found[kind].append(p)
        elif "Accession" in h and any(
            RAW_ABUNDANCE.match(c) or NORMALIZED_ABUNDANCE.match(c) or c.startswith("Abundance")
            for c in h
        ):
            found["proteins"].append(p)
        elif "Study File ID" in h and "Sample" in h:
            found["study"].append(p)
        elif {"pd_file_id", "sample_name"} <= h:
            found["design"].append(p)
    for kind, files in found.items():
        if len(files) > 1:
            names = ", ".join(f.name for f in files)
            raise ValueError(f"Found more than one {kind} file in {d}: {names}. Keep only one.")
    if not found["proteins"]:
        raise ValueError(
            f"No PD Proteins export found in {d}. Export the Proteins table as text with the "
            "Accession and Abundance columns."
        )
    one = lambda k: found[k][0] if found[k] else None  # noqa: E731
    peptides, level = one("peptides"), "modified"
    if peptides is not None and found["peptide sequence groups"]:
        logger.info(
            "Using Peptide Groups export %s; ignoring Peptide Sequence Groups export %s",
            peptides.name,
            found["peptide sequence groups"][0].name,
        )
    if peptides is None:
        peptides, level = one("peptide sequence groups"), "sequence"
        if peptides is not None:
            logger.info(
                "Peptide Sequence Groups export (no Modifications column): peptides are "
                "sequence-level, so no PTM sites reach MD"
            )
    return InputFiles(
        found["proteins"][0],
        peptides,
        one("study"),
        one("design"),
        level if peptides is not None else None,
    )


def header_labels(column: str, pattern: re.Pattern[str]) -> list[str]:
    """Labels after the sample-type word: 'Abundance: F28: Sample, r1, X' -> ['r1', 'X']."""
    m = pattern.match(column)
    if not m:
        return []
    rest = column[m.end() :].strip()
    parts = [p.strip() for p in rest.split(",")]
    if not parts:
        return []
    head = parts[0].split(None, 1)  # sample-type word, plus any space-separated labels
    labels = ([head[1]] if len(head) > 1 else []) + parts[1:]
    return [lab for lab in labels if lab and lab.lower() != "n/a"]


def header_name_proposals(columns: dict[SampleKey, str], pattern) -> dict[SampleKey, str]:
    """Proposed sample names from header labels (docs/spec.md section 2b)."""
    base = {
        k: re.sub(r"[^A-Za-z0-9._-]+", "_", "_".join(header_labels(c, pattern))).strip("_")
        for k, c in columns.items()
    }
    vals = list(base.values())
    if any(v == "" for v in vals) or len(set(vals)) != len(vals):
        return {
            k: "_".join(x for x in (v, file_map_key(*k).replace(":", "_")) if x)
            for k, v in base.items()
        }
    return base


# ---------------------------------------------------------------------------- samples


def file_map_key(file_id: str, channel: str | None) -> str:
    """The key format convert(..., file_map=...) expects: 'F1' or 'F1:126'."""
    return file_id if channel is None else f"{file_id}:{channel}"


def parse_file_map(file_map: dict[str, str], is_tmt: bool) -> dict[SampleKey, str]:
    """Caller-supplied mapping ('F1' or 'F1:126' -> sample name) as SampleKey -> name."""
    out: dict[SampleKey, str] = {}
    for raw_key, name in file_map.items():
        parts = [p for p in re.split(r"[:,\s]+", str(raw_key).strip()) if p]
        if not parts or not re.fullmatch(r"F\d+", parts[0]) or len(parts) > 2:
            raise ValueError(f"file_map key {raw_key!r} is not a PD file ID like 'F1' or 'F1:126'.")
        channel = normalise_channel(parts[1]) if len(parts) == 2 else None
        if is_tmt and channel is None:
            raise ValueError(f"file_map key {raw_key!r} needs a TMT channel, e.g. 'F1:126'.")
        if not is_tmt and channel is not None:
            raise ValueError(f"file_map key {raw_key!r} has a channel but the data is label-free.")
        key = (parts[0], channel)
        if key in out:
            raise ValueError(f"file_map has two keys for the same sample: {raw_key!r}")
        out[key] = str(name).strip()
    return out


def sample_map(
    files: InputFiles, is_tmt: bool, file_map: dict[str, str] | None = None
) -> dict[SampleKey, str]:
    """SampleKey -> sample name: file_map, else Study Information, else a design CSV."""
    if file_map is not None:
        logger.info("Sample names taken from the file_map argument")
        return parse_file_map(file_map, is_tmt)
    if files.study_information is not None and not is_tmt:
        s = read_pd_table(files.study_information)
        name_col = "Sample Identifier" if "Sample Identifier" in s else None
        out: dict[SampleKey, str] = {}
        for _, r in s.iterrows():
            fid = r.get("Study File ID", "").strip()
            if not fid:
                continue
            name = r.get(name_col, "").strip() if name_col else ""
            if not name:
                name = Path(r.get("File Name", "").replace("\\", "/")).stem
            out[(fid, None)] = name
        logger.info("Sample names taken from %s", files.study_information.name)
        return out
    if files.design is not None:
        d = read_pd_table(files.design)
        if is_tmt and "tmt_channel" not in d:
            raise ValueError(f"{files.design.name} needs a tmt_channel column for TMT data.")
        out = {}
        for _, r in d.iterrows():
            ch = normalise_channel(r.get("tmt_channel")) if is_tmt else None
            out[(r["pd_file_id"].strip(), ch)] = r["sample_name"].strip()
        logger.info("Sample names taken from %s", files.design.name)
        return out
    raise ValueError(
        "Cannot tell which PD file is which sample. Add PD's Study Information export, or a "
        "design CSV with columns pd_file_id, sample_name"
        + (", tmt_channel" if is_tmt else "")
        + ", to the input folder."
    )


def resolve_samples(
    columns: dict[SampleKey, str], mapping: dict[SampleKey, str], sample_names: list[str]
) -> dict[str, str]:
    """Return sample name -> quantity column, checking both directions."""
    if len(set(sample_names)) != len(sample_names):
        raise ValueError("sample_names contains duplicates.")
    out: dict[str, str] = {}
    unmapped = [c for k, c in columns.items() if k not in mapping]
    for key, col in columns.items():
        name = mapping.get(key)
        if name is not None and name in sample_names:
            out[name] = col
    missing = [s for s in sample_names if s not in out]
    extra = [mapping[k] for k in columns if k in mapping and mapping[k] not in sample_names]
    problems = []
    if missing:
        problems.append(f"no quantity column for sample(s): {missing}")
    if unmapped:
        problems.append(f"quantity columns with no sample name: {unmapped}")
    if extra:
        problems.append(f"samples in the export but not in sample_names: {extra}")
    if problems:
        raise ValueError("Sample mapping failed: " + "; ".join(problems))
    return out
