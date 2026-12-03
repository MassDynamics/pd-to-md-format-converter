"""Public entry point. Pure: reads files, returns DataFrames, writes nothing.

Signature:

    convert(input_dir, sample_names, quantity="raw", file_map=None)
        -> {"protein": DataFrame, "peptide": DataFrame | None}

file_map (optional): {"F1": "Sample_A", ...} or {"F1:126": "Sample_A", ...} for TMT. When
given it replaces any Study Information / design CSV in the folder (docs/spec.md section 4).

Raises ValueError with a message a scientist can act on for unrecoverable input.
Rules: docs/spec.md.
"""

from __future__ import annotations

import logging
import re
from collections import Counter
from pathlib import Path

import pandas as pd

from . import modifications as mods
from .inputs import (
    FOUND_IN_SAMPLE,
    LOCAL_Q,
    NORMALIZED_ABUNDANCE,
    RAW_ABUNDANCE,
    detect_files,
    is_ratio_only,
    multiplex_message,
    per_sample_columns,
    read_pd_table,
    resolve_samples,
    sample_map,
    tmt_plexes,
)
from .validate import validate

logger = logging.getLogger(__name__)

PSM_BY_ENGINE = "<PSM q-Value / PEP by search engine>"
_PSM_ENGINE = re.compile(r"^PSM (q-Value|PEP) \(by Search Engine\): (.+)$")

PROTEIN_METADATA = {
    "calc. pI": "CalcPI",
    "MW [kDa]": "MW_kDa",
    "Coverage [%]": "CoveragePct",
    "# Peptides": "NPeptides",
    "# Unique Peptides": "NUniquePeptides",
    "# PSMs": "NPSMs",
    "Protein FDR Confidence: Combined": "ProteinFDRConfidence",
    "Protein Group FDR Confidence: Combined": "ProteinGroupFDRConfidence",
    "Exp. q-value: Combined": "ProteinQValue",
    "Exp. Protein q-value: Combined": "ProteinQValue",
    "Exp. Protein Group q-value: Combined": "ProteinGroupQValue",
    "Contaminant": "Contaminant",
}
PEPTIDE_METADATA = {
    "Top Apex RT [min]": "TopApexRT_min",
    "q-Value": "QValue",
    "PEP": "PEP",
    "Qvality q-value": "QValue",  # PD 2.x
    "Qvality PEP": "PEP",  # PD 2.x
    "Confidence": "Confidence",
    PSM_BY_ENGINE: "",  # expanded per search engine present (any engine)
    "# Missed Cleavages": "NMissedCleavages",
    "# PSMs": "NPSMs",
    "Quan Info": "QuanInfo",
    "Modifications (all possible sites)": "PD_ModificationsAllSites",
    "q-Value (Best File-Local)": "QValueBestFileLocal",
}
FOUND_VALUES = {"High", "Medium", "Low", "Peak Found"}


def convert(
    input_dir: str | Path,
    sample_names: list[str],
    quantity: str = "raw",
    file_map: dict[str, str] | None = None,
) -> dict[str, pd.DataFrame | None]:
    """Convert the PD export(s) in ``input_dir`` into MD Format tables."""
    if quantity not in ("raw", "normalized"):
        raise ValueError("quantity must be 'raw' or 'normalized'")
    sample_names = list(sample_names)
    files = detect_files(input_dir)
    prot_raw = read_pd_table(files.proteins)

    pattern = RAW_ABUNDANCE if quantity == "raw" else NORMALIZED_ABUNDANCE
    if is_ratio_only(list(prot_raw.columns)):
        raise ValueError(
            "The Proteins export only has Abundance Ratio columns. Ratios are relative values; "
            "re-export from PD with the Abundance columns."
        )
    qcols = per_sample_columns(list(prot_raw.columns), pattern)
    if not qcols:
        which = "Abundance" if quantity == "raw" else "Abundances (Normalized)"
        raise ValueError(f"No '{which}' columns found in {files.proteins.name}.")
    is_tmt = any(ch is not None for _, ch in qcols)
    plexes = tmt_plexes(qcols)
    if len(plexes) > 1:
        raise ValueError(multiplex_message(plexes))
    mapping = sample_map(files, is_tmt, file_map)
    prot_samples = resolve_samples(qcols, mapping, sample_names)

    pep_raw = None
    if files.peptides is not None:
        if is_tmt:
            logger.info("TMT data: peptide table not produced (protein only).")
        else:
            pep_raw = _prepare_peptides(read_pd_table(files.peptides))

    protein, acc_to_id = _protein_table(
        prot_raw, prot_samples, mapping, sample_names, quantity, pep_raw
    )
    peptide = None
    if pep_raw is not None:
        pep_q = per_sample_columns(list(pep_raw.columns), pattern)
        pep_samples = resolve_samples(pep_q, mapping, sample_names)
        peptide = _peptide_table(
            pep_raw, pep_samples, mapping, sample_names, quantity, acc_to_id, protein
        )
    tables = {"protein": protein, "peptide": peptide}
    validate(tables, sample_names)
    return tables


# ---------------------------------------------------------------------------- shared


def _clean(values: pd.Series, label: str) -> pd.Series:
    s = values.astype(str).str.strip()
    num = pd.to_numeric(s, errors="coerce")
    counts = {
        "empty": int((s == "").sum()),
        "text": int(((s != "") & num.isna()).sum()),
        "zero": int((num == 0).sum()),
        "negative": int((num < 0).sum()),
    }
    return num.where(num > 0), counts


def _long(
    entities: pd.DataFrame,
    key: str,
    sample_cols: dict[str, str],
    sample_names: list[str],
    value_name: str,
    label: str,
) -> pd.DataFrame:
    """Wide entity table -> long rows (entity x sample) with cleaned values and Imputed."""
    total: Counter = Counter()
    cleaned = {}
    for s in sample_names:
        cleaned[s], counts = _clean(entities[sample_cols[s]], label)
        total.update(counts)
    if any(total.values()):
        logger.info("%s values set to missing: %s", label, dict(total))
    if total["negative"]:
        logger.warning("%s: %d negative values. Was the data logged?", label, total["negative"])
    wide = pd.DataFrame(cleaned)
    wide[key] = entities[key].values
    long = wide.melt(id_vars=key, var_name="SampleName", value_name=value_name)
    long["Imputed"] = long[value_name].isna().astype(int)
    return long


def _per_sample_metadata(raw: pd.DataFrame, mapping: dict, sample_names: list[str]) -> pd.DataFrame:
    """Found_<sample>, NSamplesHigh, NSamplesPeakFound, LocalQValue_<sample> (if present)."""
    out = pd.DataFrame(index=raw.index)
    found = per_sample_columns(list(raw.columns), FOUND_IN_SAMPLE)
    by_name = {mapping[k]: c for k, c in found.items() if k in mapping}
    if by_name:
        for s in sample_names:
            if s in by_name:
                v = raw[by_name[s]].str.strip()
                out[f"Found_{s}"] = v.where(v.isin(FOUND_VALUES), "Not Found")
        fcols = [c for c in out.columns if c.startswith("Found_")]
        out["NSamplesHigh"] = (out[fcols] == "High").sum(axis=1)
        out["NSamplesPeakFound"] = (out[fcols] == "Peak Found").sum(axis=1)
    lq = per_sample_columns(list(raw.columns), LOCAL_Q)
    lq_by_name = {mapping.get((fid, None)): c for (fid, _), c in lq.items()}
    for s in sample_names:
        if s in lq_by_name:
            out[f"LocalQValue_{s}"] = raw[lq_by_name[s]].str.strip()
    return out


def _expand_spec(columns: list[str], spec: dict[str, str]) -> dict[str, str]:
    """Replace the PSM_BY_ENGINE placeholder with one entry per search-engine column present."""
    out: dict[str, str] = {}
    for src, dst in spec.items():
        if src != PSM_BY_ENGINE:
            out[src] = dst
            continue
        for c in columns:
            if m := _PSM_ENGINE.match(c):
                engine = re.sub(r"[^A-Za-z0-9.-]+", "_", m.group(2).strip()).strip("_")
                out[c] = ("PSMQValue_" if m.group(1) == "q-Value" else "PSMPEP_") + engine
    return out


def _copy_metadata(raw: pd.DataFrame, spec: dict[str, str]) -> pd.DataFrame:
    out = pd.DataFrame(index=raw.index)
    for src, dst in _expand_spec(list(raw.columns), spec).items():
        if src in raw and dst not in out:
            out[dst] = raw[src].str.strip()
    return out


def _gene_names(prot: pd.DataFrame) -> pd.Series:
    acc = prot["Accession"]
    gene = prot["Gene Symbol"] if "Gene Symbol" in prot else pd.Series("", index=prot.index)
    gene = gene.fillna("").str.strip().str.replace(r"\s*;\s*", ";", regex=True)
    gn = prot.get("Description", pd.Series("", index=prot.index)).str.extract(
        r"GN=(\S+)", expand=False
    )
    return gene.where(gene != "", gn.fillna("")).where(lambda g: g != "", acc)


# ---------------------------------------------------------------------------- protein


def _protein_table(prot_raw, prot_samples, mapping, sample_names, quantity, pep_raw):
    prot = prot_raw
    if "Master" in prot:
        keep = prot["Master"].str.strip() == "IsMasterProtein"
        if (~keep).any():
            logger.info("Dropped %d non-master protein rows", int((~keep).sum()))
        prot = prot[keep]
    prot = prot.copy()
    prot["Accession"] = prot["Accession"].str.strip()
    if prot["Accession"].duplicated().any():
        dup = prot.loc[prot["Accession"].duplicated(), "Accession"].head(5).tolist()
        raise ValueError(f"Duplicate protein accessions in the Proteins export: {dup}")

    # placeholders for peptide master proteins missing from the protein table
    placeholders: list[str] = []
    if pep_raw is not None:
        present = set(prot["Accession"])
        wanted = {
            a.strip()
            for v in pep_raw["Master Protein Accessions"]
            for a in v.split(";")
            if a.strip()
        }
        placeholders = sorted(wanted - present)
        if placeholders:
            logger.info(
                "Added %d placeholder proteins for peptides whose master protein is "
                "not in the Proteins export",
                len(placeholders),
            )
    if placeholders:
        ph = pd.DataFrame({"Accession": placeholders})
        for c in prot.columns:
            if c != "Accession":
                ph[c] = ""
        prot = pd.concat([prot, ph], ignore_index=True)
    prot = prot.reset_index(drop=True)
    prot["PlaceholderProtein"] = (
        prot["Accession"].isin(placeholders).map({True: "TRUE", False: "FALSE"})
    )

    acc_sorted = sorted(prot["Accession"])
    acc_to_id = {a: i for i, a in enumerate(acc_sorted, start=1)}
    prot["ProteinGroupId"] = prot["Accession"].map(acc_to_id)

    ent = pd.DataFrame(
        {
            "ProteinGroupId": prot["ProteinGroupId"],
            "ProteinGroup": prot["Accession"],
            "ProteinIds": prot["Accession"],
            "GeneNames": _gene_names(prot),
            "Description": prot.get("Description", pd.Series("", index=prot.index)).str.strip(),
        }
    )
    meta = pd.concat(
        [
            _copy_metadata(prot, PROTEIN_METADATA),
            _per_sample_metadata(prot, mapping, sample_names),
            prot[["PlaceholderProtein"]],
        ],
        axis=1,
    )
    meta["PD_QuantityType"] = quantity
    for c in [c for c in meta.columns if c.startswith("Found_")]:
        meta.loc[prot["PlaceholderProtein"] == "TRUE", c] = "Not Found"

    cols = {s: prot_samples[s] for s in sample_names}
    vals = prot[list(cols.values())].copy()
    vals["ProteinGroupId"] = prot["ProteinGroupId"]
    long = _long(vals, "ProteinGroupId", cols, sample_names, "ProteinIntensity", "Protein")
    entity = pd.concat([ent, meta], axis=1)
    table = long.merge(entity, on="ProteinGroupId", how="left")
    order = [
        "ProteinGroupId",
        "ProteinGroup",
        "ProteinIds",
        "GeneNames",
        "Description",
        "SampleName",
        "ProteinIntensity",
        "Imputed",
    ]
    table = table[order + [c for c in table.columns if c not in order]]
    table = table.sort_values(["ProteinGroupId", "SampleName"], kind="stable")
    table["SampleName"] = pd.Categorical(table["SampleName"], sample_names)
    table = table.sort_values(["ProteinGroupId", "SampleName"]).reset_index(drop=True)
    table["SampleName"] = table["SampleName"].astype(str)
    logger.info("Protein table: %d proteins x %d samples", len(prot), len(sample_names))
    return table, acc_to_id


# ---------------------------------------------------------------------------- peptide


def _prepare_peptides(pep_raw: pd.DataFrame) -> pd.DataFrame:
    """Parse modifications, drop peptides with unplaced sites, build ModifiedSequence."""
    pep = pep_raw.reset_index(drop=True).copy()
    stripped = pep["Annotated Sequence"].map(mods.stripped_sequence)
    mod_text = pep["Modifications"] if "Modifications" in pep else pd.Series("", index=pep.index)
    mod_text = mod_text.str.strip()
    sites = mod_text.map(mods.parse_sites)

    unknown = set().union(*sites.map(mods.unknown_names)) if len(sites) else set()
    if unknown:
        raise ValueError(
            f"Unknown modification name(s): {sorted(unknown)}. Add their verified UniMod IDs to "
            "modifications.UNIMOD before converting."
        )
    unplaced = sites.map(lambda ss: any(not s.placed for s in ss))
    if unplaced.any():
        kinds = Counter(f"{s.name} [{s.raw}]" for ss in sites[unplaced] for s in ss if not s.placed)
        logger.info(
            "Left out %d peptides with modifications PD could not place: %s",
            int(unplaced.sum()),
            dict(kinds),
        )
    keep = ~unplaced
    pep, stripped, sites, mod_text = pep[keep], stripped[keep], sites[keep], mod_text[keep]
    modseq = [mods.modified_sequence(s, ss) for s, ss in zip(stripped, sites, strict=True)]
    pep = pep.assign(
        ModifiedSequence=modseq, StrippedSequence=stripped.values, PD_Modifications=mod_text.values
    )
    if pep["ModifiedSequence"].duplicated().any():
        dup = pep.loc[pep["ModifiedSequence"].duplicated(), "ModifiedSequence"].head(5).tolist()
        raise ValueError(f"Duplicate ModifiedSequence values: {dup}")
    return pep.reset_index(drop=True)


def _peptide_table(pep, pep_samples, mapping, sample_names, quantity, acc_to_id, protein):
    masters = pep["Master Protein Accessions"].map(
        lambda v: [a.strip() for a in v.split(";") if a.strip()]
    )
    if (masters.map(len) == 0).any():
        raise ValueError("Some peptides have no Master Protein Accessions.")
    first = masters.map(lambda m: m[0])
    pg_id = first.map(acc_to_id)
    others = masters.map(lambda m: ";".join(str(acc_to_id[a]) for a in m[1:]))
    pinfo = protein.drop_duplicates("ProteinGroupId").set_index("ProteinGroupId")

    ent = pd.DataFrame(
        {
            "ModifiedSequence": pep["ModifiedSequence"].values,
            "StrippedSequence": pep["StrippedSequence"].values,
            "ProteinGroup": first.values,
            "ProteinGroupId": pg_id.values,
            "Unique": masters.map(lambda m: "TRUE" if len(m) == 1 else "FALSE").values,
            "OtherProteinGroupIds": others.values,
            "ProteinIds": pinfo.loc[pg_id, "ProteinIds"].values,
            "GeneNames": pinfo.loc[pg_id, "GeneNames"].values,
            "Description": pinfo.loc[pg_id, "Description"].values,
        }
    )
    meta = pd.concat(
        [_copy_metadata(pep, PEPTIDE_METADATA), _per_sample_metadata(pep, mapping, sample_names)],
        axis=1,
    ).reset_index(drop=True)
    meta["PD_Modifications"] = pep["PD_Modifications"].values
    meta["PD_QuantityType"] = quantity

    cols = {s: pep_samples[s] for s in sample_names}
    vals = pep[list(cols.values())].reset_index(drop=True)
    vals["ModifiedSequence"] = ent["ModifiedSequence"]
    long = _long(vals, "ModifiedSequence", cols, sample_names, "PeptideIntensity", "Peptide")
    entity = pd.concat([ent, meta], axis=1)
    table = long.merge(entity, on="ModifiedSequence", how="left")
    order = [
        "ModifiedSequence",
        "StrippedSequence",
        "Unique",
        "ProteinGroup",
        "ProteinGroupId",
        "OtherProteinGroupIds",
        "ProteinIds",
        "GeneNames",
        "Description",
        "SampleName",
        "PeptideIntensity",
        "Imputed",
    ]
    table = table[order + [c for c in table.columns if c not in order]]
    table["SampleName"] = pd.Categorical(table["SampleName"], sample_names)
    table = table.sort_values(["ProteinGroupId", "ModifiedSequence", "SampleName"])
    table["SampleName"] = table["SampleName"].astype(str)
    logger.info("Peptide table: %d peptides x %d samples", len(ent), len(sample_names))
    return table.reset_index(drop=True)
