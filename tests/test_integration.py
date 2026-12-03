"""convert(..., file_map=...) and detect() (spec 2b, 4)."""

from __future__ import annotations

import csv
import shutil
from pathlib import Path

import pandas as pd
import pytest

from pd_to_md_format_converter import convert, detect

DATA = Path(__file__).resolve().parent / "data"
SYN_LFQ = DATA / "synthetic" / "SYN_LFQ"
SYN_TMT = DATA / "synthetic" / "SYN_TMT"


def _values(table: pd.DataFrame, key: str, value: str) -> pd.DataFrame:
    return table[[key, "SampleName", value, "Imputed"]].reset_index(drop=True)


# ---------------------------------------------------------------- file_map


def test_file_map_gives_same_values_as_study_information():
    by_study = convert(SYN_LFQ, ["S_A", "run_B", "S_C"])
    by_map = convert(SYN_LFQ, ["X", "Y", "Z"], file_map={"F1": "X", "F2": "Y", "F3": "Z"})
    rename = {"S_A": "X", "run_B": "Y", "S_C": "Z"}
    for kind, key, value in [
        ("protein", "ProteinGroupId", "ProteinIntensity"),
        ("peptide", "ModifiedSequence", "PeptideIntensity"),
    ]:
        a = _values(by_study[kind], key, value).assign(
            SampleName=lambda d: d.SampleName.map(rename)
        )
        b = _values(by_map[kind], key, value)
        key_cols = [key, "SampleName"]
        a = a.sort_values(key_cols).reset_index(drop=True)
        b = b.sort_values(key_cols).reset_index(drop=True)
        pd.testing.assert_frame_equal(a, b)


def test_file_map_overrides_study_information():
    t = convert(SYN_LFQ, ["X", "Y", "Z"], file_map={"F1": "X", "F2": "Y", "F3": "Z"})
    assert set(t["protein"]["SampleName"]) == {"X", "Y", "Z"}


@pytest.mark.parametrize("sep", [":", " ", ","])
def test_file_map_tmt_keys_and_135_normalisation(sep):
    fm = {f"F1{sep}126": "Ctrl_1", f"F1{sep}127N": "Ctrl_2", f"F1{sep}135": "Treat_1"}
    t = convert(SYN_TMT, ["Ctrl_1", "Ctrl_2", "Treat_1"], file_map=fm)
    expected = convert(SYN_TMT, ["Ctrl_1", "Ctrl_2", "Treat_1"])["protein"]
    pd.testing.assert_frame_equal(t["protein"], expected)


@pytest.mark.parametrize(
    "folder,fm,msg",
    [
        (SYN_TMT, {"F1": "A"}, "needs a TMT channel"),
        (SYN_LFQ, {"F1:126": "A"}, "label-free"),
        (SYN_LFQ, {"Sample1": "A"}, "not a PD file ID"),
        (SYN_TMT, {"F1:126": "A", "F1 126": "B"}, "two keys for the same sample"),
    ],
)
def test_file_map_errors(folder, fm, msg):
    with pytest.raises(ValueError, match=msg):
        convert(folder, list(fm.values()), file_map=fm)


# ---------------------------------------------------------------- detect


@pytest.mark.parametrize(
    "folder,labelling,n,peptides,proposed",
    [
        (DATA / "PXD051554", "lfq", 6, True, "ARID1A_KO_Rep2"),
        (DATA / "PXD058239", "tmt", 6, False, "WT_1"),
        (DATA / "PXD059385", "lfq", 4, True, "AT11"),
        (SYN_LFQ, "lfq", 3, True, "S_A"),
        (SYN_TMT, "tmt", 3, False, "Ctrl_1"),
    ],
)
def test_detect_describes_pd_exports(folder, labelling, n, peptides, proposed):
    d = detect(folder)
    assert d["is_pd_export"] and d["reason"] is None and d["problems"] == []
    assert d["labelling"] == labelling
    assert len(d["samples"]) == n
    assert d["produces_peptide_table"] is peptides
    assert d["samples"][0]["proposed_name"] == proposed
    assert "raw" in d["quantity_types"]


def test_detect_round_trip_into_convert():
    d = detect(SYN_TMT)
    fm = {s["file_map_key"]: s["proposed_name"] for s in d["samples"]}
    assert fm == {"F1:126": "Ctrl_1", "F1:127N": "Ctrl_2", "F1:135N": "Treat_1"}
    t = convert(SYN_TMT, list(fm.values()), file_map=fm)
    assert len(t["protein"]) == 2 * 3


def test_detect_reports_normalized_quantity():
    assert detect(SYN_LFQ)["quantity_types"] == ["raw", "normalized"]


def test_detect_non_pd_folder(tmp_path):
    (tmp_path / "notes.txt").write_text("hello\n")
    d = detect(tmp_path)
    assert d["is_pd_export"] is False and "No PD Proteins export" in d["reason"]


def test_detect_missing_folder(tmp_path):
    d = detect(tmp_path / "nope")
    assert d["is_pd_export"] is False and d["reason"]


def test_detect_flags_ratio_only_and_missing_names(tmp_path):
    with open(tmp_path / "Proteins.txt", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", quoting=csv.QUOTE_ALL)
        w.writerow(["Accession", "Abundance Ratio: (F2) / (F1)"])
        w.writerow(["P1", "1.5"])
    d = detect(tmp_path)
    assert d["is_pd_export"] and any("Ratio" in p for p in d["problems"])

    src = tmp_path / "lfq"
    shutil.copytree(SYN_LFQ, src)
    (src / "SYN_LFQ_StudyInformation.txt").unlink()
    d = detect(src)
    assert d["problems"] == [] and any("file_map" in n for n in d["notes"])
    assert d["proposed_name_source"] == "headers"
    # 'Abundance: F1: Sample' has no labels, so proposals fall back to the file ID
    assert [s["proposed_name"] for s in d["samples"]] == ["F1", "F2", "F3"]


# ---------------------------------------------------------------- header names, peptide kinds


def _write(path: Path, header: list[str], rows: list[list[str]]) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", quoting=csv.QUOTE_ALL, lineterminator="\r\n")
        w.writerow(header)
        w.writerows(rows)


@pytest.mark.parametrize(
    "headers,expected",
    [
        (
            [
                "Abundance: F28: Sample, r1, Pool-A",
                "Abundance: F29: Sample, r2, Pool-A",
            ],
            ["r1_Pool-A", "r2_Pool-A"],
        ),
        (
            ["Abundance: F1: Sample, Sham-IPSI-18m", "Abundance: F2: Sample, Sham-IPSI-18m"],
            ["Sham-IPSI-18m_F1", "Sham-IPSI-18m_F2"],
        ),
        (
            ["Abundance F44 Sample A control BirdA", "Abundance F45 Sample B treated BirdA"],
            ["A_control_BirdA", "B_treated_BirdA"],
        ),
        (["Abundance: F1: 126, Sample", "Abundance: F1: 127N, Sample"], ["F1_126", "F1_127N"]),
    ],
)
def test_detect_proposes_names_from_headers(tmp_path, headers, expected):
    _write(tmp_path / "Proteins.txt", ["Accession", *headers], [["P1", *["10"] * len(headers)]])
    d = detect(tmp_path)
    assert d["proposed_name_source"] == "headers"
    assert [s["proposed_name"] for s in d["samples"]] == expected


def test_header_proposals_are_never_used_by_convert(tmp_path):
    _write(
        tmp_path / "Proteins.txt",
        ["Accession", "Abundance: F28: Sample, r1, X", "Abundance: F29: Sample, r2, X"],
        [["P1", "10", "20"]],
    )
    with pytest.raises(ValueError, match="which PD file is which sample"):
        convert(tmp_path, ["X_r1", "X_r2"])


def _sequence_groups_copy(src_dir: Path, dst_dir: Path, keep_groups: bool) -> None:
    shutil.copytree(src_dir, dst_dir)
    pep = dst_dir / "SYN_LFQ_PeptideGroups.txt"
    df = pd.read_csv(pep, sep="\t", dtype=str, keep_default_na=False)
    seq = df.drop(columns=["Modifications"]).assign(**{"q-Value (Best File-Local)": "0.001"})
    _write(dst_dir / "SYN_LFQ_PeptideSequenceGroups.txt", list(seq.columns), seq.values.tolist())
    if not keep_groups:
        pep.unlink()


def test_peptide_sequence_groups_give_sequence_level_peptides(tmp_path):
    _sequence_groups_copy(SYN_LFQ, tmp_path / "s", keep_groups=False)
    d = detect(tmp_path / "s")
    assert d["peptide_level"] == "sequence" and any("Sequence Groups" in n for n in d["notes"])
    pep = convert(tmp_path / "s", ["S_A", "run_B", "S_C"])["peptide"]
    assert (pep["ModifiedSequence"] == pep["StrippedSequence"]).all()
    assert "NQPEPK" in set(pep["ModifiedSequence"])  # no modification text, so nothing is unplaced
    assert set(pep["QValueBestFileLocal"]) == {"0.001"}


def test_peptide_groups_preferred_when_both_exported(tmp_path):
    _sequence_groups_copy(SYN_LFQ, tmp_path / "b", keep_groups=True)
    assert detect(tmp_path / "b")["peptide_level"] == "modified"
    both = convert(tmp_path / "b", ["S_A", "run_B", "S_C"])
    only = convert(SYN_LFQ, ["S_A", "run_B", "S_C"])
    pd.testing.assert_frame_equal(both["peptide"], only["peptide"])
