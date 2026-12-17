"""One test per rule and per error path in docs/spec.md, on tiny made-up inputs."""

from __future__ import annotations

import csv
import logging
import os
import shutil
from pathlib import Path

import pandas as pd
import pytest

from pd_to_md_format_converter import cli, convert, write_experiment_design
from pd_to_md_format_converter import modifications as mods
from pd_to_md_format_converter.inputs import (
    FOUND_IN_SAMPLE,
    NORMALIZED_ABUNDANCE,
    RAW_ABUNDANCE,
    per_sample_columns,
)

DATA = Path(__file__).resolve().parent / "data"
SYN_LFQ = DATA / "synthetic" / "SYN_LFQ"
SYN_TMT = DATA / "synthetic" / "SYN_TMT"
LFQ_NAMES = ["S_A", "run_B", "S_C"]


def write_pd(path: Path, header: list[str], rows: list[list[str]]) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", quoting=csv.QUOTE_ALL, lineterminator="\r\n")
        w.writerow(header)
        w.writerows(rows)


def minimal(tmp_path: Path, *, prot_extra=None, pep=None, design=True) -> Path:
    """Two samples, one protein; optional peptide rows (seq, mods, masters)."""
    h = ["Master", "Accession", "Description", "Abundance: F1: Sample", "Abundance: F2: Sample"]
    rows = [["IsMasterProtein", "P1", "x GN=G1", "10", "20"]] + (prot_extra or [])
    write_pd(tmp_path / "Proteins.txt", h, rows)
    if pep is not None:
        ph = [
            "Annotated Sequence",
            "Modifications",
            "Master Protein Accessions",
            "Abundance: F1: Sample",
            "Abundance: F2: Sample",
        ]
        write_pd(tmp_path / "PeptideGroups.txt", ph, [[*r, "1", "2"] for r in pep])
    if design:
        (tmp_path / "design.csv").write_text("pd_file_id,sample_name\nF1,A\nF2,B\n")
    return tmp_path


# ---------------------------------------------------------------- headers


@pytest.mark.parametrize(
    "header,key",
    [
        ("Abundance: F1: Sample", ("F1", None)),
        ("Abundance: F1: Sample, Sham-IPSI-18m", ("F1", None)),
        ("Abundance F44 Sample A control BirdA", ("F44", None)),
        ("Abundance: F1: 126, Sample", ("F1", "126")),
        ("Abundance F16 127N Sample CORT 31h 1h", ("F16", "127N")),
        ("Abundance: F1: 135, Sample", ("F1", "135N")),
    ],
)
def test_raw_abundance_header_styles(header, key):
    assert per_sample_columns([header], RAW_ABUNDANCE) == {key: header}


@pytest.mark.parametrize(
    "header",
    [
        "Abundances (Scaled): F1: Sample",
        "Abundances (Grouped): F1",
        "Abundance Ratio: (F1, 127N) / (F1, 126)",
        "Abundances Count: F1: Sample",
    ],
)
def test_never_used_as_raw_abundance(header):
    assert per_sample_columns([header], RAW_ABUNDANCE) == {}


def test_normalized_and_found_header_styles():
    assert per_sample_columns(["Abundances (Normalized): F2: Sample"], NORMALIZED_ABUNDANCE)
    for h in [
        "Found in Sample: F1: Sample",
        "Found in Sample: [S1] F1: Sample",
        "Found in Sample in S13 F13 Sample p-JQ1",
    ]:
        assert per_sample_columns([h], FOUND_IN_SAMPLE), h


# ---------------------------------------------------------------- modifications


def test_modified_sequence_notation():
    seq = "MPEPTIDEK"
    sites = mods.parse_sites("1xAcetyl [N-Term]; 1xOxidation [M1(85.5)]")
    assert mods.modified_sequence(seq, sites) == "(UniMod:1)M(UniMod:35)PEPTIDEK"
    assert sites[1].score == 85.5
    tmt = mods.parse_sites("2xTMTpro [K1; K9]; 1xTMTpro [N-Term]")
    assert mods.modified_sequence("KPEPTIDEK", tmt) == (
        "(UniMod:2016)K(UniMod:2016)PEPTIDEK(UniMod:2016)"
    )


def test_unplaced_sites_are_recognised():
    for text in ["1xDeamidated [N]", "1xDeamidated [N/Q]", "1xDeamidated [Q/N]"]:
        assert not mods.parse_sites(text)[0].placed


def test_stripped_sequence():
    assert mods.stripped_sequence("[K].ADLINK.[S]") == "ADLINK"
    assert mods.stripped_sequence("[RK].igvdpek.[VD]") == "IGVDPEK"


# ---------------------------------------------------------------- behaviour on synthetic data


def test_raw_is_default_and_normalized_is_opt_in():
    raw = convert(SYN_LFQ, LFQ_NAMES)["protein"]
    norm = convert(SYN_LFQ, LFQ_NAMES, quantity="normalized")["protein"]
    assert set(raw["PD_QuantityType"]) == {"raw"}
    assert set(norm["PD_QuantityType"]) == {"normalized"}
    p1 = lambda t: t[(t.ProteinGroup == "SYN001") & (t.SampleName == "S_A")].iloc[0]  # noqa: E731
    assert p1(raw)["ProteinIntensity"] == 1000
    assert p1(norm)["ProteinIntensity"] == 110


def test_negative_values_warn(caplog):
    with caplog.at_level(logging.WARNING):
        convert(SYN_LFQ, LFQ_NAMES)
    assert "negative" in caplog.text


def test_tmt_is_protein_only_and_bare_135_matches_135n():
    t = convert(SYN_TMT, ["Ctrl_1", "Ctrl_2", "Treat_1"])
    assert t["peptide"] is None
    assert set(t["protein"]["SampleName"]) == {"Ctrl_1", "Ctrl_2", "Treat_1"}


def test_protein_group_id_is_stable_under_row_order(tmp_path):
    shutil.copytree(SYN_LFQ, tmp_path / "a")
    p = tmp_path / "a" / "SYN_LFQ_Proteins.txt"
    df = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
    before = convert(tmp_path / "a", LFQ_NAMES)["protein"]
    write_pd(p, list(df.columns), df.iloc[::-1].values.tolist())
    after = convert(tmp_path / "a", LFQ_NAMES)["protein"]
    key = ["ProteinGroup", "ProteinGroupId"]
    assert before[key].drop_duplicates().equals(after[key].drop_duplicates())


# ---------------------------------------------------------------- contract


def test_returns_exactly_protein_and_peptide():
    assert set(convert(SYN_LFQ, LFQ_NAMES)) == {"protein", "peptide"}


def test_convert_writes_nothing(tmp_path, monkeypatch):
    src = tmp_path / "in"
    shutil.copytree(SYN_LFQ, src)
    before = sorted(os.listdir(src))
    work = tmp_path / "cwd"
    work.mkdir()
    monkeypatch.chdir(work)
    convert(src, LFQ_NAMES)
    assert os.listdir(work) == []
    assert sorted(os.listdir(src)) == before


def test_cli_writes_the_same_tables(tmp_path):
    names = tmp_path / "s.txt"
    names.write_text("\n".join(LFQ_NAMES))
    assert cli.main([str(SYN_LFQ), "--samples", str(names), "--out", str(tmp_path / "o")]) == 0
    tables = convert(SYN_LFQ, LFQ_NAMES)
    for kind in ("protein", "peptide"):
        got = pd.read_csv(
            tmp_path / "o" / f"{kind}.tsv", sep="\t", dtype=str, keep_default_na=False
        )
        exp = tables[kind].astype(object).where(tables[kind].notna(), "").astype(str)
        assert list(got.columns) == list(exp.columns)
        assert len(got) == len(exp)


def test_experiment_design_sample_name_matches_the_tables(tmp_path):
    # MD matches the tables' SampleName to the design's sample_name, so they must be identical.
    names = tmp_path / "s.txt"
    names.write_text("\n".join(LFQ_NAMES))
    assert cli.main([str(SYN_LFQ), "--samples", str(names), "--out", str(tmp_path / "o")]) == 0
    design = pd.read_csv(tmp_path / "o" / "experiment_design.csv", dtype=str, keep_default_na=False)
    assert list(design.columns) == ["filename", "sample_name", "condition"]
    assert design["sample_name"].tolist() == LFQ_NAMES
    assert design["filename"].tolist() == LFQ_NAMES
    for kind in ("protein", "peptide"):
        table = pd.read_csv(tmp_path / "o" / f"{kind}.tsv", sep="\t", dtype=str)
        assert set(table["SampleName"]) == set(design["sample_name"])


def test_experiment_design_carries_conditions(tmp_path):
    path = tmp_path / "d.csv"
    write_experiment_design(path, ["a 1", "b 2"], {"a 1": "WT"})
    assert path.read_text().splitlines() == [
        "filename,sample_name,condition",
        "a 1,a 1,WT",
        "b 2,b 2,",
    ]


def test_cli_reports_errors_without_traceback(tmp_path, capsys):
    names = tmp_path / "s.txt"
    names.write_text("NOPE\n")
    assert cli.main([str(SYN_LFQ), "--samples", str(names), "--out", str(tmp_path / "o")]) == 1
    assert "ERROR" in capsys.readouterr().err


# ---------------------------------------------------------------- every ValueError path


def test_error_no_proteins_file(tmp_path):
    with pytest.raises(ValueError, match="No PD Proteins export"):
        convert(tmp_path, ["A"])


def test_error_two_proteins_files(tmp_path):
    minimal(tmp_path)
    shutil.copy(tmp_path / "Proteins.txt", tmp_path / "Proteins2.txt")
    with pytest.raises(ValueError, match="more than one proteins"):
        convert(tmp_path, ["A", "B"])


def test_error_ratio_only(tmp_path):
    write_pd(
        tmp_path / "Proteins.txt", ["Accession", "Abundance Ratio: (F2) / (F1)"], [["P1", "1.5"]]
    )
    with pytest.raises(ValueError, match="Abundance Ratio"):
        convert(tmp_path, ["A"])


def test_error_normalized_requested_but_absent(tmp_path):
    minimal(tmp_path)
    with pytest.raises(ValueError, match="Normalized"):
        convert(tmp_path, ["A", "B"], quantity="normalized")


def test_error_bad_quantity_option(tmp_path):
    with pytest.raises(ValueError, match="quantity"):
        convert(minimal(tmp_path), ["A", "B"], quantity="scaled")


def test_error_no_sample_mapping(tmp_path):
    minimal(tmp_path, design=False)
    with pytest.raises(ValueError, match="which PD file is which sample"):
        convert(tmp_path, ["A", "B"])


def test_error_missing_and_extra_samples(tmp_path):
    minimal(tmp_path)
    with pytest.raises(ValueError, match="no quantity column"):
        convert(tmp_path, ["A", "B", "C"])
    with pytest.raises(ValueError, match="not in sample_names"):
        convert(tmp_path, ["A"])


def test_error_duplicate_sample_names(tmp_path):
    with pytest.raises(ValueError, match="duplicates"):
        convert(minimal(tmp_path), ["A", "A"])


def test_error_tmt_design_without_channel(tmp_path):
    write_pd(tmp_path / "Proteins.txt", ["Accession", "Abundance: F1: 126, Sample"], [["P1", "1"]])
    (tmp_path / "design.csv").write_text("pd_file_id,sample_name\nF1,A\n")
    with pytest.raises(ValueError, match="tmt_channel"):
        convert(tmp_path, ["A"])


def test_error_duplicate_accessions(tmp_path):
    minimal(tmp_path, prot_extra=[["IsMasterProtein", "P1", "dup", "1", "2"]])
    with pytest.raises(ValueError, match="Duplicate protein accessions"):
        convert(tmp_path, ["A", "B"])


@pytest.mark.parametrize(
    "seq,mod,msg",
    [
        ("[K].PEPCK.[L]", "1xMethylthio [C4]", "Unknown modification"),
        ("[K].PEPK.[L]", "1xAmidated [C-Term]", "C-terminal"),
        ("[K].PEPK.[L]", "1xOxidation [M2]", "does not match peptide"),
        ("[K].PEPK.[L]", "garbled text", "Cannot read modification"),
    ],
)
def test_error_modifications(tmp_path, seq, mod, msg):
    minimal(tmp_path, pep=[[seq, mod, "P1"]])
    with pytest.raises(ValueError, match=msg):
        convert(tmp_path, ["A", "B"])


def test_error_duplicate_modified_sequence(tmp_path):
    minimal(tmp_path, pep=[["[K].PEPK.[L]", "", "P1"], ["[R].PEPK.[A]", "", "P1"]])
    with pytest.raises(ValueError, match="Duplicate ModifiedSequence"):
        convert(tmp_path, ["A", "B"])


def test_psm_columns_for_any_search_engine(tmp_path):
    h = [
        "Annotated Sequence",
        "Modifications",
        "Master Protein Accessions",
        "PSM q-Value (by Search Engine): Sequest HT",
        "PSM PEP (by Search Engine): Sequest HT",
        "PSM q-Value (by Search Engine): Mascot",
        "Abundance: F1: Sample",
        "Abundance: F2: Sample",
    ]
    minimal(tmp_path)
    write_pd(
        tmp_path / "PeptideGroups.txt",
        h,
        [["[K].PEPK.[L]", "", "P1", "0.01", "0.02", "0.03", "1", "2"]],
    )
    pep = convert(tmp_path, ["A", "B"])["peptide"]
    assert {"PSMQValue_Sequest_HT", "PSMPEP_Sequest_HT", "PSMQValue_Mascot"} <= set(pep.columns)
    assert set(pep["PSMQValue_Sequest_HT"]) == {"0.01"}


# ---------------------------------------------------------------- multi-plex TMT (spec 2b, 10)


def _two_plex(tmp_path: Path) -> Path:
    h = [
        "Master",
        "Accession",
        "Description",
        "Abundance: F1: 126, Sample",
        "Abundance: F1: 127N, Sample",
        "Abundance: F2: 126, Sample",
        "Abundance: F2: 127N, Sample",
    ]
    write_pd(
        tmp_path / "Proteins.txt", h, [["IsMasterProtein", "P1", "x GN=G1", "1", "2", "3", "4"]]
    )
    return tmp_path


def test_multiplex_tmt_is_a_detect_problem(tmp_path):
    from pd_to_md_format_converter import detect

    d = detect(_two_plex(tmp_path))
    assert d["labelling"] == "tmt"
    assert any("Multi-plex TMT" in p and "F1, F2" in p for p in d["problems"])


def test_multiplex_tmt_stops_convert(tmp_path):
    fm = {"F1:126": "A", "F1:127N": "B", "F2:126": "C", "F2:127N": "D"}
    with pytest.raises(ValueError, match="Multi-plex TMT"):
        convert(_two_plex(tmp_path), list(fm.values()), file_map=fm)


def test_single_plex_tmt_has_no_multiplex_problem():
    from pd_to_md_format_converter import detect

    assert not any("Multi-plex" in p for p in detect(SYN_TMT)["problems"])
