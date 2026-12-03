"""Golden test: convert() must equal the expected tables in tests/golden/.

Values are compared as numbers where both sides are numeric, because the export's digits and
a float writer print the same value differently.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from pd_to_md_format_converter import convert

ROOT = Path(__file__).resolve().parent
SAMPLES = {
    "PXD051554": [
        "ARID1A_KO_Rep2",
        "ARID1A_KO_Rep3",
        "ARID1A_KO_Rep4",
        "ARID1A_WT_Rep1",
        "ARID1A_WT_Rep2",
        "ARID1A_WT_Rep4",
    ],
    "PXD058239": ["WT_1", "WT_2", "WT_3", "Tumour_1", "Tumour_2", "Tumour_3"],
    "PXD059385": ["AT11", "AT12", "AT15", "AT17"],
}


def _as_text(df: pd.DataFrame) -> pd.DataFrame:
    return df.astype(object).where(df.notna(), "").astype(str)


def assert_same(expected: pd.DataFrame, actual: pd.DataFrame) -> None:
    assert list(actual.columns) == list(expected.columns)
    assert len(actual) == len(expected)
    e, a = _as_text(expected), _as_text(actual.reset_index(drop=True))
    for col in e.columns:
        x, y = e[col].str.strip(), a[col].str.strip()
        nx, ny = pd.to_numeric(x, errors="coerce"), pd.to_numeric(y, errors="coerce")
        same = (x == y) | (nx.notna() & ny.notna() & np.isclose(nx, ny, rtol=1e-12, atol=0))
        bad = ~same
        assert not bad.any(), f"{col}: {list(zip(x[bad].head(3), y[bad].head(3), strict=True))}"


@pytest.mark.parametrize("dataset", sorted(SAMPLES))
def test_matches_expected_tables(dataset):
    tables = convert(ROOT / "data" / dataset, SAMPLES[dataset])
    for kind in ("protein", "peptide"):
        path = ROOT / "golden" / dataset / f"expected_{kind}.tsv"
        if path.exists():
            expected = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
            assert tables[kind] is not None, f"{kind} table missing"
            assert_same(expected, tables[kind])
        else:
            assert tables[kind] is None


SYNTHETIC = [
    ("SYN_LFQ", "raw", ["S_A", "run_B", "S_C"], ""),
    ("SYN_LFQ", "normalized", ["S_A", "run_B", "S_C"], "_normalized"),
    ("SYN_TMT", "raw", ["Ctrl_1", "Ctrl_2", "Treat_1"], ""),
]


@pytest.mark.parametrize("dataset,quantity,names,suffix", SYNTHETIC)
def test_synthetic_matches_expected_tables(dataset, quantity, names, suffix):
    tables = convert(ROOT / "data" / "synthetic" / dataset, names, quantity=quantity)
    for kind in ("protein", "peptide"):
        path = ROOT / "golden" / "synthetic" / dataset / f"expected_{kind}{suffix}.tsv"
        if path.exists():
            expected = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
            assert tables[kind] is not None, f"{kind} table missing"
            assert_same(expected, tables[kind])
        else:
            assert tables[kind] is None
