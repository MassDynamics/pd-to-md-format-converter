"""Command line: write MD Format TSVs for a manual upload."""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

from .convert import convert
from .design import write_experiment_design


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="pd-to-md-format",
        description="Convert Proteome Discoverer text exports into MD Format TSVs.",
    )
    parser.add_argument("input_dir", help="Folder holding the PD export files")
    parser.add_argument("--samples", required=True, help="Text file, one sample name per line")
    parser.add_argument("--out", required=True, help="Output folder for protein.tsv / peptide.tsv")
    parser.add_argument(
        "--quantity",
        choices=["raw", "normalized"],
        default="raw",
        help="PD abundance columns to use (default: raw)",
    )
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")

    names = [s.strip() for s in Path(args.samples).read_text().splitlines() if s.strip()]
    try:
        tables = convert(args.input_dir, names, quantity=args.quantity)
    except ValueError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    for kind in ("protein", "peptide"):
        df = tables[kind]
        if df is not None:
            path = out / f"{kind}.tsv"
            df.to_csv(path, sep="\t", index=False, na_rep="")
            print(f"wrote {path} ({len(df):,} rows)")
    design = out / "experiment_design.csv"
    write_experiment_design(design, names)
    print(f"wrote {design} (fill in the condition column before uploading)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
