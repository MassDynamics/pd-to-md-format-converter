"""PD to MD Format converter, packaged as a standalone app.

Run it, give it the folder with your Proteome Discoverer exports (drag the folder
onto the app or into its window), check the sample names it suggests, and it
writes MD Format files into an md_format folder inside your export folder.
"""

import csv
import io
import logging
import sys
from importlib.metadata import version
from pathlib import Path

from pd_to_md_format_converter import convert, detect, write_experiment_design

SHEET = "sample_names.csv"
DESIGN = "experiment_design.csv"
KEY, NAME, CONDITION = "PD sample", "Sample name", "Condition"


def ask_folder() -> Path:
    if len(sys.argv) > 1:
        return Path(sys.argv[1])
    print("Drag your PD export folder into this window, then press Enter:")
    return Path(input("> ").strip().strip("'\"").replace("\\ ", " "))


def read_sheet(path: Path) -> tuple[dict[str, str], dict[str, str]]:
    """PD sample -> sample name, and sample name -> condition (the Condition column is optional)."""
    # Excel may save with a BOM and, in some locales, with ';' as the separator.
    text = path.read_text(encoding="utf-8-sig")
    dialect = csv.Sniffer().sniff(text.splitlines()[0], delimiters=",;\t")
    rows = [r for r in csv.DictReader(io.StringIO(text), dialect=dialect) if r.get(KEY)]
    names = {r[KEY].strip(): (r[NAME] or "").strip() for r in rows}
    conditions = {(r[NAME] or "").strip(): (r.get(CONDITION) or "").strip() for r in rows}
    return names, conditions


def write_sheet(path: Path, samples: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow([KEY, NAME, CONDITION])
        for s in samples:
            w.writerow([s["file_map_key"], s["proposed_name"] or s["file_map_key"], ""])


def check_names(names: dict[str, str], samples: list[dict]) -> list[str]:
    expected = {s["file_map_key"] for s in samples}
    errors = []
    if set(names) != expected:
        errors.append(f"The '{KEY}' column must list exactly: {', '.join(sorted(expected))}")
    if any(not n for n in names.values()):
        errors.append(f"Every row needs a '{NAME}'.")
    dupes = {n for n in names.values() if n and list(names.values()).count(n) > 1}
    if dupes:
        errors.append(f"Sample names must be unique: {', '.join(sorted(dupes))}")
    return errors


def run() -> int:
    print(f"PD to MD Format converter v{version('pd-to-md-format-converter')} (beta)\n")
    folder = ask_folder()
    if not folder.is_dir():
        print(f"ERROR: folder not found: {folder}")
        return 1
    out = folder / "md_format"
    out.mkdir(exist_ok=True)

    log_file = out / "converter_log.txt"
    logging.basicConfig(
        level=logging.INFO,
        format="%(levelname)s %(message)s",
        handlers=[
            logging.StreamHandler(sys.stdout),
            logging.FileHandler(log_file, "w", encoding="utf-8"),
        ],
    )
    log = logging.getLogger("app")

    info = detect(folder)
    if not info["is_pd_export"]:
        log.error("Not a PD export folder: %s", info["reason"])
        return 1
    for note in info["notes"]:
        log.info("Note: %s", note)
    if info["problems"]:
        for p in info["problems"]:
            log.error("%s", p)
        return 1
    log.info("Found a %s export with %d samples.", info["labelling"].upper(), len(info["samples"]))

    sheet = out / SHEET
    if not sheet.exists():
        write_sheet(sheet, info["samples"])
        print(f"\nSuggested sample names are in:\n  {sheet}")
        print("Open it in Excel, change any names in the 'Sample name' column to the names")
        print("you want in Mass Dynamics, fill in the 'Condition' column (for example WT, KO),")
        print("save it (keep CSV format), close it,")
        input("then press Enter here to continue... ")

    names, conditions = read_sheet(sheet)
    errors = check_names(names, info["samples"])
    if errors:
        for e in errors:
            log.error("%s (in %s)", e, sheet)
        log.error("Fix the file, or delete it to get fresh suggestions, and run again.")
        return 1

    tables = convert(folder, list(names.values()), file_map=names)
    for kind in ("protein", "peptide"):
        if tables[kind] is not None:
            path = out / f"{kind}.tsv"
            tables[kind].to_csv(path, sep="\t", index=False, na_rep="")
            log.info("Wrote %s (%s rows)", path, f"{len(tables[kind]):,}")
    design = out / DESIGN
    write_experiment_design(design, list(names.values()), conditions)
    log.info("Wrote %s", design)
    if not all(conditions.get(n) for n in names.values()):
        log.warning(
            "Some samples have no condition: fill them in %s (or %s) before uploading.",
            DESIGN,
            SHEET,
        )
    print("\nDone. Upload the .tsv files in md_format to Mass Dynamics as 'MD Format',")
    print(f"with {DESIGN} as the experiment design.")
    print(f"If anything looks wrong, send us {log_file.name} from that folder.")
    return 0


def main() -> None:
    try:
        code = run()
    except ValueError as e:
        logging.getLogger("app").error("%s", e)
        code = 1
    except Exception:
        logging.getLogger("app").exception("Unexpected error")
        code = 1
    input("\nPress Enter to close.")
    sys.exit(code)


if __name__ == "__main__":
    main()
