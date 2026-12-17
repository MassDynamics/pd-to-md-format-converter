# pd-to-md-format-converter (Beta)

Converts **Proteome Discoverer (PD)** text exports into **Mass Dynamics MD Format**: a protein
table and a peptide table, long format (one row per entity per sample), linked by
`ProteinGroupId`. The rules are in [`docs/spec.md`](docs/spec.md).

> **Beta (pre-release), v0.1.4b3.** You can start using it, but we are still verifying some
> things, so please check your results and let us know if you find any issues.

## Before you convert: filter in Proteome Discoverer

The proteins and peptides you get depend on your PD output, so make filtering decisions in PD
before you export. For example, in PD you can:

- filter proteins and peptides by quality (such as FDR confidence);
- filter proteins and peptides by missing values;
- remove proteins with just one peptide;
- remove contaminants.

Export the Proteins and Peptide Groups tables from the same PD results, with matching filters.
Otherwise peptides can refer to proteins that are missing from the Proteins export.

The converter takes the final export and writes it directly in MD Format. It does not filter by
quality, missing values, number of peptides or contaminants, and it does not impute or normalise.

A few fixed format rules always apply:

- only PD master proteins are kept;
- peptides with a modification that PD could not place on an exact position are left out;
- values that are empty, zero, negative or text become missing (`Imputed = 1`);
- proteins that peptides refer to but the Proteins export lacks are added with missing values
  ([details](#proteins-missing-from-the-proteins-export));
- for TMT, only the protein table is written.

```
PD export folder (Proteins.txt, PeptideGroups.txt, StudyInformation.txt or design.csv)
        │
        ▼
convert(input_dir, sample_names, quantity="raw")
        ──► {"protein": DataFrame, "peptide": DataFrame | None}   (pure: writes nothing)
        │
        └─ CLI writes protein.tsv / peptide.tsv / experiment_design.csv for a manual "MD Format" upload
```

## What it supports

| | Supported | Not supported |
|---|---|---|
| Input files | PD text exports: Proteins (required), Peptide Groups or Peptide Sequence Groups, Study Information; or a design CSV / `file_map` | `.xlsx`, `.msf`, `.pdResult`, `.pdResultView`/`.msfView`, Protein Groups / PSMs tables |
| PD versions | tested on 2.4, 3.0, 3.1, 3.3 exports, DDA and DIA (CHIMERYS) | other versions have not been tested |
| Experiments | label-free (protein + peptide); single-plex TMT (protein only) | multi-plex TMT (rejected with a clear error), TMT peptides, iTRAQ, SILAC |
| Quantity | raw `Abundance` (default); `Abundances (Normalized)` with `--quantity normalized` | scaled, grouped, ratio columns (ratio-only exports are rejected) |
| Modifications | Carbamidomethyl, Oxidation, Deamidated, TMTpro, TMT6plex, Acetyl, Phospho, incl. N-terminal | C-terminal; unknown names stop with an error; peptides with sites PD could not place are left out and logged |
| Metadata | calc. pI, MW, coverage, counts, FDR/q-values, RT, per-sample Found in Sample and Local q-Value, PD modification text | localisation probabilities |

## Running it without Python experience

There are two ways to run it without scripting. You drag in a folder, edit the suggested sample
names and conditions in Excel, press Enter, and upload the files it writes: `protein.tsv` and
`peptide.tsv` as **MD Format**, and `experiment_design.csv` as the experiment design.

- **Windows or Apple silicon Mac, standalone:** a ZIP with its own Python and pandas. Nothing to
  install, no admin rights, no network access. Download it from
  [Releases](https://github.com/MassDynamics/pd-to-md-format-converter/releases).
- **Mac (or Windows with Python allowed):** [uv](https://docs.astral.sh/uv/) and one command.

`experiment_design.csv` carries the same sample names as the tables. Upload it as the experiment
design rather than typing the design in: Mass Dynamics links the tables to the design by
`sample_name`, and a design whose names differ from the tables makes the intensity step fail.
See [the experiment design](docs/running-the-converter.md#the-experiment-design).

Step-by-step instructions for both:
**[docs/running-the-converter.md](docs/running-the-converter.md)**.

## Usage

Install [uv](https://docs.astral.sh/uv/), download this repository, and run these commands from
its folder:

```bash
uv sync
uv run pd-to-md-format <input_dir> --samples samples.txt --out out/ [--quantity normalized]
```

- `input_dir`: one folder with the PD exports (and a `design.csv` with `pd_file_id`,
  `sample_name`, plus `tmt_channel` for TMT, if there is no Study Information export).
- `samples.txt`: one sample name per line, exactly as in the Mass Dynamics experiment design.
- The CLI also writes `experiment_design.csv` (`filename`, `sample_name`, `condition`) with the
  sample names already matching the tables. Fill in `condition` and use it as the experiment
  design: Mass Dynamics matches the tables' `SampleName` to the design's `sample_name`.
- Upload `protein.tsv` (and `peptide.tsv`) to Mass Dynamics as **MD Format**. With the raw
  default, run Mass Dynamics' normalisation step before comparisons: MD Format stores values
  as uploaded.

```python
from pd_to_md_format_converter import convert

tables = convert("path/to/export", ["S1", "S2", "S3"])
```

### Proteins missing from the Proteins export

A peptide's master protein can be absent from the Proteins export, for example when the export
was filtered. The converter keeps these peptides and adds a placeholder row per sample for each
such protein:

- `ProteinIntensity` is empty and `Imputed = 1` in every sample, so it counts as a missing value.
- `PlaceholderProtein = TRUE` (`FALSE` for every other protein).
- The peptides keep their own measured intensities.

The number added is logged. It can be large: in the public PXD065220 export, 724 of 3,492 proteins
are placeholders, each with one peptide.

### From Python: `detect()` and `file_map`

```python
from pd_to_md_format_converter import convert, detect

info = detect(input_dir)  # never raises for an ordinary folder
if info["is_pd_export"] and not info["problems"]:
    # info["labelling"] -> "lfq" | "tmt"; info["samples"] -> one row per PD sample:
    # {"file_id": "F1", "channel": None, "file_map_key": "F1", "proposed_name": "AT11"}
    file_map = {"F1": "Sample_A", "F2": "Sample_B"}  # one entry per info["samples"]
    tables = convert(input_dir, list(file_map.values()), file_map=file_map)
```

- `detect()` recognises a PD export from its column headers and proposes sample
  names. `proposed_name` comes from PD's Study Information export or a design CSV; failing
  that, from the labels in the Abundance headers (`Sample, r1, Pool-A` →
  `r1_Pool-A`, labels kept in PD's order). Header proposals are suggestions to confirm; `convert` never uses them
  on its own. `proposed_name_source` says which was used.
- Peptide tables: PD's **Peptide Groups** export gives modification-level peptides (and PTM
  sites in MD). **Peptide Sequence Groups** gives sequence-level peptides only, which `detect()`
  reports in `peptide_level` and `notes`. If both are exported, Peptide Groups is used.
- `file_map` sets the sample names directly: `{"F1": "Sample_A"}` for
  label-free, `{"F1:126": "Sample_A"}` for TMT. It replaces any Study Information or design CSV
  in the folder. See `docs/spec.md` sections 2b and 4.

## Tests

```bash
uv run pytest -q
```

Test data in `tests/data/` comes from public PRIDE datasets (CC0) listed in
[`tests/data/PROVENANCE.md`](tests/data/PROVENANCE.md), or is synthetic
(`tests/data/synthetic/`). Expected outputs are in `tests/golden/`.

## Licence

Apache License 2.0. See [`LICENSE`](LICENSE).
