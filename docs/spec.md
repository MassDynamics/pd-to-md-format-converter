# Spec: Proteome Discoverer text export → MD Format

## 1. Goal

Turn a PD Proteins export and Peptide Groups export into an MD Format **protein table** and
**peptide table** that are linked in Mass Dynamics through `ProteinGroupId`. Both tables are long
format: one row per entity per sample, full matrix (every entity × every sample).

## 2. Inputs and file detection

- Tab-separated `.txt`, as written by PD: header row, fields double-quoted, CRLF or LF.
- **Proteins file**: header has `Accession` and at least one `Abundance` or
  `Abundances (Normalized)` column, and no `Annotated Sequence`.
- **Peptide file** (optional): header has `Annotated Sequence` and `Master Protein Accessions`.
  Two PD tables qualify:
  - **Peptide Groups** (has a `Modifications` column): one row per modified form.
  - **Peptide Sequence Groups** (no `Modifications` column): one row per amino-acid sequence,
    modified forms merged. `ModifiedSequence` is then the plain sequence and no PTM sites
    reach MD. This is logged and reported by `detect()`.
  If both are present, Peptide Groups is used and the Sequence Groups file is ignored (logged).
  Two files of the same kind → `ValueError`.
- **Study Information file** (optional): header has `Study File ID` and `Sample`. PD's Input
  Files export (`Study File ID`, `File Name`, `Instrument Name`, no `Sample`) is not a Study
  Information file and is ignored.
- Zero or more than one Proteins file, or more than one Study Information or design file →
  `ValueError`.
- Columns are found by header pattern, never by position. Column count varies with sample count
  and export settings.
- Cell values are trimmed of leading and trailing spaces before use (PD sometimes writes
  `" Peak Found"` or `" 21912.89"`).

### Raw abundance header patterns

| Style | Example |
|---|---|
| PD 3.x label-free | `Abundance: F1: Sample` |
| PD 3.x with study factors | `Abundance: F1: Sample, Sham-IPSI-18m` |
| PD 2.x / no colons | `Abundance F44 Sample A control BirdA` |
| TMT | `Abundance: F1: 126, Sample` |

Rule: the header starts with the word `Abundance` (singular), then an `F<n>` file ID, then an
optional TMT channel, then the sample-type word and optional factors.
Never used: `Abundances (Scaled)`, `Abundances (Grouped)`, `Abundance Ratio`,
`Abundances Count`. `Abundances (Normalized)` columns (same layout, e.g.
`Abundances (Normalized): F1: Sample`) are used only with `quantity="normalized"` (section 3).
If the only quantity columns are ratios → `ValueError` asking for a re-export with the Abundance
columns.

## 2b. detect(input_dir)

A second public function recognises a PD export and proposes sample names before converting. It reads headers and the small mapping files only, never
raises for an ordinary folder, and returns a JSON-friendly dict:

| Key | Value |
|---|---|
| `is_pd_export` | `True` if exactly one Proteins export is found and no file-detection error occurs |
| `reason` | why not, when `is_pd_export` is `False` (e.g. "No PD Proteins export found"); else `None` |
| `labelling` | `"tmt"` if any quantity column has a channel, else `"lfq"` |
| `quantity_types` | which of `"raw"`, `"normalized"` are present |
| `samples` | one entry per raw quantity column, in header order: `{"file_id", "channel", "file_map_key", "proposed_name"}`; `proposed_name` comes from Study Information or a design CSV when present, else `None` |
| `has_peptides` | a Peptide Groups export is present |
| `produces_peptide_table` | `has_peptides` and label-free |
| `peptide_level` | `"modified"` (Peptide Groups), `"sequence"` (Peptide Sequence Groups), or `None` |
| `files` | file names found per kind (`proteins`, `peptides`, `study_information`, `design`) |
| `problems` | list of plain-language issues that would stop `convert`, e.g. ratio-only export, or multi-plex TMT (TMT channels under more than one PD file ID) |
| `notes` | non-blocking information, e.g. sequence-level peptides (no PTMs), names proposed from headers |
| `proposed_name_source` | `"study_information"`, `"design"`, `"headers"` or `None` |

`file_map_key` is the exact key to use in `convert(..., file_map=...)`.

**Names proposed from headers.** When there is no Study Information export or design CSV,
`proposed_name` is built from the labels PD appends after the sample-type word in the raw
Abundance header: `Abundance: F28: Sample, r1, Pool-A` → labels `r1`, `Pool-A`.
The proposal is the labels in the order PD writes them, joined with `_` (`r1_Pool-A`). No
label is assumed to be a replicate or a sample name, because PD orders these labels by the
study factors each user sets up. Characters other than letters, digits, `-`, `_`
and `.` become `_`. If any proposal is empty or two proposals are equal, the PD file ID (and
channel) is appended to every proposal (`r1_Pool-A_F28`). Header proposals are
suggestions for the user to confirm; `convert` never uses them on its own (it needs
`file_map`, Study Information or a design CSV). The problem "No sample names found" is then
replaced by a note that names were proposed from headers.

## 3. Value scale and cleaning

- Default: raw `Abundance` values, linear scale, used as-is.
- Option `quantity="normalized"` (CLI `--quantity normalized`): use PD's
  `Abundances (Normalized)` columns instead, for users who chose a normalisation in PD. If
  they are not in the export → `ValueError` saying so. Never falls back silently.
- The choice is written to every row as metadata column `PD_QuantityType` (`raw` or
  `normalized`) so a dataset always shows which it holds.
- Scaled columns are row-scaled display values and are never used.
- Empty, `NaN`, `0`, text (e.g. `n/a`), or negative → missing, `Imputed = 1`. Each kind is
  counted and logged.
- `Imputed = 0` only where a positive value exists. No imputation is done.
- `Imputed` follows the selected quantity column only. `Found in Sample` flags never change
  it (a `High` flag with no value is still missing).

## 4. Sample mapping

A sample is identified by its PD file ID (`F1`), plus the TMT channel (`126`) for TMT.

0. If the caller passes `file_map` (a dict), it is used and any Study Information or design
   CSV in the folder is ignored for mapping. Keys are the PD file ID for label-free (`"F1"`)
   and file ID plus channel for TMT (`"F1:126"`; a space or comma separator is also accepted).
   Values are sample names. A TMT key without a channel, or a label-free key with one →
   `ValueError`.
1. Otherwise, if a Study Information export is present (label-free only), map `Study File ID` → sample
   name using its `Sample Identifier` column. If that is empty, use the raw file name from
   `File Name` without folders and extension (`E:\x\AT11.raw` → `AT11`). Rows with an empty
   `Study File ID` are ignored.
2. Otherwise a design CSV is required with columns `pd_file_id`, `sample_name` and, for TMT,
   `tmt_channel`.
3. Every mapped sample name must be in `sample_names`, and every name in `sample_names` must map
   to a quantity column. Otherwise `ValueError` listing the mismatches.
4. TMT channel names are compared after normalising a bare `135` to `135N`.

## 5. Protein table

Rows: only `Master == IsMasterProtein`. Candidate and rejected rows are dropped (count logged).

| MD column | Source | Rule |
|---|---|---|
| ProteinGroupId | derived | integer 1..N in order of `Accession` (sorted), stable for a given input |
| ProteinGroup | `Accession` | as-is |
| ProteinIds | `Accession` | as-is |
| GeneNames | `Gene Symbol` | as-is; if absent or empty, `GN=` value from `Description`; else `Accession` |
| Description | `Description` | as-is |
| SampleName | section 4 | |
| ProteinIntensity | raw abundance | section 3 |
| Imputed | derived | section 3 |

- Proteins with no value in any sample are **kept** (all rows `Imputed = 1`).
- Contaminants are **not** filtered. `Contaminant`, if exported, is carried as metadata.
- **Placeholder proteins**: an accession that is a master protein of a peptide kept after the
  section 7 rules, but is absent
  from the protein table gets a protein row: ProteinGroup = ProteinIds = GeneNames = the
  accession, Description empty, all intensities missing (`Imputed = 1`),
  `PlaceholderProtein = TRUE`. All other proteins have `PlaceholderProtein = FALSE`.

- GeneNames: a `Gene Symbol` list such as `H4C1; H4C11` is written `H4C1;H4C11`.

Protein metadata, copied as text exactly as exported, only when the source column exists
(if two sources map to the same name, the first listed wins):

| PD column | Output column |
|---|---|
| `calc. pI` | CalcPI |
| `MW [kDa]` | MW_kDa |
| `Coverage [%]` | CoveragePct |
| `# Peptides` | NPeptides |
| `# Unique Peptides` | NUniquePeptides |
| `# PSMs` | NPSMs |
| `Protein FDR Confidence: Combined` | ProteinFDRConfidence |
| `Protein Group FDR Confidence: Combined` | ProteinGroupFDRConfidence |
| `Exp. q-value: Combined` | ProteinQValue |
| `Exp. Protein q-value: Combined` | ProteinQValue |
| `Exp. Protein Group q-value: Combined` | ProteinGroupQValue |
| `Contaminant` | Contaminant |

Placeholder proteins have these metadata columns empty.

## 6. Peptide table

| MD column | Source | Rule |
|---|---|---|
| StrippedSequence | `Annotated Sequence` | text between the flank dots, upper case: `[K].ADLINK.[S]` → `ADLINK` |
| ModifiedSequence | sequence + `Modifications` | section 7 |
| ProteinGroup | first accession in `Master Protein Accessions` | split on `; ` |
| ProteinGroupId | lookup of ProteinGroup in the protein table | must exist (placeholders included) |
| Unique | derived | `TRUE` if one master protein, else `FALSE` |
| OtherProteinGroupIds | remaining master accessions | their ProteinGroupIds, `;`-joined |
| GeneNames, Description, ProteinIds | linked protein | |
| SampleName / PeptideIntensity / Imputed | as protein | |

`Unique` is always written.
Peptides with no value in any sample are kept. Shared (`NotUnique`) peptides are kept.

Peptide metadata, copied as text exactly as exported, only when the source column exists
(if two sources map to the same name, the first listed wins). `<engine>` is the search-engine name
PD writes (e.g. `CHIMERYS`, `Sequest HT`, `Mascot`), with characters other than letters, digits,
`-` and `.` replaced by `_` (`Sequest HT` → `PSMQValue_Sequest_HT`); engines keep header order:

| PD column | Output column |
|---|---|
| `Top Apex RT [min]` | TopApexRT_min |
| `q-Value` | QValue |
| `PEP` | PEP |
| `Qvality q-value` (PD 2.x) | QValue |
| `Qvality PEP` (PD 2.x) | PEP |
| `Confidence` | Confidence |
| `PSM q-Value (by Search Engine): <engine>` | PSMQValue_<engine> (one per search engine, any engine) |
| `PSM PEP (by Search Engine): <engine>` | PSMPEP_<engine> |
| `# Missed Cleavages` | NMissedCleavages |
| `# PSMs` | NPSMs |
| `Quan Info` | QuanInfo |
| `Modifications (all possible sites)` | PD_ModificationsAllSites |
| `q-Value (Best File-Local)` | QValueBestFileLocal |
| `Modifications` | PD_Modifications (always written; empty if no modifications) |

## 7. Modifications → ModifiedSequence

PD writes modifications in a separate column: `NxName [site; site]`, several joined by `; `.
A site is `<residue><1-based position>`, optionally with a score `M2(100)`, or `N-Term`/`C-Term`.

- Each placed modification is written as `(UniMod:<id>)` straight after its residue.
- N-terminal modifications are written before the first residue:
  `(UniMod:2016)AAAAAAALQAK(UniMod:2016)`.
- Fixed and label modifications are written like any other (Carbamidomethyl, TMTpro on every
  site where PD reports them).
- UniMod table (extend only with verified IDs): Carbamidomethyl 4, Oxidation 35,
  Deamidated 7, TMTpro 2016, TMT6plex 737, Acetyl 1, Phospho 21.
- An unknown modification name → `ValueError` naming it.
- **Unplaced** sites (`[N]`, `[N/Q]`: no single position): the peptide is left out and
  counted. MD Format treats every site as certain, and dropping only the
  modification creates duplicate ModifiedSequence values.
- **Site scores** (`M2(100)`, 0 to 100): not used in `ModifiedSequence`, because MD Format has no
  probability field. The score stays in `PD_Modifications`.
- Note: MD Format still builds PTM tables from these UniMod codes, with every site at
  probability 1. Only sites PD placed exactly are written.
- Several modifications on the same residue are written in the order PD lists them.
- `ModifiedSequence` must be unique per peptide row. A duplicate → `ValueError`.

## 8. Per-sample detection flags

`Found in Sample: F<n>: ...` holds `High` (identified in that run), `Peak Found` (feature matched
from another run, similar to match-between-runs) or `n/a`/empty (not found).

- Kept as one metadata column per sample: `Found_<SampleName>`. Values `High`, `Medium`,
  `Low` and `Peak Found` are kept as-is; anything else (`n/a`, empty, `Not Found`) becomes
  `Not Found`. Placeholder proteins get `Not Found`. The values are constant per entity, so
  the MD rule holds.
- Plus counts over those columns: `NSamplesHigh` (= `High`), `NSamplesPeakFound`
  (= `Peak Found`). Only written when the export has `Found in Sample` columns.
- `Peak Found` values are measured: `Imputed = 0`.
- Per-sample `Local q-Value: F<n>` (peptides) is kept the same way as `LocalQValue_<SampleName>`.

## 8b. Output layout

- Protein columns, in order: ProteinGroupId, ProteinGroup, ProteinIds, GeneNames,
  Description, SampleName, ProteinIntensity, Imputed, then protein metadata (table order),
  Found_<sample> columns (sample_names order), NSamplesHigh, NSamplesPeakFound,
  PlaceholderProtein, PD_QuantityType.
- Peptide columns, in order: ModifiedSequence, StrippedSequence, Unique, ProteinGroup,
  ProteinGroupId, OtherProteinGroupIds, ProteinIds, GeneNames, Description, SampleName,
  PeptideIntensity, Imputed, then peptide metadata (table order, PD_Modifications excluded),
  Found_<sample>, NSamplesHigh, NSamplesPeakFound, LocalQValue_<sample>, PD_Modifications,
  PD_QuantityType.
- Row order: protein by ProteinGroupId then sample_names order; peptide by ProteinGroupId,
  then ModifiedSequence (alphabetical), then sample_names order.
- Values: intensities as numbers, empty when missing; Imputed integer 0/1; Unique and
  PlaceholderProtein the text `TRUE`/`FALSE`; OtherProteinGroupIds empty when there are none;
  ProteinIds, GeneNames and Description on peptide rows copied from the linked protein.
- The CLI writes tab-separated `protein.tsv` and `peptide.tsv`, missing values as empty cells.

## 9. Validation (runs inside convert before returning)

Required columns present; rows = entities × samples with no duplicates; every SampleName in
`sample_names`; no negative intensities; `Imputed` is 0/1; `Imputed = 0` rows carry a positive
value; metadata single-valued per entity; `ProteinGroupId` integer; protein table has no
`ModifiedSequence`/`StrippedSequence`; every peptide `ProteinGroupId` exists in the protein
table; ModifiedSequence unique per peptide.

## 10. Scope

The converter writes MD Format protein and peptide tables, using only what MD Format supports.

TMT is **protein table only**. A TMT Peptide Groups file in `input_dir` is ignored with a log
message; `peptide` is returned as `None`.

**Multi-plex TMT is rejected, not converted.** If the TMT quantity columns span more than one
PD file ID (`F1: 126` ... `F2: 126`), `detect()` adds a problem and `convert()` raises
`ValueError`: reporter abundances from different plexes are not comparable without a bridge or
reference-channel normalisation, which this package does not do. Single-plex exports
(one file ID, fractions combined by PD) are unaffected.

Out of scope: `.xlsx`, `.pdResult`, `.msf` inputs; multi-plex TMT; precursor
level (not in MD Format); scaled and ratio columns; localisation probabilities.
