# Synthetic test data (made up, no real measurements)

Hand-written files in Proteome Discoverer's exact text layout (tab-separated, fields
double-quoted, CRLF), used to test rules that the public PRIDE cuts do not cover. Accessions
(`SYN...`), genes, sequences and values are invented.

**SYN_LFQ** (label-free, 3 samples, Study Information export):
- Gene Symbol list `GENA; GENB` → `GENA;GENB`; `GN=` fallback; accession fallback.
- Values `0`, `n/a`, `-5`, `" 2000 "` (spaces); empty cells.
- Found values `Low`, `Medium`, `" Peak Found"`, `Not Found`, `n/a`.
- A candidate (non-master) row that must be dropped.
- Scaled and Normalized columns next to raw (raw by default, Normalized on request).
- Peptides: carbamidomethyl; N-terminal Acetyl plus a scored oxidation `M1(85.5)`; an
  unplaced `Deamidated [N/Q]` (left out); a shared peptide; a peptide whose master `SYN999`
  is absent (placeholder protein); a peptide with no values.
- Per-sample `Local q-Value` columns; both `q-Value` and `Qvality q-value` present
  (first listed wins).
- Study Information: `F2` has an empty Sample Identifier → raw file name `run_B`.
- An Input Files export that must be ignored.

**SYN_TMT** (single plex, 3 channels, design CSV):
- Design lists channel `135`, header says `135N` (must match).
- A rejected master row (dropped); a zero and an empty value.
- A ratio column next to the abundances (ignored).
- A TMT Peptide Groups file (ignored: protein-only for TMT).
