# PXD059385 mini (label-free)

Source: PRIDE PXD059385, licence CC0 (public domain), checked 2026-10-27 via the PRIDE API.
Software: Proteome Discoverer 3.1.0.638 (from InputFiles.txt), label-free, Orbitrap Fusion.
Original files: AUSDCA_Proteins.txt, AUSDCA_PeptideGroups.txt, AUSDCA_StudyInformation.txt, AUSDCA_InputFiles.txt

Cut down to 5 proteins x 4 samples (F1, F2, F5, F7; non-contiguous on purpose), 11 peptides.
Rows and values are copied unchanged. Columns about the 6 dropped samples are removed.
Format kept as PD writes it: tab-separated, every field double-quoted, CRLF line endings.

Edge cases present in this cut:
- Shared peptide: [RK].IGVDPEK.[VD] maps to two master proteins, flagged Quan Info = NotUnique
- Same sequence with and without a modification: MDSTSLGVR vs MDSTSLGVR + 1xOxidation [M1]
- Carbamidomethyl: CPFQEDR 1xCarbamidomethyl [C1]
- Peptides with no values at all: Quan Info = NoQuanValues (2)
- Protein with partial missing values and "Peak Found" detections: Ds.00g028190_hypothetical
- Protein with no values in any kept sample: Ds.00g014460_DEAD/DEAH
- "Found in Sample" uses the literal text n/a for not found
- Empty abundance cells are written as ""

Gotchas found in the full file:
- Contaminant = True on all 1,430 proteins. A blanket "drop contaminants" rule would delete everything.
- No Gene Symbol column in this export (non-model organism). GeneNames needs a fallback.
- No peptides whose master protein is missing from the protein table (real exports can have
  them), so the synthetic data covers that case.
