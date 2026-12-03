# PXD051554 mini (label-free, 3 KO vs 3 WT)
Source: PRIDE PXD051554, CC0 (checked 2026-10-27). PD 2.4, Q Exactive HF, label-free. Human.
Original: QE_LFQ_Search_Proteins.txt, QE_LFQ_Search_PeptideGroups.txt, QE_LFQ_Labelling-Scheme.xlsx
Cut: 6 proteins, 15 peptides, 6 samples F1 F2 F3 (ARID1A_KO Rep2-4) and F4 F6 F7 (ARID1A_WT Rep1, Rep2, Rep4). F5 skipped on purpose.
Sample mapping: PXD051554_mini_design.csv, built from the authors' labelling sheet (no Study Information export in this project, so this tests the design-CSV fallback).
Edge cases: shared NotUnique peptides; same sequence with and without Oxidation; Deamidated with NO position ("1xDeamidated [N]"); two NoQuanValues peptides; protein with no values (P68133); proteins with partial missing values.
