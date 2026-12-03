# PXD058239 mini (TMTpro 18-plex, 3 WT vs 3 Tumour)
Source: PRIDE PXD058239, CC0 (checked 2026-10-27). PD 3.0, TMTpro 18-plex, single plex (F1), mouse CSF.
Original: 18102024_Ascend_CSF_Proteins.txt, 18102024_Ascend_CSF_PeptideGroups.txt, Labelling-Scheme_18plex_TMTpro_CSF.xlsx
Cut: 5 proteins, 12 peptides, channels 126 127N 127C (WT_1-3) and 131N 131C 132N (Tumour_1-3).
Quantity columns: "Abundance: F1: <channel>, Sample" (reporter abundances). The export has NO ratio columns.
Sample mapping: PXD058239_mini_design.csv keyed by pd_file_id + tmt_channel, from the authors' labelling sheet.
Edge cases: TMTpro on N-term ("1xTMTpro [N-Term]"); Deamidated with ambiguous residue ("[N/Q]") and no position ("[N]"); shared NotUnique peptides; NoQuanValues peptide; a rejected master row (P05213, IsMasterProteinRejected) that is dropped. This set does NOT test an all-missing protein.
Gotchas: the labelling sheet calls the last channel "135" but PD headers say "135N". The PRIDE SDRF wrongly labels this as label-free, so the SDRF must not be trusted for design.
