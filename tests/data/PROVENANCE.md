# Test data provenance

Every folder here holds a small cut of a **public** PRIDE dataset, licence **CC0** (public
domain), checked via the PRIDE API on 2026-10-27. Rows and values are copied unchanged; only
columns about dropped samples are removed. Each folder's README lists the edge cases it holds.

| Folder | PRIDE | PD | Type | Samples kept | Design source |
|---|---|---|---|---|---|
| PXD051554 | https://www.ebi.ac.uk/pride/archive/projects/PXD051554 | 2.4 | label-free | 3 ARID1A KO, 3 WT | authors' labelling sheet → design CSV |
| PXD058239 | https://www.ebi.ac.uk/pride/archive/projects/PXD058239 | 3.0 | TMTpro 18-plex, 1 plex | 3 WT, 3 Tumour channels | authors' labelling sheet → design CSV |
| PXD059385 | https://www.ebi.ac.uk/pride/archive/projects/PXD059385 | 3.1 | label-free | F1, F2, F5, F7 | PD Study Information export |

`synthetic/` holds made-up files in PD's layout (no real measurements); see its README.
