"""PD modification text -> MD Format ModifiedSequence with UniMod codes.

PD writes modifications in a separate column, e.g.
    "1xCarbamidomethyl [C5]; 2xDeamidated [N2; N12]; 1xTMTpro [N-Term]"
    "1xOxidation [M2(100)]"            site with a localisation score (0-100)
    "1xDeamidated [N]" / "[N/Q]"       unplaced: no single position

Returns the parsed sites, including scores and unplaced ones, not only the final string.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

# Verified UniMod accessions. Extend only with IDs checked against unimod.org.
UNIMOD: dict[str, int] = {
    "Carbamidomethyl": 4,
    "Oxidation": 35,
    "Deamidated": 7,
    "TMTpro": 2016,
    "TMT6plex": 737,
    "Acetyl": 1,
    "Phospho": 21,
}

_TOKEN = re.compile(r"(\d+)x([^\[\];]+?)\s*\[([^\]]*)\]")
_PLACED = re.compile(r"^([A-Z])(\d+)(?:\(([\d.]+)\))?$")
_TERM = re.compile(r"^(N-Term|C-Term)(?:\(([\d.]+)\))?$")


@dataclass(frozen=True)
class Site:
    name: str
    residue: str | None  # None for termini
    position: int | None  # 1-based; 0 for N-term; None if unplaced
    score: float | None  # 0-100 as PD writes it, if given
    placed: bool
    raw: str


def stripped_sequence(annotated: str) -> str:
    """'[K].ADLINK.[S]' -> 'ADLINK'."""
    parts = annotated.split(".")
    seq = parts[1] if len(parts) >= 3 else annotated
    return re.sub(r"[^A-Za-z]", "", seq).upper()


def parse_sites(modifications: str) -> list[Site]:
    sites: list[Site] = []
    text = (modifications or "").strip()
    if not text:
        return sites
    tokens = _TOKEN.findall(text)
    if not tokens:
        raise ValueError(f"Cannot read modification text: {text!r}")
    for _count, name, inner in tokens:
        name = name.strip()
        for raw in (s.strip() for s in inner.split(";")):
            if not raw:
                continue
            if m := _PLACED.match(raw):
                score = float(m.group(3)) if m.group(3) else None
                sites.append(Site(name, m.group(1), int(m.group(2)), score, True, raw))
            elif m := _TERM.match(raw):
                score = float(m.group(2)) if m.group(2) else None
                pos = 0 if m.group(1) == "N-Term" else None
                sites.append(Site(name, None, pos, score, m.group(1) == "N-Term", raw))
                if m.group(1) == "C-Term":
                    raise ValueError(
                        f"C-terminal modification {name!r} is not supported ({text!r})."
                    )
            else:
                sites.append(Site(name, None, None, None, False, raw))
    return sites


def unknown_names(sites: list[Site]) -> set[str]:
    return {s.name for s in sites if s.name not in UNIMOD}


def modified_sequence(seq: str, sites: list[Site]) -> str:
    """Build e.g. '(UniMod:2016)AAAC(UniMod:4)K(UniMod:2016)'. All sites must be placed."""
    nterm: list[str] = []
    after: dict[int, list[str]] = {}
    for s in sites:
        if not s.placed:
            raise ValueError(f"Unplaced modification {s.name} [{s.raw}] on {seq}")
        code = f"(UniMod:{UNIMOD[s.name]})"
        if s.position == 0:
            nterm.append(code)
            continue
        if not (1 <= s.position <= len(seq)) or seq[s.position - 1] != s.residue:
            raise ValueError(
                f"Modification site {s.residue}{s.position} does not match peptide {seq}"
            )
        after.setdefault(s.position, []).append(code)
    out = ["".join(nterm)]
    for i, aa in enumerate(seq, start=1):
        out.append(aa + "".join(after.get(i, [])))
    return "".join(out)
