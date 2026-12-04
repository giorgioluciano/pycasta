"""Per-residue conservation (JS divergence, P2Rank COACH420 dataset) mapped onto a cleaned PDB (read-only)."""
import gzip
from pathlib import Path

import numpy as np

AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
       "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
       "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}


def read_hom(path):
    scores, cols = [], []
    with gzip.open(path, "rt") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 3:
                continue
            scores.append(float(parts[1]))
            cols.append(parts[2])
    return np.array(scores, float), cols


def pdb_residues(pdb_text):
    seen, order, atom_res = {}, [], []
    for line in pdb_text.splitlines():
        if not line.startswith("ATOM"):
            continue
        key = (line[21], line[22:26].strip(), line[26].strip())
        if key not in seen:
            seen[key] = len(order)
            order.append(AA3.get(line[17:20].strip(), "X"))
        atom_res.append(seen[key])
    return "".join(order), np.array(atom_res, int)


def query_row(cols, pdb_seq):
    if not cols:
        return None
    for j in range(len(cols[0])):
        if "".join(c[j] for c in cols).replace("-", "") == pdb_seq:
            return j
    return None


def residue_scores(scores, cols, row):
    idx = [i for i, c in enumerate(cols) if c[row] != "-"]
    s = scores[idx].astype(float).copy()
    s[s <= -999] = np.nan
    return s
