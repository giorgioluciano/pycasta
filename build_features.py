"""Per-region chemistry and shape features from finished batch runs (read-only)."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

HYD = ("ALA", "VAL", "LEU", "ILE", "MET", "PRO", "PHE", "TRP", "CYS")
ARO = ("PHE", "TYR", "TRP", "HIS")
CHG = ("ARG", "LYS", "ASP", "GLU")
POL = ("SER", "THR", "ASN", "GLN")
BACK = ("N", "CA", "C", "O", "OXT")


def atom_flags(assignments):
    a = sorted(assignments, key=lambda x: x["index"])
    res = np.array([str(x["residue_name"]).strip() for x in a])
    name = np.array([str(x["atom_name"]).strip() for x in a])
    elem = np.array([str(x["element"]).strip().upper() for x in a])
    return {"frac_C": elem == "C", "frac_N": elem == "N", "frac_O": elem == "O", "frac_S": elem == "S",
            "frac_hydrophobic": np.isin(res, HYD), "frac_aromatic": np.isin(res, ARO),
            "frac_charged": np.isin(res, CHG), "frac_polar": np.isin(res, POL),
            "frac_backbone": np.isin(name, BACK)}


def region_features(cells, xyz, flags, region, centroid, rg):
    tet = np.asarray(cells, int)[np.asarray(region["tetra_indices"], int)]
    idx = np.unique(tet)
    pts = xyz[idx]
    row = {"region_id": region["region_id"]}
    for k, v in flags.items():
        row[k] = float(v[idx].mean())
    center = xyz[tet].reshape(-1, 3).mean(axis=0)
    if len(idx) >= 4:
        eig = np.sort(np.clip(np.linalg.eigvalsh(np.cov(pts.T)), 0, None))[::-1]
    else:
        eig = np.zeros(3)
    row["extent"] = float(np.sqrt(eig[0]))
    row["flat"] = float(eig[1] / eig[0]) if eig[0] > 0 else 0.0
    row["thin"] = float(eig[2] / eig[0]) if eig[0] > 0 else 0.0
    row["centre_burial"] = float(np.linalg.norm(center - centroid) / rg) if rg > 0 else 0.0
    return row


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--batch-dir", default=r".\output_batch\coach420_full_se")
    ap.add_argument("--out", default=r".\output_batch\regions_se")
    args = ap.parse_args(argv)
    rows, bad = [], []
    for sp in sorted(Path(args.batch_dir).glob("*/batch_status.json")):
        status = json.loads(sp.read_text(encoding="utf-8"))
        if status.get("status") != "ok":
            continue
        pdb = status["pdb"]
        cells = np.asarray(json.loads(Path(status["complex"]).read_text(encoding="utf-8-sig"))["cells_idx"], int)
        man = json.loads(Path(status["manifest"]).read_text(encoding="utf-8-sig"))
        xyz = np.asarray(man["coordinates"], float)
        assign = man["radius_assignment"]["assignments"]
        if len(assign) != len(xyz):
            bad.append(pdb)
            continue
        flags = atom_flags(assign)
        centroid = xyz.mean(axis=0)
        rg = float(np.sqrt(((xyz - centroid) ** 2).sum(axis=1).mean()))
        regions = json.loads(Path(status["results"]).read_text(encoding="utf-8-sig"))["regions"]
        for r in regions:
            if len(r.get("tetra_indices", [])) > 0:
                row = region_features(cells, xyz, flags, r, centroid, rg)
                row["pdb"] = pdb
                rows.append(row)
    df = pd.DataFrame(rows)
    cols = ["pdb", "region_id"] + [c for c in df.columns if c not in ("pdb", "region_id")]
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    df[cols].to_csv(out / "batch_features.csv", index=False)
    print(json.dumps({"proteins": int(df["pdb"].nunique()), "rows": int(len(df)), "skipped_atom_mismatch": bad}, indent=2))


if __name__ == "__main__":
    main()
