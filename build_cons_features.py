"""Per-region conservation features from finished batch runs (read-only)."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from conservation import pdb_residues, query_row, read_hom, residue_scores


def region_cons(cells, region, atom_res, res_score, prot_mean):
    tet = np.asarray(cells, int)[np.asarray(region["tetra_indices"], int)]
    res = np.unique(atom_res[np.unique(tet)])
    v = res_score[res]
    v = v[~np.isnan(v)]
    row = {"region_id": region["region_id"]}
    if v.size == 0:
        row.update(cons_mean=np.nan, cons_max=np.nan, cons_top3=np.nan, cons_rel=np.nan)
    else:
        row.update(cons_mean=float(v.mean()), cons_max=float(v.max()),
                   cons_top3=float(np.sort(v)[-3:].mean()), cons_rel=float(v.mean() - prot_mean))
    return row


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--batch-dir", default=r".\output_batch\coach420_full_se")
    ap.add_argument("--pdb-dir", default=r"C:\data\coach420")
    ap.add_argument("--cons-dir", default=r"C:\data\coach420\conservation\e5i1\scores")
    ap.add_argument("--out", default=r".\output_batch\regions_se")
    args = ap.parse_args(argv)
    stems = {p.stem.lower(): p.stem for p in Path(args.pdb_dir).glob("*.pdb")}
    rows, skipped = [], []
    for sp in sorted(Path(args.batch_dir).glob("*/batch_status.json")):
        st = json.loads(sp.read_text(encoding="utf-8"))
        if st.get("status") != "ok":
            continue
        pdb = st["pdb"]
        stem = stems[pdb]
        hom = Path(args.cons_dir) / (stem + stem[-1] + ".pdb.seq.fasta.hom.gz")
        if not hom.is_file():
            skipped.append(pdb)
            continue
        seq, atom_res = pdb_residues((sp.parent / (pdb + "_clean.pdb")).read_text(encoding="utf-8", errors="replace"))
        scores, cols = read_hom(hom)
        j = query_row(cols, seq)
        n_atoms = json.loads(Path(st["manifest"]).read_text(encoding="utf-8-sig"))["n_atoms"]
        if j is None or len(atom_res) != n_atoms:
            skipped.append(pdb)
            continue
        res_score = residue_scores(scores, cols, j)
        prot_mean = float(np.nanmean(res_score)) if np.isfinite(res_score).any() else 0.0
        cells = np.asarray(json.loads(Path(st["complex"]).read_text(encoding="utf-8-sig"))["cells_idx"], int)
        for r in json.loads(Path(st["results"]).read_text(encoding="utf-8-sig"))["regions"]:
            if len(r.get("tetra_indices", [])) > 0:
                row = region_cons(cells, r, atom_res, res_score, prot_mean)
                row["pdb"] = pdb
                rows.append(row)
    df = pd.DataFrame(rows)
    cols_out = ["pdb", "region_id", "cons_mean", "cons_max", "cons_top3", "cons_rel"]
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    df[cols_out].to_csv(out / "batch_cons.csv", index=False)
    print(json.dumps({"proteins": int(df["pdb"].nunique()), "regions": int(len(df)),
                      "regions_without_score": int(df["cons_mean"].isna().sum()), "skipped": len(skipped)}, indent=2))


if __name__ == "__main__":
    main()
