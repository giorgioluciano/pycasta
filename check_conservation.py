"""Check how many COACH420 proteins can be mapped to their conservation scores (read-only)."""
import argparse
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

from conservation import pdb_residues, query_row, read_hom, residue_scores


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--batch-dir", default=r".\output_batch\coach420_full_se")
    ap.add_argument("--pdb-dir", default=r"C:\data\coach420")
    ap.add_argument("--cons-dir", default=r"C:\data\coach420\conservation\e5i1\scores")
    ap.add_argument("--out", default=r".\output_batch\regions_se\conservation_check.csv")
    args = ap.parse_args(argv)
    stems = {p.stem.lower(): p.stem for p in Path(args.pdb_dir).glob("*.pdb")}
    rows = []
    for sp in sorted(Path(args.batch_dir).glob("*/batch_status.json")):
        st = json.loads(sp.read_text(encoding="utf-8"))
        if st.get("status") != "ok":
            continue
        pdb = st["pdb"]
        stem = stems[pdb]
        hom = Path(args.cons_dir) / (stem + stem[-1] + ".pdb.seq.fasta.hom.gz")
        row = {"pdb": pdb, "state": "ok", "n_res": 0, "n_cols": 0, "nan_frac": ""}
        seq, _ = pdb_residues((sp.parent / (pdb + "_clean.pdb")).read_text(encoding="utf-8", errors="replace"))
        row["n_res"] = len(seq)
        if not hom.is_file():
            row["state"] = "no_hom_file"
        else:
            scores, cols = read_hom(hom)
            row["n_cols"] = len(cols)
            j = query_row(cols, seq)
            if j is None:
                row["state"] = "no_match"
            else:
                row["nan_frac"] = round(float(np.isnan(residue_scores(scores, cols, j)).mean()), 4)
        rows.append(row)
    df = pd.DataFrame(rows)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.out, index=False)
    print(json.dumps({"proteins": len(df), "states": dict(Counter(df["state"])),
                      "first_no_match": df[df["state"] == "no_match"]["pdb"].head(10).tolist(),
                      "first_no_file": df[df["state"] == "no_hom_file"]["pdb"].head(10).tolist()}, indent=2))


if __name__ == "__main__":
    main()
