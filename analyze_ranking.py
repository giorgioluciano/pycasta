"""Evaluate pre-declared ranking rules on exported regions, one COACH420 split at a time."""
import argparse
import sys
from pathlib import Path

import pandas as pd

from export_regions import split_of

RULES = {
    "tetvol_all": (lambda d: d, "tetvol"),
    "tetvol_noncavity": (lambda d: d[d["classification"] != "cavity"], "tetvol"),
    "tetvol_pocket": (lambda d: d[d["classification"] == "pocket"], "tetvol"),
    "lining_noncavity": (lambda d: d[d["classification"] != "cavity"], "n_lining_atoms"),
}


def ranks_for(rule_filter, key, reg, dca, threshold):
    r = rule_filter(reg).sort_values(["pdb", key, "region_id"], ascending=[True, False, True]).copy()
    r["pos"] = r.groupby("pdb").cumcount() + 1
    m = dca.merge(r[["pdb", "region_id", "pos"]], on=["pdb", "region_id"])
    m = m[m["dca_A"] <= threshold]
    return m.groupby(["pdb", "ligand"])["pos"].min().rename("rank").reset_index()


def topn_row(name, ranked, lig):
    k = lig.merge(ranked, on=["pdb", "ligand"], how="left")
    n = len(k)
    row = {"method": name, "ligands": n}
    for t in (1, 3, 5):
        row["top%d" % t] = round(float((k["rank"] <= t).sum()) / n, 4)
    row["found_any"] = round(float(k["rank"].notna().sum()) / n, 4)
    return row


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--split", choices=["dev", "test"], default="dev")
    ap.add_argument("--rule", action="append", choices=sorted(RULES))
    ap.add_argument("--threshold", type=float, default=4.0)
    ap.add_argument("--batch-dir", default=r".\output_batch\coach420_full_se")
    ap.add_argument("--regions-dir", default=r".\output_batch\regions_se")
    ap.add_argument("--p2rank-dir", default=r".\output_batch\ext_p2rank_full")
    args = ap.parse_args(argv)
    if args.split == "test" and (not args.rule or len(args.rule) != 1):
        sys.exit("test split: name exactly one --rule, decided on dev first")
    rdir = Path(args.regions_dir)
    reg = pd.read_csv(rdir / "batch_regions.csv", dtype={"pdb": str})
    dca = pd.read_csv(rdir / "batch_region_dca.csv", dtype={"pdb": str})
    lig = pd.read_csv(Path(args.batch_dir) / "batch_ligands.csv", dtype={"pdb": str})
    lig = lig[lig["run_status"] == "ok"][["pdb", "ligand"]].copy()
    lig["pdb"] = lig["pdb"].str.lower()
    keep = lig["pdb"].map(split_of) == args.split
    lig = lig[keep]
    reg = reg[reg["split"] == args.split]
    dca = dca[dca["pdb"].isin(set(reg["pdb"]))]
    rows = []
    for name in (args.rule or sorted(RULES)):
        f, key = RULES[name]
        rows.append(topn_row(name, ranks_for(f, key, reg, dca, args.threshold), lig))
    p2 = pd.read_csv(Path(args.p2rank_dir) / "method_ligands.csv", dtype={"pdb": str})
    p2["pdb"] = p2["pdb"].str.lower()
    col = [c for c in p2.columns if c.startswith("rank_")][0]
    rows.append(topn_row("p2rank", p2[["pdb", "ligand", col]].rename(columns={col: "rank"}), lig))
    table = pd.DataFrame(rows)
    print("split=%s threshold=%.1f A" % (args.split, args.threshold))
    print(table.to_string(index=False))
    table.to_csv(rdir / ("ranking_%s.csv" % args.split), index=False)
    hit = dca[dca["dca_A"] <= args.threshold].merge(reg[["pdb", "region_id", "classification"]], on=["pdb", "region_id"])
    per = hit.groupby(["pdb", "ligand"])["classification"].agg(frozenset).rename("cls").reset_index()
    k = lig.merge(per, on=["pdb", "ligand"], how="left")
    has = k["cls"].map(lambda s: isinstance(s, frozenset))
    non = k["cls"].map(lambda s: isinstance(s, frozenset) and bool(s - {"cavity"}))
    print("\nligands: %d | any region within threshold: %d | non-cavity region: %d | only cavities: %d"
          % (len(k), int(has.sum()), int(non.sum()), int((has & ~non).sum())))


if __name__ == "__main__":
    main()
