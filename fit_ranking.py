"""Pre-declared region-scoring models: grouped cross-validation on dev, one final run on test."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from analyze_ranking import RULES, ranks_for, topn_row
from export_regions import split_of

CLASSES = ("pocket", "cavity", "simple_connector", "multiple_connector")
CHEM = ["frac_C", "frac_N", "frac_O", "frac_S", "frac_hydrophobic", "frac_aromatic", "frac_charged",
        "frac_polar", "frac_backbone", "extent", "flat", "thin", "centre_burial"]
FEATS = (["log_tetvol", "log_lining", "n_mouths", "tetvol_rel", "vol_rank_frac", "log_n_regions", "vol_per_atom"]
         + ["cls_" + c for c in CLASSES] + CHEM)

CONS_FEATS = ["cons_mean", "cons_max", "cons_top3", "cons_rel", "has_cons"]

MODELS = {
    "logreg": lambda: make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=2000)),
    "gbm": lambda: HistGradientBoostingClassifier(max_depth=3, max_iter=150, learning_rate=0.05, random_state=0),
}


def add_features(df):
    d = df.copy()
    g = d.groupby("pdb")["tetvol"]
    d["log_tetvol"] = np.log1p(d["tetvol"])
    d["log_lining"] = np.log1p(d["n_lining_atoms"])
    d["tetvol_rel"] = d["tetvol"] / g.transform("max")
    d["vol_rank_frac"] = g.rank(ascending=False, method="first") / g.transform("count")
    d["log_n_regions"] = np.log(g.transform("count"))
    d["vol_per_atom"] = d["tetvol"] / d["n_lining_atoms"]
    for c in CLASSES:
        d["cls_" + c] = (d["classification"] == c).astype(float)
    return d


def ranks_from_scores(reg, scores, dca, threshold):
    r = reg[["pdb", "region_id"]].copy()
    r["score"] = np.asarray(scores, float)
    r = r.sort_values(["pdb", "score", "region_id"], ascending=[True, False, True])
    r["pos"] = r.groupby("pdb").cumcount() + 1
    m = dca.merge(r[["pdb", "region_id", "pos"]], on=["pdb", "region_id"])
    m = m[m["dca_A"] <= threshold]
    return m.groupby(["pdb", "ligand"])["pos"].min().rename("rank").reset_index()


def add_labels(reg, dca, threshold):
    pos = dca[dca["dca_A"] <= threshold][["pdb", "region_id"]].drop_duplicates()
    pos["y"] = 1
    out = reg.merge(pos, on=["pdb", "region_id"], how="left")
    out["y"] = out["y"].fillna(0).astype(int)
    return out


def oof_scores(reg, name, folds):
    X = reg[FEATS].to_numpy(float)
    y = reg["y"].to_numpy()
    s = np.zeros(len(reg))
    for tr, te in GroupKFold(n_splits=folds).split(X, y, groups=reg["pdb"]):
        m = MODELS[name]()
        m.fit(X[tr], y[tr])
        s[te] = m.predict_proba(X[te])[:, 1]
    return s


def p2_row(p2, ligs):
    col = [c for c in p2.columns if c.startswith("rank_")][0]
    return topn_row("p2rank", p2[["pdb", "ligand", col]].rename(columns={col: "rank"}), ligs)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--split", choices=["dev", "test"], default="dev")
    ap.add_argument("--model", action="append", choices=sorted(MODELS))
    ap.add_argument("--threshold", type=float, default=4.0)
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--cons", action="store_true")
    ap.add_argument("--batch-dir", default=r".\output_batch\coach420_full_se")
    ap.add_argument("--regions-dir", default=r".\output_batch\regions_se")
    ap.add_argument("--p2rank-dir", default=r".\output_batch\ext_p2rank_full")
    args = ap.parse_args(argv)
    if args.split == "test" and (not args.model or len(args.model) != 1):
        sys.exit("test split: name exactly one --model, decided on dev first")
    rdir = Path(args.regions_dir)
    reg = pd.read_csv(rdir / "batch_regions.csv", dtype={"pdb": str})
    feat = pd.read_csv(rdir / "batch_features.csv", dtype={"pdb": str})
    reg = add_features(reg.merge(feat, on=["pdb", "region_id"], how="left"))
    if args.cons:
        cons = pd.read_csv(rdir / "batch_cons.csv", dtype={"pdb": str})
        reg = reg.merge(cons, on=["pdb", "region_id"], how="left")
        reg["has_cons"] = reg["cons_mean"].notna().astype(float)
        for c in CONS_FEATS[:-1]:
            reg[c] = reg[c].fillna(reg.loc[reg["split"] == "dev", c].median())
        FEATS.extend(CONS_FEATS)
    if reg[FEATS].isna().any().any():
        sys.exit("missing feature values: " + ", ".join(c for c in FEATS if reg[c].isna().any()))
    dca = pd.read_csv(rdir / "batch_region_dca.csv", dtype={"pdb": str})
    reg = add_labels(reg, dca, args.threshold)
    lig = pd.read_csv(Path(args.batch_dir) / "batch_ligands.csv", dtype={"pdb": str})
    lig = lig[lig["run_status"] == "ok"][["pdb", "ligand"]].copy()
    lig["pdb"] = lig["pdb"].str.lower()
    p2 = pd.read_csv(Path(args.p2rank_dir) / "method_ligands.csv", dtype={"pdb": str})
    p2["pdb"] = p2["pdb"].str.lower()
    ligs = lig[lig["pdb"].map(split_of) == args.split]
    r = reg[reg["split"] == args.split].reset_index(drop=True)
    d = dca[dca["pdb"].isin(set(r["pdb"]))]
    thr = args.threshold
    rows = [topn_row("tetvol_all", ranks_for(*RULES["tetvol_all"], r, d, thr), ligs)]
    if args.split == "dev":
        for name in (args.model or sorted(MODELS)):
            rows.append(topn_row("cv_" + name, ranks_from_scores(r, oof_scores(r, name, args.folds), d, thr), ligs))
    else:
        name = args.model[0]
        dev = reg[reg["split"] == "dev"]
        m = MODELS[name]()
        m.fit(dev[FEATS].to_numpy(float), dev["y"].to_numpy())
        scores = m.predict_proba(r[FEATS].to_numpy(float))[:, 1]
        rows.append(topn_row("final_" + name, ranks_from_scores(r, scores, d, thr), ligs))
        log = rdir / "test_log.json"
        prev = json.loads(log.read_text(encoding="utf-8")) if log.is_file() else []
        prev.append({"model": name, "threshold": thr})
        log.write_text(json.dumps(prev, indent=1), encoding="utf-8")
        if len(prev) > 1:
            print("WARNING: test split evaluated %d times; further tuning on it is not valid" % len(prev))
    rows.append(p2_row(p2, ligs))
    table = pd.DataFrame(rows)
    print("split=%s threshold=%.1f A | regions=%d positive=%d (%.1f%%)"
          % (args.split, thr, len(r), int(r["y"].sum()), 100.0 * r["y"].mean()))
    print(table.to_string(index=False))
    table.to_csv(rdir / ("model_%s%s.csv" % (args.split, "_cons" if args.cons else "")), index=False)
    if args.split == "dev" and (not args.model or "logreg" in args.model):
        m = MODELS["logreg"]()
        m.fit(r[FEATS].to_numpy(float), r["y"].to_numpy())
        coef = pd.Series(m[-1].coef_[0], index=FEATS).sort_values()
        print("\nlogreg standardized coefficients (fit on all dev):")
        print(coef.round(3).to_string())


if __name__ == "__main__":
    main()
