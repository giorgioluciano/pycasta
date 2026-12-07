r"""Merge a patch batch (re-run of failed proteins) into a main batch and recompute the ranking summary.
Usage (cmd, env pycasta):
  python merge_batches.py --main C:\data\pycasta2_coach420_se --patch C:\data\pycasta2_coach420_se_p_clean --out C:\data\pycasta2_coach420_merged
A protein is taken from --patch only if it is not 'ok' in --main and 'ok' in --patch. Nothing in the input folders is modified.
Success at top-k = rank is present and <= k; ok_runs = ligands of proteins with run_status 'ok'; all_ligands = every ligand row."""
import argparse, csv, json, sys
from pathlib import Path

KS = (1, 3, 5)
RANKS = {"support": "rank_support", "tetvol": "rank_tetvol"}


def read(path):
    with open(path, newline="", encoding="utf-8") as f:
        r = csv.DictReader(f)
        return r.fieldnames, list(r)


def summarize(runs, ligs):
    ok = {r["pdb"] for r in runs if r["status"] == "ok"}
    out = {"proteins_attempted": len(runs), "proteins_ok": len(ok), "ligands_total": len(ligs),
           "ligands_in_ok_runs": sum(1 for l in ligs if l["pdb"] in ok), "rankings": {}}
    for name, col in RANKS.items():
        d = {}
        for k in KS:
            hits_ok = sum(1 for l in ligs if l["pdb"] in ok and l[col].strip() and float(l[col]) <= k)
            hits_all = sum(1 for l in ligs if l[col].strip() and float(l[col]) <= k)
            d["top%d_ok_runs" % k] = hits_ok / out["ligands_in_ok_runs"] if out["ligands_in_ok_runs"] else None
            d["top%d_all_ligands" % k] = hits_all / out["ligands_total"] if out["ligands_total"] else None
        out["rankings"][name] = d
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--main", required=True)
    ap.add_argument("--patch", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    M, P, O = Path(a.main), Path(a.patch), Path(a.out)
    rh, mruns = read(M / "batch_runs.csv"); _, pruns = read(P / "batch_runs.csv")
    lh, mligs = read(M / "batch_ligands.csv"); _, pligs = read(P / "batch_ligands.csv")

    mstat = {r["pdb"]: r["status"] for r in mruns}
    take = sorted(r["pdb"] for r in pruns if r["status"] == "ok" and mstat.get(r["pdb"], "missing") != "ok")
    print("proteins taken from patch:", take)

    runs = [r for r in mruns if r["pdb"] not in take] + [r for r in pruns if r["pdb"] in take]
    ligs = [l for l in mligs if l["pdb"] not in take] + [l for l in pligs if l["pdb"] in take]

    mf = M / "batch_summary.json"
    if mf.exists():
        old, new = json.loads(mf.read_text(encoding="utf-8")), summarize(mruns, mligs)
        bad = [(n, k, old["rankings"][n][k], v) for n, d in new["rankings"].items() for k, v in d.items()
               if abs(old["rankings"][n][k] - v) > 1e-9]
        print("self-check on main summary:", "OK" if not bad and old["ligands_total"] == new["ligands_total"] else "MISMATCH %s" % bad)

    summ = summarize(runs, ligs)
    summ["settings"] = {"merged_from": [str(M), str(P)], "proteins_from_patch": take,
                        "note": "main: castp_protor_se; patch proteins: castp_protor_se_p (P = 1.82 A); recomputed by merge_batches.py"}
    O.mkdir(parents=True, exist_ok=True)
    for name, hdr, rows in (("batch_runs.csv", rh, runs), ("batch_ligands.csv", lh, ligs)):
        with open(O / name, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=hdr); w.writeheader(); w.writerows(rows)
    (O / "batch_summary.json").write_text(json.dumps(summ, indent=2), encoding="utf-8")
    print(json.dumps(summ["rankings"], indent=1)); print({k: summ[k] for k in list(summ)[:4]})


if __name__ == "__main__":
    sys.exit(main())
