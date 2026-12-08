"""Batch runner and ligand-based evaluation for the new PyCASTa pipeline.

For each PDB: run app.py pdb (resumable), optionally analytic_report.py, then score every pocket/cavity region against
the ligands found in the PDB file itself (HETATM groups): DCA = distance between the region centre and the closest
ligand atom (hit if <= threshold). Rankings compared: results.json order ("support"), sum of Delaunay tetrahedron
volumes ("tetvol", same formula as the old pycasta) and, when analytic_measures.json exists, exact free volume.
"""
import argparse
import csv
import json
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
WATER = {"HOH", "WAT", "DOD", "H2O"}
MODIFIED = {"MSE", "SEP", "TPO", "PTR", "CSO", "HYP", "MLY", "KCX", "LLP", "CME", "CSD", "PCA", "OCS", "SMC", "TPQ"}
ADDITIVES = {"SO4", "PO4", "GOL", "EDO", "PEG", "PGE", "PG4", "ACT", "ACE", "FMT", "DMS", "TRS", "MES", "EPE", "CIT",
             "TLA", "MPD", "MRD", "BME", "IMD", "NH4", "NO3", "SCN", "AZI", "CO3", "EOH", "IPA", "1PE", "P6G", "PE4",
             "PE8", "15P", "2PE", "HED"}


def parse_ligands(text, min_atoms=6, exclude=None):
    exclude = WATER | MODIFIED | ADDITIVES if exclude is None else exclude
    groups = {}
    for line in text.splitlines():
        if line.startswith("ENDMDL"):
            break
        if not line.startswith("HETATM") or len(line) < 54:
            continue
        res = line[17:20].strip()
        element = (line[76:78].strip() if len(line) >= 78 else "") or line[12:16].strip().lstrip("0123456789")[:1]
        if res in exclude or element.upper() in ("H", "D") or line[16] not in (" ", "A"):
            continue
        key = (res, line[21], line[22:26].strip(), line[26].strip())
        groups.setdefault(key, []).append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return [{"name": "%s_%s%s%s" % (k[0], k[1].strip(), k[2], k[3]), "xyz": np.array(v)}
            for k, v in groups.items() if len(v) >= min_atoms]


def region_stats(cells, xyz, region):
    verts = xyz[np.asarray(cells, int)[np.asarray(region["tetra_indices"], int)]]
    a, b, c, d = (verts[:, i] for i in range(4))
    volume = float(np.abs(np.einsum("ij,ij->i", np.cross(b - a, c - a), d - a)).sum() / 6.0)
    return verts.reshape(-1, 3).mean(axis=0), volume


def rankings(pockets, freevol=None):
    idx = list(range(len(pockets)))
    out = {"support": idx, "tetvol": sorted(idx, key=lambda i: -pockets[i]["tetvol"])}
    if freevol is not None:
        out["freevol"] = sorted(idx, key=lambda i: -freevol.get(pockets[i]["region_id"], 0.0))
    return out


def dca_rank(order, dists, threshold):
    for pos, i in enumerate(order, 1):
        if dists[i] <= threshold:
            return pos
    return None


def evaluate_run(pdb_text, complex_path, manifest_path, results_path, threshold=4.0, min_atoms=6, classes=None):
    ligands = parse_ligands(pdb_text, min_atoms)
    cells = np.asarray(json.loads(Path(complex_path).read_text(encoding="utf-8-sig"))["cells_idx"], int)
    xyz = np.asarray(json.loads(Path(manifest_path).read_text(encoding="utf-8-sig"))["coordinates"], float)
    regions = [r for r in json.loads(Path(results_path).read_text(encoding="utf-8-sig"))["regions"]
               if (classes is None or r.get("classification") in classes) and len(r.get("tetra_indices", [])) > 0]
    pockets = []
    for r in regions:
        center, vol = region_stats(cells, xyz, r)
        pockets.append({"region_id": r["region_id"], "center": center, "tetvol": vol})
    measures = Path(results_path).with_name("analytic_measures.json")
    freevol = None
    if measures.is_file():
        freevol = {r["region_id"]: r["free_volume_A3"] for r in json.loads(measures.read_text(encoding="utf-8"))["regions"]}
    orders = rankings(pockets, freevol)
    rows = []
    for lig in ligands:
        dists = [float(np.min(np.linalg.norm(lig["xyz"] - p["center"], axis=1))) for p in pockets]
        row = {"ligand": lig["name"], "ligand_atoms": len(lig["xyz"]), "n_regions": len(pockets),
               "min_dca_A": min(dists) if dists else None}
        for name, order in orders.items():
            row["rank_" + name] = dca_rank(order, dists, threshold)
        rows.append(row)
    return {"n_regions": len(pockets), "ligands": rows, "rankings": sorted(orders)}


def locate(pdir):
    cx = max(Path(pdir).rglob("cast_complex_all_dims.json"), key=lambda p: p.stat().st_mtime)
    manifest = cx.parent / "manifest.json"
    results = max(cx.parent.rglob("results.json"), key=lambda p: p.stat().st_mtime)
    if not manifest.is_file():
        raise FileNotFoundError("manifest.json missing next to " + str(cx))
    return cx, manifest, results


def run_one(pdb, outroot, opts, runner=subprocess.run):
    pdb = Path(pdb)
    pdir = Path(outroot) / pdb.stem.lower()
    stamp = {"radius_model": opts["radius_model"], "probe": opts["probe"], "measures": opts["measures"], "clean": bool(opts.get("clean"))}
    status_path = pdir / "batch_status.json"
    if status_path.is_file() and not opts.get("force"):
        old = json.loads(status_path.read_text(encoding="utf-8"))
        if old.get("stamp") == stamp and old.get("status") == "ok":
            return old
    pdir.mkdir(parents=True, exist_ok=True)
    started = time.time()
    status = {"pdb": pdb.stem.lower(), "stamp": stamp, "status": "ok", "error": "", "measures_error": ""}
    target = pdb
    if opts.get("clean"):
        from pdb_clean import clean_pdb_text
        target = pdir / (pdb.stem.lower() + "_clean.pdb")
        target.write_text(clean_pdb_text(pdb.read_text(encoding="utf-8", errors="replace")), encoding="utf-8")
    cmd = [opts["python"], str(HERE / "app.py"), "pdb", str(target), "--alpha-squared", "0", "--radius-model",
           opts["radius_model"], "--probe-radius", str(opts["probe"]), "--samples", "0", "--out", str(pdir)]
    try:
        proc = runner(cmd, cwd=str(HERE), capture_output=True, text=True, timeout=opts["timeout"])
        if proc.returncode != 0:
            status.update(status="failed", error=((proc.stderr or "") + (proc.stdout or ""))[-600:].strip())
    except subprocess.TimeoutExpired:
        status.update(status="timeout", error="timeout after %s s" % opts["timeout"])
    if status["status"] == "ok":
        try:
            cx, manifest, results = locate(pdir)
            status.update(complex=str(cx), manifest=str(manifest), results=str(results))
            if opts["measures"] == "all":
                m = runner([opts["python"], str(HERE / "analytic_report.py"), str(cx), str(manifest), str(results),
                            "--probe", str(opts["probe"]), "--workers", str(opts["workers"])],
                           cwd=str(HERE), capture_output=True, text=True, timeout=opts["timeout"])
                if m.returncode != 0:
                    status["measures_error"] = ((m.stderr or "") + (m.stdout or ""))[-600:].strip()
        except subprocess.TimeoutExpired:
            status["measures_error"] = "timeout in analytic_report"
        except (FileNotFoundError, ValueError) as exc:
            status.update(status="failed", error="outputs not found: %s" % exc)
    status["seconds"] = round(time.time() - started, 1)
    status_path.write_text(json.dumps(status, indent=2), encoding="utf-8")
    return status


def summarize(ligand_rows, run_rows, ks=(1, 3, 5)):
    names = sorted({k[5:] for r in ligand_rows for k in r if k.startswith("rank_")})
    out = {"proteins_attempted": len(run_rows), "proteins_ok": sum(r["status"] == "ok" for r in run_rows),
           "ligands_total": len(ligand_rows), "ligands_in_ok_runs": sum(r["run_status"] == "ok" for r in ligand_rows),
           "rankings": {}}
    ok = [r for r in ligand_rows if r["run_status"] == "ok"]
    for name in names:
        entry = {}
        for k in ks:
            hit = lambda r: r.get("rank_" + name) is not None and r["rank_" + name] <= k
            entry["top%d_ok_runs" % k] = sum(hit(r) for r in ok) / len(ok) if ok else None
            entry["top%d_all_ligands" % k] = sum(hit(r) for r in ligand_rows) / len(ligand_rows) if ligand_rows else None
        out["rankings"][name] = entry
    return out


def collect_pdbs(args):
    pdbs = []
    if args.pdb_dir and not args.list:
        pdbs += sorted(Path(args.pdb_dir).glob("*.pdb"))
    if args.list:
        for line in Path(args.list).read_text(encoding="utf-8-sig").splitlines():
            for token in line.split("#", 1)[0].replace(",", " ").split():
                p = Path(token) if Path(token).suffix else Path(args.pdb_dir or ".") / (token.lower() + ".pdb")
                if not p.is_file():
                    print("MISSING:", p, flush=True)
                else:
                    pdbs.append(p)
    pdbs = list(dict.fromkeys(pdbs))
    return pdbs[:args.limit] if args.limit else pdbs


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--pdb-dir", type=Path)
    ap.add_argument("--list", type=Path, help="codes or paths, one per line; codes are looked up in --pdb-dir")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--radius-model", default="castp_protor")
    ap.add_argument("--probe", type=float, default=1.4)
    ap.add_argument("--measures", choices=("none", "all"), default="none", help="all = also run analytic_report (slow)")
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--workers", type=int, default=4, help="workers of analytic_report per protein")
    ap.add_argument("--timeout", type=int, default=1800)
    ap.add_argument("--threshold", type=float, default=4.0)
    ap.add_argument("--min-ligand-atoms", type=int, default=6)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--clean", action="store_true", help="run on a cleaned copy: first model, one conformation, no hydrogens")
    ap.add_argument("--classes", default="all", help="comma-separated region classes to score (e.g. pocket,cavity) or all")
    args = ap.parse_args(argv)
    if not args.pdb_dir and not args.list:
        ap.error("give --pdb-dir and/or --list")
    pdbs = collect_pdbs(args)
    if not pdbs:
        ap.error("no PDB files found")
    args.out.mkdir(parents=True, exist_ok=True)
    opts = {"python": sys.executable, "radius_model": args.radius_model, "probe": args.probe, "measures": args.measures,
            "timeout": args.timeout, "workers": args.workers, "force": args.force, "clean": args.clean}
    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
        futures = []
        for p in pdbs:
            futures.append((p, pool.submit(run_one, p, args.out, opts)))
        run_rows, ligand_rows = [], []
        for p, fut in futures:
            st = fut.result()
            row = {k: st.get(k, "") for k in ("pdb", "status", "seconds", "error", "measures_error")}
            text = p.read_text(encoding="utf-8", errors="replace")
            ligs = None
            if st["status"] == "ok":
                try:
                    ev = evaluate_run(text, st["complex"], st["manifest"], st["results"], args.threshold, args.min_ligand_atoms,
                                  None if args.classes == "all" else tuple(args.classes.split(",")))
                    row["n_regions"] = ev["n_regions"]
                    ligs = ev["ligands"]
                except (OSError, ValueError, KeyError) as exc:
                    row.update(status="failed", error="evaluation: %s" % exc)
            if ligs is None:
                ligs = [{"ligand": l["name"], "ligand_atoms": len(l["xyz"])} for l in parse_ligands(text, args.min_ligand_atoms)]
            for l in ligs:
                l.update(pdb=row["pdb"], run_status=row["status"])
                ligand_rows.append(l)
            row["n_ligands"] = len(ligs)
            run_rows.append(row)
            print("%-6s %-8s regions=%s ligands=%d %s" % (row["pdb"], row["status"], row.get("n_regions", "-"), len(ligs), row["error"][:80]), flush=True)
    for name, rows in (("batch_runs.csv", run_rows), ("batch_ligands.csv", ligand_rows)):
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with open(args.out / name, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)
    summary = summarize(ligand_rows, run_rows)
    summary.update(settings={"radius_model": args.radius_model, "probe": args.probe, "threshold_A": args.threshold,
                             "measures": args.measures, "min_ligand_atoms": args.min_ligand_atoms})
    (args.out / "batch_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
