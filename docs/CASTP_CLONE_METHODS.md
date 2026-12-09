# pycasta_cast: CASTp-style pocket measures (methods, validation, limits)

Status: research code, 2026-11-27. PyCASTa follows the CASTp method as described in the literature (ProtOr radii, weighted alpha complex at alpha = 0, CASTp-style pocket and mouth definitions). The CASTp source code is not available, so equivalence cannot be certified; agreement with CASTp is established only empirically (sections 4 to 5 and the benchmarks below).
Target: reproduce CASTp 3.0 SA (solvent-accessible) pocket volume and area as closely as possible.

## 1. Pipeline

1. Radii: ProtOr radii (Tsai et al. 1999, as tabulated by CASTpFold) per atom type, plus the probe (1.4 A).
   Types are assigned from residue and atom name (castp_radii.py); hydrogens ignored; ligand/HETATM not used.
2. Exact backend (CGAL, EPECK): weighted (regular) triangulation, alpha complex K at alpha = 0.
   Degenerate predicates are rejected; no symbolic perturbation.
3. Regions (cast_alpha.py): tetrahedra not in K and not reachable from outside, connected through faces not in K.
   Mouths: boundary triangles of a region that are not in K, grouped by shared non-K simplices.

## 2. Measures (SA model, radii = base + probe)

- Union volume/area (analytic_measures.py, analytic_union.py): inclusion-exclusion over the simplices of K,
  sum of (-1)^dim of the exact volume/area of the intersection of the balls of each simplex.
- Pocket free volume and lining area (analytic_polytope.py, analytic_geometric.py): the identity
  1_U(x) = sum over K of (-1)^dim 1_{B_sigma}(x) holds pointwise, so for a tetrahedron R:
  |U cap R| = sum (-1)^dim |B_sigma cap R| and the same for the sphere area inside R.
  Free volume = |R| - |U cap R|; lining area = boundary of U inside R. All atoms count.
- Mouth free area, SA (analytic_geometric.py): |triangle| - |U cap triangle| with the same identity in 2D.
  Not comparable with the CASTp SA mouth area (definition not understood).
- Mouth area/circumference, MS-like (analytic_mouth_ms.py), bare radii (r - probe), only the triangle's own
  three atoms: area = triangle minus the union of its vertex disks; circumference = circle arcs bounding the
  free region + uncovered parts of rim edges. APPROXIMATE: CASTp mouths are rounder (see section 4).
- Variants kept for comparison: vertex-only (CAST-style) free volume and lining (analytic_pockets.py,
  analytic_surface.py). They differ from the all-atom geometry by 10-38% and are NOT used as the result.

## 3. Verification

- Exact primitives: two-ball lens (closed form), solid angle of a vertex ball, large-ball limit; Monte Carlo
  for 3-6 balls and for ball-tetrahedron/triangle intersections; full inclusion-exclusion unions.
- 1FKF, legacy per-element radii: union volume 20414 A^3 and area 5963 A^2, z = -0.63 / -0.17 vs Monte Carlo.
- Per-region exact free volume and lining area vs independent Monte Carlo (all atoms): |z| <= 2.2.
- Runs are deterministic (identical numbers across repeated runs).
- Tests: python -m unittest discover -s . -p "test*.py"

## 4. Comparison with CASTp (1FKF, ProtOr radii, probe 1.4; CASTp values from the server output)

7 regions, 5 mouths, mouth triangle counts 14/4/5/1/1: identical to CASTp.

| CASTp pocket | Vol SA (CASTp / ours) A^3 | Area SA (CASTp / ours) A^2 |
|---|---|---|
| 1 | 74.053 / 74.338 | 105.898 / 105.01 |
| 4 (cavity) | 1.529 / 1.529 | 10.602 / 10.60 |
| 3 | 2.298 / 2.312 | 9.325 / 8.60 |
| 2 | 2.600 / 2.529 | 6.780 / 6.77 |
| 5 | 0.104 / 0.104 | 1.361 / 1.36 |
| 6 (cavity) | 0.058 / 0.054 | 1.306 / 1.20 |
| 7 | 0.001 / 0.000 | 0.063 / 0.06 |

The pairing of pockets is by class, volume order and triangle counts; the CASTp table was read from a
concatenated text (trailing zeros of some columns may be lost).
MS mouth (ours vs CASTp): area +8..19%, circumference +13..40%; CASTp mouth shapes are rounder.

## 5. Known limits

- The CASTp source code is not available. This implementation follows the method as described in the literature, so equivalence to CASTp cannot be certified; agreement is established only empirically.
- The region-by-region comparison with CASTp (section 4) covers one protein, 1FKF: pocket volumes agree within about 3%, SA areas differ by up to about 8%, and mouth area and circumference (MS-like) are approximate (area +8..19%, circumference +13..40%).
- Pocket ranking was compared with CASTp/CASTpFold on COACH420 (420 structures, 653 ligands) and on the Huang-Schroeder set (48 bound, 47 unbound). On Huang-Schroeder the differences are 1-3 structures out of 47 and not distinguishable from noise.
- The bound Huang-Schroeder set was used to tune the clone, and the analytic ranking was introduced after seeing the results; neither is an independent validation.
- Mouth area/circumference (SA and MS) do not reproduce CASTp; the CASTp definition is not documented in the sources consulted.
- Pocket merging rule for tetrahedra sharing only an edge (flow to different sinks) is not audited.
- Only alpha = 0 is supported; molecular-surface (MS) pocket volume/area are not implemented.
- physical_analytic_measures_computed stays false in results.json until the measures are integrated.

## 6. Reproduce

    python castp_radii.py --pdb 1fkf.pdb --manifest manifest.json --probe 1.4 --out radii.json --manifest-out manifest_protor.json
    python app.py radii manifest.json --radii-file radii.json --samples 0 --out out
    python analytic_geometric.py out/.../cast_complex_all_dims.json manifest_protor.json out/.../results.json
    python analytic_mouth_ms.py manifest_protor.json out/.../results.json --probe 1.4
## castp_protor_se (selenomethionine input normalization)

`castp_protor_se` is `castp_protor` plus one documented normalization. An atom named `SE` with element `SE` in a residue named `MET` (selenomethionine deposited as ATOM records, as in part of COACH420) is assigned element `S` for the radius lookup only. It receives the ProtOr default radius for sulfur (1.77 A), the same as methionine sulfur. Coordinates are unchanged. `SE` in any other residue is still rejected, and each assignment records `normalized_from: SE`.

This is a project decision, not a statement about CASTp behaviour: the model remains not certified equivalent to CASTp. Phosphorus (for example phosphorylated THR/SER written as ATOM records) has no radius in the ProtOr table and is still rejected by `castp_protor_se`; in COACH420 this affects 4 of 420 proteins (1h1pa, 1h1sa, 1ydse, 1ydte), which are run with `castp_protor_se_p` (next section). `castp_protor` is unchanged and keeps rejecting every element other than C, N, O, S.

## castp_protor_se_p (phosphorus patch)

`castp_protor_se_p` is `castp_protor_se` plus one radius: P atoms receive 1.82 A (NucProt P4H0u). Phosphate oxygens keep their existing ProtOr radii. This is a project decision, not a statement about CASTp behaviour, and the model remains not certified equivalent to CASTp. In the COACH420 benchmark it is used only for the four proteins with phosphorylated residues; the other 416 use `castp_protor_se`. The patch run uses the same parameters (`--clean`), and `benchmarks/merge_batches.py` merges the two runs into the 420-structure result.

## Known limitations on COACH420 (castp_protor_se)

- The model rejects elements other than C, N, O and S. The selenium of selenomethionine is treated as sulfur (`castp_protor_se`).
- Four structures contain phosphorylated residues (a P atom under THR/SER) and are rejected by `castp_protor_se`: 1h1pa (pThr161), 1h1sa (pThr161), 1ydse (pThr183, pSer324), 1ydte (pThr183, pSer324). They are re-run with `castp_protor_se_p` and merged into the COACH420 result (420 structures, 653 ligands).
- The phosphorus radius (1.82 A, NucProt P4H0u) is a project choice: there is no verified CASTp source for this value.

## Huang-Schroeder benchmark (48 bound structures), castp_protor_se

- Structures: 48 bound complexes (codes from Table 1 of MSPocket), downloaded from RCSB; prepared with `benchmarks/prep_huang48.py`.
- Receptor: ATOM chains with at least one atom within 4.0 A of the ligand; no water, ions, hydrogens or other HETATM; one conformation (altloc blank or A); first model.
- Ligand: a single copy (chain with the lowest ID). 1apu and 1pso: the whole chain I. 1ida: 0PO. 2tmn: 0FA. 4phv: only residue B100 (two orientations of VAC).
- Evaluation: `pycasta2 batch --radius-model castp_protor_se --probe 1.4 --clean`, DCA from the center of each region (all classes), threshold 4.0 A.
- Result: top-1 56.3%, top-3 83.3%, top-5 83.3% (48 ligands); 42/48 with at least one region within 4 A. No optimization on this set.
- This is not the PPc criterion on the pockets of the original set: the comparison with the published CAST values (67% and 83%) is indicative.

## Comparison with the real CASTpFold on the 48 bound structures

- CASTpFold (https://cfold.bme.uic.edu/castpfold/) run on 2026-12-01 on 48 receptors without HETATM (same files as the clone). Evaluation with a script that is not included in this branch, pockets sorted by index (verified: it follows Vol_sa in all 48).
- Centroid criterion (centroid of the pocket atoms, threshold 4.0 A): top-1 58.3%, top-3 81.2%, top-5 83.3%.
- Contact criterion (at least one ligand atom within 4.0 A of a pocket atom; more permissive): top-1 75.0%, top-3 93.8%, top-5 95.8%.
- castp_protor_se clone (DCA from the region center): top-1 56.3%, top-3 83.3%, top-5 83.3%. Difference from the CASTp centroid: one structure per threshold.
- Per-structure detail: docs/castp_real_huang48.csv. The criteria do not coincide with the PPc of the original publication.

## Huang-Schroeder 48 bound: contact criterion

Model `castp_protor_se`, probe 1.4 A, ligands with at least 6 heavy atoms, 48/48 structures. Script: `benchmarks/eval_contact.py`.

| Criterion | Top-1 | Top-3 | Top-5 |
|---|---|---|---|
| DCA 4 A from the center, `support` | 27/48 (56.2%) | 40/48 (83.3%) | 40/48 (83.3%) |
| Atomic contact 4 A, `support` | 34/48 (70.8%) | 46/48 (95.8%) | 46/48 (95.8%) |
| Atomic contact 4 A, `tetvol` | 33/48 (68.8%) | 45/48 (93.8%) | 46/48 (95.8%) |

Cases not ranked first with contact: 12 at rank 2 or 3, 1blh at rank 14 (site fragmented into tiny regions), 2pk4 with no contacting region (the closest has its center 8.4 A away). In 1ulb the ligand sits in a connector of 204 tetrahedra whose center is beyond 4 A: DCA on the center penalizes it.

Limitations: the bound set was used to tune the clone, with no independent verification. Contact on the lining atoms is not certified as equivalent to the one in CASTp.

## Huang-Schroeder 48 unbound

Preparation: `benchmarks/prep_huang48_unbound.py` superimposes the identical C-alpha atoms (per-chain sequence alignment, Kabsch, excluding deviations above 3 A) of the bound protein onto the unbound one and moves the bound ligand into the unbound coordinate system. 47 pairs out of 48: 3mth/6ins is excluded (no consistent superposition, strong conformational change). Model `castp_protor_se`, probe 1.4 A, ligands with at least 6 heavy atoms.

| Criterion | Top-1 | Top-3 | Top-5 |
|---|---|---|---|
| DCA 4 A from the center, `support` | 29/47 (61.7%) | 37/47 (78.7%) | 41/47 (87.2%) |
| Contact 4 A, `support` | 33/47 (70.2%) | 41/47 (87.2%) | 45/47 (95.7%) |
| Contact 4 A, `tetvol` | 34/47 (72.3%) | 40/47 (85.1%) | 45/47 (95.7%) |

Same 47 structures on the bound set (contact, `support`): 34/47 (72.3%), 45/47 (95.7%), 45/47 (95.7%). Of the 47 pairs: 30 keep the same rank, 8 improve, 9 get worse (1mtw 1->7, 1pdz 1->5, 1hyt 1->4).

Limitations: the unbound ligand is the bound ligand carried over by superposition (C-alpha RMSD 0.14-1.39 A), not an experimental position. The clone was tuned on the bound set.

## CASTpFold real vs clone, Huang-Schroeder 47 unbound

Unbound set: 47 receptors (3mth/6ins excluded: unreliable alignment, 1 inlier of 49 within 3 A). The ligand is the bound ligand transferred by superposition, not an experimental position. CASTp real results (47/47 matched) are in `docs/castp_real_huang47_unbound.csv`; the evaluation script is not included in this branch.

Contact criterion (4 A from any pocket atom), top-1 / top-3 / top-5:

| Method | Top-1 | Top-3 | Top-5 |
|---|---|---|---|
| CASTp real | 31/47 | 44/47 | 47/47 |
| Clone, support ranking | 33/47 | 41/47 | 45/47 |
| Clone, tetvol ranking | 34/47 | 40/47 | 45/47 |
| Clone, analytic ranking | 31/47 | 45/47 | 47/47 |

DCA criterion (4 A from pocket centroid):

| Method | Top-1 | Top-3 | Top-5 |
|---|---|---|---|
| CASTp real | 27/47 | 40/47 | 42/47 |
| Clone, support ranking | 29/47 | 37/47 | 41/47 |
| Clone, tetvol ranking | 30/47 | 36/47 | 41/47 |
| Clone, analytic ranking | 27/47 | 41/47 | 42/47 |

Caveats: differences are 1-3 structures out of 47 and not distinguishable from noise. The analytic ranking was introduced after seeing the results, so this is not an independent validation. The clone is experimental and not certified equivalent to CASTp.
