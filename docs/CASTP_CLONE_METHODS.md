# pycasta_cast: CASTp-style pocket measures (methods, validation, limits)

Status: research code, 2026-11-27. Not certified equivalent to the 1998 CAST program or to the CASTp server.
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

- One protein tested (1FKF). Radii types are assigned by our own residue/atom table.
- Mouth area/circumference (SA and MS) do not reproduce CASTp; the CASTp definition is not documented in the
  sources consulted. They are reported as approximate.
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

This is a project decision, not a statement about CASTp behaviour: the model remains not certified equivalent to CASTp. Phosphorus (for example phosphorylated THR/SER written as ATOM records) has no radius in the table and is still rejected; in COACH420 this affects 4 of 420 proteins (1h1pa, 1h1sa, 1ydse, 1ydte). `castp_protor` is unchanged and keeps rejecting every element other than C, N, O, S.

## Limiti noti su COACH420 (castp_protor_se)

- Il modello rifiuta elementi diversi da C, N, O, S. Il selenio della selenometionina e' trattato come zolfo (`castp_protor_se`).
- Quattro strutture contengono residui fosforilati (atomo P sotto THR/SER) e falliscono: 1h1pa (pThr161), 1h1sa (pThr161), 1ydse (pThr183, pSer324), 1ydte (pThr183, pSer324). I loro 4 ligandi sono contati come mancati (4 su 653, 0,6 %).
- Nessun raggio e' stato inventato per il fosforo: non esiste una fonte CASTp verificata per questo valore.

## Benchmark Huang-Schroeder (48 strutture bound), castp_protor_se

- Strutture: 48 complessi bound (codici dalla Tabella 1 di MSPocket), scaricati da RCSB; preparazione con `prep_huang48.py`.
- Recettore: catene ATOM con almeno un atomo a 4,0 A o meno dal ligando; niente acqua, ioni, idrogeni, altri HETATM; una conformazione (altloc vuoto o A); primo modello.
- Ligando: una sola copia (catena con ID piu' basso). 1apu e 1pso: tutta la catena I. 1ida: 0PO. 2tmn: 0FA. 4phv: solo il residuo B100 (due orientazioni di VAC).
- Valutazione: `batch_pycasta.py --radius-model castp_protor_se --probe 1.4 --clean`, DCA dal centro di ogni regione (tutte le classi), soglia 4,0 A.
- Risultato: top-1 56,3 %, top-3 83,3 %, top-5 83,3 % (48 ligandi); 42/48 con almeno una regione entro 4 A. Nessuna ottimizzazione su questo set.
- Non e' il criterio PPc sulle tasche del set originale: il confronto con i valori pubblicati di CAST (67 % e 83 %) e' indicativo.

## Confronto con CASTpFold reale sulle 48 bound

- CASTpFold (https://cfold.bme.uic.edu/castpfold/) eseguito il 2026-12-01 su 48 recettori senza HETATM (stessi file del clone). Valutazione con `castp_eval48.py`, tasche ordinate per indice (verificato: segue Vol_sa in tutte le 48).
- Criterio sul centroide (centroide degli atomi della tasca, soglia 4,0 A): top-1 58,3 %, top-3 81,2 %, top-5 83,3 %.
- Criterio sul contatto (almeno un atomo del ligando entro 4,0 A da un atomo di tasca; piu' permissivo): top-1 75,0 %, top-3 93,8 %, top-5 95,8 %.
- Clone castp_protor_se (DCA dal centro regione): top-1 56,3 %, top-3 83,3 %, top-5 83,3 %. Differenza dal centroide di CASTp: una struttura per soglia.
- Dettaglio per struttura: docs/castp_real_huang48.csv. I criteri non coincidono con il PPc della pubblicazione originale.

## Huang-Schroeder 48 bound: criterio sul contatto

Modello `castp_protor_se`, sonda 1,4 A, ligandi con almeno 6 atomi pesanti, 48/48 strutture. Script: `eval_contact.py`.

| Criterio | Top-1 | Top-3 | Top-5 |
|---|---|---|---|
| DCA 4 A dal centro, `support` | 27/48 (56,2%) | 40/48 (83,3%) | 40/48 (83,3%) |
| Contatto atomico 4 A, `support` | 34/48 (70,8%) | 46/48 (95,8%) | 46/48 (95,8%) |
| Contatto atomico 4 A, `tetvol` | 33/48 (68,8%) | 45/48 (93,8%) | 46/48 (95,8%) |

Casi non al primo posto col contatto: 12 al rango 2 o 3, 1blh al rango 14 (sito frammentato in regioni minuscole), 2pk4 senza regione a contatto (la piu vicina ha il centro a 8,4 A). In 1ulb il ligando sta in un connettore da 204 tetraedri il cui centro supera i 4 A: il DCA sul centro lo penalizza.

Limiti: set bound usato per mettere a punto il clone, nessuna verifica indipendente. Il contatto sugli atomi di rivestimento non e certificato come equivalente a quello di CASTp.

## Huang-Schroeder 48 unbound

Preparazione: `prep_huang48_unbound.py` sovrappone i Calpha identici (allineamento di sequenza per catena, Kabsch, esclusione degli scostamenti oltre 3 A) della proteina bound a quella unbound e porta il ligando bound nel sistema di coordinate dell'unbound. 47 coppie su 48: 3mth/6ins esclusa (nessuna sovrapposizione coerente, forte cambio conformazionale). Modello `castp_protor_se`, sonda 1,4 A, ligandi con almeno 6 atomi pesanti.

| Criterio | Top-1 | Top-3 | Top-5 |
|---|---|---|---|
| DCA 4 A dal centro, `support` | 29/47 (61,7%) | 37/47 (78,7%) | 41/47 (87,2%) |
| Contatto 4 A, `support` | 33/47 (70,2%) | 41/47 (87,2%) | 45/47 (95,7%) |
| Contatto 4 A, `tetvol` | 34/47 (72,3%) | 40/47 (85,1%) | 45/47 (95,7%) |

Stesse 47 strutture sul bound (contatto, `support`): 34/47 (72,3%), 45/47 (95,7%), 45/47 (95,7%). Dalle 47 coppie: 30 con rango invariato, 8 migliorano, 9 peggiorano (1mtw 1->7, 1pdz 1->5, 1hyt 1->4).

Limiti: il ligando unbound e il ligando bound portato per sovrapposizione (RMSD Calpha 0,14-1,39 A), non una posizione sperimentale. Il clone e stato messo a punto sul set bound.

## CASTpFold real vs clone, Huang-Schroeder 47 unbound

Unbound set: 47 receptors (3mth/6ins excluded: unreliable alignment, 1 inlier of 49 within 3 A). The ligand is the bound ligand transferred by superposition, not an experimental position. CASTp real results (47/47 matched) are in `docs/castp_real_huang47_unbound.csv`; evaluation script `castp_eval48.py`.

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
