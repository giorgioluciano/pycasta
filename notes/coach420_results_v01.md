# COACH420 benchmark: PyCASTa vs CASTpFold (v01, 2026-12-07 16:23)

## Setup
- Benchmark: COACH420, 420 structures, 653 ligands (min 6 ligand atoms, success threshold 4.0 A).
- PyCASTa models: castp_protor_se (416 structures) and castp_protor_se_p (4 phosphorus cases: 1h1pa, 1h1sa, 1ydse, 1ydte). P radius 1.82 A (NucProt P4H0u).
- Main run: C:\data\pycasta2_coach420_se. Patch run (--clean, same parameters): C:\data\pycasta2_coach420_se_p_clean. Merged: C:\data\pycasta2_coach420_merged (merge_batches.py, self-check OK).
- 420/420 structures ok; 653/653 ligands in ok runs.
- Fallback radii: 932,967 atoms, 211 without a ProtOr entry (0.023%): 171 SE of MET (S radius), 6 P and 18 phosphate O (handled by the _p model), 16 other non-standard names (0.0017%, per-element default radius).

## PyCASTa results (ligands found, out of 653)
| Ranking | Top-1 | Top-3 | Top-5 |
|---|---:|---:|---:|
| tetvol | 300 (0.4594) | 370 (0.5666) | 389 (0.5957) |
| support | 298 (0.4564) | 366 (0.5605) | 389 (0.5957) |

## CASTpFold, centroid criterion (out of 653)
Pocket position = centroid of the pocket atoms (.poc). A ligand is found at rank k if the centroid of the k-th pocket is within 4.0 A of any ligand atom. Same rule as eval_external.py.
| Ranking | Top-1 | Top-3 | Top-5 |
|---|---:|---:|---:|
| vol_ms | 289 (0.4426) | 366 (0.5605) | 383 (0.5865) |
| area_ms | 288 (0.4410) | 357 (0.5467) | 378 (0.5789) |
| area_sa | 287 (0.4395) | 369 (0.5651) | 385 (0.5896) |
| id (= vol_sa) | 283 (0.4334) | 368 (0.5636) | 388 (0.5942) |

## CASTpFold, atom-contact criterion (out of 653)
A ligand is found at rank k if any pocket atom of the k-th pocket is within 4.0 A of any ligand atom. This is a lenient upper bound; there is no equivalent measure for PyCASTa regions yet, so it is not comparable with the table above.
| Ranking | Top-1 | Top-3 | Top-5 |
|---|---:|---:|---:|
| area_ms | 416 | 491 | 513 |
| vol_ms | 410 | 497 | 522 |
| area_sa | 405 | 496 | 526 |
| id (= vol_sa) | 402 | 500 | 527 |

## Notes
- CASTp pocket ID order equals the Vol_sa ordering (identical results for id and vol_sa).
- Two inputs were submitted: coach420_prot (protein only) and coach420_withlig. Centroid results are identical in the two; contact results differ by at most one ligand at top-5. No HETATM lines appear in any withlig .poc file.
- coach420_prot has one failed job (2g25A, empty folder, 2 ligands counted as missed); coach420_withlig has no failures.
- The gap between the two CASTp criteria (about 18-20 points) shows that the result depends on how pocket position is defined.
- PyCASTa is ahead of CASTp by 9-17 ligands at top-1 and by 1-5 at top-3 and top-5 (except area_ms), under the centroid criterion. No paired per-ligand comparison yet.

## Commands
python merge_batches.py --main C:\data\pycasta2_coach420_se --patch C:\data\pycasta2_coach420_se_p_clean --out C:\data\pycasta2_coach420_merged
python count_fallback_atoms.py --pdb-dir C:\data\coach420 --map nucprot_protor_map.csv --out fallback_atoms.csv
python eval_castp.py --root C:\data\coach420 --castp-dir C:\data\castp_real\coach420_prot --out C:\data\eval_castp_prot_centroid
python eval_castp.py --root C:\data\coach420 --castp-dir C:\data\castp_real\coach420_prot --mode contact --out C:\data\eval_castp_prot_contact
(the same two with --castp-dir ...\coach420_withlig and outputs eval_castp_withlig_centroid / eval_castp_withlig_contact)

## Open items
- Paired per-ligand comparison PyCASTa vs CASTp.
- Readers for the other methods in C:\data\coach420 (deepsite, fpocket, metapocket2, sitehound; p2rank is handled by eval_external.py).
- Atom-contact measure for PyCASTa regions.
- Re-download of 2g25A for coach420_prot (optional).
## Script versions

- batch_pycasta.py: SHA256 6211103B340CB0B0C5B6D388AE8B2AFE157C27D361ED969DE9455F446D7B2F02
- merge_batches.py: SHA256 720AE370491B21C76534787FAA6EC5960C0AAA95C51D55684CEDEF1A866C2D97
- eval_external.py: SHA256 3848FA671F86548ECCF810D3934F49D32EB39AD4C0A640D0FE645E3CE599F693
- eval_castp.py: SHA256 27A8AA1E86BE7ADCB082987486F38941E4EDC8C8524883AC8EA858368AD3290D
- count_fallback_atoms.py: SHA256 C5D1F6AED5CB72FC17E7019D2884BE356D5F312366935FC17AEB5D8109137E29
